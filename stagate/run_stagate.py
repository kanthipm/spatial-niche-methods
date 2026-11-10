"""Run STAGATE (QIFEIDKN/STAGATE_pyG) from a YAML config.

Follows the authors' pyG tutorial (stagate.readthedocs.io T7): filter_genes -> highly_variable_genes (seurat_v3)
-> normalize_total(1e4) -> log1p -> STAGATE_pyG.Cal_Spatial_Net(rad_cutoff | k_cutoff) -> train_STAGATE
-> sc.pp.neighbors(use_rep='STAGATE') -> louvain/leiden.  Writes the output contract + native results.
"""
from __future__ import annotations

import argparse
import sys
from datetime import datetime
from pathlib import Path

sys.stdout.reconfigure(errors="replace")
REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT))

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import scanpy as sc  # noqa: E402
import torch  # noqa: E402
import STAGATE_pyG  # noqa: E402

from common.cluster_search import cluster_to_target  # noqa: E402
from common.anndata_io import (anndata_from_csv, anndata_from_prepared, load_config, package_versions,  # noqa: E402
                               require_file, resolve, write_metadata)


def log(msg: str) -> None:
    print(f"[{datetime.now():%H:%M:%S}] {msg}", flush=True)


def load_input(cfg: dict):
    inp = cfg["input"]
    t = inp["type"]
    if t == "h5ad":
        return sc.read_h5ad(require_file(resolve(inp["path"]), "h5ad"))
    if t == "csv":
        return anndata_from_csv(inp)
    if t == "prepared":
        return anndata_from_prepared(inp.get("paths") or inp["path"])
    raise ValueError(f"unknown input.type {t}")


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--config", required=True)
    ap.add_argument("--run_id", default=None)
    a = ap.parse_args()
    cfg = load_config(a.config)
    if a.run_id:
        cfg["run_id"] = a.run_id
    out_dir = resolve(cfg["output_dir"]) / cfg["run_id"]
    out_dir.mkdir(parents=True, exist_ok=True)
    native = out_dir / "native_results"
    native.mkdir(exist_ok=True)
    t0 = datetime.now()
    seed = int(cfg.get("seed", 0))

    inp = cfg["input"]
    adata = load_input(cfg)
    spatial_key = inp.get("spatial_key", "spatial")
    counts_layer = inp.get("counts_layer", "counts")
    if counts_layer and counts_layer in adata.layers:
        adata.X = adata.layers[counts_layer].copy()
    if spatial_key != "spatial":
        adata.obsm["spatial"] = adata.obsm[spatial_key]
    n = inp.get("subsample_n_obs")
    if n and adata.n_obs > n:
        sc.pp.subsample(adata, n_obs=int(n), random_state=seed)
        log(f"Subsampled to {adata.n_obs} cells")
    sample_key = inp.get("sample_key")
    if sample_key and sample_key in adata.obs and adata.obs[sample_key].nunique() > 1:
        raise ValueError("STAGATE runner handles one sample per run (the tutorial builds one spatial net per section); "
                         "run each prepared sample folder separately")
    log(f"Input: {adata.n_obs} cells x {adata.n_vars} genes")

    # ---- preprocessing (tutorial cells 12-13)
    pp = cfg.get("preprocess", {})
    sc.pp.filter_genes(adata, min_cells=int(pp.get("min_cells", 50)))
    n_top = pp.get("n_top_genes")
    if n_top and adata.n_vars > int(n_top):
        sc.pp.highly_variable_genes(adata, flavor="seurat_v3", n_top_genes=int(n_top))
    else:
        adata.var["highly_variable"] = True   # targeted panel: use all genes
    sc.pp.normalize_total(adata, target_sum=float(pp.get("target_sum", 1e4)))
    sc.pp.log1p(adata)
    log(f"After filtering: {adata.n_obs} cells x {adata.n_vars} genes, {int(adata.var['highly_variable'].sum())} used")

    # ---- spatial network (tutorial cell 14)
    g = cfg.get("spatial_net", {})
    if g.get("k_cutoff"):
        STAGATE_pyG.Cal_Spatial_Net(adata, k_cutoff=int(g["k_cutoff"]), model="KNN")
    else:
        STAGATE_pyG.Cal_Spatial_Net(adata, rad_cutoff=float(g.get("rad_cutoff", 50)), model="Radius")
    STAGATE_pyG.Stats_Spatial_Net(adata)
    n_edges = int(adata.uns["Spatial_Net"].shape[0])
    log(f"Spatial net: {n_edges} edges, {n_edges / adata.n_obs:.1f} neighbours per cell")

    # ---- training (tutorial cell 15; train_STAGATE defaults = hidden [512,30], 1000 epochs, lr 1e-3)
    tr = cfg.get("training", {})
    device = torch.device("cuda:0" if torch.cuda.is_available() and tr.get("use_cuda_if_available", True) else "cpu")
    log(f"train_STAGATE n_epochs={tr.get('n_epochs', 1000)} hidden_dims={tr.get('hidden_dims', [512, 30])} device={device} ...")
    adata = STAGATE_pyG.train_STAGATE(adata, hidden_dims=list(tr.get("hidden_dims", [512, 30])),
                                      n_epochs=int(tr.get("n_epochs", 1000)), lr=float(tr.get("lr", 0.001)),
                                      weight_decay=float(tr.get("weight_decay", 1e-4)),
                                      gradient_clipping=float(tr.get("gradient_clipping", 5.0)),
                                      random_seed=seed, verbose=False, device=device)
    log(f"STAGATE embedding: {adata.obsm['STAGATE'].shape}")
    # save the embedding before clustering so a clustering failure does not lose the training run
    pd.DataFrame(adata.obsm["STAGATE"], index=adata.obs_names).rename_axis("cell_id").to_csv(out_dir / "embedding.csv")

    # ---- clustering (tutorial cells 16-17)
    cl = cfg.get("clustering", {})
    sc.pp.neighbors(adata, use_rep="STAGATE", random_state=seed)
    res = float(cl.get("resolution", 0.5))
    method = cl.get("method", "louvain")
    if method not in ("louvain", "leiden"):
        raise ValueError("clustering.method must be louvain or leiden (mclust needs rpy2 + R; not used here)")
    if cl.get("target_n_clusters"):   # equal-resolution rule
        res, _ = cluster_to_target(adata, int(cl["target_n_clusters"]), seed=seed, method=method, key_added="domain", log=log)
    elif method == "louvain":
        sc.tl.louvain(adata, resolution=res, random_state=seed, key_added="domain")
    elif method == "leiden":
        sc.tl.leiden(adata, resolution=res, random_state=seed, key_added="domain")
    else:
        raise ValueError("clustering.method must be louvain or leiden (mclust needs rpy2 + R; not used here)")
    if cl.get("umap", False):
        sc.tl.umap(adata, random_state=seed)
        pd.DataFrame(adata.obsm["X_umap"], index=adata.obs_names, columns=["UMAP1", "UMAP2"]).rename_axis("cell_id").to_csv(native / "umap.csv")
    log(f"Domains: {adata.obs['domain'].nunique()} ({method}, resolution {res})")

    # ---- outputs
    obs = adata.obs
    pd.DataFrame({"cell_id": obs.index, "label": obs["domain"].astype(str).values}).to_csv(out_dir / "labels.csv", index=False)
    pd.DataFrame(adata.obsm["spatial"][:, :2], index=obs.index, columns=["x", "y"]).rename_axis("cell_id").to_csv(out_dir / "coordinates.csv")
    adata.uns["Spatial_Net"].to_csv(native / "spatial_net_edges.csv", index=False)
    ct = inp.get("cell_type_key")
    if ct and ct in obs:
        pd.crosstab(obs["domain"], obs[ct]).rename_axis(index="domain").to_csv(native / "domain_composition_counts.csv")
    if cfg.get("save_h5ad", False):
        adata.write_h5ad(out_dir / "adata_with_results.h5ad")
    write_metadata(out_dir, "STAGATE", cfg, {
        "package_versions": package_versions(["STAGATE_pyG", "torch", "torch-geometric", "scanpy", "anndata"]),
        "stagate_source": str(Path(STAGATE_pyG.__file__).resolve()), "device": str(device),
        "n_cells": int(adata.n_obs), "n_genes": int(adata.n_vars), "n_edges": n_edges,
        "label_column": "domain", "embedding": "STAGATE", "n_clusters": int(obs["domain"].nunique())}, t0)
    log(f"Status: success. Outputs in {out_dir}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
