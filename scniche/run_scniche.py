"""Run scNiche (ZJUFanLab/scNiche) from a YAML config.

Follows the authors' tutorial (vendor/scNiche/tutorial/tutorial_STARmap.ipynb): normalize_total/log1p ->
sn.pp.cal_spatial_neighbors (cell-type composition view) -> sn.pp.cal_spatial_exp (neighbour expression view)
-> sn.pp.prepare_data -> sn.tr.Runner(...).fit(lr, epochs) -> sn.tr.clustering(target_k).
Needs a cell-type column. Output contract: labels.csv, embedding.csv (X_scniche), coordinates.csv, run_metadata.json.
"""
from __future__ import annotations

import argparse
import sys
from datetime import datetime
from pathlib import Path

sys.stdout.reconfigure(errors="replace")
REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT))

import numpy as np
import pandas as pd  # noqa: E402
import scanpy as sc  # noqa: E402
import torch  # noqa: E402
import scniche as sn  # noqa: E402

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
    native = out_dir / "native_results"
    native.mkdir(parents=True, exist_ok=True)
    t0 = datetime.now()
    sn.pp.set_seed()   # authors' fixed seed helper (123); overridden by `seed` in the config for multi-seed runs
    seed = int(cfg.get("seed", 123))
    import random, dgl, torch
    random.seed(seed); np.random.seed(seed); torch.manual_seed(seed); dgl.random.seed(seed)

    inp = cfg["input"]
    adata = load_input(cfg)
    ct = inp.get("cell_type_key", "cell_type")
    if ct not in adata.obs:
        raise ValueError(f"scNiche needs a cell-type column; '{ct}' not in obs ({list(adata.obs.columns)})")
    adata = adata[~adata.obs[ct].isna()].copy()
    adata.obs[ct] = adata.obs[ct].astype(str).astype("category")
    spatial_key = inp.get("spatial_key", "spatial")
    if spatial_key != "spatial":
        adata.obsm["spatial"] = adata.obsm[spatial_key]
    counts_layer = inp.get("counts_layer", "counts")
    if counts_layer and counts_layer in adata.layers:
        adata.X = adata.layers[counts_layer].copy()
    n = inp.get("subsample_n_obs")
    if n and adata.n_obs > n:
        sc.pp.subsample(adata, n_obs=int(n), random_state=0)
        log(f"Subsampled to {adata.n_obs} cells")
    sample_key = inp.get("sample_key")
    if sample_key and sample_key in adata.obs and adata.obs[sample_key].nunique() > 1:
        raise ValueError("scNiche runner handles one sample per run (tutorial); run prepared sample folders separately")
    log(f"Input: {adata.n_obs} cells x {adata.n_vars} genes, {adata.obs[ct].nunique()} cell types")

    # ---- tutorial cell 2
    sc.pp.normalize_total(adata, target_sum=float(cfg.get("preprocess", {}).get("target_sum", 1e4)))
    sc.pp.log1p(adata)
    g = cfg.get("spatial_graph", {})
    mode = g.get("mode", "KNN")
    cutoff = g.get("k_cutoff", 30) if mode == "KNN" else g.get("rad_cutoff", 20)
    kw = {"k_cutoff": cutoff} if mode == "KNN" else {"rad_cutoff": cutoff}
    adata = sn.pp.cal_spatial_neighbors(adata=adata, celltype_key=ct, mode=mode, verbose=False, **kw)
    adata = sn.pp.cal_spatial_exp(adata=adata, mode=mode, is_pca=bool(g.get("is_pca", True)),
                                  n_comps=int(g.get("n_comps", 10)), verbose=False, **kw)
    adata = sn.pp.prepare_data(adata=adata, verbose=False)
    log(f"Views prepared ({mode} cutoff {cutoff}, pca comps {g.get('n_comps', 10)})")

    tr = cfg.get("training", {})
    device = "cuda:0" if torch.cuda.is_available() and tr.get("use_cuda_if_available", True) else "cpu"
    model = sn.tr.Runner(adata=adata, device=device, verbose=False)
    log(f"Runner.fit lr={tr.get('lr', 0.01)} epochs={tr.get('epochs', 100)} device={device} ...")
    adata = model.fit(lr=float(tr.get("lr", 0.01)), epochs=int(tr.get("epochs", 100)))
    log(f"Embedding X_scniche: {adata.obsm['X_scniche'].shape}")

    cl = cfg.get("clustering", {})
    target_k = int(cl.get("target_k", 10))
    adata = sn.tr.clustering(adata=adata, target_k=target_k, clustering_method=cl.get("method", "kmeans"),
                             resolution=float(cl.get("resolution", 0.5)), n_neighbor=int(cl.get("n_neighbor", 20)))
    log(f"Niches: {adata.obs['scNiche'].nunique()} ({cl.get('method', 'kmeans')}, target {target_k})")

    # ---- outputs
    obs = adata.obs
    pd.DataFrame({"cell_id": obs.index, "label": obs["scNiche"].astype(str).values}).to_csv(out_dir / "labels.csv", index=False)
    pd.DataFrame(adata.obsm["X_scniche"], index=obs.index).rename_axis("cell_id").to_csv(out_dir / "embedding.csv")
    pd.DataFrame(adata.obsm["spatial"][:, :2], index=obs.index, columns=["x", "y"]).rename_axis("cell_id").to_csv(out_dir / "coordinates.csv")
    pd.crosstab(obs["scNiche"], obs[ct]).rename_axis(index="niche").to_csv(native / "niche_composition_counts.csv")
    if "loss" in adata.uns:
        pd.DataFrame({"loss": list(adata.uns["loss"])}).to_csv(native / "training_loss.csv", index_label="epoch")
    write_metadata(out_dir, "scNiche", cfg, {
        "package_versions": package_versions(["scniche", "dgl", "torch", "scanpy", "squidpy"]),
        "scniche_source": str(Path(sn.__file__).resolve()), "device": device,
        "n_cells": int(adata.n_obs), "n_genes": int(adata.n_vars), "label_column": "scNiche", "embedding": "X_scniche",
        "n_clusters": int(obs["scNiche"].nunique()), "n_clusters_target": target_k}, t0)
    log(f"Status: success. Outputs in {out_dir}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
