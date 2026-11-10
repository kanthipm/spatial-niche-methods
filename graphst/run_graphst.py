"""Run GraphST (JinmiaoChenLab/GraphST) from a YAML config.

Follows the authors' tutorial flow (GraphST constructor + train + GraphST.utils.clustering):
preprocess (HVG seurat_v3 3000 if > 3000 genes, normalize_total 1e4, log1p, scale) -> KNN interaction graph
-> contrastive labels + features -> GraphST(...).train() -> clustering(n_clusters, leiden|louvain|mclust).
NOTE: GraphST stores a dense n_cells x n_cells adjacency (even with datatype Stereo/Slide), so memory is O(n^2):
~5 GB at 36k cells. Subsample or split large samples.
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
from GraphST import GraphST  # noqa: E402
from GraphST.preprocess import (add_contrastive_label, construct_interaction, construct_interaction_KNN,  # noqa: E402
                                get_feature, fix_seed)
from GraphST.utils import clustering  # noqa: E402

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
    seed = int(cfg.get("seed", 41))
    fix_seed(seed)

    inp = cfg["input"]
    adata = load_input(cfg)
    spatial_key = inp.get("spatial_key", "spatial")
    counts_layer = inp.get("counts_layer", "counts")
    if counts_layer and counts_layer in adata.layers:
        adata.X = adata.layers[counts_layer].copy()
    if spatial_key != "spatial":
        adata.obsm["spatial"] = adata.obsm[spatial_key]
    adata.var_names_make_unique()
    n = inp.get("subsample_n_obs")
    if n and adata.n_obs > n:
        sc.pp.subsample(adata, n_obs=int(n), random_state=seed)
        log(f"Subsampled to {adata.n_obs} cells")
    sample_key = inp.get("sample_key")
    if sample_key and sample_key in adata.obs and adata.obs[sample_key].nunique() > 1:
        raise ValueError("GraphST runner handles one sample per run; run prepared sample folders separately")
    mem_gb = adata.n_obs ** 2 * 8 / 1e9
    log(f"Input: {adata.n_obs} cells x {adata.n_vars} genes (dense n x n adjacency ~{mem_gb:.1f} GB per copy)")

    # ---- preprocessing (= GraphST.preprocess.preprocess, with HVG only when there are more than n_top genes)
    pp = cfg.get("preprocess", {})
    n_top = int(pp.get("n_top_genes", 3000))
    if adata.n_vars > n_top:
        sc.pp.highly_variable_genes(adata, flavor="seurat_v3", n_top_genes=n_top)
    else:
        adata.var["highly_variable"] = True
    sc.pp.normalize_total(adata, target_sum=float(pp.get("target_sum", 1e4)))
    sc.pp.log1p(adata)
    sc.pp.scale(adata, zero_center=False, max_value=10)
    log(f"Preprocessed: {int(adata.var['highly_variable'].sum())} genes used")

    # ---- graph + features (what the GraphST constructor would do; done explicitly so n_neighbors is configurable)
    g = cfg.get("spatial_graph", {})
    k = int(g.get("n_neighbors", 3))
    datatype = cfg.get("model", {}).get("datatype", "Slide")
    if datatype in ("Stereo", "Slide"):
        construct_interaction_KNN(adata, n_neighbors=k)
    else:
        construct_interaction(adata, n_neighbors=k)
    add_contrastive_label(adata)
    get_feature(adata)
    log(f"Interaction graph: KNN k={k}, datatype={datatype}")

    # ---- training
    m = cfg.get("model", {})
    device = torch.device("cuda:0" if torch.cuda.is_available() and m.get("use_cuda_if_available", True) else "cpu")
    model = GraphST.GraphST(adata, device=device, learning_rate=float(m.get("learning_rate", 0.001)),
                            weight_decay=float(m.get("weight_decay", 0.0)), epochs=int(m.get("epochs", 600)),
                            dim_output=int(m.get("dim_output", 64)), random_seed=seed,
                            alpha=float(m.get("alpha", 10)), beta=float(m.get("beta", 1)), datatype=datatype)
    log(f"GraphST training epochs={m.get('epochs', 600)} device={device} ...")
    adata = model.train()
    log(f"Embedding: {adata.obsm['emb'].shape}")

    # ---- clustering (GraphST.utils.clustering: PCA 20 -> resolution search to hit n_clusters)
    cl = cfg.get("clustering", {})
    n_clusters = int(cl.get("n_clusters", 7))
    method = cl.get("method", "leiden")
    if method == "mclust":
        raise ValueError("mclust needs rpy2 + R mclust; use leiden or louvain (both supported by the authors' clustering())")
    clustering(adata, n_clusters=n_clusters, key="emb", method=method, start=float(cl.get("res_start", 0.1)),
               end=float(cl.get("res_end", 3.0)), increment=float(cl.get("res_increment", 0.01)),
               refinement=bool(cl.get("refinement", False)))
    log(f"Domains: {adata.obs['domain'].nunique()} (target {n_clusters}, {method})")

    # ---- outputs
    obs = adata.obs
    pd.DataFrame({"cell_id": obs.index, "label": obs["domain"].astype(str).values}).to_csv(out_dir / "labels.csv", index=False)
    pd.DataFrame(adata.obsm["emb"], index=obs.index).rename_axis("cell_id").to_csv(out_dir / "embedding.csv")
    pd.DataFrame(adata.obsm["emb_pca"], index=obs.index).rename_axis("cell_id").to_csv(native / "embedding_pca20.csv")
    pd.DataFrame(adata.obsm["spatial"][:, :2], index=obs.index, columns=["x", "y"]).rename_axis("cell_id").to_csv(out_dir / "coordinates.csv")
    ct = inp.get("cell_type_key")
    if ct and ct in obs:
        pd.crosstab(obs["domain"], obs[ct]).rename_axis(index="domain").to_csv(native / "domain_composition_counts.csv")
    write_metadata(out_dir, "GraphST", cfg, {
        "package_versions": package_versions(["GraphST", "torch", "scanpy", "anndata", "POT"]),
        "graphst_source": str(Path(GraphST.__file__).resolve()), "device": str(device),
        "n_cells": int(adata.n_obs), "n_genes": int(adata.n_vars), "label_column": "domain", "embedding": "emb",
        "n_clusters": int(obs["domain"].nunique()), "n_clusters_target": n_clusters}, t0)
    log(f"Status: success. Outputs in {out_dir}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
