"""Run CellCharter (CSOgroup/cellcharter) from a YAML config.

Reproduces docs/notebooks/cosmx_human_nsclc.ipynb with the authors' functions:
filter -> normalize_total/log1p -> scVI (batch = sample) -> sq.gr.spatial_neighbors -> cc.gr.aggregate_neighbors
-> cc.tl.ClusterAutoK (or cc.tl.Cluster with fixed k) -> predict.  Writes the output contract
(labels.csv, embedding.csv, coordinates.csv, run_metadata.json) plus native results.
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
import squidpy as sq  # noqa: E402
import cellcharter as cc  # noqa: E402
import scvi  # noqa: E402
from lightning.pytorch import seed_everything  # noqa: E402

from common.anndata_io import (anndata_from_csv, anndata_from_prepared, load_config, package_versions,  # noqa: E402
                               require_file, resolve, write_metadata)


def log(msg: str) -> None:
    print(f"[{datetime.now():%H:%M:%S}] {msg}", flush=True)


def load_input(cfg: dict):
    inp = cfg["input"]
    t = inp["type"]
    if t == "h5ad":
        adata = sc.read_h5ad(require_file(resolve(inp["path"]), "h5ad"))
    elif t == "csv":
        adata = anndata_from_csv(inp)
    elif t == "prepared":
        adata = anndata_from_prepared(inp.get("paths") or inp["path"])
    else:
        raise ValueError(f"unknown input.type {t}")
    return adata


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
    t0 = datetime.now()
    seed = int(cfg.get("seed", 12345))
    seed_everything(seed)
    scvi.settings.seed = seed

    inp = cfg["input"]
    adata = load_input(cfg)
    sample_key = inp.get("sample_key", "sample_id")
    spatial_key = inp.get("spatial_key", "spatial")
    counts_layer = inp.get("counts_layer", "counts")
    if sample_key not in adata.obs:
        adata.obs[sample_key] = "sample"
    adata.obs[sample_key] = pd.Categorical(adata.obs[sample_key].astype(str))
    if spatial_key not in adata.obsm:
        raise ValueError(f"adata.obsm['{spatial_key}'] missing")
    if counts_layer and counts_layer in adata.layers:
        adata.X = adata.layers[counts_layer].copy()
    n = inp.get("subsample_n_obs")
    if n and adata.n_obs > n:
        sc.pp.subsample(adata, n_obs=int(n), random_state=seed)
        log(f"Subsampled to {adata.n_obs} cells")
    log(f"Input: {adata.n_obs} cells x {adata.n_vars} genes, {adata.obs[sample_key].nunique()} sample(s)")

    # ---- preprocessing (tutorial cells 8-9)
    pp = cfg.get("preprocess", {})
    sc.pp.filter_genes(adata, min_counts=int(pp.get("min_gene_counts", 3)))
    sc.pp.filter_cells(adata, min_counts=int(pp.get("min_cell_counts", 3)))
    adata.layers["counts"] = adata.X.copy()
    sc.pp.normalize_total(adata, target_sum=float(pp.get("target_sum", 1e6)))
    sc.pp.log1p(adata)
    log(f"After filtering: {adata.n_obs} cells x {adata.n_vars} genes")

    # ---- scVI (tutorial cells 11-13)
    sv = cfg.get("scvi", {})
    scvi.model.SCVI.setup_anndata(adata, layer="counts", batch_key=sample_key)
    model = scvi.model.SCVI(adata, **(sv.get("model_kwargs") or {}))
    train_kwargs = dict(early_stopping=True, enable_progress_bar=bool(sv.get("progress_bar", False)))
    if sv.get("max_epochs") is not None:
        train_kwargs["max_epochs"] = int(sv["max_epochs"])
    log(f"scVI training {train_kwargs} ...")
    model.train(**train_kwargs)
    adata.obsm["X_scVI"] = model.get_latent_representation(adata).astype(np.float32)
    log(f"scVI latent: {adata.obsm['X_scVI'].shape}")

    # ---- spatial graph + neighborhood aggregation (tutorial cells 15, 17)
    g = cfg.get("spatial_graph", {})
    sq.gr.spatial_neighbors(adata, library_key=sample_key, coord_type=g.get("coord_type", "generic"),
                            delaunay=bool(g.get("delaunay", True)), spatial_key=spatial_key,
                            percentile=g.get("percentile", 99),
                            **({"n_neighs": int(g["n_neighs"])} if g.get("n_neighs") else {}))
    agg = cfg.get("aggregate", {})
    cc.gr.aggregate_neighbors(adata, n_layers=int(agg.get("n_layers", 3)), use_rep="X_scVI",
                              out_key="X_cellcharter", sample_key=sample_key)
    log(f"CellCharter features: {adata.obsm['X_cellcharter'].shape}")

    # ---- clustering (tutorial cells 19-24)
    cl = cfg.get("clustering", {})
    native = out_dir / "native_results"
    native.mkdir(exist_ok=True)
    extra = {}
    if cl.get("n_clusters_fixed"):
        k = int(cl["n_clusters_fixed"])
        log(f"cc.tl.GaussianMixture(n_clusters={k}) (the model class ClusterAutoK uses)")
        gmm = cc.tl.GaussianMixture(n_clusters=k, random_state=seed)
        gmm.fit(adata.obsm["X_cellcharter"])
        adata.obs["cluster_cellcharter"] = pd.Categorical(gmm.predict(adata.obsm["X_cellcharter"]))
        extra["n_clusters"] = k
    else:
        lo, hi = cl.get("n_clusters_range", [2, 10])
        autok = cc.tl.ClusterAutoK(n_clusters=(int(lo), int(hi)), max_runs=int(cl.get("max_runs", 10)),
                                   convergence_tol=float(cl.get("convergence_tol", 0.001)),
                                   model_params={"random_state": seed})
        log(f"cc.tl.ClusterAutoK(n_clusters=({lo},{hi}), max_runs={cl.get('max_runs', 10)}) ...")
        autok.fit(adata, use_rep="X_cellcharter")
        adata.obs["cluster_cellcharter"] = autok.predict(adata, use_rep="X_cellcharter")
        extra["best_k"] = int(autok.best_k)
        extra["stability_peaks"] = [int(p) for p in autok.peaks]
        extra["n_clusters"] = int(adata.obs["cluster_cellcharter"].nunique())
        pd.DataFrame({"k": autok.n_clusters, "stability_mean": np.mean(autok.stability, axis=1),
                      "stability_sd": np.std(autok.stability, axis=1)}).to_csv(native / "autok_stability.csv", index=False)
        try:
            import matplotlib
            matplotlib.use("Agg")
            import matplotlib.pyplot as plt
            cc.pl.autok_stability(autok)
            plt.savefig(native / "autok_stability.png", dpi=120, bbox_inches="tight")
            plt.close("all")
        except Exception as e:  # plotting must not fail the run
            log(f"autok_stability plot skipped: {e}")
    log(f"Clusters: {adata.obs['cluster_cellcharter'].nunique()}")

    # ---- outputs (contract + native)
    obs = adata.obs
    pd.DataFrame({"cell_id": obs.index, "label": obs["cluster_cellcharter"].astype(str).values}).to_csv(out_dir / "labels.csv", index=False)
    pd.DataFrame(adata.obsm["X_cellcharter"], index=obs.index).rename_axis("cell_id").to_csv(out_dir / "embedding.csv")
    pd.DataFrame(adata.obsm["X_scVI"], index=obs.index).rename_axis("cell_id").to_csv(native / "embedding_scvi.csv")
    pd.DataFrame(adata.obsm[spatial_key][:, :2], index=obs.index, columns=["x", "y"]).rename_axis("cell_id").to_csv(out_dir / "coordinates.csv")
    ct = inp.get("cell_type_key")
    if ct and ct in obs:
        pd.crosstab(obs["cluster_cellcharter"], obs[ct]).rename_axis(index="cluster").to_csv(native / "cluster_composition_counts.csv")
    if cfg.get("save_h5ad", False):
        adata.write_h5ad(out_dir / "adata_with_results.h5ad")
    write_metadata(out_dir, "CellCharter", cfg, {
        "package_versions": package_versions(["cellcharter", "scvi-tools", "torch", "squidpy", "scanpy", "anndata", "torchgmm"]),
        "cellcharter_source": str(Path(cc.__file__).resolve()),
        "n_cells": int(adata.n_obs), "n_genes": int(adata.n_vars), "label_column": "cluster_cellcharter",
        "embedding": "X_cellcharter", **extra}, t0)
    log(f"Status: success. Outputs in {out_dir}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
