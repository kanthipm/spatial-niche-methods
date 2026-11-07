"""GraphSAGE baseline (not a published spatial method): a plain graph auto-encoder with PyG SAGEConv layers on
the spatial KNN graph, trained to reconstruct normalised expression; embedding clustered with Leiden.

Purpose in the benchmark: measure what the published methods add over a generic GNN. Kept deliberately simple:
  normalize_total/log1p (HVG if > n_top genes) -> KNN graph (k from config) -> SAGEConv(in,hidden) -> SAGEConv(hidden,
  latent) -> Linear decoder -> MSE -> sc.pp.neighbors(use_rep) -> leiden(resolution).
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
import torch.nn.functional as F  # noqa: E402
from sklearn.neighbors import kneighbors_graph  # noqa: E402
from torch_geometric.nn import SAGEConv  # noqa: E402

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


class SageAE(torch.nn.Module):
    def __init__(self, n_in: int, hidden: int, latent: int):
        super().__init__()
        self.conv1 = SAGEConv(n_in, hidden)
        self.conv2 = SAGEConv(hidden, latent)
        self.dec = torch.nn.Sequential(torch.nn.Linear(latent, hidden), torch.nn.ReLU(), torch.nn.Linear(hidden, n_in))

    def forward(self, x, edge_index):
        h = F.relu(self.conv1(x, edge_index))
        z = self.conv2(h, edge_index)
        return z, self.dec(z)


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
    seed = int(cfg.get("seed", 0))
    torch.manual_seed(seed)
    np.random.seed(seed)

    inp = cfg["input"]
    adata = load_input(cfg)
    spatial_key = inp.get("spatial_key", "spatial")
    counts_layer = inp.get("counts_layer", "counts")
    if counts_layer and counts_layer in adata.layers:
        adata.X = adata.layers[counts_layer].copy()
    n = inp.get("subsample_n_obs")
    if n and adata.n_obs > n:
        sc.pp.subsample(adata, n_obs=int(n), random_state=seed)
        log(f"Subsampled to {adata.n_obs} cells")
    sample_key = inp.get("sample_key", "sample_id")
    log(f"Input: {adata.n_obs} cells x {adata.n_vars} genes")

    pp = cfg.get("preprocess", {})
    n_top = pp.get("n_top_genes")
    if n_top and adata.n_vars > int(n_top):
        sc.pp.highly_variable_genes(adata, flavor="seurat_v3", n_top_genes=int(n_top))
        adata = adata[:, adata.var["highly_variable"]].copy()
    sc.pp.normalize_total(adata, target_sum=float(pp.get("target_sum", 1e4)))
    sc.pp.log1p(adata)
    sc.pp.scale(adata, max_value=10)
    X = torch.tensor(np.asarray(adata.X, dtype=np.float32))

    # KNN graph per sample, concatenated with offsets
    k = int(cfg.get("spatial_graph", {}).get("k", 15))
    coords = adata.obsm[spatial_key][:, :2]
    groups = adata.obs[sample_key].astype(str).values if sample_key in adata.obs else np.array(["s"] * adata.n_obs)
    rows, cols = [], []
    for s in np.unique(groups):
        idx = np.where(groups == s)[0]
        A = kneighbors_graph(coords[idx], k, mode="connectivity", include_self=False)
        A = A + A.T
        r, c = A.nonzero()
        rows.append(idx[r]); cols.append(idx[c])
    edge_index = torch.tensor(np.vstack([np.concatenate(rows), np.concatenate(cols)]), dtype=torch.long)
    log(f"Spatial KNN graph: k={k}, {edge_index.shape[1]} directed edges")

    tr = cfg.get("training", {})
    device = torch.device("cuda" if torch.cuda.is_available() and tr.get("use_cuda_if_available", True) else "cpu")
    model = SageAE(X.shape[1], int(tr.get("hidden", 256)), int(tr.get("latent", 32))).to(device)
    opt = torch.optim.Adam(model.parameters(), lr=float(tr.get("lr", 1e-3)), weight_decay=float(tr.get("weight_decay", 1e-4)))
    X, edge_index = X.to(device), edge_index.to(device)
    epochs = int(tr.get("epochs", 200))
    losses = []
    for ep in range(1, epochs + 1):
        model.train(); opt.zero_grad()
        z, rec = model(X, edge_index)
        loss = F.mse_loss(rec, X)
        loss.backward(); opt.step()
        losses.append(loss.item())
        if ep % max(1, epochs // 5) == 0 or ep == 1:
            log(f"epoch {ep}/{epochs} loss {loss.item():.4f}")
    model.eval()
    with torch.no_grad():
        z, _ = model(X, edge_index)
    adata.obsm["X_graphsage"] = z.cpu().numpy()

    cl = cfg.get("clustering", {})
    sc.pp.neighbors(adata, use_rep="X_graphsage", random_state=seed)
    res = float(cl.get("resolution", 0.5))
    if cl.get("target_n_clusters"):   # equal-resolution rule
        res, _ = cluster_to_target(adata, int(cl["target_n_clusters"]), seed=seed, key_added="domain", log=log)
    else:
        sc.tl.leiden(adata, resolution=res, random_state=seed, key_added="domain")
    log(f"Domains: {adata.obs['domain'].nunique()} (leiden, resolution {res:.4f})")

    obs = adata.obs
    pd.DataFrame({"cell_id": obs.index, "label": obs["domain"].astype(str).values}).to_csv(out_dir / "labels.csv", index=False)
    pd.DataFrame(adata.obsm["X_graphsage"], index=obs.index).rename_axis("cell_id").to_csv(out_dir / "embedding.csv")
    pd.DataFrame(coords, index=obs.index, columns=["x", "y"]).rename_axis("cell_id").to_csv(out_dir / "coordinates.csv")
    pd.DataFrame({"loss": losses}).to_csv(native / "training_loss.csv", index_label="epoch")
    ct = inp.get("cell_type_key")
    if ct and ct in obs:
        pd.crosstab(obs["domain"], obs[ct]).rename_axis(index="domain").to_csv(native / "domain_composition_counts.csv")
    write_metadata(out_dir, "GraphSAGE-baseline", cfg, {
        "package_versions": package_versions(["torch", "torch-geometric", "scanpy"]), "device": str(device),
        "n_cells": int(adata.n_obs), "n_genes": int(adata.n_vars), "label_column": "domain", "embedding": "X_graphsage",
        "n_clusters": int(obs["domain"].nunique()), "final_loss": losses[-1]}, t0)
    log(f"Status: success. Outputs in {out_dir}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
