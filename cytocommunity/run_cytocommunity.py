"""Run CytoCommunity (tanlabcode/CytoCommunity, unsupervised mode) from a YAML config.

The authors ship the method as four step scripts with hard-coded hyperparameters
(vendor/CytoCommunity/Tutorial/Unsupervised/Step1..Step4). This runner executes the same code with the
hyperparameters read from the config:
  Step1  KNN graph on coordinates + one-hot cell-type node attributes  -> torch_geometric Data
  Step2  GraphConv + MinCut pooling (authors' sparse_mincut_pool.py, imported from the vendored tutorial),
         Num_Run independent runs, soft TCN assignment per run
  Step3  majority voting over runs (authors' Step3_TCNEnsemble.R, diceR::majority_voting) via Rscript
Input = cell-type labels + coordinates only (no expression).  Output contract: labels.csv (TCN per cell).
"""
from __future__ import annotations

import argparse
import csv
import shutil
import subprocess
import sys
import os
from datetime import datetime
from pathlib import Path

sys.stdout.reconfigure(errors="replace")
REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT))
TUTORIAL = REPO_ROOT / "vendor" / "CytoCommunity" / "Tutorial" / "Unsupervised"
sys.path.insert(0, str(TUTORIAL))

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import torch  # noqa: E402
import torch.nn.functional as F  # noqa: E402
from sklearn.neighbors import kneighbors_graph  # noqa: E402
from torch.nn import Linear  # noqa: E402
from torch_geometric.data import Data  # noqa: E402
from torch_geometric.loader import DataLoader  # noqa: E402
from torch_geometric.nn import GraphConv  # noqa: E402
from sparse_mincut_pool import sparse_mincut_pool_batch  # noqa: E402  (authors' file)

from common.anndata_io import load_config, package_versions, resolve, write_metadata  # noqa: E402


def log(msg: str) -> None:
    print(f"[{datetime.now():%H:%M:%S}] {msg}", flush=True)


def read_prepared(path: Path, cell_type_col: str):
    cells = pd.read_csv(path / "cells.csv", dtype={"cell_id": str})
    if cell_type_col not in cells.columns:
        raise ValueError(f"cells.csv has no '{cell_type_col}' column; CytoCommunity needs cell-type labels")
    cells = cells.dropna(subset=[cell_type_col])
    return cells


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
    if native.exists():
        shutil.rmtree(native)
    native.mkdir(parents=True)
    t0 = datetime.now()
    seed = int(cfg.get("seed", 0))
    torch.manual_seed(seed)
    np.random.seed(seed)

    inp = cfg["input"]
    if inp["type"] != "prepared":
        raise ValueError("CytoCommunity runner supports input.type: prepared")
    cells = read_prepared(resolve(inp["path"]), inp.get("cell_type_key", "cell_type"))
    n = inp.get("subsample_n_obs")
    if n and len(cells) > n:
        cells = cells.sample(n=int(n), random_state=seed).sort_index()
        log(f"Subsampled to {len(cells)} cells")
    hp = cfg["hyperparameters"]
    KNN_K, Num_TCN, Num_Run = int(hp["KNN_K"]), int(hp["Num_TCN"]), int(hp["Num_Run"])
    Num_Epoch, Embedding_Dimension = int(hp["Num_Epoch"]), int(hp["Embedding_Dimension"])
    Learning_Rate, Loss_Cutoff = float(hp["Learning_Rate"]), float(hp["Loss_Cutoff"])
    log(f"Input: {len(cells)} cells, {cells[inp.get('cell_type_key', 'cell_type')].nunique()} cell types; "
        f"KNN_K={KNN_K} Num_TCN={Num_TCN} Num_Run={Num_Run} Num_Epoch={Num_Epoch}")

    # ---- Step1: KNN graph topology + one-hot node attributes (authors' code, hyperparameters from config)
    x_y_coordinates = cells[["x", "y"]].to_numpy(dtype=float)
    KNNgraph_sparse = kneighbors_graph(x_y_coordinates, KNN_K, mode="connectivity", include_self=False, n_jobs=-1)
    KNNgraph_AdjMat_fix = KNNgraph_sparse + KNNgraph_sparse.T            # undirected (sparse; authors densify)
    KNNgraph_EdgeIndex = np.argwhere(KNNgraph_AdjMat_fix.toarray() > 0) if len(cells) <= 20000 \
        else np.vstack(KNNgraph_AdjMat_fix.nonzero()).T
    cell_type_label = cells[inp.get("cell_type_key", "cell_type")].astype(str).values
    cell_type_vec_uniq = sorted(set(cell_type_label))      # authors use list(set()) (unordered); sorted for reproducibility
    node_attr_matrix = np.zeros((len(cell_type_label), len(cell_type_vec_uniq)), dtype="float32")
    for cell_ind, ct in enumerate(cell_type_label):
        node_attr_matrix[cell_ind, cell_type_vec_uniq.index(ct)] = 1
    edge_index = torch.from_numpy(KNNgraph_EdgeIndex.astype("int64"))
    data = Data(x=torch.from_numpy(node_attr_matrix), edge_index=edge_index.t().contiguous())
    (native / "UniqueCellTypeList.txt").write_text("\n".join(cell_type_vec_uniq) + "\n", encoding="utf-8")
    log(f"Step1: graph with {edge_index.shape[0]} directed edges, {node_attr_matrix.shape[1]} node attributes")

    # ---- Step2: TCN learning (authors' Net / train, verbatim apart from the config-driven constants)
    class Net(torch.nn.Module):
        def __init__(self, in_channels, out_channels, hidden_channels=Embedding_Dimension):
            super().__init__()
            self.conv1 = GraphConv(in_channels, hidden_channels)
            self.pool1 = Linear(hidden_channels, Num_TCN)

        def forward(self, x, edge_index, batch):
            x = F.relu(self.conv1(x, edge_index))
            s = self.pool1(x)
            x_pool, adj_pool, mc1, o1 = sparse_mincut_pool_batch(x, edge_index, s, batch)
            return F.log_softmax(x_pool, dim=-1), mc1, o1, s, adj_pool

    device = torch.device("cuda" if torch.cuda.is_available() and cfg.get("use_cuda_if_available", True) else "cpu")
    train_loader = DataLoader([data], batch_size=1)

    def train():
        model.train()
        loss_all = 0
        for d in train_loader:
            d = d.to(device)
            optimizer.zero_grad()
            out, mc_loss, o_loss, _, _ = model(d.x, d.edge_index, d.batch)
            loss = mc_loss + o_loss
            loss.backward()
            loss_all += loss.item()
            optimizer.step()
        return loss_all

    run_number, attempts, max_attempts = 1, 0, Num_Run * int(hp.get("max_restarts_per_run", 5))
    while run_number <= Num_Run:
        attempts += 1
        if attempts > max_attempts:
            raise RuntimeError(f"too many restarts: final loss never below Loss_Cutoff={Loss_Cutoff}; relax Loss_Cutoff or raise Num_Epoch")
        model = Net(data.num_features, 1).to(device)
        optimizer = torch.optim.Adam(model.parameters(), lr=Learning_Rate)
        run_dir = native / f"Run{run_number}"
        if run_dir.exists():
            shutil.rmtree(run_dir)
        run_dir.mkdir()
        previous_loss = float("inf")
        with open(run_dir / "Epoch_UnsupervisedLoss.csv", "w", newline="") as f0:
            w = csv.writer(f0)
            w.writerow(["Epoch", "UnsupervisedLoss"])
            for epoch in range(1, Num_Epoch + 1):
                train_loss = train()
                w.writerow([epoch, train_loss])
                if train_loss == 0 and train_loss == previous_loss:
                    break
                previous_loss = train_loss
        log(f"Run{run_number:02d}: final loss {train_loss:.4f}")
        if train_loss >= Loss_Cutoff:          # authors' empirical cutoff: restart the run
            shutil.rmtree(run_dir)
            continue
        model.eval()
        with torch.no_grad():
            d = data.to(device)
            res = model(d.x, d.edge_index, torch.zeros(d.x.shape[0], dtype=torch.long, device=device))
        soft = torch.softmax(res[3], dim=-1).cpu().numpy()
        np.savetxt(run_dir / "TCN_AssignMatrix1.csv", soft, delimiter=",")
        np.savetxt(run_dir / "TCN_AdjMatrix1.csv", res[4][0].cpu().numpy(), delimiter=",")
        np.savetxt(run_dir / "NodeMask.csv", np.ones(d.x.shape[0], dtype=int), delimiter=",", fmt="%i")
        run_number += 1

    # ---- Step3: majority voting over runs (authors' R code; diceR::majority_voting)
    # Rscript for Step3: RSCRIPT env var (cluster container wrapper) > config path if it exists > Rscript on PATH
    rscript = os.environ.get("RSCRIPT") or cfg.get("rscript") or "Rscript"
    if rscript != "Rscript" and not (Path(rscript).exists() or shutil.which(rscript)):
        rscript = "Rscript"
    cmd = [rscript, str(REPO_ROOT / "cytocommunity" / "tcn_ensemble.R"), str(native)]
    log("Step3: " + " ".join(cmd))
    subprocess.run(cmd, check=True)
    final = np.loadtxt(native / "TCNLabel_MajorityVoting.csv", dtype=int)
    cells["TCN"] = final

    # ---- outputs
    cells[["cell_id"]].assign(label=cells["TCN"].astype(str)).to_csv(out_dir / "labels.csv", index=False)
    cells[["cell_id", "x", "y"]].to_csv(out_dir / "coordinates.csv", index=False)
    pd.crosstab(cells["TCN"], cells[inp.get("cell_type_key", "cell_type")]).rename_axis(index="TCN").to_csv(native / "tcn_composition_counts.csv")
    write_metadata(out_dir, "CytoCommunity", cfg, {
        "package_versions": package_versions(["torch", "torch-geometric", "scikit-learn"]),
        "cytocommunity_source": str(TUTORIAL), "device": str(device), "n_cells": int(len(cells)),
        "label_column": "TCN", "embedding": None, "n_clusters": int(cells["TCN"].nunique()), "runs_kept": Num_Run}, t0)
    log(f"Status: success. {cells['TCN'].nunique()} TCNs. Outputs in {out_dir}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
