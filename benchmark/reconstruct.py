"""Standardised region reconstruction: one shared clusterer applied to every method's output.

    python benchmark/reconstruct.py                      # grid runs listed in benchmark/results/runs.csv
    python benchmark/reconstruct.py --all                # every finished outputs/<method>/<run_id>
    python benchmark/reconstruct.py outputs/banksy/x ... # given run folders            (--force redoes existing)
    -> outputs/<method>_std/<run_id>/{labels.csv, coordinates.csv, embedding.csv, run_metadata.json}

The native labels keep each method's own clusterer (Leiden, GMM, mclust, HMRF ...), so accuracy differences mix
representation quality with clustering choice. Here every run gets the same clusterer:
  embedding runs   kNN graph (k = 15) on embedding.csv -> Leiden, resolution bisected to the grid target (cluster_to_target)
  label-only runs  neighbourhood composition of the native labels over the 15 nearest cells (+ self) -> same pipeline;
                   the composition matrix is written as embedding.csv so the embedding metrics have something to score
Target = n_target from runs.csv (grid runs), else the native cluster count. Seed = the run's seed.
The derived runs appear as method "<method>_std" in compute_metrics / downstream_metrics / aggregate, next to the native rows.
"""
import json
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp
from sklearn.neighbors import NearestNeighbors

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from common.cluster_search import cluster_to_target  # noqa: E402

RESULTS = ROOT / "benchmark" / "results"
K_NEIGHBOURS = 15
sc.settings.verbosity = 0


def composition(labels: np.ndarray, coords: np.ndarray, k: int = K_NEIGHBOURS) -> np.ndarray:
    _, idx = NearestNeighbors(n_neighbors=k + 1).fit(coords).kneighbors(coords)
    cats, codes = np.unique(labels, return_inverse=True)
    onehot = np.eye(len(cats), dtype=np.float32)[codes]
    return onehot[idx].mean(1)


def knn_graph(a: sc.AnnData, rep: np.ndarray, k: int = K_NEIGHBOURS):
    """kNN graph with Gaussian weights scaled by each cell's k-th neighbour distance, symmetrised (max). Built directly
    because scanpy's neighbors() trips over scipy sparse arrays on large inputs (csr_array has no getnnz)."""
    n = len(rep)
    d, idx = NearestNeighbors(n_neighbors=k + 1).fit(rep).kneighbors(rep)
    d, idx = d[:, 1:], idx[:, 1:]
    rows = np.repeat(np.arange(n), k)
    sigma = np.maximum(d[:, -1], 1e-12)
    w = np.exp(-(d / sigma[:, None]) ** 2).ravel()
    D = sp.csr_matrix((d.ravel(), (rows, idx.ravel())), shape=(n, n))
    C = sp.csr_matrix((w, (rows, idx.ravel())), shape=(n, n))
    C = C.maximum(C.T).tocsr()
    a.obsp["distances"], a.obsp["connectivities"] = D, C
    a.uns["neighbors"] = {"connectivities_key": "connectivities", "distances_key": "distances",
                          "params": {"n_neighbors": k, "method": "knn_gaussian", "metric": "euclidean"}}


def reconstruct(run_dir: Path, index: dict, force: bool) -> dict | None:
    meta = json.loads((run_dir / "run_metadata.json").read_text(encoding="utf-8"))
    if meta.get("status") != "success" or not (run_dir / "labels.csv").exists():
        return None
    method = run_dir.parent.name
    out = ROOT / "outputs" / f"{method}_std" / run_dir.name
    if (out / "run_metadata.json").exists() and not force:
        return json.loads((out / "run_metadata.json").read_text(encoding="utf-8"))
    rel = run_dir.relative_to(ROOT).as_posix()
    info = index.get(rel, {})
    seed = int(info.get("seed", meta.get("config", {}).get("seed", 0) or 0))
    lab = pd.read_csv(run_dir / "labels.csv", dtype={"cell_id": str}).set_index("cell_id")["label"].astype(str)
    co = pd.read_csv(run_dir / "coordinates.csv", dtype={"cell_id": str}).set_index("cell_id").loc[lab.index]
    xy = co.iloc[:, :2].to_numpy(dtype=float)
    target = int(info.get("n_target") or lab.nunique())
    t0 = time.time()
    if (run_dir / "embedding.csv").exists():
        rep = pd.read_csv(run_dir / "embedding.csv", dtype={"cell_id": str}).set_index("cell_id").loc[lab.index].to_numpy(dtype=float)
        source = "embedding"
    else:
        rep = composition(lab.to_numpy(), xy)
        source = "composition"
    a = sc.AnnData(obs=pd.DataFrame(index=lab.index))
    a.obsm["X_rep"] = rep
    knn_graph(a, rep)
    res, n = cluster_to_target(a, target, seed=seed, method="leiden", key_added="std", log=lambda *x: None)
    out.mkdir(parents=True, exist_ok=True)
    pd.DataFrame({"cell_id": lab.index, "label": a.obs["std"].astype(str).to_numpy()}).to_csv(out / "labels.csv", index=False)
    co.reset_index().to_csv(out / "coordinates.csv", index=False)
    if source == "embedding":
        pd.read_csv(run_dir / "embedding.csv", dtype={"cell_id": str}).to_csv(out / "embedding.csv", index=False)
    else:
        pd.DataFrame(rep, index=lab.index, columns=[f"comp{i}" for i in range(rep.shape[1])]).rename_axis("cell_id").reset_index().to_csv(out / "embedding.csv", index=False)
    recon_sec = time.time() - t0
    new_meta = {"method": f"{method}_std", "run_id": run_dir.name, "status": "success",
                "runtime_sec": (meta.get("runtime_sec") or 0) + recon_sec, "reconstruction_sec": recon_sec,
                "source_run": rel, "seed": seed, "dataset": info.get("dataset"), "sample": info.get("sample"), "group": info.get("group"),
                "reconstruction": {"input": source, "k_neighbours": K_NEIGHBOURS, "graph": "knn_gaussian", "clusterer": "leiden", "target_n": target,
                                   "resolution": res, "n_clusters": int(n), "native_n_clusters": int(lab.nunique())},
                "config": {"input": meta.get("config", {}).get("input", {}), "seed": seed}}
    (out / "run_metadata.json").write_text(json.dumps(new_meta, indent=2), encoding="utf-8")
    return new_meta


def main(argv):
    force = "--force" in argv
    argv = [a for a in argv if a != "--force"]
    index = {}
    runs_csv = RESULTS / "runs.csv"
    if runs_csv.exists():
        r = pd.read_csv(runs_csv)
        index = {row.run_dir: {"dataset": row.dataset, "sample": str(row["sample"]), "seed": int(row.seed), "n_target": int(row.n_target),
                               "group": row.get("group", row.dataset)} for _, row in r.iterrows()}
    if argv and argv[0] != "--all":
        dirs = [Path(a) if Path(a).is_absolute() else ROOT / a for a in argv]
    elif argv or not runs_csv.exists():
        dirs = sorted(p for p in (ROOT / "outputs").glob("*/*") if (p / "run_metadata.json").exists() and not p.parent.name.endswith("_std"))
    else:
        dirs = [ROOT / d for d in index if (ROOT / d / "run_metadata.json").exists()]
    n_ok = 0
    for d in dirs:
        try:
            m = reconstruct(d, index, force)
        except Exception as e:
            print(f"FAIL {d.relative_to(ROOT).as_posix()}: {type(e).__name__}: {e}")
            continue
        if m is None:
            print(f"skip {d.relative_to(ROOT).as_posix()}: not a finished run with labels")
            continue
        n_ok += 1
        rc = m["reconstruction"]
        print(f"ok   {m['method']}/{m['run_id']}: {rc['input']} -> {rc['n_clusters']} clusters (target {rc['target_n']}, native {rc['native_n_clusters']}, res {rc['resolution']:.3f}, {m['reconstruction_sec']:.0f} s)")
    print(f"{n_ok} standardised reconstructions in outputs/<method>_std/")
    return 0 if n_ok else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
