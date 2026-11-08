"""Layer 3b: one metrics row per run folder, from the output contract files only.

    python benchmark/compute_metrics.py                      # grid runs listed in benchmark/results/runs.csv
    python benchmark/compute_metrics.py --all                # every outputs/<method>/<run_id> with status success
    python benchmark/compute_metrics.py outputs/banksy/x ... # given run folders
    -> benchmark/results/metrics.csv

Dataset / sample come from the run's input path (datasets/<dataset>/prepared/<sample>); seed from
benchmark/results/runs.csv when the run is part of the grid. Metrics (direction in benchmark/aggregate.R):
  ari, nmi, ami          agreement with reference_label in cells.csv (labelled datasets only)        higher
  macro_f1               clusters matched one-to-one to reference labels (Hungarian), mean F1 per label higher
  *_fine                 the same four against the dataset's fine_label_column (dataset.yaml), when it exists
  chaos                  spatial continuity: mean 1-NN distance within clusters, z-scored coords     lower
  pas                    fraction of cells whose label differs from >= 6 of their 10 nearest cells    lower
  emb_silhouette         silhouette of the labels in the method's embedding (<= 5000 cells)           higher
  stability_ari          mean pairwise ARI between seeds of the same method / sample                  higher
  runtime_sec            from run_metadata.json                                                       lower
  ct_ari, ct_entropy     how far labels follow cell types (ARI; mean normalised entropy of cell types per niche)
  n_clusters, n_cells, cluster_balance (normalised entropy of cluster sizes)                           descriptive
"""
import json
import sys
from itertools import combinations
from pathlib import Path

import numpy as np
import pandas as pd
import yaml
from scipy.stats import entropy
from sklearn.metrics import adjusted_mutual_info_score, adjusted_rand_score, normalized_mutual_info_score, silhouette_score
from sklearn.neighbors import NearestNeighbors
from scipy.optimize import linear_sum_assignment

ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "benchmark" / "results"


def load_run(run_dir: Path):
    meta = json.loads((run_dir / "run_metadata.json").read_text(encoding="utf-8"))
    lab = pd.read_csv(run_dir / "labels.csv", dtype={"cell_id": str}).set_index("cell_id")["label"].astype(str)
    co = pd.read_csv(run_dir / "coordinates.csv", dtype={"cell_id": str}).set_index("cell_id")
    co.columns = ["x", "y"] + list(co.columns[2:])   # BANKSY writes sdimx/sdimy
    co = co.loc[lab.index, ["x", "y"]].to_numpy(dtype=float)
    emb = None
    if (run_dir / "embedding.csv").exists():
        emb = pd.read_csv(run_dir / "embedding.csv", dtype={"cell_id": str}).set_index("cell_id").loc[lab.index].to_numpy(dtype=float)
    inp = meta.get("config", {}).get("input", {})
    path = inp.get("path") or (inp.get("paths") or [None])[0]
    cells = None
    if path and (ROOT / path / "cells.csv").exists():
        cells = pd.read_csv(ROOT / path / "cells.csv", dtype={"cell_id": str}).set_index("cell_id")
        cells = cells.reindex(lab.index)
    return meta, lab, co, emb, cells, path


def chaos(labels: np.ndarray, coords: np.ndarray) -> float:
    z = (coords - coords.mean(0)) / coords.std(0)
    total = 0.0
    for k in np.unique(labels):
        pts = z[labels == k]
        if len(pts) < 2:
            continue
        d, _ = NearestNeighbors(n_neighbors=2).fit(pts).kneighbors(pts)
        total += d[:, 1].sum()
    return float(total / len(labels))


def pas(labels: np.ndarray, coords: np.ndarray, k: int = 10) -> float:
    _, idx = NearestNeighbors(n_neighbors=k + 1).fit(coords).kneighbors(coords)
    diff = (labels[idx[:, 1:]] != labels[:, None]).sum(1)
    return float((diff >= 6).mean())


def macro_f1(ref: np.ndarray, labels: np.ndarray) -> float:
    """Match clusters to reference labels one-to-one (maximum total overlap), F1 per reference label, unweighted mean.
    Unmatched reference labels (more labels than clusters) score 0."""
    tab = pd.crosstab(pd.Series(ref, name="ref"), pd.Series(labels, name="cl"))
    r, c = linear_sum_assignment(-tab.to_numpy())
    f1 = np.zeros(tab.shape[0])
    for i, j in zip(r, c):
        tp = tab.iat[i, j]
        prec = tp / tab.iloc[:, j].sum() if tab.iloc[:, j].sum() else 0.0
        rec = tp / tab.iloc[i].sum()
        f1[i] = 2 * prec * rec / (prec + rec) if prec + rec else 0.0
    return float(f1.mean())


def norm_entropy(counts) -> float:
    counts = np.asarray(counts, dtype=float)
    return float(entropy(counts) / np.log(len(counts))) if len(counts) > 1 else 0.0


def ct_entropy(labels: pd.Series, ct: pd.Series) -> float:
    tab = pd.crosstab(labels, ct)
    n_types = tab.shape[1]
    if n_types < 2:
        return 0.0
    per = tab.apply(lambda r: entropy(r.to_numpy(dtype=float)) / np.log(n_types), axis=1)
    return float(np.average(per, weights=tab.sum(1)))


def metrics_for(run_dir: Path, seeds: dict) -> dict:
    meta, lab, co, emb, cells, path = load_run(run_dir)
    # dataset / sample from the prepared path  .../datasets/<dataset>/prepared/<sample>  (absolute or relative)
    parts = Path(path).parts if path else ()
    dataset, sample = "unknown", parts[-1] if parts else "unknown"
    if "prepared" in parts and parts.index("prepared") >= 1:
        dataset = parts[parts.index("prepared") - 1]
    info = seeds.get(run_dir.relative_to(ROOT).as_posix())
    if isinstance(info, dict):   # grid run: take the index entry
        dataset, sample = info["dataset"], info["sample"]
    elif meta.get("seed") is not None:   # derived run (reconstruct.py): index fields carried in its metadata
        info = {"dataset": meta.get("dataset") or dataset, "sample": meta.get("sample") or sample, "seed": meta["seed"],
                "group": meta.get("group") or dataset, "label_column": None}
        dataset, sample = info["dataset"], info["sample"]
    labels = lab.to_numpy()
    ds_yaml = Path(path).parents[1] / "dataset.yaml" if path and "prepared" in parts else None
    if ds_yaml is not None and not ds_yaml.is_absolute():
        ds_yaml = ROOT / ds_yaml
    ds_meta = yaml.safe_load(ds_yaml.read_text(encoding="utf-8")) if ds_yaml is not None and ds_yaml.exists() else {}
    row = {"method": run_dir.parent.name, "run_id": run_dir.name, "run_dir": run_dir.relative_to(ROOT).as_posix(),   # folder names = grid names
           "dataset": dataset, "sample": sample, "seed": info["seed"] if isinstance(info, dict) else None,
           "group": info.get("group", dataset) if isinstance(info, dict) else dataset,
           "label_column": info.get("label_column") if isinstance(info, dict) else None,
           "n_cells": len(labels), "n_clusters": int(lab.nunique()),
           "cluster_balance": norm_entropy(lab.value_counts().to_numpy()),
           "runtime_sec": meta.get("runtime_sec"), "chaos": chaos(labels, co), "pas": pas(labels, co)}
    if emb is not None and emb.shape[1] >= 2 and lab.nunique() > 1:
        rng = np.random.default_rng(0)
        sel = rng.choice(len(labels), size=min(5000, len(labels)), replace=False)
        row["emb_silhouette"] = float(silhouette_score(emb[sel], labels[sel]))
    if cells is not None:
        fine_col = ds_meta.get("fine_label_column")
        for col, suffix in (("reference_label", ""), (fine_col, "_fine")):
            if col and col in cells and cells[col].notna().any():
                m = cells[col].notna().to_numpy()
                ref = cells[col].astype(str).to_numpy()[m]
                row.update({f"ari{suffix}": adjusted_rand_score(ref, labels[m]), f"nmi{suffix}": normalized_mutual_info_score(ref, labels[m]),
                            f"ami{suffix}": adjusted_mutual_info_score(ref, labels[m]), f"macro_f1{suffix}": macro_f1(ref, labels[m]),
                            f"n_ref_labels{suffix}": int(len(np.unique(ref)))})
        if "cell_type" in cells and cells["cell_type"].notna().any():
            m = cells["cell_type"].notna().to_numpy()
            ct = cells["cell_type"].astype(str)[m]
            row["ct_ari"] = adjusted_rand_score(ct.to_numpy(), labels[m])
            row["ct_entropy"] = ct_entropy(lab[m], ct)
    return row


def add_stability(df: pd.DataFrame, labels_by_run: dict) -> pd.DataFrame:
    df["stability_ari"] = np.nan
    for (_, _, _), g in df.groupby(["method", "dataset", "sample"]):
        g = g[g["seed"].notna()]
        if len(g) < 2:
            continue
        vals = []
        for a, b in combinations(g["run_dir"], 2):
            la, lb = labels_by_run[a], labels_by_run[b]
            common = la.index.intersection(lb.index)
            vals.append(adjusted_rand_score(la.loc[common].to_numpy(), lb.loc[common].to_numpy()))
        df.loc[g.index, "stability_ari"] = float(np.mean(vals))
    return df


def main(argv):
    seeds = {}
    runs_csv = RESULTS / "runs.csv"
    if runs_csv.exists():
        r = pd.read_csv(runs_csv)
        seeds = {row.run_dir: {"dataset": row.dataset, "sample": row["sample"], "seed": int(row.seed),
                               "group": row.get("group", row.dataset), "label_column": row.get("label_column")} for _, row in r.iterrows()}
    if argv and argv[0] != "--all":
        dirs = [Path(a) if Path(a).is_absolute() else ROOT / a for a in argv]
    elif argv or not runs_csv.exists():
        dirs = sorted(p for p in (ROOT / "outputs").glob("*/*") if (p / "run_metadata.json").exists())
    else:
        dirs = [ROOT / d for d in seeds if (ROOT / d / "run_metadata.json").exists()]
        if not dirs:
            print("no finished grid runs in results/runs.csv yet (use --all for every outputs/ run)")
            return 1
    rows, labels_by_run = [], {}
    for d in dirs:
        meta = json.loads((d / "run_metadata.json").read_text(encoding="utf-8"))
        if meta.get("status") != "success" or not (d / "labels.csv").exists():
            print(f"skip {d.relative_to(ROOT).as_posix()}: status {meta.get('status')} / no labels.csv")
            continue
        try:
            row = metrics_for(d, seeds)
        except Exception as e:  # keep going; report at the end
            print(f"FAIL {d.relative_to(ROOT).as_posix()}: {type(e).__name__}: {e}")
            continue
        labels_by_run[row["run_dir"]] = pd.read_csv(d / "labels.csv", dtype={"cell_id": str}).set_index("cell_id")["label"].astype(str)
        rows.append(row)
        print(f"ok   {row['run_dir']}: {row['n_clusters']} clusters, chaos {row['chaos']:.3f}, pas {row['pas']:.3f}")
    if not rows:
        return 1
    df = add_stability(pd.DataFrame(rows), labels_by_run)
    RESULTS.mkdir(exist_ok=True)
    df.to_csv(RESULTS / "metrics.csv", index=False)
    print(f"{len(df)} rows -> {(RESULTS / 'metrics.csv').relative_to(ROOT).as_posix()}")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
