"""Layer 3c: label-free "downstream" metrics per run, from the niche labels plus the prepared counts.

    python benchmark/downstream_metrics.py                      # grid runs listed in benchmark/results/runs.csv
    python benchmark/downstream_metrics.py --all                # every outputs/<method>/<run_id> with status success
    python benchmark/downstream_metrics.py outputs/banksy/x ... # given run folders
    -> benchmark/results/downstream.csv, results/markers/<method>__<run_id>.csv, results/programs/<method>__<run_id>.csv

Questions these answer (no reference labels needed):
  marker_frac        does each niche have its own genes? fraction of niches with >= MIN_MARKERS one-vs-rest markers
                     (Wilcoxon on log-normalised counts; padj < 0.01, log2FC > 1, expressed in >= 20% of the niche)   higher
  markers_median     median number of markers per niche                                                             descriptive
  marker_unique      mean fraction of a niche's markers found in no other niche of the same run                      higher
  program_eta2       do niches line up with known biology? mean over gene programs (dataset.yaml `programs` yaml)
                     of the fraction of per-cell program-score variance explained by niche membership (eta squared)  higher
  repro_frac         do the same niches appear in the other samples? for each niche, best marker-set Jaccard with the
                     niches of every other sample of the same dataset (same method, seed); fraction >= REPRO_JACCARD  higher
  repro_jaccard      mean of those best Jaccard values                                                               higher
"""
import json
import sys
import warnings
from itertools import permutations
from pathlib import Path

import numpy as np
import pandas as pd
import scanpy as sc
import scipy.io
import scipy.sparse as sp
import yaml

ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "benchmark" / "results"
MIN_CELLS = 20          # niches smaller than this are not tested
MIN_MARKERS = 5         # "has its own genes" threshold
TOP_MARKERS = 50        # marker set used for cross-sample matching (top by Wilcoxon score)
REPRO_JACCARD = 0.25    # a niche is reproduced if its best match in another sample shares this much of the marker set
MAX_CELLS = 100_000     # subsample larger runs (seed 0) before the DE test
warnings.filterwarnings("ignore", category=FutureWarning)
warnings.filterwarnings("ignore", category=UserWarning)
sc.settings.verbosity = 0


def load_counts(prep: Path) -> sc.AnnData:
    m = scipy.io.mmread(prep / "counts.mtx")
    m = sp.csr_matrix(m.T) if sp.issparse(m) else sp.csr_matrix(np.asarray(m).T)   # cells x genes
    genes = (prep / "genes.tsv").read_text(encoding="utf-8").split("\n")
    cells = (prep / "cells.tsv").read_text(encoding="utf-8").split("\n")
    a = sc.AnnData(m.astype(np.float32))
    a.var_names = [g for g in genes if g][: a.n_vars]
    a.obs_names = [c for c in cells if c][: a.n_obs]
    a.var_names_make_unique()
    return a


def run_info(run_dir: Path, index: dict):
    meta = json.loads((run_dir / "run_metadata.json").read_text(encoding="utf-8"))
    inp = meta.get("config", {}).get("input", {})
    path = inp.get("path") or (inp.get("paths") or [None])[0]
    prep = Path(path) if path and Path(path).is_absolute() else (ROOT / path if path else None)
    rel = run_dir.relative_to(ROOT).as_posix() if run_dir.is_relative_to(ROOT) else run_dir.as_posix()
    info = {"run_dir": rel, "method": run_dir.parent.name, "run_id": run_dir.name, "dataset": None, "sample": None, "seed": None}
    if rel in index:
        info.update(index[rel])
    elif prep is not None and prep.parent.name == "prepared":
        info["dataset"], info["sample"] = prep.parents[1].name, prep.name
    if info["seed"] is None:
        info["seed"] = meta.get("config", {}).get("seed")
    return meta, prep, info


def markers_for(a: sc.AnnData, labels: pd.Series) -> pd.DataFrame:
    a = a[labels.index].copy()
    if a.n_obs > MAX_CELLS:
        keep = np.random.default_rng(0).choice(a.n_obs, MAX_CELLS, replace=False)
        a, labels = a[keep].copy(), labels.iloc[keep]
    a.obs["niche"] = pd.Categorical(labels.to_numpy())
    sizes = a.obs["niche"].value_counts()
    tested = sizes[sizes >= MIN_CELLS].index.tolist()
    if len(tested) < 2:
        return pd.DataFrame(columns=["niche", "gene", "score", "log2fc", "padj", "pct_in", "pct_out"])
    sc.pp.normalize_total(a)
    sc.pp.log1p(a)
    sc.tl.rank_genes_groups(a, "niche", groups=tested, method="wilcoxon", pts=True)
    df = sc.get.rank_genes_groups_df(a, group=None)
    df = df.rename(columns={"group": "niche", "names": "gene", "scores": "score", "logfoldchanges": "log2fc",
                            "pvals_adj": "padj", "pct_nz_group": "pct_in", "pct_nz_reference": "pct_out"})
    df = df[(df["padj"] < 0.01) & (df["log2fc"] > 1) & (df["pct_in"] >= 0.2)]
    df["n_cells"] = df["niche"].map(sizes).to_numpy()
    return df.sort_values(["niche", "score"], ascending=[True, False])[["niche", "n_cells", "gene", "score", "log2fc", "padj", "pct_in", "pct_out"]]


def marker_summary(markers: pd.DataFrame, niches: list) -> dict:
    per = markers.groupby("niche")["gene"].apply(set) if len(markers) else pd.Series(dtype=object)
    n = pd.Series({k: len(per.get(k, set())) for k in niches})
    uniq = []
    for k in niches:
        s = per.get(k, set())
        if not s:
            continue
        others = set().union(*[per.get(j, set()) for j in niches if j != k])
        uniq.append(len(s - others) / len(s))
    return {"n_niches_tested": len(niches), "marker_frac": float((n >= MIN_MARKERS).mean()) if len(n) else np.nan,
            "markers_median": float(n.median()) if len(n) else np.nan,
            "marker_unique": float(np.mean(uniq)) if uniq else np.nan}


def program_scores(a: sc.AnnData, labels: pd.Series, programs: dict) -> pd.DataFrame:
    a = a[labels.index].copy()
    sc.pp.normalize_total(a)
    sc.pp.log1p(a)
    rows = []
    for name, genes in programs.items():
        present = [g for g in genes if g in a.var_names]
        if len(present) < 5:
            rows.append({"program": name, "n_genes": len(genes), "n_present": len(present), "eta2": np.nan})
            continue
        sc.tl.score_genes(a, present, score_name="_s", random_state=0)
        s = a.obs["_s"].to_numpy(dtype=float)
        grand = s.mean()
        groups = pd.Series(s).groupby(labels.to_numpy())
        ss_between = sum(len(g) * (g.mean() - grand) ** 2 for _, g in groups)
        ss_total = ((s - grand) ** 2).sum()
        rows.append({"program": name, "n_genes": len(genes), "n_present": len(present), "eta2": float(ss_between / ss_total) if ss_total > 0 else np.nan})
    return pd.DataFrame(rows)


def load_programs(prep: Path) -> dict:
    ds_yaml = prep.parents[1] / "dataset.yaml"
    if not ds_yaml.exists():
        return {}
    ds = yaml.safe_load(ds_yaml.read_text(encoding="utf-8")) or {}
    p = ds.get("programs")
    if not p:
        return {}
    p = Path(p) if Path(p).is_absolute() else ROOT / p
    return yaml.safe_load(p.read_text(encoding="utf-8")) or {}


def add_reproducibility(df: pd.DataFrame, marker_sets: dict) -> pd.DataFrame:
    df["repro_frac"], df["repro_jaccard"], df["repro_n_samples"] = np.nan, np.nan, 0
    for (_, _, _), g in df.groupby(["method", "dataset", "seed"], dropna=False):
        g = g[g["sample"].notna()]
        if g["sample"].nunique() < 2:
            continue
        best = {r: [] for r in g["run_dir"]}
        for ra, rb in permutations(g["run_dir"], 2):
            sa, sb = marker_sets[ra], marker_sets[rb]
            if not sa or not sb:
                continue
            for k, s in sa.items():
                best[ra].append(max(len(s & t) / len(s | t) for t in sb.values()))
        for r in g["run_dir"]:
            if best[r]:
                v = np.asarray(best[r])
                df.loc[df["run_dir"] == r, ["repro_frac", "repro_jaccard"]] = [float((v >= REPRO_JACCARD).mean()), float(v.mean())]
        df.loc[g.index, "repro_n_samples"] = g["sample"].nunique()
    return df


def main(argv):
    index = {}
    runs_csv = RESULTS / "runs.csv"
    if runs_csv.exists():
        r = pd.read_csv(runs_csv)
        index = {row.run_dir: {"dataset": row.dataset, "sample": str(row["sample"]), "seed": int(row.seed)} for _, row in r.iterrows()}
    if argv and argv[0] != "--all":
        dirs = [Path(a) if Path(a).is_absolute() else ROOT / a for a in argv]
    elif argv or not runs_csv.exists():
        dirs = sorted(p for p in (ROOT / "outputs").glob("*/*") if (p / "run_metadata.json").exists())
    else:
        dirs = [ROOT / d for d in index if (ROOT / d / "run_metadata.json").exists()]
    (RESULTS / "markers").mkdir(parents=True, exist_ok=True)
    (RESULTS / "programs").mkdir(parents=True, exist_ok=True)
    rows, marker_sets, cache = [], {}, {}
    for d in dirs:
        meta, prep, info = run_info(d, index)
        if meta.get("status") != "success" or not (d / "labels.csv").exists() or prep is None or not (prep / "counts.mtx").exists():
            print(f"skip {info['run_dir']}: status {meta.get('status')} / no labels.csv / no prepared counts")
            continue
        try:
            if prep not in cache:
                cache = {prep: load_counts(prep)}          # one dataset in memory at a time
            a = cache[prep]
            lab = pd.read_csv(d / "labels.csv", dtype={"cell_id": str}).set_index("cell_id")["label"].astype(str)
            lab = lab[lab.index.isin(a.obs_names)]
            mk = markers_for(a, lab)
            tag = f"{info['method']}__{info['run_id']}"
            mk.to_csv(RESULTS / "markers" / f"{tag}.csv", index=False)
            sizes = lab.value_counts()
            niches = sizes[sizes >= MIN_CELLS].index.tolist()
            row = {**info, "n_cells": int(len(lab)), "n_clusters": int(lab.nunique()), **marker_summary(mk, niches)}
            top = mk.groupby("niche").head(TOP_MARKERS)
            marker_sets[info["run_dir"]] = {k: set(g["gene"]) for k, g in top.groupby("niche") if len(g) >= MIN_MARKERS}
            programs = load_programs(prep)
            row["program_eta2"] = np.nan
            if programs:
                ps = program_scores(a, lab, programs)
                ps.to_csv(RESULTS / "programs" / f"{tag}.csv", index=False)
                row["program_eta2"] = float(ps["eta2"].mean()) if ps["eta2"].notna().any() else np.nan
            rows.append(row)
            print(f"ok   {info['run_dir']}: {row['n_clusters']} niches, marker_frac {row['marker_frac']:.2f}, "
                  f"median markers {row['markers_median']:.0f}, unique {row['marker_unique']:.2f}"
                  + (f", program eta2 {row['program_eta2']:.2f}" if programs else ""))
        except Exception as e:
            print(f"FAIL {info['run_dir']}: {type(e).__name__}: {e}")
    if not rows:
        return 1
    df = add_reproducibility(pd.DataFrame(rows), marker_sets)
    df.to_csv(RESULTS / "downstream.csv", index=False)
    print(f"{len(df)} rows -> {(RESULTS / 'downstream.csv').relative_to(ROOT).as_posix()}")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
