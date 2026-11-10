"""Label-free metrics per run, from the niche labels plus the prepared counts. -> benchmark/results/downstream.csv

    python benchmark/downstream_metrics.py [--all | run dirs ...]

  marker_frac, markers_median, marker_unique   does each niche have its own marker genes? (one-vs-rest Wilcoxon)
  program_r2_niche (+ _celltype / _spatial baselines, gains)   do niche means predict held-out gene-program scores?
  repro_corr, repro_frac, repro_jaccard        do the same niches recur in the other samples? (signature / marker-set match)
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
from scipy.optimize import linear_sum_assignment
from sklearn.neighbors import KNeighborsRegressor

ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "benchmark" / "results"
MIN_CELLS = 20          # niches smaller than this are not tested
MIN_MARKERS = 5         # "has its own genes" threshold
TOP_MARKERS = 50        # marker set used for cross-sample matching
REPRO_JACCARD = 0.25    # marker-set overlap that counts as the same niche
MAX_CELLS = 100_000     # subsample larger runs before the DE test
warnings.filterwarnings("ignore", category=FutureWarning)
warnings.filterwarnings("ignore", category=UserWarning)
warnings.filterwarnings("ignore", category=RuntimeWarning)
sc.settings.verbosity = 0


def load_prepared(prep: Path) -> sc.AnnData:
    """cells x genes, log-normalised in .X, raw counts in layers['counts'], cells.csv columns in .obs."""
    m = scipy.io.mmread(prep / "counts.mtx")
    m = sp.csr_matrix(m.T) if sp.issparse(m) else sp.csr_matrix(np.asarray(m).T)
    genes = [g for g in (prep / "genes.tsv").read_text(encoding="utf-8").split("\n") if g]
    cells = [c for c in (prep / "cells.tsv").read_text(encoding="utf-8").split("\n") if c]
    a = sc.AnnData(m.astype(np.float32))
    a.var_names, a.obs_names = genes[: a.n_vars], cells[: a.n_obs]
    a.var_names_make_unique()
    a.layers["counts"] = a.X.copy()
    sc.pp.normalize_total(a)
    sc.pp.log1p(a)
    obs = pd.read_csv(prep / "cells.csv", dtype={"cell_id": str}).set_index("cell_id")
    a.obs = a.obs.join(obs, how="left")
    return a


def run_info(run_dir: Path, index: dict):
    meta = json.loads((run_dir / "run_metadata.json").read_text(encoding="utf-8"))
    inp = meta.get("config", {}).get("input", {})
    path = inp.get("path") or (inp.get("paths") or [None])[0]
    prep = Path(path) if path and Path(path).is_absolute() else (ROOT / path if path else None)
    rel = run_dir.relative_to(ROOT).as_posix() if run_dir.is_relative_to(ROOT) else run_dir.as_posix()
    info = {"run_dir": rel, "method": run_dir.parent.name, "run_id": run_dir.name, "dataset": None, "sample": None, "seed": None, "group": None}
    if rel in index:
        info.update(index[rel])
    elif prep is not None and prep.parent.name == "prepared":
        info["dataset"], info["sample"] = prep.parents[1].name, prep.name
    if info["seed"] is None:
        info["seed"] = meta.get("seed", meta.get("config", {}).get("seed"))
    if info["group"] is None:
        info["group"] = meta.get("group") or info["dataset"]
    if meta.get("method"):
        info["method"] = meta["method"]
    return meta, prep, info


def markers_for(a: sc.AnnData, labels: pd.Series) -> pd.DataFrame:
    """One-vs-rest Wilcoxon markers per niche: padj < 0.01, log2FC > 1, expressed in >= 20% of the niche."""
    a = a[labels.index].copy()
    if a.n_obs > MAX_CELLS:
        keep = np.random.default_rng(0).choice(a.n_obs, MAX_CELLS, replace=False)
        a, labels = a[keep].copy(), labels.iloc[keep]
    a.obs["niche"] = pd.Categorical(labels.to_numpy())
    sizes = a.obs["niche"].value_counts()
    tested = sizes[sizes >= MIN_CELLS].index.tolist()
    cols = ["niche", "n_cells", "gene", "score", "log2fc", "padj", "pct_in", "pct_out"]
    if len(tested) < 2:
        return pd.DataFrame(columns=cols)
    sc.tl.rank_genes_groups(a, "niche", groups=tested, method="wilcoxon", pts=True)
    df = sc.get.rank_genes_groups_df(a, group=None)
    df = df.rename(columns={"group": "niche", "names": "gene", "scores": "score", "logfoldchanges": "log2fc",
                            "pvals_adj": "padj", "pct_nz_group": "pct_in", "pct_nz_reference": "pct_out"})
    df = df[(df["padj"] < 0.01) & (df["log2fc"] > 1) & (df["pct_in"] >= 0.2)]
    df["n_cells"] = df["niche"].map(sizes).to_numpy()
    return df.sort_values(["niche", "score"], ascending=[True, False])[cols]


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


def signatures(a: sc.AnnData, labels: pd.Series) -> pd.DataFrame:
    """niche x gene mean log expression, z-scored per gene across the run's niches."""
    a = a[labels.index]
    cats = pd.Categorical(labels.to_numpy())
    ind = sp.csr_matrix((np.ones(len(cats)), (cats.codes, np.arange(len(cats)))), shape=(len(cats.categories), len(cats)))
    M = ind @ a.X
    M = M.toarray() if sp.issparse(M) else np.asarray(M)
    means = M / np.asarray(ind.sum(1)).reshape(-1, 1)
    sig = pd.DataFrame(means, index=cats.categories, columns=a.var_names)
    sig = sig.loc[labels.value_counts().reindex(sig.index) >= MIN_CELLS]
    sd = sig.std(0).replace(0, np.nan)
    return ((sig - sig.mean(0)) / sd).dropna(axis=1)


def r2(y_true, y_pred) -> float:
    ss = ((y_true - y_true.mean()) ** 2).sum()
    return float(1 - ((y_true - y_pred) ** 2).sum() / ss) if ss > 0 else np.nan


def group_mean_predict(train_keys, train_y, test_keys):
    means = pd.Series(train_y).groupby(np.asarray(train_keys)).mean()
    return pd.Series(test_keys).map(means).fillna(train_y.mean()).to_numpy()


def program_prediction(a: sc.AnnData, labels: pd.Series, programs: dict) -> pd.DataFrame:
    """Held-out R2 of per-cell program scores from niche means vs cell-type means and spatial kNN (50/50 cell split)."""
    a = a[labels.index].copy()
    n = a.n_obs
    rng = np.random.default_rng(0)
    test = np.zeros(n, dtype=bool)
    test[rng.choice(n, n // 2, replace=False)] = True
    train = ~test
    niche = labels.to_numpy()
    ct = a.obs["cell_type"].astype(str).to_numpy() if "cell_type" in a.obs and a.obs["cell_type"].notna().all() else None
    xy = a.obs[["x", "y"]].to_numpy(dtype=float)
    knn = KNeighborsRegressor(n_neighbors=15).fit(xy[train], np.zeros(train.sum()))
    rows = []
    for name, genes in programs.items():
        present = [g for g in genes if g in a.var_names]
        row = {"program": name, "n_genes": len(genes), "n_present": len(present)}
        if len(present) < 5:
            rows.append(row)
            continue
        sc.tl.score_genes(a, present, score_name="_s", random_state=0)
        s = a.obs["_s"].to_numpy(dtype=float)
        row["r2_niche"] = r2(s[test], group_mean_predict(niche[train], s[train], niche[test]))
        row["r2_celltype"] = r2(s[test], group_mean_predict(ct[train], s[train], ct[test])) if ct is not None else np.nan
        row["r2_spatial"] = r2(s[test], knn.fit(xy[train], s[train]).predict(xy[test]))
        rows.append(row)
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


def add_reproducibility(df: pd.DataFrame, marker_sets: dict, sigs: dict) -> pd.DataFrame:
    """Per method x dataset x seed: match niches one-to-one across samples (Hungarian on signature correlation) and
    by best marker-set Jaccard; never by niche id."""
    for c in ("repro_frac", "repro_jaccard", "repro_corr"):
        df[c] = np.nan
    df["repro_n_samples"] = 0
    for (_, _, _), g in df.groupby(["method", "dataset", "seed"], dropna=False):
        g = g[g["sample"].notna()]
        if g["sample"].nunique() < 2:
            continue
        best_j, corr = {r: [] for r in g["run_dir"]}, {r: [] for r in g["run_dir"]}
        for ra, rb in permutations(g["run_dir"], 2):
            if df.loc[df["run_dir"] == ra, "sample"].iloc[0] == df.loc[df["run_dir"] == rb, "sample"].iloc[0]:
                continue
            sa, sb = marker_sets.get(ra, {}), marker_sets.get(rb, {})
            for s in sa.values():
                if sb:
                    best_j[ra].append(max(len(s & t) / len(s | t) for t in sb.values()))
            A, B = sigs.get(ra), sigs.get(rb)
            if A is not None and B is not None and len(A) and len(B):
                common = A.columns.intersection(B.columns)
                C = np.corrcoef(A[common].to_numpy(), B[common].to_numpy())[: len(A), len(A):]
                C = np.nan_to_num(C, nan=-1.0)
                ri, ci = linear_sum_assignment(-C)
                corr[ra].extend(C[ri, ci].tolist())
        for r in g["run_dir"]:
            if best_j[r]:
                v = np.asarray(best_j[r])
                df.loc[df["run_dir"] == r, ["repro_frac", "repro_jaccard"]] = [float((v >= REPRO_JACCARD).mean()), float(v.mean())]
            if corr[r]:
                df.loc[df["run_dir"] == r, "repro_corr"] = float(np.mean(corr[r]))
        df.loc[g.index, "repro_n_samples"] = g["sample"].nunique()
    return df


def main(argv):
    index = {}
    runs_csv = RESULTS / "runs.csv"
    if runs_csv.exists():
        r = pd.read_csv(runs_csv)
        index = {row.run_dir: {"dataset": row.dataset, "sample": str(row["sample"]), "seed": int(row.seed), "group": row.get("group", row.dataset)}
                 for _, row in r.iterrows()}
    if argv and argv[0] != "--all":
        dirs = [Path(a) if Path(a).is_absolute() else ROOT / a for a in argv]
    elif argv or not runs_csv.exists():
        dirs = sorted(p for p in (ROOT / "outputs").glob("*/*") if (p / "run_metadata.json").exists())
    else:
        dirs = [ROOT / d for d in index if (ROOT / d / "run_metadata.json").exists()]
    (RESULTS / "markers").mkdir(parents=True, exist_ok=True)
    (RESULTS / "programs").mkdir(parents=True, exist_ok=True)
    rows, marker_sets, sigs, cache = [], {}, {}, {}
    # runs sorted by sample so one prepared sample is in memory at a time
    for d in sorted(dirs, key=lambda p: str(run_info(p, index)[1]) if (p / "run_metadata.json").exists() else ""):
        meta, prep, info = run_info(d, index)
        if meta.get("status") != "success" or not (d / "labels.csv").exists() or prep is None or not (prep / "counts.mtx").exists():
            print(f"skip {info['run_dir']}: status {meta.get('status')} / no labels.csv / no prepared counts")
            continue
        try:
            if prep not in cache:
                cache = {prep: load_prepared(prep)}
            a = cache[prep]
            lab = pd.read_csv(d / "labels.csv", dtype={"cell_id": str}).set_index("cell_id")["label"].astype(str)
            lab = lab[lab.index.isin(a.obs_names)]
            tag = f"{info['method']}__{info['run_id']}"
            mk = markers_for(a, lab)
            mk.to_csv(RESULTS / "markers" / f"{tag}.csv", index=False)
            sizes = lab.value_counts()
            niches = sizes[sizes >= MIN_CELLS].index.tolist()
            row = {**info, "n_cells": int(len(lab)), "n_clusters": int(lab.nunique()), **marker_summary(mk, niches)}
            top = mk.groupby("niche").head(TOP_MARKERS)
            marker_sets[info["run_dir"]] = {k: set(g["gene"]) for k, g in top.groupby("niche") if len(g) >= MIN_MARKERS}
            sigs[info["run_dir"]] = signatures(a, lab)
            programs = load_programs(prep)
            msg = ""
            if programs:
                ps = program_prediction(a, lab, programs)
                ps.to_csv(RESULTS / "programs" / f"{tag}.csv", index=False)
                if "r2_niche" in ps:
                    row["program_r2_niche"] = float(ps["r2_niche"].mean())
                    row["program_r2_celltype"] = float(ps["r2_celltype"].mean()) if ps["r2_celltype"].notna().any() else np.nan
                    row["program_r2_spatial"] = float(ps["r2_spatial"].mean())
                    row["program_gain_celltype"] = row["program_r2_niche"] - row["program_r2_celltype"]
                    row["program_gain_spatial"] = row["program_r2_niche"] - row["program_r2_spatial"]
                    msg = f", program R2 niche {row['program_r2_niche']:.2f} / celltype {row['program_r2_celltype']:.2f} / spatial {row['program_r2_spatial']:.2f}"
            rows.append(row)
            print(f"ok   {info['run_dir']}: {row['n_clusters']} niches, marker_frac {row['marker_frac']:.2f}, "
                  f"median markers {row['markers_median']:.0f}, unique {row['marker_unique']:.2f}{msg}")
        except Exception as e:
            print(f"FAIL {info['run_dir']}: {type(e).__name__}: {e}")
    if not rows:
        return 1
    df = add_reproducibility(pd.DataFrame(rows), marker_sets, sigs)
    df.to_csv(RESULTS / "downstream.csv", index=False)
    print(f"{len(df)} rows -> {(RESULTS / 'downstream.csv').relative_to(ROOT).as_posix()}")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
