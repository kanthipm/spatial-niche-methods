"""Stage one: which label-free metrics predict reference-label agreement, on the labelled datasets?

    python benchmark/alignment.py            # results/metrics.csv (+ downstream.csv) -> results/alignment.csv, alignment.md

Units are method x dataset x sample with seeds averaged (seeds of one method are not independent runs). For every
label-free metric x accuracy metric (ari, nmi, ami, macro_f1, and the *_fine versions where a dataset has two label
levels): Spearman rho within each dataset, and the n-weighted mean of those within-dataset rhos. Lower-is-better
metrics are sign-flipped so positive rho always means "agrees with the labels".
Held-out validation: groups = `group` in runs.csv (dataset, or dataset:donor for DLPFC). Leave one group out, fit a
ridge regression of the accuracy metric on the z-scored label-free metrics using the other groups, and report the
Spearman rho between predicted and actual accuracy on the held-out group (mean over groups) - the honest estimate of
how well the label-free metrics together predict ground-truth agreement on a dataset they were not tuned on.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from sklearn.linear_model import Ridge

ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "benchmark" / "results"
ACCURACY = ["ari", "nmi", "ami", "macro_f1", "ari_fine", "nmi_fine", "ami_fine", "macro_f1_fine"]
LABEL_FREE = {"chaos": -1, "pas": -1, "emb_silhouette": 1, "stability_ari": 1, "runtime_sec": -1,
              "marker_frac": 1, "marker_unique": 1, "markers_median": 1, "program_r2_niche": 1, "program_gain_celltype": 1,
              "program_gain_spatial": 1, "repro_frac": 1, "repro_jaccard": 1, "repro_corr": 1}
MIN_UNITS = 5


def units(m: pd.DataFrame) -> pd.DataFrame:
    """Average seeds: one row per method x dataset x sample (group kept)."""
    keys = ["method", "dataset", "sample"]
    num = [c for c in m.columns if c in ACCURACY or c in LABEL_FREE]
    u = m.groupby(keys, dropna=False)[num].mean().reset_index()
    grp = m.groupby(keys, dropna=False)["group"].first().reset_index() if "group" in m.columns else None
    return u.merge(grp, on=keys) if grp is not None else u.assign(group=u["dataset"])


def within_dataset(u: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for ds, g in u.groupby("dataset"):
        for lf, sign in LABEL_FREE.items():
            if lf not in g:
                continue
            for acc in ACCURACY:
                if acc not in g:
                    continue
                sub = g[[lf, acc]].dropna()
                if len(sub) < MIN_UNITS or sub[lf].nunique() < 3 or sub[acc].nunique() < 3:
                    continue
                rho, p = spearmanr(sign * sub[lf], sub[acc])
                rows.append({"dataset": ds, "label_free": lf, "accuracy": acc, "n_units": len(sub),
                             "n_methods": g.loc[sub.index, "method"].nunique(), "spearman_rho": float(rho), "p_value": float(p)})
    return pd.DataFrame(rows)


def held_out(u: pd.DataFrame) -> pd.DataFrame:
    """Leave-one-group-out ridge: all label-free metrics -> one accuracy metric; rho on the held-out group."""
    rows = []
    feats = [f for f in LABEL_FREE if f in u.columns and u[f].notna().mean() >= 0.8]
    for acc in ACCURACY:
        if acc not in u.columns:
            continue
        d = u[u[acc].notna() & u["group"].notna()]
        groups = [g for g, n in d["group"].value_counts().items() if n >= MIN_UNITS]
        if len(groups) < 2:
            continue
        rhos = []
        for g in groups:
            tr, te = d[d["group"] != g], d[d["group"] == g]
            med = tr[feats].median()
            Xtr, Xte = tr[feats].fillna(med), te[feats].fillna(med)
            mu, sd = Xtr.mean(), Xtr.std().replace(0, 1)
            Xtr, Xte = (Xtr - mu) / sd, (Xte - mu) / sd
            for f in feats:                       # sign-flip so coefficients are comparable
                Xtr[f], Xte[f] = LABEL_FREE[f] * Xtr[f], LABEL_FREE[f] * Xte[f]
            model = Ridge(alpha=1.0).fit(Xtr, tr[acc])
            pred = model.predict(Xte)
            if te[acc].nunique() >= 3 and np.std(pred) > 0:
                rhos.append({"accuracy": acc, "held_out_group": g, "n_train": len(tr), "n_test": len(te), "spearman_rho": float(spearmanr(pred, te[acc])[0]),
                             **{f"coef_{f}": float(c) for f, c in zip(feats, model.coef_)}})
        rows += rhos
    return pd.DataFrame(rows)


def fmt(v):
    return "" if pd.isna(v) else f"{v:+.2f}"


def main():
    m = pd.read_csv(RESULTS / "metrics.csv")
    ds = RESULTS / "downstream.csv"
    if ds.exists():
        d = pd.read_csv(ds)
        m = m.merge(d[["run_dir"] + [c for c in LABEL_FREE if c in d.columns and c not in m.columns]], on="run_dir", how="left")
    m = m[m["ari"].notna()]
    if m.empty:
        print("no runs with reference labels in results/metrics.csv")
        return 1
    u = units(m)
    wd = within_dataset(u)
    ho = held_out(u)
    if wd.empty and ho.empty:
        print(f"fewer than {MIN_UNITS} seed-averaged units per dataset; nothing to correlate yet "
              f"({len(u)} units: {u.groupby('dataset').size().to_dict()})")
        return 1
    wd.to_csv(RESULTS / "alignment.csv", index=False)
    ho.to_csv(RESULTS / "alignment_heldout.csv", index=False)
    acc_present = [a for a in ACCURACY if a in wd["accuracy"].unique()] if not wd.empty else []
    md = ["# Label-free vs reference-label metrics (stage one)", "",
          f"{len(u)} units (method x sample, seeds averaged) from {m['run_dir'].nunique()} runs, {u['method'].nunique()} methods, "
          f"{u['dataset'].nunique()} labelled datasets. Lower-is-better metrics sign-flipped: positive = agrees with the labels.", ""]
    if not wd.empty:
        pooled = (wd.assign(w=wd["n_units"] * wd["spearman_rho"]).groupby(["label_free", "accuracy"])
                  .apply(lambda g: g["w"].sum() / g["n_units"].sum()).unstack("accuracy").reindex(columns=acc_present))
        md += ["## Mean within-dataset Spearman rho (weighted by units)", "",
               "| label-free metric | " + " | ".join(acc_present) + " |", "|---|" + "---|" * len(acc_present)]
        md += [f"| {lf} | " + " | ".join(fmt(v) for v in r) + " |" for lf, r in pooled.iterrows()]
        for dsn, g in wd.groupby("dataset"):
            w = g.pivot(index="label_free", columns="accuracy", values="spearman_rho").reindex(columns=acc_present)
            n = g.groupby("label_free")["n_units"].max()
            md += ["", f"### {dsn}", "", "| label-free metric | n | " + " | ".join(acc_present) + " |", "|---|---|" + "---|" * len(acc_present)]
            md += [f"| {lf} | {int(n[lf])} | " + " | ".join(fmt(v) for v in r) + " |" for lf, r in w.iterrows()]
    if not ho.empty:
        summ = ho.groupby("accuracy")["spearman_rho"].agg(["mean", "min", "max", "count"])
        md += ["", "## Held-out prediction (leave one group out, ridge on all label-free metrics)", "",
               "| accuracy metric | mean rho on held-out group | min | max | groups |", "|---|---|---|---|---|"]
        md += [f"| {a} | {r['mean']:+.2f} | {r['min']:+.2f} | {r['max']:+.2f} | {int(r['count'])} |" for a, r in summ.iterrows()]
        coefs = ho[[c for c in ho.columns if c.startswith("coef_")]].mean().sort_values(ascending=False)
        md += ["", "Mean standardised coefficient (which label-free metrics carry the prediction):", ""]
        md += [f"- {c[5:]}: {v:+.2f}" for c, v in coefs.items()]
    (RESULTS / "alignment.md").write_text("\n".join(md) + "\n", encoding="utf-8")
    print("\n".join(md))
    return 0


if __name__ == "__main__":
    sys.exit(main())
