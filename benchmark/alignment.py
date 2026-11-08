"""Stage one: do the label-free metrics track the reference-label metrics on the labelled datasets?

    python benchmark/alignment.py            # reads results/metrics.csv (+ results/downstream.csv), writes results/alignment.csv, alignment.md

For every label-free metric x every accuracy metric (ari, nmi, ami, macro_f1): Spearman correlation across runs,
pooled over all labelled datasets and per dataset, with the number of runs and the p-value. Metrics whose direction
is "lower is better" (chaos, pas, runtime) are sign-flipped first, so a positive rho always means "agrees with the
answer key". A label-free metric that correlates with all four accuracy metrics can stand in for them on data
without labels; one that tracks macro_f1 but not ari is sensitive to small regions.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "benchmark" / "results"
ACCURACY = ["ari", "nmi", "ami", "macro_f1"]
LABEL_FREE = {"chaos": -1, "pas": -1, "emb_silhouette": 1, "stability_ari": 1, "runtime_sec": -1,
              "marker_frac": 1, "marker_unique": 1, "markers_median": 1, "program_eta2": 1, "repro_frac": 1, "repro_jaccard": 1}
MIN_RUNS = 5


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
    rows = []
    for scope, g in [("all", m)] + [(k, v) for k, v in m.groupby("dataset")]:
        for lf, sign in LABEL_FREE.items():
            if lf not in g.columns:
                continue
            for acc in ACCURACY:
                sub = g[[lf, acc]].dropna()
                if len(sub) < MIN_RUNS or sub[lf].nunique() < 3:
                    continue
                rho, p = spearmanr(sign * sub[lf], sub[acc])
                rows.append({"scope": scope, "label_free": lf, "accuracy": acc, "n_runs": len(sub), "n_methods": g.loc[sub.index, "method"].nunique(),
                             "spearman_rho": float(rho), "p_value": float(p)})
    if not rows:
        print(f"fewer than {MIN_RUNS} labelled runs per metric pair; nothing to correlate yet")
        return 1
    out = pd.DataFrame(rows)
    out.to_csv(RESULTS / "alignment.csv", index=False)
    wide = out[out["scope"] == "all"].pivot(index="label_free", columns="accuracy", values="spearman_rho").reindex(columns=ACCURACY)
    n = out[out["scope"] == "all"].groupby("label_free")["n_runs"].max()
    md = ["# Label-free vs reference-label metrics", "",
          f"Spearman rho across {m['run_dir'].nunique()} labelled runs ({m['method'].nunique()} methods, {m['dataset'].nunique()} datasets). "
          "Lower-is-better metrics sign-flipped: positive = agrees with the labels.", "",
          "| label-free metric | n | " + " | ".join(ACCURACY) + " |", "|---|---|" + "---|" * len(ACCURACY)]
    for lf, r in wide.iterrows():
        md.append(f"| {lf} | {int(n[lf])} | " + " | ".join("" if np.isnan(v) else f"{v:+.2f}" for v in r) + " |")
    per = out[out["scope"] != "all"]
    if not per.empty:
        md += ["", "## Per dataset", ""]
        for dsn, g in per.groupby("scope"):
            w = g.pivot(index="label_free", columns="accuracy", values="spearman_rho").reindex(columns=ACCURACY)
            md += [f"### {dsn}", "", "| label-free metric | " + " | ".join(ACCURACY) + " |", "|---|" + "---|" * len(ACCURACY)]
            md += [f"| {lf} | " + " | ".join("" if np.isnan(v) else f"{v:+.2f}" for v in r) + " |" for lf, r in w.iterrows()]
            md.append("")
    (RESULTS / "alignment.md").write_text("\n".join(md) + "\n", encoding="utf-8")
    print("\n".join(md[:6 + len(wide)]))
    print(f"-> {(RESULTS / 'alignment.csv').relative_to(ROOT).as_posix()}, alignment.md")
    return 0


if __name__ == "__main__":
    sys.exit(main())
