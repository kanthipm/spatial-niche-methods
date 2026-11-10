"""Run GraphCompass (theislab/graphcompass) analyses from a YAML config.

Follows notebooks/tutorials/MIBITOF_breast_cancer.ipynb for the three analysis levels, and
notebooks/cellular_neighborhoods/01_*.ipynb + 02_*_python.ipynb for the neighborhood-enrichment GLM.
"""
from __future__ import annotations

import argparse
import sys
import traceback
import warnings
from datetime import datetime
from pathlib import Path

warnings.filterwarnings("ignore")

import numpy as np
import pandas as pd
import scanpy as sc
import squidpy as sq
import graphcompass as gc

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from common.anndata_io import (anndata_from_csv, anndata_from_prepared, load_config, package_versions, require_file, resolve,
                               uns_to_json_safe, write_metadata)


def log(msg: str) -> None:
    print(f"[{datetime.now():%H:%M:%S}] {msg}", flush=True)


# ------------------------------------------------------------------ input ---
def load_input(cfg: dict):
    inp = cfg["input"]
    t = inp["type"]
    if t == "builtin_mibitof_breast_cancer":
        path = resolve(inp.get("cache_path", "data/graphcompass/mibitof_breast_cancer.h5ad"))
        path.parent.mkdir(parents=True, exist_ok=True)
        if not path.exists() or path.stat().st_size == 0:
            # gc.datasets uses https://figshare.com/ndownloader/files/44696053, which sits behind an AWS WAF
            # challenge (HTTP 202, empty body) for non-browser clients; ndownloader.figshare.com redirects to S3.
            import urllib.request
            url = "https://ndownloader.figshare.com/files/44696053"
            log(f"Downloading MIBI-TOF breast cancer dataset from {url} ...")
            urllib.request.urlretrieve(url, path)
        log(f"Loading gc.datasets.mibitof_breast_cancer() (cached at {path})")
        adata = gc.datasets.mibitof_breast_cancer(path=path)
    elif t == "h5ad":
        adata = sc.read_h5ad(require_file(resolve(inp["path"]), "h5ad"))
    elif t == "csv":
        adata = anndata_from_csv(inp)
    elif t == "prepared":
        adata = anndata_from_prepared(inp.get("paths") or inp["path"])
    else:
        raise ValueError(f"unknown input.type {t}")
    return adata


def validate(adata, keys: dict, spatial_key: str) -> None:
    for k in ("library_key", "cluster_key", "condition_key"):
        col = keys[k]
        if col not in adata.obs.columns:
            raise ValueError(f"{k}='{col}' not found in adata.obs; available: {list(adata.obs.columns)}")
        if adata.obs[col].isna().any():
            raise ValueError(f"adata.obs['{col}'] contains NA values")
    if spatial_key not in adata.obsm:
        raise ValueError(f"adata.obsm['{spatial_key}'] (coordinates) missing")
    per_lib = adata.obs.groupby(keys["library_key"], observed=True)[keys["condition_key"]].nunique()
    bad = per_lib[per_lib > 1]
    if len(bad):
        raise ValueError(f"each library must map to exactly one condition; violating libraries: {list(bad.index)}")
    for c in (keys["library_key"], keys["cluster_key"], keys["condition_key"]):
        adata.obs[c] = adata.obs[c].astype(str).astype("category")


# --------------------------------------------- neighborhood enrichment GLM --
def neighborhood_feature_matrix(adata, library_key: str, cluster_key: str, nhood: dict) -> pd.DataFrame:
    """Authors' code from notebooks/cellular_neighborhoods/01_neighborhood_enrichment_mibitof.ipynb:
    stack the upper triangle of each sample's z-score matrix into a samples x interactions matrix."""
    cell_type_levels = adata.obs[cluster_key].cat.categories
    sample_id = list(adata.obs[library_key].cat.categories)
    zscore_list, celltype_names = [], []
    for s in sample_id:
        zscore_list.append(np.asarray(nhood[s]["zscore"]))
        celltype_names.append(adata[adata.obs[library_key] == s].obs[cluster_key].cat.categories)

    cell_types = pd.Series(cell_type_levels)
    list_of_lists = np.repeat([cell_types], len(cell_type_levels), axis=0).reshape(-1, 1).tolist()
    combos = pd.DataFrame()
    combos["cell_type"] = cell_types.repeat(len(cell_types))
    combos["interactor"] = [l[0] for l in list_of_lists]
    combos["combination"] = combos["cell_type"].add("_" + combos["interactor"])
    combos["dummy"] = combos["combination"].factorize()[0]
    n = len(cell_type_levels)
    celltypexcelltype = pd.DataFrame(np.array(combos.dummy).reshape(n, n), index=cell_type_levels, columns=cell_type_levels)

    df_list = []
    for i in range(len(zscore_list)):
        a = zscore_list[i]
        df = pd.DataFrame()
        df["values"] = a[np.triu_indices(a.shape[0])].reshape(-1, 1).ravel()
        dummy_vars = celltypexcelltype.loc[celltypexcelltype.index.isin(celltype_names[i]), celltype_names[i]]
        dummy_vars = np.array(dummy_vars)
        df["interaction_id"] = dummy_vars[np.triu_indices(dummy_vars.shape[0])].reshape(-1, 1).ravel()
        df.index = np.repeat(sample_id[i], df.shape[0])
        df_list.append(df)
    df_long = pd.concat(df_list)
    df_long["interaction_id"] = df_long["interaction_id"].map(dict(zip(combos["dummy"], combos["combination"])))
    df_wide = df_long.pivot(columns="interaction_id", values="values")
    df_wide[np.isnan(df_wide)] = 0
    return df_wide


def fit_neighborhood_glm(adata, df_wide: pd.DataFrame, library_key: str, condition_key: str,
                         subject_key: str | None, formula: str, reference_condition: str | None):
    """Authors' code from notebooks/cellular_neighborhoods/02_lm_models_mibitof_python.ipynb."""
    import statsmodels.api as sm

    subject_key = subject_key or library_key
    group = adata.obs[[library_key, subject_key, condition_key]].drop_duplicates().set_index(library_key)
    mat = df_wide.copy()
    mat["condition"] = group.loc[mat.index, condition_key].astype(str).values
    mat["subject_id"] = group.loc[mat.index, subject_key].astype(str).values
    mat = pd.melt(mat, id_vars=["condition", "subject_id"])
    mat["subject_id"] = mat["subject_id"].astype("category")
    cats = sorted(mat["condition"].unique())
    if reference_condition is not None:
        if reference_condition not in cats:
            raise ValueError(f"reference_condition '{reference_condition}' not among conditions {cats}")
        cats = [reference_condition] + [c for c in cats if c != reference_condition]
    mat["condition"] = pd.Categorical(mat["condition"], categories=cats, ordered=True)
    model = sm.formula.ols(formula=formula, data=mat).fit()
    coefs = pd.DataFrame({"coef": model.params, "pvalue": model.pvalues, "tvalue": model.tvalues,
                          "ci_low": model.conf_int()[0], "ci_high": model.conf_int()[1]})
    coefs.index.name = "term"
    return model, coefs, mat


# ------------------------------------------------------------------- main ---
def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--config", required=True)
    ap.add_argument("--run_id", default=None)
    args = ap.parse_args()
    cfg = load_config(args.config)
    if args.run_id:
        cfg["run_id"] = args.run_id
    t0 = datetime.now()
    out_dir = resolve(cfg["output_dir"]) / cfg["run_id"]
    out_dir.mkdir(parents=True, exist_ok=True)
    native = out_dir / "native_results"
    native.mkdir(exist_ok=True)
    fig_dir = out_dir / "figures"
    fig_dir.mkdir(exist_ok=True)
    keys = cfg["keys"]
    lib, clu, cond = keys["library_key"], keys["cluster_key"], keys["condition_key"]
    spatial_key = cfg.get("spatial_key", "spatial")
    status, errors = "success", []

    adata = load_input(cfg)
    log(f"Loaded AnnData: {adata.n_obs} cells x {adata.n_vars} features")
    validate(adata, keys, spatial_key)

    pp = cfg.get("preprocess", {})
    if pp.get("normalize_total"):
        sc.pp.normalize_total(adata)
    if pp.get("log1p"):
        sc.pp.log1p(adata)

    flt = cfg.get("filter", {})
    if flt.get("condition_values"):
        adata = adata[adata.obs[cond].isin(flt["condition_values"])].copy()
    if flt.get("max_samples"):
        keep = list(adata.obs[lib].unique())[: int(flt["max_samples"])]
        adata = adata[adata.obs[lib].isin(keep)].copy()
        log(f"Subset to {len(keep)} libraries for a quick run: {keep}")
    for c in (lib, clu, cond):
        adata.obs[c] = adata.obs[c].astype(str).astype("category")
    log(f"After filtering: {adata.n_obs} cells, {adata.obs[lib].nunique()} libraries, "
        f"conditions={adata.obs[cond].value_counts().to_dict()}")

    sg = cfg.get("spatial_graph", {})
    kwargs_spatial_neighbors = {k: v for k, v in sg.items() if v is not None}
    ne = cfg["analyses"].get("neighborhood_enrichment", {})
    kwargs_nhood_enrich = {"n_perms": ne.get("n_perms", 1000), "seed": ne.get("seed", 0), "show_progress_bar": False}
    an = cfg["analyses"]
    graphs_computed = False

    def ensure_graphs():
        nonlocal graphs_computed
        if not graphs_computed:
            log(f"Computing spatial graphs + per-sample neighborhood enrichment (sq.gr.spatial_neighbors {kwargs_spatial_neighbors})")
            gc.tl.utils._calculate_graph(adata, library_key=lib, cluster_key=clu,
                                         kwargs_nhood_enrich=kwargs_nhood_enrich,
                                         kwargs_spatial_neighbors=kwargs_spatial_neighbors)
            graphs_computed = True

    # --- 1. entire graph: WL kernel
    if an.get("wl_kernel", {}).get("enabled"):
        try:
            ensure_graphs()
            log("gc.tl.wlkernel.compare_conditions ...")
            gc.tl.wlkernel.compare_conditions(adata=adata, library_key=lib, cluster_key=clu,
                                              compute_spatial_graphs=False,
                                              num_iterations=an["wl_kernel"].get("num_iterations", 3))
            wd = adata.uns["wl_kernel"]["wasserstein_distance"]
            wd.to_csv(native / "wl_kernel_wasserstein_distance.csv")
            log(f"  saved {wd.shape} sample x sample Wasserstein distance matrix")
        except Exception as e:
            errors.append(f"wl_kernel: {e}"); traceback.print_exc(); status = "partial"

    # --- 1b. entire graph: filtration curves
    if an.get("filtration_curves", {}).get("enabled"):
        try:
            ensure_graphs()
            log("gc.tl.filtration_curves.compare_conditions ...")
            gc.tl.filtration_curves.compare_conditions(adata=adata, library_key=lib, cluster_key=clu,
                                                       condition_key=cond, compute_spatial_graphs=False)
            fc = adata.uns["filtration_curves"]
            frames = []
            for s, df in fc["curves"].items():
                d = pd.DataFrame(df); d.insert(0, "sample", s); frames.append(d)
            pd.concat(frames).to_csv(native / "filtration_curves.csv", index=False)
            pd.Series(fc["threshold_vals"], name="threshold").to_csv(native / "filtration_curve_thresholds.csv", index=False)
            log(f"  saved filtration curves for {len(fc['curves'])} samples")
        except Exception as e:
            errors.append(f"filtration_curves: {e}"); traceback.print_exc(); status = "partial"

    # --- 2. cell-type-specific subgraphs: portrait / diffusion
    if an.get("distance", {}).get("enabled"):
        try:
            ensure_graphs()
            d = an["distance"]
            log(f"gc.tl.distance.compare_conditions method={d.get('method', 'portrait')} ...")
            gc.tl.distance.compare_conditions(adata=adata, library_key=lib, cluster_key=clu,
                                              method=d.get("method", "portrait"),
                                              cell_types=d.get("cell_types"),
                                              max_depth=d.get("max_depth", 500),
                                              compute_spatial_graphs=False)
            ps = adata.uns["pairwise_similarities"]
            cond_map = adata.obs[[lib, cond]].drop_duplicates().set_index(lib)[cond].astype(str)
            ps = ps.copy()
            ps["condition_a"] = ps["sample_a"].astype(str).map(cond_map)
            ps["condition_b"] = ps["sample_b"].astype(str).map(cond_map)
            ps.to_csv(native / f"pairwise_similarities_{d.get('method', 'portrait')}.csv", index=False)
            log(f"  saved {len(ps)} pairwise cell-type-specific similarity rows")
        except Exception as e:
            errors.append(f"distance: {e}"); traceback.print_exc(); status = "partial"

    # --- 3. cellular neighborhoods: enrichment z-scores + GLM
    if ne.get("enabled"):
        try:
            ensure_graphs()
            nh = adata.uns[f"{clu}_{lib}_nhood_enrichment"]
            cats = list(adata.obs[clu].cat.categories)
            nd = native / "nhood_enrichment"
            nd.mkdir(exist_ok=True)
            for s, res in nh.items():
                z = np.asarray(res["zscore"]); c = np.asarray(res["count"])
                lab = cats if z.shape[0] == len(cats) else None
                pd.DataFrame(z, index=lab, columns=lab).to_csv(nd / f"zscore_{s}.csv")
                pd.DataFrame(c, index=lab, columns=lab).to_csv(nd / f"count_{s}.csv")
            df_wide = neighborhood_feature_matrix(adata, lib, clu, nh)
            df_wide.to_csv(native / "nhood_enrichment_zscore_wide.csv")
            log(f"  saved per-sample enrichment matrices and {df_wide.shape} samples x interactions matrix")
            if ne.get("glm", {}).get("enabled"):
                g = ne["glm"]
                model, coefs, mat = fit_neighborhood_glm(adata, df_wide, lib, cond, g.get("subject_key"),
                                                         g.get("formula", "value ~ subject_id + variable * condition"),
                                                         g.get("reference_condition"))
                coefs.to_csv(native / "nhood_glm_coefficients.csv")
                (native / "nhood_glm_summary.txt").write_text(str(model.summary()), encoding="utf-8")
                log(f"  GLM fitted: {len(coefs)} terms, {(coefs['pvalue'] < 0.05).sum()} with p<0.05")
        except Exception as e:
            errors.append(f"neighborhood_enrichment: {e}"); traceback.print_exc(); status = "partial"

    # --- plots (authors' plotting functions)
    pl = cfg.get("plots", {})
    if pl.get("enabled"):
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        ctrl = pl.get("control_group")
        if "wl_kernel" in adata.uns and "wasserstein_distance" in adata.uns["wl_kernel"]:
            try:
                gc.pl.wlkernel.compare_conditions(adata=adata, library_key=lib, condition_key=cond, control_group=ctrl,
                                                  metric_key="wasserstein_distance", method="wl_kernel",
                                                  figsize=(3, 5), dpi=100, save=str(fig_dir / "wl_kernel.png"))
                plt.close("all")
            except Exception as e:
                errors.append(f"plot wl_kernel: {e}")
        if "filtration_curves" in adata.uns and pl.get("filtration_node_labels"):
            try:
                gc.pl.filtration_curves.compare_conditions(adata=adata, node_labels=pl["filtration_node_labels"],
                                                           metric_key="filtration_curves", palette="Set2", dpi=100,
                                                           figsize=(20, 6), right=pl.get("filtration_right"),
                                                           save=str(fig_dir / "filtration_curves.png"))
                plt.close("all")
            except Exception as e:
                errors.append(f"plot filtration_curves: {e}")
        if "pairwise_similarities" in adata.uns:
            try:
                gc.pl.distance.compare_conditions(adata=adata, library_key=lib, condition_key=cond, control_group=ctrl,
                                                  palette="Reds", dpi=100, figsize=(8, 6),
                                                  save=str(fig_dir / "celltype_subgraph_similarity.png"))
                plt.close("all")
            except Exception as e:
                errors.append(f"plot distance: {e}")

    if cfg.get("save_h5ad", True):
        try:
            # filtration curve dict-of-DataFrames does not serialise to h5ad; it is already exported to CSV
            adata.uns.pop("filtration_curves", None)
            adata.write_h5ad(out_dir / "adata_with_results.h5ad")
        except Exception as e:
            errors.append(f"write h5ad: {e}")

    extra = {
        "package_versions": package_versions(["graphcompass", "squidpy", "scanpy", "anndata", "numpy", "statsmodels"]),
        "graphcompass_source": str(Path(gc.__file__).resolve()),
        "n_cells": int(adata.n_obs), "n_features": int(adata.n_vars),
        "n_libraries": int(adata.obs[lib].nunique()),
        "conditions": adata.obs[cond].value_counts().to_dict(),
        "errors": errors,
        "outputs": sorted(str(p.relative_to(out_dir)) for p in out_dir.rglob("*") if p.is_file()),
    }
    write_metadata(out_dir, "GraphCompass", cfg, extra, t0, status=status)
    log(f"Status: {status}. Outputs in {out_dir}")
    if errors:
        log("Errors:\n  " + "\n  ".join(errors))
    return 0 if status == "success" else 1


if __name__ == "__main__":
    sys.exit(main())
