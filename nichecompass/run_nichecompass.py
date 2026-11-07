"""Run NicheCompass (Lotfollahi-lab/nichecompass) from a YAML config.

Follows docs/tutorials/notebooks/mouse_cns_single_sample.ipynb (and the sample-integration
notebook for the categorical-covariate / multi-sample settings).
"""
from __future__ import annotations

import argparse
import sys
import traceback
import warnings
from datetime import datetime
from pathlib import Path

warnings.filterwarnings("ignore")
for _s in (sys.stdout, sys.stderr):  # Windows consoles default to cp1252; the trainer prints unicode progress bars
    if hasattr(_s, "reconfigure"):
        _s.reconfigure(errors="replace")

import numpy as np
import pandas as pd
import scanpy as sc
import squidpy as sq
import torch
from nichecompass.models import NicheCompass
from nichecompass.utils import (add_gps_from_gp_dict_to_adata,
                                extract_gp_dict_from_mebocost_ms_interactions,
                                extract_gp_dict_from_nichenet_lrt_interactions,
                                extract_gp_dict_from_omnipath_lr_interactions,
                                filter_and_combine_gp_dict_gps_v2)

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from common.cluster_search import cluster_to_target
from common.anndata_io import (REPO_ROOT, anndata_from_csv, anndata_from_prepared, load_config, package_versions, require_file,
                               resolve, write_metadata)

VENDOR = REPO_ROOT / "vendor" / "nichecompass"
TUTORIAL_GDRIVE_ID = "1MOjIyue7a-JDAcnAseqIljDyoO7KtH99"  # starmap_plus_mouse_cns_batch1.h5ad (from the tutorial)


def log(msg: str) -> None:
    print(f"[{datetime.now():%H:%M:%S}] {msg}", flush=True)


# ------------------------------------------------------------------ input ---
def load_input(cfg: dict):
    inp = cfg["input"]
    t = inp["type"]
    if t == "tutorial_starmap_plus_mouse_cns":
        path = resolve(inp.get("cache_path", "data/nichecompass/spatial_omics/starmap_plus_mouse_cns_batch1.h5ad"))
        if not path.exists():
            import gdown
            path.parent.mkdir(parents=True, exist_ok=True)
            log(f"Downloading tutorial data from Google Drive to {path} ...")
            gdown.download(f"https://drive.google.com/uc?id={TUTORIAL_GDRIVE_ID}", str(path), quiet=False)
        adata = sc.read_h5ad(path)
    elif t == "h5ad":
        adata = sc.read_h5ad(require_file(resolve(inp["path"]), "h5ad"))
    elif t == "csv":
        adata = anndata_from_csv(inp)
    elif t == "prepared":
        adata = anndata_from_prepared(inp.get("paths") or inp["path"])
    else:
        raise ValueError(f"unknown input.type {t}")
    return adata


def validate(adata, inp: dict) -> str | None:
    counts_key = inp.get("counts_layer", "counts")
    if counts_key is not None and counts_key not in adata.layers:
        raise ValueError(f"adata.layers['{counts_key}'] (raw counts) missing; available layers: {list(adata.layers.keys())}. "
                         "Set input.counts_layer: null to use adata.X as counts.")
    X = adata.layers[counts_key] if counts_key is not None else adata.X
    sample = X[:200].toarray() if hasattr(X, "toarray") else np.asarray(X[:200])
    if sample.min() < 0 or not np.allclose(sample, np.round(sample)):
        raise ValueError("NicheCompass expects raw (non-negative integer) counts; the selected matrix is not integer-valued")
    sk = inp.get("spatial_key", "spatial")
    if sk not in adata.obsm:
        raise ValueError(f"adata.obsm['{sk}'] (coordinates) missing")
    for key in ("cell_type_key", "sample_key"):
        col = inp.get(key)
        if col is not None and col not in adata.obs.columns:
            raise ValueError(f"input.{key}='{col}' not in adata.obs; available: {list(adata.obs.columns)}")
    if adata.var_names.duplicated().any():
        raise ValueError("duplicated gene names in adata.var_names")
    return counts_key


# --------------------------------------------------------- gene programs ----
def _clean_omnipath_cache(f: Path) -> None:
    """nichecompass 0.3.3 writes the OmniPath network with index=False but reloads it with index_col=0, and
    interactions without a gene symbol become NaN after the CSV round trip and crash the loader. Rewrite the
    cache with an index column and without such rows so that load_from_disk=True works on later runs."""
    df = pd.read_csv(f)
    if df.columns[0].startswith("Unnamed"):
        df = df.drop(columns=df.columns[0])
    n0 = len(df)
    df = df.dropna(subset=["genesymbol_intercell_source", "genesymbol_intercell_target"])
    if len(df) < n0:
        log(f"OmniPath cache: dropped {n0 - len(df)} interactions without gene symbols")
    df.to_csv(f)


def build_gp_dict(cfg: dict, species: str, gp_dir: Path) -> dict:
    g = cfg["gene_programs"]
    gp_dir.mkdir(parents=True, exist_ok=True)
    orthologs = VENDOR / "data" / "gene_annotations" / "human_mouse_gene_orthologs.csv"
    dicts = []
    if g.get("omnipath", True):
        f = gp_dir / "omnipath_lr_network.csv"
        log(f"OmniPath ligand-receptor GPs ({'cached file' if f.exists() else 'downloading via omnipath API'})")
        cached = f.exists()
        dicts.append(extract_gp_dict_from_omnipath_lr_interactions(
            species=species, min_curation_effort=g.get("omnipath_min_curation_effort", 2),
            load_from_disk=cached, save_to_disk=not cached, lr_network_file_path=str(f),
            gene_orthologs_mapping_file_path=str(orthologs), plot_gp_gene_count_distributions=False))
        if not cached:
            _clean_omnipath_cache(f)
    if g.get("nichenet", True):
        lr = gp_dir / f"nichenet_lr_network_v2_{species}.csv"
        ltm = gp_dir / f"nichenet_ligand_target_matrix_v2_{species}.csv"
        cached = lr.exists() and ltm.exists()
        log(f"NicheNet ligand-receptor-target GPs ({'cached files' if cached else 'downloading from Zenodo, large'})")
        dicts.append(extract_gp_dict_from_nichenet_lrt_interactions(
            species=species, version="v2", keep_target_genes_ratio=g.get("nichenet_keep_target_genes_ratio", 1.0),
            max_n_target_genes_per_gp=g.get("nichenet_max_n_target_genes_per_gp", 250),
            load_from_disk=cached, save_to_disk=not cached, lr_network_file_path=str(lr),
            ligand_target_matrix_file_path=str(ltm), gene_orthologs_mapping_file_path=str(orthologs),
            plot_gp_gene_count_distributions=False))
    if g.get("mebocost", True):
        log("MEBOCOST enzyme-sensor GPs (bundled in vendor/nichecompass/data/gene_programs)")
        dicts.append(extract_gp_dict_from_mebocost_ms_interactions(
            dir_path=str(VENDOR / "data" / "gene_programs" / "metabolite_enzyme_sensor_gps"),
            species=species, plot_gp_gene_count_distributions=False))
    if not dicts:
        raise ValueError("no gene-program source enabled in gene_programs")
    combined = filter_and_combine_gp_dict_gps_v2(dicts, overlap_thresh_target_genes=g.get("overlap_thresh_target_genes", 1.0),
                                                 verbose=False)
    log(f"Gene programs after filtering/combining: {len(combined)}")
    return combined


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
    model_dir = out_dir / "model"
    inp, m, tr, an = cfg["input"], cfg["model"], cfg["training"], cfg["analysis"]
    spatial_key = inp.get("spatial_key", "spatial")
    sample_key, cell_type_key = inp.get("sample_key"), inp.get("cell_type_key")
    seed = int(m.get("seed", 0))
    np.random.seed(seed); torch.manual_seed(seed)
    errors, status = [], "success"

    # keys as in the tutorial
    K = dict(counts_key=None, adj_key="spatial_connectivities", gp_names_key="nichecompass_gp_names",
             active_gp_names_key="nichecompass_active_gp_names", gp_targets_mask_key="nichecompass_gp_targets",
             gp_targets_categories_mask_key="nichecompass_gp_targets_categories",
             gp_sources_mask_key="nichecompass_gp_sources",
             gp_sources_categories_mask_key="nichecompass_gp_sources_categories", latent_key="nichecompass_latent")

    adata = load_input(cfg)
    log(f"Loaded AnnData: {adata.n_obs} cells x {adata.n_vars} genes")
    K["counts_key"] = validate(adata, inp)
    if inp.get("subsample_n_obs"):
        n = int(inp["subsample_n_obs"])
        if n < adata.n_obs:
            rng = np.random.default_rng(seed)
            adata = adata[np.sort(rng.choice(adata.n_obs, n, replace=False))].copy()
            log(f"Subsampled to {n} cells (input.subsample_n_obs) for a quick run")
    adata.obs_names = adata.obs_names.astype(str)

    # 2.1 prior gene program mask
    gp_dict = build_gp_dict(cfg, cfg["species"], resolve(cfg["gene_programs"].get("cache_dir", "data/nichecompass/gene_programs")))

    # 2.2 spatial neighbour graph (symmetrised, as in the tutorial); per-sample graphs when sample_key is given
    n_neigh = int(cfg["spatial_graph"]["n_neighbors"])
    sq.gr.spatial_neighbors(adata, coord_type="generic", spatial_key=spatial_key, n_neighs=n_neigh,
                            library_key=sample_key if (sample_key and adata.obs[sample_key].nunique() > 1) else None)
    adata.obsp[K["adj_key"]] = adata.obsp[K["adj_key"]].maximum(adata.obsp[K["adj_key"]].T)
    log(f"Spatial kNN graph: n_neighs={n_neigh}, edges={adata.obsp[K['adj_key']].nnz}")

    # 2.3 add GP masks
    gpf = cfg["gene_programs"]
    add_gps_from_gp_dict_to_adata(
        gp_dict=gp_dict, adata=adata, gp_targets_mask_key=K["gp_targets_mask_key"],
        gp_targets_categories_mask_key=K["gp_targets_categories_mask_key"], gp_sources_mask_key=K["gp_sources_mask_key"],
        gp_sources_categories_mask_key=K["gp_sources_categories_mask_key"], gp_names_key=K["gp_names_key"],
        min_genes_per_gp=gpf.get("min_genes_per_gp", 2), min_source_genes_per_gp=gpf.get("min_source_genes_per_gp", 1),
        min_target_genes_per_gp=gpf.get("min_target_genes_per_gp", 1), max_genes_per_gp=gpf.get("max_genes_per_gp"),
        max_source_genes_per_gp=gpf.get("max_source_genes_per_gp"), max_target_genes_per_gp=gpf.get("max_target_genes_per_gp"))
    n_gps = len(adata.uns[K["gp_names_key"]])
    log(f"GP mask added: {n_gps} prior GPs retained for {adata.n_vars} genes")

    # 3. model
    cat_kwargs = {}
    cov_keys = m.get("cat_covariates_keys")
    if cov_keys:
        for c in cov_keys:
            if c not in adata.obs.columns:
                raise ValueError(f"model.cat_covariates_keys entry '{c}' not in adata.obs")
        cat_kwargs = dict(cat_covariates_keys=cov_keys,
                          cat_covariates_embeds_injection=m.get("cat_covariates_embeds_injection", ["gene_expr_decoder"]),
                          cat_covariates_no_edges=m.get("cat_covariates_no_edges", [True] * len(cov_keys)),
                          cat_covariates_embeds_nums=m.get("cat_covariates_embeds_nums", [int(adata.obs[c].nunique()) for c in cov_keys]))
    use_cuda = bool(tr.get("use_cuda_if_available", True))
    log(f"Initialising NicheCompass (conv={m.get('conv_layer_encoder', 'gcnconv')}, cuda_available={torch.cuda.is_available()})")
    model = NicheCompass(adata, counts_key=K["counts_key"], adj_key=K["adj_key"], gp_names_key=K["gp_names_key"],
                         active_gp_names_key=K["active_gp_names_key"], gp_targets_mask_key=K["gp_targets_mask_key"],
                         gp_targets_categories_mask_key=K["gp_targets_categories_mask_key"],
                         gp_sources_mask_key=K["gp_sources_mask_key"],
                         gp_sources_categories_mask_key=K["gp_sources_categories_mask_key"], latent_key=K["latent_key"],
                         conv_layer_encoder=m.get("conv_layer_encoder", "gcnconv"),
                         active_gp_thresh_ratio=float(m.get("active_gp_thresh_ratio", 0.01)),
                         n_addon_gp=int(m.get("n_addon_gp", 100)), seed=seed, use_cuda_if_available=use_cuda, **cat_kwargs)
    log(f"Training: n_epochs={tr['n_epochs']} edge_batch_size={tr.get('edge_batch_size', 1024)}")
    model.train(n_epochs=int(tr["n_epochs"]), n_epochs_all_gps=int(tr.get("n_epochs_all_gps", 25)),
                lr=float(tr.get("lr", 0.001)), lambda_edge_recon=float(tr.get("lambda_edge_recon", 500000.0)),
                lambda_gene_expr_recon=float(tr.get("lambda_gene_expr_recon", 300.0)),
                lambda_l1_masked=float(tr.get("lambda_l1_masked", 0.0)), lambda_l1_addon=float(tr.get("lambda_l1_addon", 30.0)),
                edge_batch_size=int(tr.get("edge_batch_size", 1024)), n_sampled_neighbors=int(tr.get("n_sampled_neighbors", 4)),
                use_cuda_if_available=use_cuda, verbose=bool(tr.get("verbose", False)))
    train_sec = (datetime.now() - t0).total_seconds()
    log(f"Training finished ({train_sec:.0f} s since start)")

    # latent space, neighbours, UMAP, Leiden niches (tutorial section 3/4.2)
    sc.pp.neighbors(model.adata, use_rep=K["latent_key"], key_added=K["latent_key"], random_state=seed)
    if an.get("umap", True):
        sc.tl.umap(model.adata, neighbors_key=K["latent_key"], random_state=seed)
    res = float(an.get("leiden_resolution", 0.4))
    niche_key = "latent_leiden"
    if an.get("target_n_clusters"):   # equal-resolution rule: tune the resolution to a target cluster count
        res, _ = cluster_to_target(model.adata, int(an["target_n_clusters"]), seed=seed, key_added=niche_key,
                                   neighbors_key=K["latent_key"], log=log)
    else:
        sc.tl.leiden(adata=model.adata, resolution=res, key_added=niche_key, neighbors_key=K["latent_key"], random_state=seed)
    log(f"Niches: {model.adata.obs[niche_key].nunique()} Leiden clusters at resolution {res:.4f}")

    # save model + adata (native format, reloadable with NicheCompass.load)
    model.save(dir_path=str(model_dir), overwrite=True, save_adata=True, adata_file_name="adata.h5ad")

    # ------------------------------------------------------------ exports ---
    obs = model.adata.obs
    cols = [niche_key] + [c for c in (cell_type_key, sample_key) if c]
    niches = obs[cols].copy(); niches.insert(0, "cell_id", obs.index)
    niches.rename(columns={niche_key: "niche"}).to_csv(out_dir / "niches.csv", index=False)
    pd.DataFrame({"cell_id": obs.index, "label": obs[niche_key].astype(str).values}).to_csv(out_dir / "labels.csv", index=False)  # output contract

    active_gps = list(model.get_active_gps())
    latent = model.get_latent_representation(only_active_gps=True)
    cols_l = active_gps if latent.shape[1] == len(active_gps) else [f"latent_{i}" for i in range(latent.shape[1])]
    pd.DataFrame(latent, index=obs.index, columns=cols_l).rename_axis("cell_id").to_csv(out_dir / "latent_active_gps.csv")
    pd.DataFrame(latent, index=obs.index, columns=cols_l).rename_axis("cell_id").to_csv(out_dir / "embedding.csv")  # output contract
    pd.Series(active_gps, name="gp_name").to_csv(out_dir / "active_gp_names.csv", index=False)
    if "X_umap" in model.adata.obsm:
        pd.DataFrame(model.adata.obsm["X_umap"], index=obs.index, columns=["UMAP1", "UMAP2"]).rename_axis("cell_id").to_csv(out_dir / "umap.csv")
    pd.DataFrame(model.adata.obsm[spatial_key][:, :2], index=obs.index, columns=["x", "y"]).rename_axis("cell_id").to_csv(out_dir / "coordinates.csv")
    model.get_gp_summary().to_csv(out_dir / "gp_summary.csv", index=False)
    if cell_type_key:
        pd.crosstab(obs[niche_key], obs[cell_type_key]).rename_axis(index="niche").to_csv(out_dir / "niche_composition_counts.csv")

    if an.get("differential_gp_tests", True):
        try:
            thresh = float(an.get("log_bayes_factor_thresh", 2.3))
            enriched = model.run_differential_gp_tests(cat_key=niche_key, selected_cats=None, comparison_cats="rest",
                                                       log_bayes_factor_thresh=thresh)
            model.adata.uns["nichecompass_differential_gp_test_results"].to_csv(out_dir / "differential_gp_tests.csv", index=False)
            pd.Series(enriched, name="gp_name").to_csv(out_dir / "enriched_gps.csv", index=False)
            log(f"Differential GP tests: {len(enriched)} enriched GPs (log Bayes factor > {thresh})")
        except Exception as e:
            errors.append(f"differential_gp_tests: {e}"); traceback.print_exc(); status = "partial"

    extra = {
        "package_versions": package_versions(["nichecompass", "torch", "torch-geometric", "torch_sparse", "torch_scatter",
                                              "scanpy", "squidpy", "anndata", "omnipath", "decoupler", "numpy"]),
        "nichecompass_source": str(Path(sys.modules["nichecompass"].__file__).resolve()),
        "device": "cuda" if (use_cuda and torch.cuda.is_available()) else "cpu",
        "n_cells": int(model.adata.n_obs), "n_genes": int(model.adata.n_vars), "n_prior_gps": int(n_gps),
        "n_active_gps": len(active_gps), "niche_key": niche_key, "n_niches": int(obs[niche_key].nunique()),
        "training_runtime_sec": train_sec, "model_dir": str(model_dir), "errors": errors,
        "outputs": sorted(str(p.relative_to(out_dir)) for p in out_dir.rglob("*") if p.is_file()),
    }
    write_metadata(out_dir, "NicheCompass", cfg, extra, t0, status=status)
    log(f"Status: {status}. Outputs in {out_dir}")
    return 0 if status == "success" else 1


if __name__ == "__main__":
    sys.exit(main())
