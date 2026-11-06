"""Shared helpers for the Python runners: config loading, path resolution, CSV -> AnnData."""
from __future__ import annotations

import json
import os
import platform
import sys
from datetime import datetime
from importlib.metadata import PackageNotFoundError, version as _pkg_version
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.sparse as sp
import yaml
from anndata import AnnData

REPO_ROOT = Path(__file__).resolve().parents[1]


def load_config(path: str) -> dict:
    with open(path, encoding="utf-8") as fh:
        return yaml.safe_load(fh)


def resolve(p: str | None) -> Path | None:
    if p is None:
        return None
    p = Path(p)
    return p if p.is_absolute() else REPO_ROOT / p


def require_file(p: Path, what: str) -> Path:
    if not p.exists():
        raise FileNotFoundError(f"{what} not found: {p}")
    return p


def anndata_from_csv(inp: dict) -> AnnData:
    """Build an AnnData from an expression CSV + coordinates CSV (+ optional metadata CSV).

    inp keys: expression, orientation (genes_x_cells | cells_x_genes), coordinates,
    coordinate_columns {id, x, y, z}, metadata (optional).
    Counts are stored in adata.X (sparse) and in adata.layers["counts"]; coordinates in adata.obsm["spatial"].
    """
    expr_path = require_file(resolve(inp["expression"]), "expression CSV")
    coord_path = require_file(resolve(inp["coordinates"]), "coordinates CSV")
    cc = inp.get("coordinate_columns") or {"id": "cell_id", "x": "x", "y": "y", "z": None}

    expr = pd.read_csv(expr_path, index_col=0)
    orientation = inp.get("orientation", "genes_x_cells")
    if orientation == "genes_x_cells":
        expr = expr.T
    elif orientation != "cells_x_genes":
        raise ValueError("input.orientation must be genes_x_cells or cells_x_genes")
    expr.index = expr.index.astype(str)
    expr.columns = expr.columns.astype(str)
    if expr.index.duplicated().any():
        raise ValueError("duplicated cell ids in expression matrix")
    if expr.columns.duplicated().any():
        raise ValueError("duplicated gene names in expression matrix")
    if expr.isna().any().any():
        raise ValueError("NA values in expression matrix")

    coords = pd.read_csv(coord_path)
    for c in [cc["id"], cc["x"], cc["y"]] + ([cc["z"]] if cc.get("z") else []):
        if c not in coords.columns:
            raise ValueError(f"coordinates CSV is missing column '{c}'")
    coords[cc["id"]] = coords[cc["id"]].astype(str)
    if coords[cc["id"]].duplicated().any():
        raise ValueError("duplicated cell ids in coordinates CSV")
    coords = coords.set_index(cc["id"])

    common = expr.index.intersection(coords.index)
    if len(common) == 0:
        raise ValueError("no overlapping cell ids between expression and coordinates")
    if len(common) < len(expr) or len(common) < len(coords):
        print(f"WARNING: keeping {len(common)} cells shared by expression ({len(expr)}) and coordinates ({len(coords)})")
    expr = expr.loc[common]
    coords = coords.loc[common]
    xyz = [cc["x"], cc["y"]] + ([cc["z"]] if cc.get("z") else [])
    spatial = coords[xyz].to_numpy(dtype=float)
    if np.isnan(spatial).any():
        raise ValueError("NA values in coordinates")

    obs = pd.DataFrame(index=common)
    if inp.get("metadata"):
        md = pd.read_csv(require_file(resolve(inp["metadata"]), "metadata CSV"))
        if cc["id"] not in md.columns:
            raise ValueError(f"metadata CSV is missing id column '{cc['id']}'")
        md[cc["id"]] = md[cc["id"]].astype(str)
        md = md.drop_duplicates(subset=cc["id"]).set_index(cc["id"])
        missing = common.difference(md.index)
        if len(missing):
            raise ValueError(f"{len(missing)} cells have no metadata row (e.g. {missing[0]})")
        obs = md.loc[common].copy()
        for c in obs.columns:
            if obs[c].dtype == object:
                obs[c] = obs[c].astype("category")

    X = sp.csr_matrix(expr.to_numpy(dtype=np.float32))
    adata = AnnData(X=X, obs=obs, var=pd.DataFrame(index=expr.columns))
    adata.layers["counts"] = X.copy()
    adata.obsm["spatial"] = spatial
    return adata


def anndata_from_prepared(paths) -> AnnData:
    """Build an AnnData from one or more prepared sample folders (datasets/README.md format).

    counts.mtx (genes x cells, raw integer) -> adata.X and adata.layers["counts"] (cells x genes, csr);
    cells.csv -> adata.obs; x/y -> adata.obsm["spatial"]. Samples are concatenated on the shared gene set.
    """
    from scipy.io import mmread

    if isinstance(paths, (str, Path)):
        paths = [paths]
    parts = []
    for p in paths:
        d = resolve(str(p))
        for f in ("counts.mtx", "genes.tsv", "cells.tsv", "cells.csv"):
            require_file(d / f, f"prepared sample file {f}")
        X = sp.csr_matrix(mmread(d / "counts.mtx").T.astype(np.float32))
        genes = pd.Index([l.rstrip("\n") for l in open(d / "genes.tsv", encoding="utf-8")])
        cells = pd.Index([l.rstrip("\n") for l in open(d / "cells.tsv", encoding="utf-8")])
        obs = pd.read_csv(d / "cells.csv", dtype={"cell_id": str}).set_index("cell_id")
        if not obs.index.equals(cells):
            raise ValueError(f"cells.csv order does not match cells.tsv in {d}")
        spatial = obs[["x", "y"]].to_numpy(dtype=float)
        a = AnnData(X=X, obs=obs.drop(columns=["x", "y"]), var=pd.DataFrame(index=genes))
        a.obsm["spatial"] = spatial
        parts.append(a)
    if len(parts) == 1:
        adata = parts[0]
    else:
        import anndata as ad
        adata = ad.concat(parts, join="inner", merge="same")
    if adata.obs_names.duplicated().any():
        raise ValueError("duplicated cell ids across prepared samples")
    for c in adata.obs.columns:
        if adata.obs[c].dtype == object:
            adata.obs[c] = adata.obs[c].astype("category")
    adata.layers["counts"] = adata.X.copy()
    return adata


def package_versions(names: list[str]) -> dict:
    out = {}
    for n in names:
        try:
            out[n] = _pkg_version(n)
        except PackageNotFoundError:
            out[n] = None
    return out


def write_metadata(out_dir: Path, method: str, cfg: dict, extra: dict, t0: datetime, status: str = "success") -> None:
    meta = {
        "method": method,
        "run_id": cfg.get("run_id"),
        "status": status,
        "timestamp": t0.isoformat(timespec="seconds"),
        "runtime_sec": (datetime.now() - t0).total_seconds(),
        "python": sys.version.split()[0],
        "python_executable": sys.executable,
        "platform": platform.platform(),
        "config": cfg,
    }
    meta.update(extra)
    with open(out_dir / "run_metadata.json", "w", encoding="utf-8") as fh:
        json.dump(meta, fh, indent=2, default=str)


def uns_to_json_safe(obj):
    if isinstance(obj, dict):
        return {str(k): uns_to_json_safe(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [uns_to_json_safe(v) for v in obj]
    if isinstance(obj, np.ndarray):
        return obj.tolist()
    if isinstance(obj, (np.integer, np.floating)):
        return obj.item()
    if isinstance(obj, pd.DataFrame):
        return obj.to_dict(orient="split")
    return obj
