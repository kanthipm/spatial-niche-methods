"""STARmap PLUS mouse CNS (Shi et al. 2023), batch 1 as shipped with the NicheCompass tutorial -> prepared/sagittal1.

    envs/nichecompass/Scripts/python.exe datasets/starmap_plus_mouse_cns/prepare.py

Input: data/nichecompass/spatial_omics/starmap_plus_mouse_cns_batch1.h5ad (downloaded by the NicheCompass example,
Google Drive id in nichecompass/run_nichecompass.py). 1,022 genes x 91,246 cells, raw counts in layers['counts'],
author labels: Main/Sub_molecular_cell_type, Main/Sub_molecular_tissue_region. Tissue regions are the reference
niche labels (13 main, 57 sub = sub-region recovery test).
"""
import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scipy.io
import scipy.sparse as sp
import yaml

ROOT = Path(__file__).resolve().parents[2]
SRC = ROOT / "data" / "nichecompass" / "spatial_omics" / "starmap_plus_mouse_cns_batch1.h5ad"
OUT = ROOT / "datasets" / "starmap_plus_mouse_cns" / "prepared"


def calibrate_radius(xy, target_neighbours, n_sample=5000):
    from sklearn.neighbors import KDTree
    tree = KDTree(xy)
    sel = xy[np.random.default_rng(0).choice(len(xy), min(n_sample, len(xy)), replace=False)]
    lo, hi = 1e-4, np.ptp(xy, axis=0).max()
    for _ in range(60):
        mid = (lo * hi) ** 0.5
        n = tree.query_radius(sel, r=mid, count_only=True).mean() - 1
        if abs(n - target_neighbours) < 0.5:
            break
        lo, hi = (mid, hi) if n < target_neighbours else (lo, mid)
    return float(mid)


def main():
    if not SRC.exists():
        sys.exit(f"missing {SRC}: run the NicheCompass example once (config/nichecompass_example.yaml) to download it")
    a = ad.read_h5ad(SRC)
    counts = a.layers["counts"]
    counts = sp.csr_matrix(counts) if not sp.issparse(counts) else counts.tocsr()
    assert np.allclose(counts.data[:1000], np.round(counts.data[:1000])), "counts layer is not integer"
    xy = np.asarray(a.obsm["spatial"][:, :2], dtype=float)
    # units of the h5ad are not documented (range ~0-50, median nearest-neighbour distance ~0.056): keep them and
    # calibrate the radius so that a cell has ~28 neighbours, as a Xenium mouse brain cell has within 50 um
    radius = calibrate_radius(xy, target_neighbours=28)
    for sid, obs_idx in a.obs.groupby("batch", observed=True).indices.items():
        out = OUT / str(sid)
        out.mkdir(parents=True, exist_ok=True)
        m = counts[obs_idx].T.tocsr()                      # genes x cells
        keep_g = np.asarray(m.sum(1)).ravel() > 0
        keep_c = np.asarray(m.sum(0)).ravel() > 0
        m = m[keep_g][:, keep_c]
        obs = a.obs.iloc[obs_idx][keep_c]
        scipy.io.mmwrite(out / "counts.mtx", m.astype(np.int32), field="integer")
        (out / "genes.tsv").write_text("\n".join(a.var_names[keep_g]) + "\n", encoding="utf-8")
        (out / "cells.tsv").write_text("\n".join(obs.index) + "\n", encoding="utf-8")
        cells = pd.DataFrame({"cell_id": obs.index, "x": xy[obs_idx][keep_c, 0], "y": xy[obs_idx][keep_c, 1], "sample_id": str(sid),
                              "cell_type": obs["Main_molecular_cell_type"].astype(str).values,
                              "reference_label": obs["Main_molecular_tissue_region"].astype(str).values,
                              "sub_region": obs["Sub_molecular_tissue_region"].astype(str).values,
                              "sub_cell_type": obs["Sub_molecular_cell_type"].astype(str).values})
        cells.to_csv(out / "cells.csv", index=False)
        print(f"{sid}: {m.shape[0]} genes x {m.shape[1]} cells -> {out.relative_to(ROOT).as_posix()}")
    samples = sorted(p.name for p in OUT.iterdir() if (p / "counts.mtx").exists())
    yaml.safe_dump({
        "name": "starmap_plus_mouse_cns", "technology": "STARmap PLUS (1,022-gene panel), mouse CNS sagittal section",
        "species": "mouse", "source": "Shi et al. 2023 (Nature); batch 1 h5ad from the NicheCompass tutorial (Google Drive)",
        "coordinate_units": "unknown (as in the h5ad; radius below calibrated to ~28 neighbours per cell)",
        "samples": [{"id": s, "path": f"datasets/starmap_plus_mouse_cns/prepared/{s}"} for s in samples],
        "neighbourhood": {"k": 15, "radius": round(radius, 4), "note": "single-cell imaging; kNN k=15, or the radius (h5ad units) giving ~28 neighbours per cell like 50 um on Xenium"},
        "genes": "all (targeted panel)", "cell_type_column": "cell_type", "reference_label_column": "reference_label", "fine_label_column": "sub_region",
        "reference_label_source": "Main_molecular_tissue_region (13 regions); sub_region = Sub_molecular_tissue_region (57) for sub-region recovery",
        "cell_type_source": "Main_molecular_cell_type (26); sub_cell_type = Sub_molecular_cell_type (213)",
    }, open(ROOT / "datasets" / "starmap_plus_mouse_cns" / "dataset.yaml", "w", encoding="utf-8"), sort_keys=False)


if __name__ == "__main__":
    main()
