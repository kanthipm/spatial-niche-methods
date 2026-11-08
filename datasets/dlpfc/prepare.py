"""DLPFC 12 Visium sections (Maynard et al. 2021, spatialLIBD / LieberInstitute HumanPilot) -> prepared/<sample>.

    envs/nichecompass/Scripts/python.exe datasets/dlpfc/prepare.py [--samples 151673 151507 ...]

Per sample it downloads (into data/dlpfc/raw/<sample>/):
  <id>_filtered_feature_bc_matrix.h5   https://spatial-dlpfc.s3.us-east-2.amazonaws.com/h5/   (10x h5, ~30 MB)
  tissue_positions_list.txt, scalefactors_json.json   raw.githubusercontent.com/LieberInstitute/HumanPilot/master/10X/<id>/
  cluster_labels_<id>.csv              .../HumanPilot/master/outputs/SpatialDE_clustering/  (column ground_truth = layer)
Reference label = manual layer annotation (Layer_1..Layer_6, WM); spots without one are kept with an empty label.
Coordinates: full-resolution pixels converted to microns with spot_diameter_fullres = 65 um (10x spot size).
"""
import argparse
import json
import sys
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd
import scanpy as sc
import scipy.io
import scipy.sparse as sp
import yaml

ROOT = Path(__file__).resolve().parents[2]
RAW = ROOT / "data" / "dlpfc" / "raw"
OUT = ROOT / "datasets" / "dlpfc" / "prepared"
SAMPLES = ["151507", "151508", "151509", "151510", "151669", "151670", "151671", "151672", "151673", "151674", "151675", "151676"]
S3 = "https://spatial-dlpfc.s3.us-east-2.amazonaws.com/h5/{id}_filtered_feature_bc_matrix.h5"
GH = "https://raw.githubusercontent.com/LieberInstitute/HumanPilot/master/"
SPOT_DIAMETER_UM = 65.0
DONOR = {s: d for d, ids in {"Br5292": SAMPLES[0:4], "Br5595": SAMPLES[4:8], "Br8100": SAMPLES[8:12]}.items() for s in ids}


def fetch(url: str, dest: Path):
    if not dest.exists():
        print(f"  downloading {url}")
        dest.parent.mkdir(parents=True, exist_ok=True)
        urllib.request.urlretrieve(url, dest)
    return dest


def prepare(sid: str):
    raw = RAW / sid
    h5 = fetch(S3.format(id=sid), raw / f"{sid}_filtered_feature_bc_matrix.h5")
    pos = fetch(GH + f"10X/{sid}/tissue_positions_list.txt", raw / "tissue_positions_list.txt")
    scale = fetch(GH + f"10X/{sid}/scalefactors_json.json", raw / "scalefactors_json.json")
    lab = fetch(GH + f"outputs/SpatialDE_clustering/cluster_labels_{sid}.csv", raw / f"cluster_labels_{sid}.csv")

    a = sc.read_10x_h5(h5)
    a.var_names_make_unique()
    p = pd.read_csv(pos, header=None, names=["barcode", "in_tissue", "array_row", "array_col", "pxl_row", "pxl_col"]).set_index("barcode")
    p = p.loc[p.index.intersection(a.obs_names)]
    a = a[p.index].copy()
    px_per_um = json.loads(scale.read_text())["spot_diameter_fullres"] / SPOT_DIAMETER_UM
    x = p["pxl_col"].to_numpy(float) / px_per_um
    y = p["pxl_row"].to_numpy(float) / px_per_um
    gt = pd.read_csv(lab, usecols=["key", "ground_truth"]).set_index("key")["ground_truth"]
    gt.index = gt.index.str.replace(f"{sid}_", "", regex=False)
    ref = gt.reindex(a.obs_names)

    m = sp.csr_matrix(a.X).T.tocsr()                       # genes x spots
    keep_g = np.asarray(m.sum(1)).ravel() > 0
    keep_c = np.asarray(m.sum(0)).ravel() > 0
    m = m[keep_g][:, keep_c]
    out = OUT / sid
    out.mkdir(parents=True, exist_ok=True)
    scipy.io.mmwrite(out / "counts.mtx", m.astype(np.int32), field="integer")
    (out / "genes.tsv").write_text("\n".join(a.var_names[keep_g]) + "\n", encoding="utf-8")
    cell_ids = [f"{sid}_{b}" for b in a.obs_names[keep_c]]
    (out / "cells.tsv").write_text("\n".join(cell_ids) + "\n", encoding="utf-8")
    pd.DataFrame({"cell_id": cell_ids, "x": x[keep_c], "y": y[keep_c], "sample_id": sid,
                  "reference_label": ref.to_numpy()[keep_c], "array_row": p["array_row"].to_numpy()[keep_c],
                  "array_col": p["array_col"].to_numpy()[keep_c]}).to_csv(out / "cells.csv", index=False)
    n_lab = int(ref.notna().to_numpy()[keep_c].sum())
    print(f"{sid}: {m.shape[0]} genes x {m.shape[1]} spots, {n_lab} with a layer label -> {out.relative_to(ROOT).as_posix()}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--samples", nargs="*", default=SAMPLES)
    a = ap.parse_args()
    for sid in a.samples:
        prepare(sid)
    done = [s for s in SAMPLES if (OUT / s / "counts.mtx").exists()]
    yaml.safe_dump({
        "name": "dlpfc", "technology": "10x Visium (55 um spots, 100 um centre-to-centre), human dorsolateral prefrontal cortex",
        "species": "human", "source": "Maynard et al. 2021 (Nat Neurosci); h5 from spatial-dlpfc S3, positions + layer labels from LieberInstitute/HumanPilot",
        "coordinate_units": "micron (full-res pixels / (spot_diameter_fullres / 65 um))",
        "samples": [{"id": s, "path": f"datasets/dlpfc/prepared/{s}"} for s in done],
        "neighbourhood": {"k": 6, "radius_um": 150, "note": "hexagonal spot grid: 6 direct neighbours at 100 um; radius 150 um = first ring"},
        "genes": "top 3000 HVG (whole transcriptome)", "n_top_genes": 3000,
        "cell_type_column": None, "reference_label_column": "reference_label",
        "sample_groups": {s: DONOR[s] for s in done},   # 3 donors x 4 sections: held-out groups for alignment.py
        "programs": "benchmark/programs/human_generic.yaml",
        "reference_label_source": "manual cortical layer annotation ground_truth (Layer_1..Layer_6, WM); 5 or 7 labels per section",
    }, open(ROOT / "datasets" / "dlpfc" / "dataset.yaml", "w", encoding="utf-8"), sort_keys=False)
    print(f"dataset.yaml: {len(done)} of {len(SAMPLES)} samples prepared")


if __name__ == "__main__":
    main()
