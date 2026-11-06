"""Contract check for run folders: labels.csv / embedding.csv / coordinates.csv / run_metadata.json.

    python scripts/check_outputs.py outputs/banksy/<run_id> [more run dirs...]
    python scripts/check_outputs.py --all            # every outputs/<method>/<run_id>

Exit code 1 if any run fails. Checks: files exist, cell ids unique and consistent across files, labels non-empty
and > 1 distinct, embedding numeric, metadata status == success.
"""
import json
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]


def check(run_dir: Path) -> list[str]:
    errs = []
    need = ["labels.csv", "coordinates.csv", "run_metadata.json"]
    for f in need:
        if not (run_dir / f).exists():
            errs.append(f"missing {f}")
    if errs:
        return errs
    meta = json.loads((run_dir / "run_metadata.json").read_text(encoding="utf-8"))
    if meta.get("status") != "success":
        errs.append(f"status = {meta.get('status')}")
    lab = pd.read_csv(run_dir / "labels.csv", dtype={"cell_id": str})
    if list(lab.columns[:2]) != ["cell_id", "label"]:
        errs.append(f"labels.csv columns {list(lab.columns)} != [cell_id, label]")
    if lab["cell_id"].duplicated().any():
        errs.append("duplicated cell ids in labels.csv")
    if lab["label"].isna().any():
        errs.append("NA labels")
    if lab["label"].nunique() < 2:
        errs.append(f"only {lab['label'].nunique()} distinct label")
    co = pd.read_csv(run_dir / "coordinates.csv", dtype={"cell_id": str})
    if set(co["cell_id"]) != set(lab["cell_id"]):
        errs.append(f"coordinates ({len(co)}) and labels ({len(lab)}) cell ids differ")
    if (run_dir / "embedding.csv").exists():
        emb = pd.read_csv(run_dir / "embedding.csv", dtype={"cell_id": str})
        if set(emb["cell_id"]) != set(lab["cell_id"]):
            errs.append("embedding cell ids differ from labels")
        if emb.shape[1] < 3 or not all(pd.api.types.is_numeric_dtype(t) for t in emb.dtypes[1:]):
            errs.append("embedding.csv must be cell_id + >= 2 numeric columns")
    return errs


def main(argv):
    if argv and argv[0] == "--all":
        dirs = sorted(p for p in (ROOT / "outputs").glob("*/*") if p.is_dir() and (p / "run_metadata.json").exists())
    else:
        dirs = [Path(a) if Path(a).is_absolute() else ROOT / a for a in argv]
    if not dirs:
        print(__doc__)
        return 2
    bad = 0
    for d in dirs:
        errs = check(d)
        rel = d.relative_to(ROOT) if d.is_relative_to(ROOT) else d
        if errs:
            bad += 1
            print(f"FAIL {rel}: " + "; ".join(errs))
        else:
            n = len(pd.read_csv(d / "labels.csv"))
            print(f"ok   {rel}: {n} cells")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
