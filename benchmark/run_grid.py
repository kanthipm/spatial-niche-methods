"""Layer 3a: generate one config per (dataset, sample, method, seed) and run them one after another.

    python benchmark/run_grid.py                       # everything in benchmark/grid.yaml not yet successful
    python benchmark/run_grid.py --dry-run             # only write benchmark/configs/ and benchmark/results/runs.csv
    python benchmark/run_grid.py --methods banksy stagate --datasets xenium_mouse_brain_10x --seeds 0

Runs are skipped when outputs/<method>/<run_id>/run_metadata.json already says status success (--force reruns).
Rscript comes from the RSCRIPT env var (cluster container wrapper) or PATH. Logs: logs/grid/<method>__<run_id>.log.
"""
import argparse
import csv
import json
import os
import shutil
import subprocess
import sys
from datetime import datetime
from pathlib import Path

import pandas as pd
import yaml

ROOT = Path(__file__).resolve().parents[1]
BENCH = ROOT / "benchmark"


def set_path(cfg: dict, dotted: str, value):
    keys = dotted.split(".")
    d = cfg
    for k in keys[:-1]:
        d = d.setdefault(k, {})
    d[keys[-1]] = value


def dataset_info(name: str) -> dict:
    y = yaml.safe_load((ROOT / "datasets" / name / "dataset.yaml").read_text(encoding="utf-8"))
    return {"samples": [(s["id"], ROOT / s["path"]) for s in y["samples"]],
            "cell_type_column": y.get("cell_type_column"),
            "reference_label_column": y.get("reference_label_column"),
            "species": y.get("species"),
            "sample_groups": y.get("sample_groups") or {},
            "k": (y.get("neighbourhood") or {}).get("k"),
            "radius": (y.get("neighbourhood") or {}).get("radius_um", (y.get("neighbourhood") or {}).get("radius")),
            "n_top_genes": y.get("n_top_genes")}


def n_distinct(sample_dir: Path, col: str) -> int:
    return int(pd.read_csv(sample_dir / "cells.csv", usecols=[col])[col].dropna().nunique())


def build_runs(grid: dict, methods_cfg: dict):
    runs = []
    for ds_name, ds_cfg in grid["datasets"].items():
        src = ds_cfg.get("dataset", ds_name)          # grid entry may alias a dataset folder (e.g. a finer label level)
        if not (ROOT / "datasets" / src / "dataset.yaml").exists():
            print(f"skip {ds_name}: no datasets/{src}/dataset.yaml")
            continue
        info = dataset_info(src)
        ct_col = info["cell_type_column"]
        label_col = ds_cfg.get("reference_label_column", info["reference_label_column"])
        k = ds_cfg.get("k", info["k"])
        radius = ds_cfg.get("radius", info["radius"])
        n_top_genes = ds_cfg.get("n_top_genes", info["n_top_genes"])
        for sid, sdir in info["samples"]:
            if not (sdir / "counts.mtx").exists():
                print(f"skip {ds_name}/{sid}: not prepared ({sdir.relative_to(ROOT)})")
                continue
            n_target = ds_cfg["n_niches"]
            if n_target == "reference":
                n_target = n_distinct(sdir, label_col)
            group = f"{src}:{info['sample_groups'][sid]}" if sid in info["sample_groups"] else src
            for m in grid["methods"]:
                mc = methods_cfg[m]
                if mc.get("required") and not ct_col:
                    print(f"skip {m} on {ds_name}: needs cell-type labels, dataset has none")
                    continue
                for seed in grid["seeds"]:
                    cfg = yaml.safe_load((BENCH / "templates" / f"{m}.yaml").read_text(encoding="utf-8"))
                    run_id = f"{ds_name}__{sid}__s{seed}"
                    cfg["run_id"] = run_id
                    # absolute paths: runners resolve relative paths differently (BANKSY: config dir; Python: repo root)
                    cfg["input"]["path"] = sdir.resolve().as_posix()
                    cfg["output_dir"] = (ROOT / "outputs" / m).resolve().as_posix()
                    if "species" in cfg and info["species"]:   # gene-program databases follow the dataset, not the template
                        cfg["species"] = info["species"]
                    if mc.get("seed"):
                        set_path(cfg, mc["seed"], int(seed))
                    if mc.get("target_n"):
                        set_path(cfg, mc["target_n"], int(n_target))
                    if mc.get("k") and k:
                        set_path(cfg, mc["k"], int(k))
                    if mc.get("radius") and radius:
                        set_path(cfg, mc["radius"], float(radius))
                    if mc.get("hvg") and n_top_genes:
                        set_path(cfg, mc["hvg"], int(n_top_genes))
                    if mc.get("cell_type"):
                        set_path(cfg, mc["cell_type"], ct_col)
                    if mc.get("n_cell_types") and ct_col:
                        set_path(cfg, mc["n_cell_types"], n_distinct(sdir, ct_col))
                    for dotted, v in ((grid.get("overrides") or {}).get(m) or {}).items():
                        set_path(cfg, dotted, v)
                    cfg_path = BENCH / "configs" / ds_name / f"{m}__{sid}__s{seed}.yaml"
                    cfg_path.parent.mkdir(parents=True, exist_ok=True)
                    cfg_path.write_text(yaml.safe_dump(cfg, sort_keys=False), encoding="utf-8")
                    runs.append({"dataset": ds_name, "sample": sid, "method": m, "seed": seed, "run_id": run_id,
                                 "n_target": n_target, "label_column": label_col, "group": group,
                                 "config": cfg_path.relative_to(ROOT).as_posix(),
                                 "run_dir": f"outputs/{m}/{run_id}", "runner": mc["runner"]})
    return runs


def find_rscript() -> str:
    """RSCRIPT env var (cluster container wrapper) > Rscript on PATH > newest R install under Program Files."""
    if os.environ.get("RSCRIPT"):
        return os.environ["RSCRIPT"]
    if shutil.which("Rscript"):
        return shutil.which("Rscript")
    cands = sorted(Path(r"C:/Program Files/R").glob("R-*/bin/Rscript.exe")) if os.name == "nt" else []
    if cands:
        return str(cands[-1])
    sys.exit("Rscript not found: set the RSCRIPT environment variable or add R to PATH")


def run_status(run_dir: Path):
    f = run_dir / "run_metadata.json"
    if not f.exists():
        return None, None
    meta = json.loads(f.read_text(encoding="utf-8"))
    return meta.get("status"), meta.get("runtime_sec")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--grid", default=str(BENCH / "grid.yaml"))
    ap.add_argument("--methods", nargs="*")
    ap.add_argument("--datasets", nargs="*")
    ap.add_argument("--seeds", nargs="*", type=int)
    ap.add_argument("--samples", nargs="*")
    ap.add_argument("--dry-run", action="store_true")
    ap.add_argument("--force", action="store_true")
    a = ap.parse_args()
    grid = yaml.safe_load(Path(a.grid).read_text(encoding="utf-8"))
    methods_cfg = yaml.safe_load((BENCH / "methods.yaml").read_text(encoding="utf-8"))
    runs = build_runs(grid, methods_cfg)
    selected = [r for r in runs if (not a.methods or r['method'] in a.methods) and (not a.datasets or r['dataset'] in a.datasets)
                and (not a.seeds or r['seed'] in a.seeds) and (not a.samples or str(r['sample']) in a.samples)]
    rscript = find_rscript()
    log_dir = ROOT / "logs" / "grid"
    log_dir.mkdir(parents=True, exist_ok=True)
    for r in runs:
        r["status"], r["runtime_sec"] = run_status(ROOT / r["run_dir"])
    for r in selected:
        status, rt = r["status"], r["runtime_sec"]
        if a.dry_run:
            continue
        if status == "success" and not a.force:
            print(f"done  {r['method']:<14} {r['run_id']} ({rt:.0f} s)")
            continue
        log = log_dir / f"{r['method']}__{r['run_id']}.log"
        print(f"run   {r['method']:<14} {r['run_id']}  log: {log.relative_to(ROOT).as_posix()}  {datetime.now():%H:%M:%S}", flush=True)
        with open(log, "w", encoding="utf-8") as fh:
            p = subprocess.run([rscript, str(ROOT / r["runner"]), "--config", str(ROOT / r["config"])],
                               cwd=ROOT, stdout=fh, stderr=subprocess.STDOUT)
        r["status"], r["runtime_sec"] = run_status(ROOT / r["run_dir"])
        if p.returncode != 0 or r["status"] != "success":
            r["status"] = r["status"] or f"failed (exit {p.returncode})"
            print(f"FAIL  {r['method']:<14} {r['run_id']}: see {log.relative_to(ROOT).as_posix()}")
    out = BENCH / "results" / "runs.csv"
    out.parent.mkdir(exist_ok=True)
    fields = list(runs[0].keys()) if runs else ["run_id"]
    with open(out, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=fields)
        w.writeheader()
        w.writerows(runs)
    n_ok = sum(r.get("status") == "success" for r in runs)
    n_sel_ok = sum(r.get("status") == "success" for r in selected)
    print(f"{len(runs)} runs in grid ({n_ok} successful), {len(selected)} selected ({n_sel_ok} successful); index: {out.relative_to(ROOT).as_posix()}")
    return 0 if a.dry_run or n_sel_ok == len(selected) else 1


if __name__ == "__main__":
    sys.exit(main())
