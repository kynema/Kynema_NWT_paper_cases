"""Analyse every completed sweep run and collect one metrics table.

Run directories mirror input_files/: RUNS/<family>/<case> for the sweeps and
RUNS/options/<config>/<family>/<case> for the option study. Each run directory holds
the copied case (input.inp, static_box.txt, case.json), the solver log run.log and
the sampler output post_processing/.

For each finished run (run.log ends with AMReX's "finalized" line) analyze_case.analyze
is evaluated over three windows and cached in <run>/analysis/:

  results   the case's analysis window (case.json analysis_time_s, 64-190 s)
  half1     64-127 s
  half2     127-190 s

noise_<metric> = |half1 - half2| / 2 (phase differences wrapped to +-180 deg) is the
stationarity yardstick used throughout: two runs are distinguished only when their
difference exceeds the noise. Cost columns come from run.log (time steps, evolve wall
time, MPI ranks) and, if --resources is given, node counts (node_hours = nodes * wall).

Usage:
  python3 sweep_analysis.py RUNS [--resources input_files/run_resources.csv]
                                 [--output plotting_outputs/sweep_metrics.csv]
"""

import argparse
import csv
import json
import math
import re
import sys
import traceback
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "reflection"))

import analyze_case  # noqa: E402

WINDOWS = {"results": (None, None), "half1": (64.0, 127.0), "half2": (127.0, 190.0)}
METRICS = ("Cr", "L2_over_H", "Linf_over_H", "bias_over_H", "h1_rel_amp_err", "h1_phase_err_deg",
           "h2_rel_amp_err", "h2_phase_err_deg")
CASE_COLUMNS = ("id", "config", "family", "case", "sweeps", "wave_type", "ka", "dx_m", "dz_m",
                "aspect_ratio", "mesh_target_cells_per_height", "cells_per_height",
                "nominal_advective_cfl")


def flatten(summary):
    acc = summary["accuracy"]
    row = {
        "Cr": summary["reflection_coefficient"],
        "L2_over_H": acc["l2_over_height"],
        "Linf_over_H": acc["linf_over_height"],
        "bias_over_H": acc["bias_m"] / (acc["l1_m"] / acc["l1_over_height"]),
    }
    for harmonic in summary["harmonic_analysis"]["harmonics"]:
        n = harmonic["order"]
        row[f"h{n}_rel_amp_err"] = harmonic["relative_amplitude_error"]
        row[f"h{n}_phase_err_deg"] = harmonic["phase_error_circular_mean_deg"]
    return row


def finished(run):
    log = run / "run.log"
    if not log.is_file():
        return False
    with log.open("rb") as stream:
        stream.seek(max(0, log.stat().st_size - 4096))
        return b"finalized" in stream.read()


def window_summaries(run, errors):
    out = {}
    for name, (start, end) in WINDOWS.items():
        cached = run / "analysis" / f"{name}.json"
        if cached.is_file():
            out[name] = json.loads(cached.read_text())
            continue
        try:
            summary, arrays = analyze_case.analyze(run, start=start, end=end)
        except Exception as exc:  # report and continue with the other runs
            errors.write(f"{run} [{name}] {exc!r}\n{traceback.format_exc()}\n")
            out[name] = None
            continue
        cached.parent.mkdir(parents=True, exist_ok=True)
        cached.write_text(json.dumps(summary, indent=2, allow_nan=False) + "\n")
        np.savez_compressed(cached.with_suffix(".npz"), **arrays)
        out[name] = summary
    return out


def cost(run):
    steps, dts, wall, ranks = 0, [], math.nan, None
    with (run / "run.log").open(errors="replace") as stream:
        for line in stream:
            if line.startswith("Step:"):
                steps += 1
                dts.append(float(line.split()[3]))
            elif line.startswith("Cumulative WallClockTime in Evolve()"):
                wall = float(line.split()[-1])
            elif ranks is None and (m := re.match(r"MPI initialized with (\d+) MPI processes", line)):
                ranks = int(m.group(1))
    dts = np.array(dts)
    return {"steps": steps, "dt_median_s": float(np.median(dts)), "evolve_wall_h": wall / 3600,
            "mpi_ranks": ranks}


def analyse(run, errors):
    windows = window_summaries(run, errors)
    row = {}
    for name in WINDOWS:
        if windows[name] is None:
            continue
        for key, value in flatten(windows[name]).items():
            if key in METRICS:
                row[key if name == "results" else f"{key}_{name}"] = value
    for key in METRICS:
        a, b = row.get(f"{key}_half1"), row.get(f"{key}_half2")
        if a is not None and b is not None:
            d = a - b
            if key.endswith("_deg"):
                d = (d + 180) % 360 - 180
            row[f"noise_{key}"] = abs(d) / 2
    row.update(cost(run))
    return row


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("runs", type=Path, help="root of the run directories (layout of input_files/)")
    parser.add_argument("--inputs", type=Path, default=ROOT / "input_files")
    parser.add_argument("--resources", type=Path, help="CSV with columns id, nodes")
    parser.add_argument("--output", type=Path, default=ROOT / "plotting_outputs" / "sweep_metrics.csv")
    args = parser.parse_args(argv)

    nodes = {}
    if args.resources:
        with args.resources.open() as stream:
            nodes = {r["id"]: int(r["nodes"]) for r in csv.DictReader(stream)}
    args.output.parent.mkdir(parents=True, exist_ok=True)
    rows, missing = [], []
    with args.output.with_name(args.output.stem + "_errors.log").open("w") as errors:
        for meta_path in sorted(args.inputs.rglob("case.json")):
            rel = meta_path.parent.relative_to(args.inputs)
            run = args.runs / rel
            if not finished(run):
                missing.append(str(rel))
                continue
            meta = json.loads(meta_path.read_text())
            row = {key: meta.get(key) for key in CASE_COLUMNS}
            row.update(id=str(rel), config=meta.get("option_config", "reference"), case=rel.name,
                       sweeps=" ".join(meta["sweeps"]))
            row.update(analyse(run, errors))
            if str(rel) in nodes:
                row["nodes"] = nodes[str(rel)]
                row["node_hours"] = nodes[str(rel)] * row["evolve_wall_h"]
            rows.append(row)
            print(rel, {k: row.get(k) for k in ("Cr", "L2_over_H", "h1_phase_err_deg", "steps")}, flush=True)
    columns = []
    for row in rows:
        columns += [key for key in row if key not in columns]
    with args.output.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=columns, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    print(f"{len(rows)} runs -> {args.output}")
    if missing:
        print(f"{len(missing)} cases without a finished run: " + ", ".join(missing))


if __name__ == "__main__":
    main()
