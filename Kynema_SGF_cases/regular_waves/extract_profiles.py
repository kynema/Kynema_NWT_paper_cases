"""Extract a compact profile archive from the run directories, for the paper figures.

For every finished run (same layout and discovery as sweep_analysis.py) this stores,
in float32 and keyed by the case id (e.g. "stokes5/mesh_cph20",
"options/b1f2_vof_beach_minmod/linear/mesh_cph5"):

  <id>/x_m                  sample positions along the tank (analysis window)
  <id>/h1_amp_m, h1_target_amp_m, h1_phase_err_deg
  <id>/h2_amp_m, h2_target_amp_m
                            harmonic amplitude (rms) and phase error along x, taken from
                            the cached 64-190 s analysis (<run>/analysis/results.npz)
  <id>/series_t_s, series_eta_m, series_target_m
                            computed and prescribed surface elevation at the sample
                            point nearest the middle of the window, last SERIES_S seconds
  <id>/snapshot_eta_m, snapshot_target_m
                            surface elevation along x at the last output in the window

The raw sampler output (about 2 GB per fine run) is not needed to redraw the figures.

Usage:
  python3 sweep_analysis.py RUNS ...          # first, fills the analysis caches
  python3 extract_profiles.py RUNS [--output data/run_profiles.npz]
"""

import argparse
import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "reflection"))

from reflection_coeff_komega import load_profiles  # noqa: E402
from sweep_analysis import finished  # noqa: E402

SERIES_S = 8.0  # about five periods of the 4 m wave


def extract(run, meta):
    out = {}
    cached = np.load(run / "analysis" / "results.npz")
    x = cached["x_m"]
    amp, target = cached["harmonic_signal_amplitude_m"], cached["harmonic_target_amplitude_m"]
    phase = np.degrees(np.where(cached["harmonic_phase_valid"], cached["harmonic_phase_error_rad"], np.nan))
    out.update(x_m=x, h1_amp_m=amp[0], h1_target_amp_m=target[0], h1_phase_err_deg=phase[0],
               h2_amp_m=amp[1], h2_target_amp_m=target[1])

    end = meta["analysis_time_s"][1]
    window = dict(start=end - SERIES_S, end=end, x_min=meta["sample_x_m"][0], x_max=meta["sample_x_m"][1])
    xs, times, eta = load_profiles(run / "post_processing", **window)
    _, _, prescribed = load_profiles(run / "post_processing", prefix="sampling_fs_target", **window)
    mid = int(np.argmin(np.abs(xs - 0.5 * (xs[0] + xs[-1]))))
    out.update(series_t_s=times, series_eta_m=eta[:, mid], series_target_m=prescribed[:, mid],
               series_x_m=np.array([xs[mid]]), snapshot_eta_m=eta[-1], snapshot_target_m=prescribed[-1],
               snapshot_t_s=np.array([times[-1]]))
    if not np.allclose(xs, x):
        raise ValueError(f"{run}: sample positions differ from the cached analysis")
    return {k: np.asarray(v, dtype=np.float32) for k, v in out.items()}


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("runs", type=Path, help="root of the run directories (layout of input_files/)")
    parser.add_argument("--inputs", type=Path, default=ROOT / "input_files")
    parser.add_argument("--output", type=Path, default=ROOT / "data" / "run_profiles.npz")
    args = parser.parse_args(argv)
    arrays, missing = {}, []
    for meta_path in sorted(args.inputs.rglob("case.json")):
        rel = str(meta_path.parent.relative_to(args.inputs))
        run = args.runs / rel
        if not finished(run) or not (run / "analysis" / "results.npz").is_file():
            missing.append(rel)
            continue
        for key, value in extract(run, json.loads(meta_path.read_text())).items():
            arrays[f"{rel}/{key}"] = value
        print(rel, flush=True)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(args.output, **arrays)
    print(f"{len(arrays)} arrays -> {args.output}")
    if missing:
        print(f"{len(missing)} cases skipped (unfinished or not analysed): " + ", ".join(missing))


if __name__ == "__main__":
    main()
