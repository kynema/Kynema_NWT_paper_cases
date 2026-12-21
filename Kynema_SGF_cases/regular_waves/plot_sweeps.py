"""Draw the regular-wave figures from the stored data (no run directories needed).

Inputs (data/):
  sweep_metrics.csv     one row per run: accuracy, reflection, half-window noise and cost
                        (written by sweep_analysis.py)
  run_profiles.npz      harmonic amplitude / phase along the tank, a short surface time
                        series and a surface snapshot per run (written by extract_profiles.py)

Figures (plotting_outputs/, PDF and PNG):
  config_study          stages 1-4: each configuration option against the reference,
                        reflection coefficient and L2/H against mesh resolution
  sweep_resolution      L2/H, first-harmonic phase and amplitude errors, Cr against cells per
                        wave height (isotropic cells, CFL 0.8), four wave families
  sweep_cfl             the same metrics against CFL, each family at its converged resolution
  sweep_aspect_ratio    the same metrics against cell aspect ratio (dx of cph5); dashed with
                        hollow markers: isotropic runs with the same dz (cph5, 10, 20)
  sweep_cost            node-hours against aspect ratio, and L2/H against node-hours
  surface_series        surface elevation at mid-window against the prescribed wave
  harmonic_profiles     first-harmonic amplitude ratio and phase error along the tank
Error bars are the half-window noise |half1 - half2| / 2.

Usage: python3 plot_sweeps.py [--data data] [--output plotting_outputs]
"""

import argparse
import csv
from pathlib import Path

import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.ticker import FuncFormatter, NullFormatter  # noqa: E402

ROOT = Path(__file__).resolve().parent
FAMILIES = {  # label, colour, marker, converged cells per height
    "linear": ("linear, ka 0.05", "#257de0", "o", 5),
    "stokes2": ("Stokes 2nd, ka 0.10", "#f47230", "s", 5),
    "stokes3": ("Stokes 3rd, ka 0.20", "#00b894", "^", 10),
    "stokes5": ("Stokes 5th, ka 0.28", "#f2a600", "D", 20),
}
PANELS = (  # column, label, scale, log axis
    ("L2_over_H", "L2 / H [%]", 100, True),
    ("h1_phase_err_deg", "1st-harmonic phase error [deg]", 1, False),
    ("h1_rel_amp_err", "1st-harmonic amplitude error [%]", 100, False),
    ("Cr", "reflection coefficient Cr", 1, True),
)
SWEEPS = (  # figure, sweep tag, x column, x label, ticks
    ("sweep_resolution", "mesh", "mesh_target_cells_per_height", "cells per wave height", (1, 2.5, 5, 10, 20)),
    ("sweep_cfl", "cfl", "nominal_advective_cfl", "CFL", (0.1, 0.2, 0.5, 0.8, 1.0)),
    ("sweep_aspect_ratio", "aspect_ratio", "aspect_ratio", "cell aspect ratio dx/dz", (1, 2, 4, 8)),
)
STAGES = (  # option configuration, stage heading
    ("b2f1_vof_beach_upwind", "Stage 1: beach of 2 wavelengths, length factor 1 (reference: 1 wavelength, factor 2)"),
    ("b1f2_novof_beach_upwind", "Stage 2: VOF forcing term disabled in the outlet zone"),
    ("b1f2_vof_outflow_upwind", "Stage 3: outflow relaxation zone instead of the numerical beach"),
    ("b1f2_vof_beach_minmod", "Stage 4: minmod mass-flux limiter (reference: upwind)"),
)
PLAIN = FuncFormatter(lambda v, _: f"{v:g}")
PLAIN_2_5 = FuncFormatter(lambda v, _: f"{v:g}" if f"{v:.0e}"[0] in "25" else "")
STYLE = dict(lw=1.6, ms=5.5, capsize=2.5, mew=1.0)
plt.rcParams.update({"font.size": 9, "axes.titlesize": 9, "legend.fontsize": 8, "pdf.fonttype": 42})


def load(path):
    rows = []
    with path.open() as stream:
        for row in csv.DictReader(stream):
            for key, value in row.items():
                try:
                    row[key] = float(value)
                except (TypeError, ValueError):
                    pass
            row["sweeps"] = row["sweeps"].split()
            rows.append(row)
    return rows


def value(row, key, scale):
    v = row.get(key)
    return None if v in (None, "") else v * scale


def draw(ax, points, key, scale, colour, marker, label=None, dashed=False):
    """points: list of (x, row); skips rows missing `key`."""
    pts = sorted((x, r) for x, r in points if value(r, key, scale) is not None)
    if not pts:
        return
    ax.errorbar([x for x, _ in pts], [value(r, key, scale) for _, r in pts],
                yerr=[value(r, f"noise_{key}", scale) or 0 for _, r in pts], color=colour, marker=marker,
                ls="--" if dashed else "-", mfc="white" if dashed else colour,
                mec=colour if dashed else "white", label=label, **STYLE)


def handles(families=FAMILIES, solid=None, dashed=None):
    """Legend proxies: one solid line per family, then black solid / dashed line-style keys."""
    out = [Line2D([], [], color=FAMILIES[f][1], marker=FAMILIES[f][2], mec="white", lw=1.6, ms=5.5,
                  label=FAMILIES[f][0]) for f in families]
    if solid:
        out.append(Line2D([], [], color="k", marker="o", mec="white", lw=1.6, ms=5.5, label=solid))
    if dashed:
        out.append(Line2D([], [], color="k", marker="o", mfc="white", ls="--", lw=1.6, ms=5.5, label=dashed))
    return out


def style(ax, xlabel, ylabel, ticks=None, logy=False, logx=True):
    if logx:
        ax.set_xscale("log")
        ax.set_xticks(ticks)
        ax.set_xticklabels([f"{t:g}" for t in ticks])
        ax.xaxis.set_minor_formatter(NullFormatter())
    if logy:
        ax.set_yscale("log")
        ax.yaxis.set_major_formatter(PLAIN)
        span = ax.get_ylim()[1] / ax.get_ylim()[0]
        ax.yaxis.set_minor_formatter(PLAIN if span < 20 else PLAIN_2_5 if span < 300 else NullFormatter())
    else:
        ax.axhline(0, color="0.6", lw=0.8, zorder=0)
    ax.set_xlabel(xlabel)
    ax.set_title(ylabel, loc="left")
    ax.grid(True, color="0.9", lw=0.6)
    ax.set_axisbelow(True)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)


def save(fig, output, name):
    for ext in ("pdf", "png"):
        fig.savefig(output / f"{name}.{ext}", dpi=200)
    plt.close(fig)


def isotropic_same_dz(fam):
    return [(r["mesh_target_cells_per_height"] / 5, r) for r in fam
            if "mesh" in r["sweeps"] and r["mesh_target_cells_per_height"] in (5, 10, 20)]


def sweep_figures(rows, output):
    ref = [r for r in rows if r["config"] == "reference"]
    for name, sweep, xcol, xlabel, ticks in SWEEPS:
        fig, axes = plt.subplots(1, len(PANELS), figsize=(13, 3.3), layout="constrained")
        for ax, (key, ylabel, scale, logy) in zip(axes, PANELS):
            for family, (label, colour, marker, _) in FAMILIES.items():
                fam = [r for r in ref if r["family"] == family]
                draw(ax, [(r[xcol], r) for r in fam if sweep in r["sweeps"]], key, scale, colour, marker, label)
                if sweep == "aspect_ratio":
                    draw(ax, isotropic_same_dz(fam), key, scale, colour, marker, dashed=True)
            if sweep == "cfl":
                ax.axvline(0.8, color="0.7", lw=1, ls=":", zorder=0)
            style(ax, xlabel, ylabel, ticks, logy)
        keys = ("stretched, dx of cph5", "isotropic, same dz") if sweep == "aspect_ratio" else (None, None)
        fig.legend(handles=handles(solid=keys[0], dashed=keys[1]), loc="outside right center", frameon=False)
        save(fig, output, name)


def cost_figure(rows, output):
    ref = [r for r in rows if r["config"] == "reference" and r.get("node_hours") not in (None, "")]
    fig, (a, b) = plt.subplots(1, 2, figsize=(10, 3.6), layout="constrained")
    for family, (label, colour, marker, _) in FAMILIES.items():
        fam = [r for r in ref if r["family"] == family]
        aniso = [(r["aspect_ratio"], r) for r in fam if "aspect_ratio" in r["sweeps"]]
        iso = isotropic_same_dz(fam)
        draw(a, aniso, "node_hours", 1, colour, marker, label)
        draw(a, iso, "node_hours", 1, colour, marker, dashed=True)
        for pts, dashed in ((aniso, False), (iso, True)):
            draw(b, sorted((r["node_hours"], r) for _, r in pts), "L2_over_H", 100, colour, marker, dashed=dashed)
    style(a, "cell aspect ratio dx/dz (isotropic: same dz)", "cost [node-hours]", (1, 2, 4, 8), True)
    style(b, "cost [node-hours]", "L2 / H [%]", (0.1, 1, 10, 100, 1000), True)
    fig.legend(handles=handles(solid="stretched, dx of cph5", dashed="isotropic, same dz"),
               loc="outside right center", frameon=False)
    save(fig, output, "sweep_cost")


def config_figure(rows, output):
    ticks = (1, 2.5, 5, 10, 20)
    fig = plt.figure(figsize=(9, 2.9 * len(STAGES)), layout="constrained")
    first = None
    for sub, (config, title) in zip(fig.subfigures(len(STAGES), 1), STAGES):
        sub.suptitle(title, x=0.01, ha="left", fontweight="bold", fontsize=9)
        axes = sub.subplots(1, 2)
        first = first if first is not None else axes[0]
        for ax, (key, ylabel, scale, logy) in zip(axes, (PANELS[3], PANELS[0])):
            for family in ("linear", "stokes5"):
                label, colour, marker, _ = FAMILIES[family]
                for cfg, dashed in (("reference", False), (config, True)):
                    pts = [(r["mesh_target_cells_per_height"], r) for r in rows
                           if r["config"] == cfg and r["family"] == family and "mesh" in r["sweeps"]]
                    draw(ax, pts, key, scale, colour, marker, None if dashed else label, dashed=dashed)
            style(ax, "cells per wave height", ylabel, ticks, logy)
    first.legend(handles=handles(("linear", "stokes5"), solid="reference", dashed="option"), frameon=False)
    save(fig, output, "config_study")


def profile(profiles, case_id, key):
    return profiles[f"{case_id}/{key}"].astype(float)


def surface_figure(profiles, output):
    fig, axes = plt.subplots(len(FAMILIES), 1, figsize=(8, 7.5), sharex=True, layout="constrained")
    for ax, (family, (label, colour, _, cph)) in zip(axes, FAMILIES.items()):
        coarse = f"{family}/mesh_cph2p5"
        fine = f"{family}/mesh_cph{cph}"
        t = profile(profiles, fine, "series_t_s")
        ax.plot(t, profile(profiles, fine, "series_target_m"), color="k", lw=1.2, label="prescribed")
        ax.plot(t, profile(profiles, fine, "series_eta_m"), color=colour, lw=1.6, label=f"cph{cph}")
        ax.plot(profile(profiles, coarse, "series_t_s"), profile(profiles, coarse, "series_eta_m"),
                color=colour, lw=1.2, ls="--", label="cph2.5")
        ax.set_title(f"{label} (x = {profile(profiles, fine, 'series_x_m')[0]:.1f} m)", loc="left")
        ax.set_ylabel("eta [m]")
        ax.legend(frameon=False, loc="center left", bbox_to_anchor=(1.0, 0.5))
        ax.grid(True, color="0.9", lw=0.6)
        for side in ("top", "right"):
            ax.spines[side].set_visible(False)
    axes[-1].set_xlabel("time [s]")
    save(fig, output, "surface_series")


def harmonic_figure(profiles, output):
    fig, axes = plt.subplots(len(FAMILIES), 2, figsize=(10, 7.5), sharex=True, layout="constrained")
    for (a, b), (family, (label, colour, _, cph)) in zip(axes, FAMILIES.items()):
        case = f"{family}/mesh_cph{cph}"
        x = profile(profiles, case, "x_m")
        a.plot(x, profile(profiles, case, "h1_amp_m") / profile(profiles, case, "h1_target_amp_m"), color=colour, lw=1.2)
        b.plot(x, profile(profiles, case, "h1_phase_err_deg"), color=colour, lw=1.2)
        a.axhline(1, color="0.6", lw=0.8, zorder=0)
        b.axhline(0, color="0.6", lw=0.8, zorder=0)
        a.set_title(f"{label}, cph{cph}: 1st-harmonic amplitude / prescribed", loc="left")
        b.set_title("1st-harmonic phase error [deg]", loc="left")
        for ax in (a, b):
            ax.grid(True, color="0.9", lw=0.6)
            for side in ("top", "right"):
                ax.spines[side].set_visible(False)
    for ax in axes[-1]:
        ax.set_xlabel("x [m]")
    save(fig, output, "harmonic_profiles")


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--data", type=Path, default=ROOT / "data")
    parser.add_argument("--output", type=Path, default=ROOT / "plotting_outputs")
    args = parser.parse_args(argv)
    rows = load(args.data / "sweep_metrics.csv")
    args.output.mkdir(parents=True, exist_ok=True)
    config_figure(rows, args.output)
    sweep_figures(rows, args.output)
    cost_figure(rows, args.output)
    profiles_path = args.data / "run_profiles.npz"
    if profiles_path.is_file():
        with np.load(profiles_path) as profiles:
            surface_figure(profiles, args.output)
            harmonic_figure(profiles, args.output)
    print(f"figures written to {args.output}")


if __name__ == "__main__":
    main()
