"""Plot the sweep and option-study results from plotting_outputs/sweep_metrics.csv.

Writes to plotting_outputs/:
  sweeps_accuracy.png   rows: mesh resolution, CFL, cell aspect ratio; columns: L2/H, first-harmonic
                        phase and amplitude errors, reflection coefficient; one line per wave family.
                        In the aspect-ratio row, dashed lines with hollow markers are the isotropic
                        runs with the same vertical spacing (cph5, cph10, cph20 at AR 1, 2, 4).
  sweeps_cost.png       node-hours against aspect ratio, and L2/H against node-hours.
  option_study.png      each option against the reference configuration, Cr and L2/H vs cph.
Error bars are the half-window noise |half1 - half2| / 2.

Usage: python3 plot_sweeps.py [--metrics plotting_outputs/sweep_metrics.csv] [--output plotting_outputs]
"""

import argparse
import csv
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.ticker import FuncFormatter, NullFormatter  # noqa: E402

ROOT = Path(__file__).resolve().parent
FAMILIES = {  # label, colour, marker
    "linear": ("linear, ka 0.05", "#257de0", "o"),
    "stokes2": ("Stokes 2nd, ka 0.10", "#f47230", "s"),
    "stokes3": ("Stokes 3rd, ka 0.20", "#00b894", "^"),
    "stokes5": ("Stokes 5th, ka 0.28", "#f2a600", "D"),
}
PANELS = (  # column, label, scale, log axis
    ("L2_over_H", "L2 / H [%]", 100, True),
    ("h1_phase_err_deg", "1st-harmonic phase error [deg]", 1, False),
    ("h1_rel_amp_err", "1st-harmonic amplitude error [%]", 100, False),
    ("Cr", "reflection coefficient Cr", 1, True),
)
SWEEPS = (  # sweep tag, x column, x label, ticks, row heading
    ("mesh", "mesh_target_cells_per_height", "cells per wave height (cph)", (1, 2.5, 5, 10, 20),
     "Mesh resolution (isotropic cells, CFL 0.8)"),
    ("cfl", "nominal_advective_cfl", "CFL", (0.1, 0.2, 0.5, 0.8, 1.0),
     "CFL (cph5: linear and Stokes 2nd; cph10: Stokes 3rd; cph20: Stokes 5th)"),
    ("aspect_ratio", "aspect_ratio", "cell aspect ratio dx/dz", (1, 2, 4, 8),
     "Cell aspect ratio (dx of cph5; dashed, hollow: isotropic run with the same dz)"),
)
PLAIN = FuncFormatter(lambda v, _: f"{v:g}")
# Minor log ticks labelled at 2x and 5x each decade, for axes spanning several decades.
PLAIN_2_5 = FuncFormatter(lambda v, _: f"{v:g}" if f"{v:.0e}"[0] in "25" else "")
OPTIONS = (
    ("b2f1_vof_beach_upwind", "beach 2 wavelengths, factor 1 (reference: 1 wavelength, factor 2)"),
    ("b1f2_novof_beach_upwind", "VOF term disabled in the outlet zone"),
    ("b1f2_vof_outflow_upwind", "outflow relaxation zone instead of the numerical beach"),
    ("b1f2_vof_beach_minmod", "minmod mass-flux limiter (reference: upwind)"),
)
STYLE = dict(lw=1.8, ms=6, capsize=2.5, mew=1.0)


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


def draw(ax, points, key, scale, colour, marker, label=None, isotropic=False):
    """points: list of (x, row); skips rows missing `key`."""
    pts = sorted((x, r) for x, r in points if value(r, key, scale) is not None)
    if not pts:
        return
    ax.errorbar([x for x, _ in pts], [value(r, key, scale) for _, r in pts],
                yerr=[value(r, f"noise_{key}", scale) or 0 for _, r in pts], color=colour, marker=marker,
                ls="--" if isotropic else "-", mfc="white" if isotropic else colour,
                mec=colour if isotropic else "white", label=label, **STYLE)


def style(ax, xlabel, ylabel, ticks, logy, logx=True):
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
    ax.set_title(ylabel, loc="left", fontsize=10)
    ax.grid(True, color="0.9", lw=0.6)
    ax.set_axisbelow(True)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)


def accuracy_figure(rows, output):
    ref = [r for r in rows if r["config"] == "reference"]
    fig = plt.figure(figsize=(17, 4.4 * len(SWEEPS)), layout="constrained")
    axes = []
    for sub, (sweep, xcol, xlabel, ticks, heading) in zip(fig.subfigures(len(SWEEPS), 1), SWEEPS):
        sub.suptitle(heading, x=0.01, ha="left", fontweight="bold")
        axes.append(sub.subplots(1, len(PANELS)))
        for ax, (key, ylabel, scale, logy) in zip(axes[-1], PANELS):
            for family, (label, colour, marker) in FAMILIES.items():
                fam = [r for r in ref if r["family"] == family]
                draw(ax, [(r[xcol], r) for r in fam if sweep in r["sweeps"]], key, scale, colour, marker, label)
                if sweep == "aspect_ratio":
                    iso = [(r["mesh_target_cells_per_height"] / 5, r) for r in fam
                           if "mesh" in r["sweeps"] and r["mesh_target_cells_per_height"] in (5, 10, 20)]
                    draw(ax, iso, key, scale, colour, marker, isotropic=True)
            if sweep == "cfl":
                ax.axvline(0.8, color="0.7", lw=1, ls=":", zorder=0)
            style(ax, xlabel, ylabel, ticks, logy)
    axes[0][0].legend(frameon=False, fontsize=9)
    axes[2][0].plot([], [], "k--", marker="o", mfc="white", label="isotropic, same dz")
    axes[2][0].plot([], [], "k-", marker="o", label="stretched, dx of cph5")
    axes[2][0].legend(handles=axes[2][0].get_lines()[-2:], frameon=False, fontsize=9)
    fig.savefig(output / "sweeps_accuracy.png", dpi=150)
    plt.close(fig)


def cost_figure(rows, output):
    ref = [r for r in rows if r["config"] == "reference" and r.get("node_hours") not in (None, "")]
    fig, (a, b) = plt.subplots(1, 2, figsize=(11, 4.2))
    for family, (label, colour, marker) in FAMILIES.items():
        fam = [r for r in ref if r["family"] == family]
        aniso = [(r["aspect_ratio"], r) for r in fam if "aspect_ratio" in r["sweeps"]]
        iso = [(r["mesh_target_cells_per_height"] / 5, r) for r in fam
               if "mesh" in r["sweeps"] and r["mesh_target_cells_per_height"] in (5, 10, 20)]
        draw(a, aniso, "node_hours", 1, colour, marker, label)
        draw(a, iso, "node_hours", 1, colour, marker, isotropic=True)
        for pts, dashed in ((aniso, False), (iso, True)):
            pts = sorted((r["node_hours"], r) for _, r in pts)
            draw(b, pts, "L2_over_H", 100, colour, marker, isotropic=dashed)
    style(a, "cell aspect ratio dx/dz (isotropic: same dz)", "cost [node-hours]", (1, 2, 4, 8), True)
    style(b, "cost [node-hours]", "L2 / H [%]", (0.1, 1, 10, 100, 1000), True)
    a.plot([], [], "k--", marker="o", mfc="white", label="isotropic, same dz")
    a.legend(frameon=False, fontsize=9)
    fig.tight_layout()
    fig.savefig(output / "sweeps_cost.png", dpi=150)
    plt.close(fig)


def option_figure(rows, output):
    ticks = (1, 2.5, 5, 10, 20)
    fig = plt.figure(figsize=(10, 3.6 * len(OPTIONS)), layout="constrained")
    axes = []
    for sub, (config, title) in zip(fig.subfigures(len(OPTIONS), 1), OPTIONS):
        sub.suptitle(f"{title} ({config})", x=0.01, ha="left", fontweight="bold", fontsize=10)
        axes.append(sub.subplots(1, 2))
        for ax, (key, ylabel, scale, logy) in zip(axes[-1], (PANELS[3], PANELS[0])):
            for family in ("linear", "stokes5"):
                label, colour, marker = FAMILIES[family]
                for cfg, dashed in (("reference", False), (config, True)):
                    pts = [(r["mesh_target_cells_per_height"], r) for r in rows
                           if r["config"] == cfg and r["family"] == family and "mesh" in r["sweeps"]]
                    draw(ax, pts, key, scale, colour, marker, None if dashed else label, isotropic=dashed)
            style(ax, "cells per wave height (cph)", ylabel, ticks, logy)
    axes[0][0].plot([], [], "k--", marker="o", mfc="white", label="option (reference: solid)")
    axes[0][0].legend(frameon=False, fontsize=9)
    fig.savefig(output / "option_study.png", dpi=150)
    plt.close(fig)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--metrics", type=Path, default=ROOT / "plotting_outputs" / "sweep_metrics.csv")
    parser.add_argument("--output", type=Path, default=ROOT / "plotting_outputs")
    args = parser.parse_args(argv)
    rows = load(args.metrics)
    args.output.mkdir(parents=True, exist_ok=True)
    accuracy_figure(rows, args.output)
    cost_figure(rows, args.output)
    option_figure(rows, args.output)
    print(f"figures written to {args.output}")


if __name__ == "__main__":
    main()
