"""Generate self-contained regular-wave mesh, aspect-ratio, and CFL sweeps."""

import argparse
import csv
import json
import math
from pathlib import Path


ROOT = Path(__file__).resolve().parent
WAVELENGTH = 4.0
DEPTH = 4.0
LENGTH = 48.0
HEIGHT = 6.0
MAX_LEVEL = 2
BASELINE_CFL = 0.8
# Fluid properties (20 C, 1 atm); viscosities are dynamic [Pa s].
WATER_DENSITY = 1000.0
AIR_DENSITY = 1.204
WATER_VISCOSITY = 1.002e-3
AIR_VISCOSITY = 1.81e-5
# Time stepping is adaptive (time.fixed_dt = -1): time.cfl is the solver's maximum
# CFL. time.initial_dt holds the calibrated estimate below; the solver uses it only
# if the initial velocity is zero, but it also documents the expected dt.
# Checkpoints for restarting interrupted long runs: every CHECKPOINT_TIME_S of
# simulated time, converted to a step interval (fixed dt).
CHECKPOINT_TIME_S = 32.0
# Free-surface sampler cadence: ~0.08 s keeps >2x margin below the Nyquist interval
# of the 5th harmonic (~0.16 s at 0.625 Hz) while halving the old 0.04 s output.
SAMPLE_TIME_S = 0.08
# Default analysis window: waves are initialized at t=0; beach reflections and one
# re-reflection have crossed the sampling line by ~55 s (group speed ~1.25 m/s).
ANALYSIS_TIME_S = (64.0, 190.0)
ASPECT_RATIOS = (1, 2, 4, 8)
# Pressure-solver smoothing sweeps (MAC, nodal) for stretched cells. The AMReX default
# (2 pre + 2 post) converges slowly at dx/dz >= 4; these values reduce the MLMG iterations
# about threefold. Aspect ratios not listed use the default.
SOLVER_SMOOTHING = {4: (8, 8), 8: (16, 8)}
# All results were produced with this Kynema-SGF revision (kynema/kynema-sgf PR #2122 head).
KYNEMA_SGF_COMMIT = "b33dcc7152ec99590078604fd0c3f4a875ed6318"
CFLS = (0.1, 0.2, 0.5, 0.8, 1.0)
CPH_TARGETS = (1, 2.5, 5, 10, 20)
FAMILIES = {
    "linear": {
        "wave_type": "LinearWaves",
        "wave_height_m": WAVELENGTH * 0.05 / math.pi,
        "spacings": (0.0625, 0.025, 0.0125, 0.00625, 0.003125),
        # dt = CFL / (F * stability_multiplier * orbital-velocity rate estimate).
        # F is the measured/estimated CFL ratio of well-resolved runs: the estimate
        # ignores faster air motion near the interface. With F fixed, dt scales with
        # the cell size. Poorly resolved meshes need extra stability margin, keyed by
        # target cells per wave height. Calibration: v3 runs (kynema-sgf bdb43d8c,
        # realistic properties), max reported CFL over the run vs. the estimate.
        # The CFL sweep is run at the cells-per-height target where the spatial error no
        # longer masks the temporal error (cph5 for linear and Stokes 2nd).
        "cfl_sweep_cph": 5,
        "cfl_rate_factor": 2.1,
        "stability_multipliers": {1: 4.3, 2.5: 4.0, 5: 1.8},
        "cfl_rate_factor_source": (
            "v3 linear runs, measured/estimated max CFL: cph1 8.88, cph2.5 8.22, cph5 3.72, "
            "cph10 2.08, cph20 >=1.55 (run ended before the plateau); F=2.1 from cph10, "
            "multipliers bring cph1/2.5/5 to an effective 9.03/8.4/3.78"
        ),
    },
    "stokes5": {
        "wave_type": "StokesWaves",
        "stokes_order": 5,
        "wave_height_m": 0.3585,
        "spacings": (0.375, 0.15, 0.075, 0.0375, 0.01875),
        "cfl_sweep_cph": 20,
        "cfl_rate_factor": 1.9,
        "stability_multipliers": {1: 2.25},
        "cfl_rate_factor_source": (
            "v3 stokes5 runs, measured/estimated max CFL: cph1 4.17, cph2.5 1.84, cph5 1.56, "
            "cph10 1.69, cph20 1.67; F=1.9 from the well-resolved cases, multiplier brings "
            "cph1 to an effective 4.275"
        ),
    },
    # Added steepnesses (reviewer request): one case inside each of the deep-water Stokes 2nd- and
    # 3rd-order bands of Le Mehaute (1976), H/gT^2 = 0.0051 and 0.0101. Same wavelength, depth and
    # period as above, so only the height (and with it the cells-per-height grids) changes.
    "stokes2": {
        "wave_type": "StokesWaves",
        "stokes_order": 2,
        "wave_height_m": WAVELENGTH * 0.10 / math.pi,  # ka = 0.10
        # Twice the linear spacings: identical cells per height.
        "spacings": (0.125, 0.05, 0.025, 0.0125, 0.00625),
        "cfl_sweep_cph": 5,
        "cfl_rate_factor": 1.9,
        "stability_multipliers": {1: 2.25},
        "cfl_rate_factor_source": (
            "not calibrated for this height: stokes5 F=1.9 and cph1 multiplier 2.25 reused "
            "(adaptive dt; initial_dt is only an estimate)"
        ),
    },
    "stokes3": {
        "wave_type": "StokesWaves",
        "stokes_order": 3,
        "wave_height_m": WAVELENGTH * 0.20 / math.pi,  # ka = 0.20
        # cph 1.02, 2.38, 5.09, 10.2, 20.4 (cph2.5 is 1.5/14 m to satisfy the blocking factors).
        "spacings": (0.25, 1.5 / 14, 0.05, 0.025, 0.0125),
        "cfl_sweep_cph": 10,
        "cfl_rate_factor": 1.9,
        "stability_multipliers": {1: 2.25},
        "cfl_rate_factor_source": (
            "not calibrated for this height: stokes5 F=1.9 and cph1 multiplier 2.25 reused "
            "(adaptive dt; initial_dt is only an estimate)"
        ),
    },
}


def tag(value):
    return f"{value:g}".replace(".", "p")


def surface_velocities(family, count=8192):
    """Planning velocities: finite-depth Airy or deep-water Fenton fifth order.

    At kd=2*pi the deep-water approximation is adequate for timestep planning;
    accuracy analysis instead samples the solver's full finite-depth target.
    """
    a = FAMILIES[family]["wave_height_m"] / 2
    k = 2 * math.pi / WAVELENGTH
    eps = k * a
    omega = math.sqrt(9.81 * k * math.tanh(k * DEPTH))
    result = []
    for index in range(count):
        phase = 2 * math.pi * index / count
        if family == "linear":
            eta = a * math.cos(phase)
            u = a * omega * math.cosh(k * (DEPTH + eta)) / math.sinh(k * DEPTH) * math.cos(phase)
            w = a * omega * math.sinh(k * (DEPTH + eta)) / math.sinh(k * DEPTH) * math.sin(phase)
        else:
            # Deep-water limits of Fenton's H-based expansion, through order 5.
            eta = (
                eps * math.cos(phase) + eps**2 / 2 * math.cos(2 * phase)
                - 3 * eps**3 / 8 * (math.cos(phase) - math.cos(3 * phase))
                + eps**4 / 3 * (math.cos(2 * phase) + math.cos(4 * phase))
                + eps**5 * (-211 / 192 * math.cos(phase)
                            + 99 / 128 * math.cos(3 * phase)
                            + 125 / 384 * math.cos(5 * phase))
            ) / k
            amplitudes = (
                (eps - eps**3 / 2 - 37 * eps**5 / 24) * math.exp(k * eta),
                eps**4 * math.exp(2 * k * eta),
                eps**5 / 4 * math.exp(3 * k * eta),
            )
            scale = math.sqrt(9.81 / k)
            u = scale * sum(value * math.cos(n * phase) for n, value in enumerate(amplitudes, 1))
            w = scale * sum(value * math.sin(n * phase) for n, value in enumerate(amplitudes, 1))
        result.append((u, w))
    return result


def case_specs():
    cases = []
    for family, wave in FAMILIES.items():
        cfl_cph = wave["cfl_sweep_cph"]
        variants = [
            (f"mesh_cph{tag(cph)}", dx, 1, BASELINE_CFL,
             ["mesh"] + (["aspect_ratio"] if cph == 5 else []) + (["cfl"] if cph == cfl_cph else []), cph)
            for cph, dx in zip(CPH_TARGETS, wave["spacings"])
        ]
        baseline_dx = wave["spacings"][CPH_TARGETS.index(5)]
        cfl_dx = wave["spacings"][CPH_TARGETS.index(cfl_cph)]
        variants.extend(
            (f"aspect_ratio_{ar}", baseline_dx, ar, BASELINE_CFL, ["aspect_ratio"], 5)
            for ar in ASPECT_RATIOS if ar != 1
        )
        variants.extend(
            (f"cfl_{tag(cfl)}", cfl_dx, 1, cfl, ["cfl"], cfl_cph)
            for cfl in CFLS if cfl != BASELINE_CFL
        )
        k = 2 * math.pi / WAVELENGTH
        velocities = surface_velocities(family)
        for name, dx, ar, cfl, sweeps, cph in variants:
            dz = dx / ar
            coarse_dx, coarse_dz = dx * 2**MAX_LEVEL, dz * 2**MAX_LEVEL
            nx, nz = round(LENGTH / coarse_dx), round(HEIGHT / coarse_dz)
            if not math.isclose(nx * coarse_dx, LENGTH) or not math.isclose(nz * coarse_dz, HEIGHT):
                raise ValueError(f"{family}/{name}: grid does not tile the domain")
            if nx % 8 or nz % 2:
                raise ValueError(f"{family}/{name}: grid violates mesh blocking factors")
            # Kynema-SGF's VOF convention doubles the summed interface rate.
            rate = 2 * max(abs(u) / dx + abs(w) / dz for u, w in velocities)
            multiplier = wave["stability_multipliers"].get(cph, 1.0)
            dt = cfl / (wave["cfl_rate_factor"] * multiplier * rate)
            cases.append({
                "id": f"{family}/{name}",
                "family": family,
                "sweeps": sweeps,
                "wave_type": wave["wave_type"],
                "wave_height_m": wave["wave_height_m"],
                "wave_length_m": WAVELENGTH,
                "water_depth_m": DEPTH,
                "ka": k * wave["wave_height_m"] / 2,
                "domain_lo_m": [0.0, -coarse_dx, -DEPTH],
                "domain_hi_m": [LENGTH, coarse_dx, HEIGHT - DEPTH],
                "n_cell": [nx, 2, nz],
                "max_level": MAX_LEVEL,
                "dx_m": dx,
                "dy_m": dx,
                "dz_m": dz,
                "aspect_ratio": ar,
                "pressure_solver_smoothing": {
                    "mac_proj": SOLVER_SMOOTHING.get(ar, (2, 2))[0],
                    "nodal_proj": SOLVER_SMOOTHING.get(ar, (2, 2))[1],
                },
                "mesh_target_cells_per_height": cph,
                "cells_per_height": wave["wave_height_m"] / dz,
                "nominal_advective_cfl": cfl,
                "cfl_rate_estimate_per_s": rate,
                "cfl_estimate_model": "2*max_phase(|u_surface|/dx + |w_surface|/dz)",
                "cfl_rate_factor": wave["cfl_rate_factor"],
                "stability_multiplier": multiplier,
                "effective_cfl_rate_factor": wave["cfl_rate_factor"] * multiplier,
                "cfl_rate_factor_source": wave["cfl_rate_factor_source"],
                "initial_dt_model": ("nominal_advective_cfl / (cfl_rate_factor * stability_multiplier"
                             " * cfl_rate_estimate_per_s)"),
                "water_density_kg_m3": WATER_DENSITY,
                "air_density_kg_m3": AIR_DENSITY,
                "water_dynamic_viscosity_Pa_s": WATER_VISCOSITY,
                "air_dynamic_viscosity_Pa_s": AIR_VISCOSITY,
                "u_peak_estimate_m_per_s": max(abs(u) for u, _ in velocities),
                "w_peak_estimate_m_per_s": max(abs(w) for _, w in velocities),
                "time_stepping": "adaptive",
                "initial_dt_s": dt,
                "stop_time_s": 192.0,
                "sample_time_interval_s": SAMPLE_TIME_S,
                "checkpoint_time_interval_s": CHECKPOINT_TIME_S,
                "sample_x_m": [8.0, 36.0],
                "sample_points": 561,
                "analysis_time_s": list(ANALYSIS_TIME_S),
                "frequency_band_hz": [0.4, 0.85],
                "kynema_sgf_commit": KYNEMA_SGF_COMMIT,
            })
    return cases


def numbers(values):
    return " ".join(f"{value:.16g}" for value in values)


def render_input(case):
    initial_dt = f"{case['initial_dt_s']:.16g}"
    order = FAMILIES[case["family"]].get("stokes_order")
    stokes_order = f"OceanWaves.Wave1.order = {order}\n" if order else ""
    smoothing = ""
    if case["aspect_ratio"] in SOLVER_SMOOTHING:
        mac, nodal = SOLVER_SMOOTHING[case["aspect_ratio"]]
        smoothing = (f"mac_proj.num_pre_smooth = {mac}\nmac_proj.num_post_smooth = {mac}\n"
                     f"nodal_proj.num_pre_smooth = {nodal}\nnodal_proj.num_post_smooth = {nodal}\n")
    text = f"""# Generated by generate_cases.py; see case.json for sweep and sampling metadata.
# Adaptive dt: time.cfl is the solver's maximum CFL. initial_dt is the calibrated
# estimate CFL / (factor * multiplier * orbital-velocity rate); see case.json.
time.stop_time = {case['stop_time_s']:g}
time.fixed_dt = -1
time.initial_dt = {initial_dt}
time.cfl = {case['nominal_advective_cfl']:g}
time.use_force_cfl = false
time.checkpoint_time_interval = {case['checkpoint_time_interval_s']:g}

transport.model = TwoPhaseTransport
transport.viscosity_fluid1 = {WATER_VISCOSITY:g}
transport.viscosity_fluid2 = {AIR_VISCOSITY:g}
transport.laminar_prandtl = 0.7
transport.turbulent_prandtl = 0.3333
turbulence.model = Laminar
incflo.physics = MultiPhase OceanWaves
incflo.gravity = 0 0 -9.81
MultiPhase.density_fluid1 = {WATER_DENSITY:g}
MultiPhase.density_fluid2 = {AIR_DENSITY:g}
ICNS.source_terms = GravityForcing
ICNS.use_perturb_pressure = true
nodal_proj.bottom_atol = 1e-14
mac_proj.bottom_atol = 1e-14
nodal_proj.bottom_solver = amg
mac_proj.bottom_solver = amg
{smoothing}
OceanWaves.label = Wave1
OceanWaves.Wave1.type = {case['wave_type']}
{stokes_order}OceanWaves.Wave1.wave_height = {case['wave_height_m']:.16g}
OceanWaves.Wave1.wave_length = {case['wave_length_m']:g}
OceanWaves.Wave1.water_depth = {case['water_depth_m']:g}
OceanWaves.Wave1.zero_sea_level = 0.
OceanWaves.Wave1.wave_phase_offset_radians = 0.
OceanWaves.Wave1.relax_zone_gen_length = 4.
OceanWaves.Wave1.numerical_beach_length = {case['wave_length_m']:g}
OceanWaves.Wave1.numerical_beach_length_factor = 2.
OceanWaves.Wave1.initialize_wave_field = true
OceanWaves.Wave1.timeramp_period = 0.

geometry.prob_lo = {numbers(case['domain_lo_m'])}
geometry.prob_hi = {numbers(case['domain_hi_m'])}
geometry.is_periodic = 0 1 0
xlo.type = "wave_generation"
xlo.density = {AIR_DENSITY:g}
xhi.type = "pressure_outflow"
zlo.type = "slip_wall"
zhi.type = "slip_wall"

amr.n_cell = {' '.join(map(str, case['n_cell']))}
amr.max_level = {case['max_level']}
amr.blocking_factor_y = 2
amr.blocking_factor_z = 2
tagging.labels = static
tagging.static.type = CartBoxRefinement
tagging.static.static_refinement_def = static_box.txt

incflo.post_processing = sampling_fs_domain sampling_fs_target
"""
    for group, label, phase_field in (
        ("sampling_fs_domain", "fs_domain", "vof"),
        ("sampling_fs_target", "fs_target", "ow_vof"),
    ):
        frequency_setting = f"{group}.output_time_interval = {case['sample_time_interval_s']:g}\n"
        phase_setting = (
            f"{group}.{label}.phase_field = {phase_field}\n"
            if phase_field != "vof" else ""
        )
        text += f"""
{frequency_setting}{group}.output_format = native
{group}.labels = {label}
{group}.fields = {phase_field}
{group}.{label}.type = FreeSurfaceSampler
{phase_setting}{group}.{label}.plane_num_points = {case['sample_points']} 1
{group}.{label}.plane_start = 8.0 0.0 0.0
{group}.{label}.plane_end = 36.0 0.0 0.0
{group}.{label}.max_sample_points_per_cell = 32
"""
    return text + "\nincflo.verbose = 1\n"


def render_refinement(case):
    lo, hi = case["domain_lo_m"], case["domain_hi_m"]
    h = case["wave_height_m"]
    lines = [str(MAX_LEVEL)]
    for half_height in (4 * h, 2 * h):
        lines += ["1", numbers([lo[0], lo[1], -half_height, hi[0], hi[1], half_height])]
    return "\n".join(lines) + "\n"


def generate(output):
    output = Path(output)
    cases = case_specs()
    for case in cases:
        directory = output / case["id"]
        directory.mkdir(parents=True, exist_ok=True)
        (directory / "input.inp").write_text(render_input(case))
        (directory / "static_box.txt").write_text(render_refinement(case))
        (directory / "case.json").write_text(json.dumps(case, indent=2, allow_nan=False) + "\n")
    columns = [
        "id", "cells_per_height", "dx_m", "dy_m", "dz_m", "aspect_ratio",
        "nominal_advective_cfl", "initial_dt_s", "sample_time_interval_s",
    ]
    with (output / "sweep_summary.csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=columns, extrasaction="ignore", lineterminator="\n")
        writer.writeheader()
        writer.writerows(cases)
    return cases


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=ROOT / "input_files")
    args = parser.parse_args(argv)
    cases = generate(args.output)
    print(f"Generated {len(cases)} cases in {args.output}")


if __name__ == "__main__":
    main()
