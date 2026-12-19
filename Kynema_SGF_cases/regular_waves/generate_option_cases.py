"""Generate the option-study decks: one-option variants of the linear and Stokes 5th mesh sweeps.

Every variant differs from the reference configuration of generate_cases.py
(numerical beach of one wavelength with length factor 2, default VOF term in the
outlet zone, numerical-beach outlet, upwind mass-flux advection) in exactly one option:

  b2f1_vof_beach_upwind    numerical beach of two wavelengths with length factor 1; the tank
                           is lengthened by at least one wavelength (whole base-level blocks
                           at unchanged spacing) so the undamped region keeps its length
  b1f2_novof_beach_upwind  OceanWaves.<label>.disable_vof_term_in_outlet_zone = true
  b1f2_vof_outflow_upwind  outflow relaxation zone of the same length instead of the beach,
                           wave-generation x-hi boundary and pressure-outflow top boundary
  b1f2_vof_beach_minmod    incflo.mflux_type = minmod

The reference configuration itself is b1f2_vof_beach_upwind (input_files/<family>/mesh_cph*).
"""

import argparse
import json
import math
import re
from pathlib import Path

from generate_cases import MAX_LEVEL, ROOT, case_specs, numbers, render_input, render_refinement

REFERENCE = "b1f2_vof_beach_upwind"
OPTIONS = {
    "b2f1_vof_beach_upwind": "relaxation-zone layout",
    "b1f2_novof_beach_upwind": "VOF term in the outlet zone",
    "b1f2_vof_outflow_upwind": "outlet treatment",
    "b1f2_vof_beach_minmod": "mass-flux advection limiter",
}
FAMILIES = ("linear", "stokes5")
BLOCK = 8  # base-level x cells stay a multiple of the AMReX blocking factor


def sub1(text, pattern, replacement):
    new, count = re.subn(pattern, replacement, text, flags=re.M)
    if count != 1:
        raise ValueError(f"pattern {pattern!r} matched {count} times")
    return new


def lengthen(case, extra_m):
    """Grow the tank in x by whole base-level blocks covering extra_m, at unchanged spacing."""
    case = dict(case)
    coarse_dx = case["dx_m"] * 2**MAX_LEVEL
    add = math.ceil(round(extra_m / coarse_dx, 9) / BLOCK) * BLOCK
    case["domain_hi_m"] = [case["domain_hi_m"][0] + add * coarse_dx] + case["domain_hi_m"][1:]
    case["n_cell"] = [case["n_cell"][0] + add] + case["n_cell"][1:]
    case["domain_growth_m"] = add * coarse_dx
    return case


def variant(case, config):
    """Return (input.inp, static_box.txt, case.json dict) of `case` in option configuration `config`."""
    wavelength = case["wave_length_m"]
    notes = []
    if config == "b2f1_vof_beach_upwind":
        case = lengthen(case, wavelength)
        notes.append(f"beach {2 * wavelength:g} m factor 1, tank lengthened by {case['domain_growth_m']:g} m")
    deck, box = render_input(case), render_refinement(case)
    if config == "b2f1_vof_beach_upwind":
        deck = sub1(deck, r"^OceanWaves\.Wave1\.numerical_beach_length\s*=.*$",
                    f"OceanWaves.Wave1.numerical_beach_length = {2 * wavelength:g}")
        deck = sub1(deck, r"^OceanWaves\.Wave1\.numerical_beach_length_factor\s*=.*$",
                    "OceanWaves.Wave1.numerical_beach_length_factor = 1.")
    elif config == "b1f2_novof_beach_upwind":
        deck = sub1(deck, r"^(OceanWaves\.Wave1\.timeramp_period\s*=.*)$",
                    r"\1\nOceanWaves.Wave1.disable_vof_term_in_outlet_zone = true")
        notes.append("disable_vof_term_in_outlet_zone = true")
    elif config == "b1f2_vof_outflow_upwind":
        deck = sub1(deck, r"^OceanWaves\.Wave1\.numerical_beach_length\s*=.*$",
                    f"OceanWaves.Wave1.relax_zone_out_length = {wavelength:g}")
        deck = sub1(deck, r"^OceanWaves\.Wave1\.numerical_beach_length_factor\s*=.*\n", "")
        deck = sub1(deck, r"^xhi\.type\s*=.*$", 'xhi.type = "wave_generation"\nxhi.density = 1.204')
        deck = sub1(deck, r"^zhi\.type\s*=.*$", 'zhi.type = "pressure_outflow"')
        notes.append(f"outflow zone {wavelength:g} m instead of the beach; xhi wave_generation; "
                     "zhi pressure_outflow")
    elif config == "b1f2_vof_beach_minmod":
        deck = sub1(deck, r"^(incflo\.physics\s*=.*)$", r"\1\nincflo.mflux_type = minmod")
        notes.append("incflo.mflux_type = minmod")
    else:
        raise ValueError(config)
    deck = f"# Option study {config} ({OPTIONS[config]}): " + "; ".join(notes) + "\n" + deck
    meta = dict(case, option_config=config, option_changes=notes, sweeps=["mesh"])
    return deck, box, meta


def generate(output):
    output = Path(output)
    cases = [case for case in case_specs()
             if case["family"] in FAMILIES and "mesh" in case["sweeps"]]
    written = []
    for config in OPTIONS:
        for case in cases:
            deck, box, meta = variant(case, config)
            directory = output / config / case["id"]
            directory.mkdir(parents=True, exist_ok=True)
            (directory / "input.inp").write_text(deck)
            (directory / "static_box.txt").write_text(box)
            (directory / "case.json").write_text(json.dumps(meta, indent=2, allow_nan=False) + "\n")
            written.append(f"{config}/{case['id']}")
    return written


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--output", type=Path, default=ROOT / "input_files" / "options")
    args = parser.parse_args(argv)
    written = generate(args.output)
    print(f"Generated {len(written)} option-study cases in {args.output}")


if __name__ == "__main__":
    main()
