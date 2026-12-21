# Offshore array of fixed-bottom jackets

Four IEA 15 MW three-legged jackets (Mroczek et al. 2023) at (±390, ±390) m in
HOS-Ocean irregular waves (Hs 6 m, Tp 12.25 s, depth 60 m) on a uniform
+1.5 m/s x-current. There are two runs:

| Run | Input | Executable | Purpose |
|---|---|---|---|
| Hybrid | `offshore_array.yaml` | `kynema_driver` | SGF background with four overset UGF jacket meshes: the capability demonstration |
| SGF only | `offshore_array_sgf_only.inp` | `kynema_sgf` | Same background grid, no structures: incident wave and current field at each jacket for the HydroDyn/SubDyn and Morison comparison |

## Code versions

Build kynema-driver, kynema-ugf and kynema-sgf from the `main` branches of the
Kynema GitHub organization. These decks were checked against driver `c9cfa02`,
UGF `af263da3` and SGF `14b94f900` (2026-12-21).

- **Driver:** `additional_picard_iterations` is a single integer. The driver
  only runs overset cases, and needs `kynema_ugf_inp`, `ugf_vars`,
  `sgf_cell_vars` and `sgf_node_vars`. The SGF-only run therefore uses the
  standalone `kynema_sgf` executable.
- **UGF:** the `sloshing_tank` pressure IC takes the liquid and gas densities
  from the `volume_of_fluid` density material property (UGF #1512). The decks set
  1025 and 1.225 kg/m^3, the same as SGF, so the initial hydrostatic pressure
  matches across the overset boundary. Older UGF builds hard-coded 1000 and 1.
- **SGF:** the W2A current option (#2106) is on main.

## Current

The HOS-Ocean precursor (`HOS_Ocean_cases/input_demo.dat`: `i_curr=1`,
`u_0=1.5`) writes wave-only SWENSE modes. The current is added in SGF by
`OceanWaves.W2A1.current = 1.5`. That adds the current to:

- `ow_velocity`, the target used by the relaxation zones and the inflow boundaries;
- the initial field, since `initialize_wave_field = false`. The whole column,
  air included, starts flat at u = 1.5 m/s;
- the numerical beach target at x_hi.

UGF jackets start at `velocity: [1.5, 0.0, 0.0]` to match. The `sloshing_tank`
VOF and pressure ICs are evaluated on displaced coordinates, so the SGF frame
applies there (SWL z = 0, top 33.75 m). The UGF seabed (`bottom`) is a
symmetry (slip) boundary, matching the SGF `zlo.type = slip_wall`, so no seabed
boundary layer forms under the current in either solver.

Sampled `velocity` and `ow_velocity` are total wave + current. Do not add the
current again, and keep SeaState `CurrMod=0`.

## SGF grid

| Level | dx, dy | dz | Where | Cells (approx.) |
|---|---|---|---|---|
| 0 | 5.86 m | 2.93 m | whole domain, seabed to top | 2.1 M |
| 1 | 2.93 m | 1.46 m | z about -13 to +16 m, plus a 45 m radius cylinder at each jacket (full depth) | 5.5 M |
| 2 | 1.46 m | 0.73 m | free-surface band, z about -10 to +13 m (box -9 to +12) | 33.6 M |

The finest band gives about 8 cells per Hs and 150 cells per peak wavelength.
Crests of 7–8 m keep about 5 m below the top of level 2; the periodic-ocean
case went unstable when the finest level ended about one cell above the crests.

The base grid is 5.86 m × 2.93 m everywhere so that motion below the band is
resolved: at the peak, kd ≈ 1.7, and the waves cross about 1000 m of this grid
before reaching the jackets. This costs about 1 M cells over a coarser base with
one more level.

The relaxation zones are 240 m (about one peak wavelength) on x_lo, y_lo and
y_hi, with a 240 m beach at x_hi and `numerical_beach_length_factor = 2.0`. That
is the configuration with 2–4 % reflection in the regular-wave study.

## Running

The driver resolves every path against the working directory. Copy the contents
of `input_files/` into the run directory:

Both runs go on Kestrel `gpu-h100` nodes (4 H100s each), with one rank per GPU,
as in the irregular-wave production runs. For the hybrid run on 2 nodes:

```bash
mkdir -p run_hybrid && cp input_files/* run_hybrid/
cd run_hybrid && srun -N 2 -n 8 --gpus-per-node=4 --gpu-bind=closest kynema_driver --sgf 4 --ugf 4 offshore_array.yaml
```

The driver gives SGF the first `--sgf` ranks and UGF the last `--ugf` ranks,
split evenly over the four jackets (`ugf_procs` in the YAML sets an uneven split).
Here, SGF has node 1 and each jacket has one GPU on node 2. The SGF-only run uses
the standalone SGF executable on one node:

```bash
mkdir -p run_sgf_only && cp input_files/* run_sgf_only/
cd run_sgf_only && srun -N 1 -n 4 --gpus-per-node=4 --gpu-bind=closest kynema_sgf offshore_array_sgf_only.inp
```

Both runs read the HOS modes from
`/scratch/mkuhn/HOS_Ocean_precursor_halflength_current/Results/`.

The `_rst` decks are examples of restart inputs. They match the fresh decks
except for the restart lines, and point at a checkpoint that has to be set.

### Before the long runs: 100-step solver test

The decks keep the original hypre settings: `nodal_proj.max_coarsening_level = 0`
and `mac_proj.max_coarsening_level = 1`, with a hypre bottom solver. With the
256 × 256 × 32 base, the nodal bottom solve is therefore a 2.1 M-cell hypre solve
every step. The irregular-wave reruns on SGF main converged in about 13 MAC and
28 nodal iterations with full coarsening and the native AMG bottom solver:

```text
# remove nodal_proj.max_coarsening_level and mac_proj.max_coarsening_level
nodal_proj.bottom_solver = amg
mac_proj.bottom_solver = amg
nodal_proj.bottom_atol = 1e-14
```

Run 100 steps of the SGF-only deck with each setting (`time.max_step = 100`),
and compare MAC/nodal iterations and s/step. Then repeat with the hybrid case,
whose overset masking may behave differently, before choosing.

### Test: starting from the HOS wave field

The production decks start flat (`initialize_wave_field = false`), so the waves
take about 240 s to fill the domain. `offshore_array_waveinit.yaml` and
`offshore_array_sgf_waveinit.inp` run the hybrid case for 60 s with SGF starting
from the HOS field at t = 0. Everything else matches the production deck, except
that plotfiles are written every 2 s.

```bash
mkdir -p run_waveinit && cp input_files/* run_waveinit/
cd run_waveinit && srun -N 2 -n 8 --gpus-per-node=4 --gpu-bind=closest kynema_driver --sgf 4 --ugf 4 offshore_array_waveinit.yaml
```

UGF has no initial condition for an HOS field, so each jacket starts flat with
the 1.5 m/s current. At t = 0 its overset boundary (r = 38.7 m) receives waves of
a few metres from SGF. The HOS ramp (Ta = 122.5 s) only phases in the nonlinear
terms; the linear waves are already full height at t = 0. The test shows whether
the hybrid run survives that jump. Things to watch in the first 10–20 s:

- UGF pressure and VOF iteration counts, and the dt history;
- `jacketN_forces.dat`, for a start-up spike and how fast it decays;
- VOF in the Exodus output near the overset boundary.

If the jump is too large, UGF can read its starting fields from its input mesh
(`input_variables_from_mesh`). That would need one mesh file per jacket holding
VOF, velocity and pressure sampled from SGF at t = 0 on the translated UGF nodes.
The jacket regions would then match SGF from the first step.

## Output and videos

Writing every field at every step would cost about 5 GB per SGF plotfile.
Output is therefore split by purpose:

| Output | Content | Cadence | Approx. size (3675 s) |
|---|---|---|---|
| `video` sampler (SGF, netCDF) | Free-surface elevation and velocity, 301 × 301 points over the domain (5 m) | 0.5 s, about 24 frames per Tp | 32 GB |
| UGF Exodus (`out/jacketPlatformN.e`) | `volume_of_fluid`, `velocity`, `pressure`, `iblank`, `mesh_displacement` | 50 steps (about 1.5 s) | 0.7 TB for four jackets |
| SGF plotfiles | `velocity vof p` (and `iblank_cell` in the hybrid run) | 10 s | 0.65 TB |
| SGF checkpoints | full state | 1000 steps (30 s) | |

The array-scale video comes from the `video` surface sampler. The near-jacket
video comes from the UGF Exodus files: apply `mesh_displacement` with Warp By
Vector in ParaView to place each jacket. The plotfiles are 3D snapshots.

For a smooth 3D video of a particular event, restart from the checkpoint before
it, with `time.plot_time_interval` set to 0.5 s and `time.stop_time` at the end
of the window. Each event costs about 1.8 GB per frame.

## SGF-only sampling

The run uses a fixed dt of 0.03 s, and every fifth step (0.15 s) is sampled.
This matches the HydroDyn grid clock in `hydrodyn/input_files/case.json`.

- `registration/`: the 12 registration probes (ASCII), the same as in the hybrid run.
- `seastate/` (netCDF): labels `jacket1`–`jacket4`, each with the 11 × 11 × 31
  SeaState grid nodes (`input_files/seastate_grid_jacketN.txt`). Ordering is x
  fastest, then y, then z from seabed to SWL, so reshape to `(nt, nz, ny, nx)`.
  Fields are `velocity p vof ow_velocity ow_levelset`. `ow_*` is the
  HOS-interpolated target, and the others are the SGF-propagated field. Expect
  about 26 GB for the full record.
- `seastate_eta/` (netCDF): `FreeSurfaceSampler` on the same 11 × 11 nodes. The
  z coordinate is the SGF elevation.

For the HydroDyn bundle (`hydrodyn/README.md`):

- **Acceleration:** central differences of `velocity` in time at fixed nodes.
- **DynP:** `p − p(t=0)`. The t = 0 state is flat water with a uniform current,
  so it is hydrostatic.
- **Trough nodes:** grid nodes near z = 0 are in air during troughs (`vof` < 0.5).
  The exporter has to handle them.

Change `seastate.output_format` to `native` if the build lacks netCDF.

## Analysis window and expected accuracy

- **Start-up:** the domain starts flat (`initialize_wave_field = false`) and fills
  from the zones. At the downstream jackets, with the current, waves at the peak
  arrive after about 70 s, at twice the peak frequency after about 140 s and at
  three times after about 190 s. Exclude the first 240 s from statistics, as the
  HydroDyn and Morison scripts already do by default.
- **Accuracy:** bulk statistics (Hs, the spectrum near the peak) should hold
  across the array. Waves at 3–6 times the peak wavenumber (25–50 cells per
  wavelength) will decay. The largest individual crests, and peak loads tied to
  them, will be under-predicted: in the irregular tank, the two largest crests
  were 16–23 % low even at 16 cells per Hs.
- **Jacket placement:** each jacket is 120 m (about half a peak wavelength) from
  a zone edge. The upstream pair (x = -390 m) sees nearly the prescribed HOS
  field. The downstream pair (x = +390 m) is 120 m ahead of the beach, where
  reflection is strongest. Compare `velocity` with `ow_velocity` in the
  `seastate` samples to see how far each jacket's incident field departs from HOS.
- **Record length:** 3675 s is about 300 peak periods (3435 s after start-up).
  That is enough for Hs and spectra, but thin for extremes.

## Mesh (`jacket_mesh.exo`, 2026-12-21)

`jacket_mesh.exo` (144 MB) is not in Git, because GitHub rejects files over
100 MB. Generate it with [mesh_generation/jacket_mesh.glf](mesh_generation/jacket_mesh.glf)
in Pointwise 2022.1.2 or later. The script writes `jacket_mesh.exo` next to
itself, so run it from a local folder, not OneDrive, where the Exodus/HDF5 export
fails. Copy the result into `input_files/`. The tracked
`jacket_mesh_origin.exo` is the earlier mesh, which used doubled tube diameters.

The mesh has 3.29 M cells: 2.80 M tets, 0.43 M hexes and 0.06 M pyramids, on
0.94 M nodes. The domain is r ≤ 38.69 m and z from 0 to 82 m (mesh frame).

- There are no zero or negative volumes. The hex minimum scaled Jacobian is 0.991,
  and the tet minimum normalized quality is 0.05 (median 0.70).
- In the z 53–69 band, the outer hex layer has dz ≈ 0.36 m and dh of 0.8–1.3 m,
  against SGF level 2 with dx of 1.46 m and dz of 0.73 m.
