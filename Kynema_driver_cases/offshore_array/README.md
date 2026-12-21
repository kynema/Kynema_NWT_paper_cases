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

## Running

The driver resolves every path against the working directory. Copy the contents
of `input_files/` into the run directory:

```bash
mkdir -p run_hybrid && cp input_files/* run_hybrid/
cd run_hybrid && srun kynema_driver --sgf NS --ugf NU offshore_array.yaml
```

`--ugf NU` is split evenly over the four jackets; `ugf_procs` in the YAML sets
an uneven split. The SGF-only run uses the standalone SGF executable:

```bash
mkdir -p run_sgf_only && cp input_files/* run_sgf_only/
cd run_sgf_only && srun kynema_sgf offshore_array_sgf_only.inp
```

Both runs read the HOS modes from
`/scratch/mkuhn/HOS_Ocean_precursor_halflength_current/Results/`.

The `_rst` decks are examples of restart inputs. They match the fresh decks
except for the restart lines, and point at a checkpoint that has to be set.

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
  against SGF level 3 with dx of 1.46 m and dz of 0.73 m.
