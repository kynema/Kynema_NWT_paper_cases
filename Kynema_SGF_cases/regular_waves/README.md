# Regular-wave accuracy and reflection sweeps

Four regular waves of the same wavelength and depth span the steepness range:
**linear** (ka 0.05) and **second-, third- and fifth-order Stokes** waves
(ka 0.10, 0.20, 0.28). The second- and third-order cases lie inside the
deep-water Stokes 2nd- and 3rd-order bands of Le Mehaute (1976),
H/gT^2 = 0.0051 and 0.0101. Every run supplies both accuracy and k-omega
reflection measurements; there are no separate reflection-only or
convergence-only inputs.

All results were produced with Kynema-SGF commit
[`b33dcc71`](https://github.com/kynema/kynema-sgf/commit/b33dcc7152ec99590078604fd0c3f4a875ed6318)
(kynema/kynema-sgf pull request #2122), built with its internal AMReX
submodule and HYPRE; the commit is also recorded in every `case.json`.

## Physical setup and cost

| Parameter | Linear | Stokes 2nd | Stokes 3rd | Stokes 5th |
|---|---:|---:|---:|---:|
| Wavelength, lambda | 4 m | 4 m | 4 m | 4 m |
| Wave height, H (crest to trough) | 0.0636619772 m | 0.1273239545 m | 0.2546479089 m | 0.3585 m |
| Steepness, ka = pi H / lambda | 0.05 | 0.10 | 0.20 | 0.281565 |
| Water depth | 4 m | 4 m | 4 m | 4 m |
| Tank length | 48 m (12 wavelengths) | 48 m | 48 m | 48 m |
| Run duration | 192 s | 192 s | 192 s | 192 s |

There is no unique maximum height for "linear." Here the explicit criterion is
**ka <= 0.05**, selecting the largest H for the retained wavelength under that
criterion. In deep water the leading second harmonic is approximately ka/2 =
2.5% of the fundamental, while nonlinear phase-speed corrections are O(ka^2).
This is not a steep-wave case; a stricter linearity tolerance would require a smaller H.
Residual weak nonlinearity can still produce an accuracy floor relative to an
Airy target, especially over a long propagation distance.

The depth is one wavelength: kd = 2*pi, effectively deep water. The upper boundary is z=2 m, well above the waves. Both the bottom
and upper air boundary use slip walls, permitting tangential flow while
preventing penetration. Generation occupies x=0--4 m, and a one-wavelength
(4 m) numerical beach occupies x=44--48 m with length factor 2. The factor
increases the effective damping length without enlarging the physical beach.
All families initialize the wave field at t=0 and apply forcing without a
startup ramp (`initialize_wave_field = true`, `timeramp_period = 0`).

For affordability, these are **quasi-2-D extrusions**, not spanwise-convergence
studies. The periodic y extent contains two base cells (eight at the finest
level). Its physical width is 2*dx_base and changes with mesh resolution, while
dx=dy at every level. Two static factor-two refinement levels cover the wave
surface: level 1 is requested over -4H <= z <= 4H and level 2 over
-2H <= z <= 2H, across the full tank and span. Refinement boxes may expand to
cell/block boundaries. Full-volume plot output is disabled by default; enable
it explicitly when needed. Checkpoints are written every 32 s of simulated
time (`time.checkpoint_time_interval`) so an interrupted long run can be
restarted with `io.restart_file`; sampler outputs carry their own times, so a
restarted run's output stays consistent. The finest linear and
highest-aspect-ratio runs remain the most expensive.

### Explicit physics and omitted defaults

Generated inputs retain physical models, material properties, gravity, domain
geometry, boundary conditions and wave parameters explicitly, even when their
values match defaults. Matching non-physics defaults are omitted (checked
against the AMReX submodule of the Kynema-SGF revision above):

* Godunov advection and WENO-Z reconstruction remain active by default.
* Unlimited step count, disabled volume output and zero MultiPhase
  verbosity need no explicit entries.
* AMR refinement ratios default to 2 and x blocking factors to 8. The nondefault
  y/z blocking factors of 2 remain explicit.
* Regridding is disabled by default through `time.regrid_interval = -1`;
  the unused `amr.regrid_int` entry is not emitted.
* `time.cfl` is omitted only for CFL=1 cases, matching the solver default.
  Every nominal CFL remains recorded in `case.json`.
* Sampler output frequency is omitted only when it equals the default 10 steps.
  The computed-surface phase field defaults to `vof`; the target's `ow_vof`
  selection remains explicit.

The diffusion scheme is left at the solver default (`incflo.diffusion_type`
is not set), so viscous terms do not enter the explicit timestep limit.

Both projections use the native AMG bottom solver
(`nodal_proj.bottom_solver = amg`, `mac_proj.bottom_solver = amg`). The default
bottom solver does not converge on the two-cell periodic span; with AMG the
nodal projection converges in about 8--11 iterations and the MAC projection in
about 11--15.

Stretched cells slow the multigrid smoother. The aspect-ratio 4 cases therefore
use 8 pre- and post-smoothing sweeps in both projections
(`mac_proj.num_pre_smooth`, `num_post_smooth` and the `nodal_proj`
equivalents), and the aspect-ratio 8 cases 16 MAC and 8 nodal sweeps
(`SOLVER_SMOOTHING` in `generate_cases.py`). The smoothing changes the cost
of each solve, not the converged solution.

### Fluid properties

Air and water use realistic properties (20 C, 1 atm) rather than an inviscid
idealization, because the air above the interface undergoes strong rotational
motion: water density 1000 kg/m^3, air density 1.204 kg/m^3, dynamic viscosity
1.002e-3 Pa s (water) and 1.81e-5 Pa s (air). The accuracy targets remain the
inviscid wave theories. `xlo.density` is set to the air density: the
`wave_generation` ghost-cell fill blends the water density with the existing
Dirichlet value, which it assumes is the gas density (solver default 1.0), and
the solver's startup density check aborts if they disagree.

## Three sweeps, for each wave model

All quoted cell sizes are on the **finest surface mesh**. The baseline uses
isotropic cells, approximately five cells per height, and target CFL 0.8.

### 1. Mesh resolution

dx=dy=dz [m] on the finest level, with the actual cells per height H/dz:

| Target H/dz | Linear | Stokes 2nd | Stokes 3rd | Stokes 5th |
|---:|---:|---:|---:|---:|
| 1 | 0.0625 (1.019) | 0.125 (1.019) | 0.25 (1.019) | 0.375 (0.956) |
| 2.5 | 0.025 (2.546) | 0.05 (2.546) | 0.107143 (2.377) | 0.15 (2.390) |
| 5 | 0.0125 (5.093) | 0.025 (5.093) | 0.05 (5.093) | 0.075 (4.780) |
| 10 | 0.00625 (10.186) | 0.0125 (10.186) | 0.025 (10.186) | 0.0375 (9.560) |
| 20 | 0.003125 (20.372) | 0.00625 (20.372) | 0.0125 (20.372) | 0.01875 (19.120) |

Grid-aligned spacings keep all resolutions within 5% of the requested targets,
except Stokes 3rd at 2.5 (2.377; 1.5/14 m satisfies the blocking factors).
Time stepping is adaptive with `time.cfl = 0.8` (see below).

### 2. Aspect ratio

Use the five-cells-per-height baseline's dx=dy and vary **dx/dz = 1, 2, 4, 8**.
Only dz changes; the lateral spacings and physical span remain fixed. Reduce dt
with dz to preserve target CFL 0.8. H/dz consequently increases with aspect
ratio; it is not held at five. Aspect ratios 1, 2 and 4 have the vertical
spacing of the isotropic cph5, cph10 and cph20 meshes, so those mesh-sweep runs
are the isotropic comparison at equal dz. Aspect ratios 4 and 8 use the extra
pressure-solver smoothing described above.

### 3. CFL

Vary nominal CFL through **0.1, 0.2, 0.5, 0.8, 1.0** on an isotropic mesh,
changing only `time.cfl`. The CFL sweep needs a mesh whose spatial error does
not mask the temporal error, so its resolution depends on the family
(`cfl_sweep_cph` in `generate_cases.py`): cph5 for linear and Stokes 2nd waves
(L2/H about 2--3% at cph5), cph10 for Stokes 3rd and cph20 for Stokes 5th.
The physical sampling cadence remains close to 0.08 s.

The mesh run at the CFL-sweep resolution is the sweep's CFL 0.8 point, and
`mesh_cph5` is also aspect ratio 1. There are **12 unique runs per family,
48 total**, with no duplicated baselines.
Every directory includes `input.inp`, its own `static_box.txt`, and `case.json`.
[The generated table](input_files/sweep_summary.csv) lists every actual spacing,
timestep, CFL target, and sampling cadence.

### CFL definition and limitations

With force-CFL disabled, Kynema-SGF's convective interface convention is
estimated from the orbital surface velocities as

```text
C_est = 2 dt max_phase (|u_surface|/dx + |w_surface|/dz).
```

**Time stepping is adaptive** (`time.fixed_dt = -1`): the solver sets each
dt so its reported CFL equals `time.cfl` (the requested CFL), starting from a
tenth of that dt and growing at most 10% per step (solver defaults
`init_shrink = 0.1`, `max_dt_growth = 0.1`). `time.initial_dt` records a
planning estimate; the solver uses it only when the initial velocity is zero,
which never happens here because the wave field is initialized, so it does
not affect the results. The estimate is

```text
initial_dt = C_requested / (F * S(cph) * estimated_rate),
```

with a per-family factor F (linear 2.1, Stokes 1.9) for the faster air motion
near the interface that the orbital estimate ignores, and a stability
multiplier S on the coarsest meshes (linear 4.3, 4.0, 1.8 at cph 1, 2.5, 5;
Stokes 2.25 at cph1; 1 elsewhere). Linear velocities are evaluated on the Airy
surface with finite-depth vertical dependence; Stokes planning velocities use
the deep-water limit of Fenton's fifth-order, H-based expansion. **Accuracy
references do not use that approximation.** The reported CFL rises from its
startup value to the requested value after the waves reach the beach (from
about 24 s for Stokes 5th and 45--55 s for linear), before the 64 s start of
the analysis window. The solver also checks bulk velocity Courant numbers; its
doubled interface rate dominates here. This is not the phase-speed Courant
number c*dt/dx. The CFL=1 cases sit at the VOF stability limit.

The conventions and target-field sampling options were checked against
[Kynema-SGF's CFL calculation](https://github.com/kynema/kynema-sgf/blob/main/src/incflo_compute_dt.cpp),
[FreeSurfaceSampler](https://github.com/kynema/kynema-sgf/blob/main/src/utilities/sampling/FreeSurfaceSampler.cpp),
and [wave forcing documentation](https://github.com/kynema/kynema-sgf/blob/main/docs/sphinx/user/inputs_ocean_waves.rst).
The Stokes planning estimate follows the deep-water limits of Fenton (1985),
with the corrected coefficients referenced in the solver's
[Stokes implementation](https://github.com/kynema/kynema-sgf/blob/main/src/ocean_waves/relaxation_zones/stokes_waves_K.H).

## Configuration study (stages 1-4)

The reference configuration above (numerical beach of one wavelength with
length factor 2, default VOF term in the outlet zone, numerical-beach outlet,
upwind mass-flux advection) was selected by comparing it with four variants
that each change one option, one stage per option. They rerun the linear and Stokes 5th mesh sweeps
(`input_files/options/<config>/<family>/mesh_cph*`, 40 runs) and are generated
by `generate_option_cases.py`:

| Configuration | Change from the reference | Main criterion |
|---|---|---|
| `b2f1_vof_beach_upwind` | beach of two wavelengths with length factor 1; tank lengthened by at least one wavelength | Cr |
| `b1f2_novof_beach_upwind` | `OceanWaves.Wave1.disable_vof_term_in_outlet_zone = true` | Cr |
| `b1f2_vof_outflow_upwind` | outflow relaxation zone of one wavelength instead of the beach; `xhi` wave generation, `zhi` pressure outflow | Cr |
| `b1f2_vof_beach_minmod` | `incflo.mflux_type = minmod` | L2/H |

Outcome (cph20 unless stated; see `plotting_outputs/config_study.pdf`):

* **Beach layout:** the reference has the lower reflection (Cr 0.037 vs 0.042
  linear, 0.022 vs 0.026 Stokes 5th).
* **VOF term in the outlet zone:** inconclusive. Disabling it lowers Cr at
  fine resolution (0.025 vs 0.037 linear, 0.015 vs 0.022 Stokes 5th) but raises
  it for coarse meshes (linear cph1 0.164 vs 0.034; Stokes 5th cph2.5 and cph5
  0.035 and 0.031 vs 0.013 and 0.0067), so the default is kept.
* **Outlet treatment:** the outflow zone forces the theoretical wave, so it wins
  when the arriving wave matches theory (linear; Stokes 5th at cph20) and loses
  when it does not (Stokes 5th cph5 and cph10, Cr 0.040 and 0.084 vs 0.0067 and
  0.015). The beach is the robust choice.
* **Advection limiter:** minmod does not converge with resolution. For Stokes
  5th its L2/H drops below upwind at cph5 and cph10 (15.5% and 1.8% vs 35.3% and
  17.1%) but rises again to 7.9% at cph20, where upwind reaches 2.5%. For linear
  waves it is slightly less accurate from cph2.5 upward and needs 1.3--1.8
  times more steps below cph20. Upwind is kept for its monotone convergence.

## Generate, run, analyze

Commands below assume the current directory is `Kynema_SGF_cases/regular_waves`.
Generation uses Python 3; analysis and tests additionally require NumPy, and
the figures Matplotlib.

```sh
python3 generate_cases.py         # input_files/<family>/<case>
python3 generate_option_cases.py  # input_files/options/<config>/<family>/<case>

# Copy a self-contained case to its run directory.
mkdir -p runs/linear/mesh_cph5
cp input_files/linear/mesh_cph5/input.inp \
   input_files/linear/mesh_cph5/static_box.txt \
   input_files/linear/mesh_cph5/case.json runs/linear/mesh_cph5/

# Replace kynema_sgf with the executable / MPI launch used on your machine.
(cd runs/linear/mesh_cph5 && kynema_sgf input.inp > run.log 2>&1)
python3 analyze_case.py runs/linear/mesh_cph5

# Optional harmonic/phase figures require Matplotlib.
python3 analyze_case.py runs/linear/mesh_cph5 --plot
```

Repeat for the other generated directories. Always launch from the case's run
directory so the refinement file resolves and outputs do not collide. Keep
`case.json` with the run; if changing input values, update metadata consistently.
Regeneration overwrites generated inputs and metadata, not simulation results.

### Shared sampling

Two synchronized `FreeSurfaceSampler` groups record the same **561 points along
x=8--36 m at y=0** (0.05 m spacing, 80 samples per wavelength):

* `sampling_fs_domain` uses the default `phase_field = vof` for the computed
  surface.
* `sampling_fs_target` uses `phase_field = ow_vof` for the prescribed target.

Setting sampled `fields = ow_vof` alone would **not** locate the target surface;
the explicit target `phase_field = ow_vof` is essential. No beach-interpolation
option is used,
and all sampling points lie outside the forcing and damping regions.
Samplers write every 0.08 s of simulated time (`output_time_interval`), more
than a factor of two below the 0.16 s Nyquist interval of the fifth harmonic.
With adaptive dt each output falls on the first step after an interval
boundary, so output times are not exactly uniform. Sampling covers the whole
run.
Sampler resolution is not CFD resolution: oversampling a coarse mesh does not
recover unresolved harmonics or interface shape.

Samplers write AMReX native particle output (`output_format = native`): one
`<label><step>/` directory per output, with the particle data in `particles/`
and the output time at full precision in the directory's `Header`
(`sampling_info.yaml` rounds it to six digits). The reader
(`reflection_coeff_komega.load_profiles`) takes these times, sorts particles
by x, and rejects duplicate times and gaps over 2.5 times the median output
interval (including the outputs just outside the window). Legacy ASCII
profiles (five-line header, used by the unit tests) carry no time and use
`step * dt` with the fixed dt. The configured upper x endpoint is dropped,
leaving 560 spatial samples for a periodic-length 28 m FFT.

Non-uniform output times are handled as follows: accuracy norms weight each
output by the time interval it represents (identical to the plain mean for
uniform output); the joint harmonic fits use the actual times; and only the
k-omega FFT linearly interpolates each x history onto a uniform grid at the
median interval (recorded as `output_times.resampled_to_uniform_for_komega`).
Because each output lands on the first step after an interval boundary,
intervals range from about the interval minus to plus one dt (with coarse
meshes, occasional gaps approach twice the interval). Harmonic Nyquist checks
therefore use the median interval; the irregular-time least-squares fits do
not alias, and an ill-conditioned fit raises an error.
The interpolation shifts samples by at most one timestep and changes
fundamental-band amplitudes by well under 1%, equally for incident and
reflected waves.

`analyze_case.py` rejects any run in which a computed or target sample point
never changes over the analysis window (a sampler that failed to track the
interface).

### Accuracy and reflection from every run

The default window is **64 <= t < 190 s**, approximately 79 wave periods,
with about 0.008 Hz nominal frequency resolution and 2*pi/28 rad/m wavenumber
resolution. Waves are initialized at t=0, so only startup transients and the
spread of beach reflections need to be excluded: at the ~1.25 m/s group speed a
beach reflection reaches the upstream end of the sampling line by ~29 s and its
re-reflection from the generation zone reaches the downstream end by ~55 s.
This is a defensible window, not a proof of stationarity. Compare
the two halves:

```sh
python3 analyze_case.py runs/linear/mesh_cph5 --start 64 --end 127 \
  --output runs/linear/mesh_cph5/analysis/half1
python3 analyze_case.py runs/linear/mesh_cph5 --start 127 --end 190 \
  --output runs/linear/mesh_cph5/analysis/half2
```

The sweep analysis below does this for every run and uses half the difference
between the halves as the noise level of each metric.

`analyze_case.py` writes `analysis/results.json` and `analysis/results.npz`:

* **Accuracy:** space-time L1, L2, Linf and bias against the synchronized target,
  plus norms normalized by H and spatially resolved RMSE. No phase alignment or
  fitted frequency is used, so phase error remains in the norms. This is a
  **same-grid prescribed-target comparison**, including propagation/reflection
  error but not isolating the target reconstruction's own interpolation error
  against a continuum analytical surface.
* **Reflection:** remove the temporal mean at each x, apply periodic Hann
  windows in space/time, perform the 2-D transform with kernel
  `exp(-i k x + i omega t)`, and integrate directional elevation variance.
  At positive omega, k>0 is incident (+x) and k<0 reflected (-x).
  `Cr = sqrt(E_reflected/E_incident)` is the amplitude coefficient; its square
  is the variance ratio. The **0.4--0.85 Hz** band includes the fundamental and
  excludes Stokes bound harmonics. Zero-k and Nyquist modes are not directional.
* **Leakage diagnostic:** the same decomposition is applied to the prescribed
  target. Its apparent reflection helps identify sampling/window leakage, but
  is not subtracted from the simulation's coefficient.
* **Harmonics and phase:** jointly fit a mean and harmonics 1--5 to computed
  and target histories at every x. Report harmonic amplitudes, amplitude errors,
  wrapped phase errors, equivalent time lags and fit residuals, as described
  below.

The NPZ contains sorted `k_rad_per_m`, positive `omega_rad_per_s`,
`variance_m2`, `target_variance_m2`, `x_m`, and `rmse_by_x_m`. Spectral arrays have
shape `(number of omega bins, number of k bins)` and contain **variance per bin**,
not density; sum bins to integrate. Missing snapshots or target histories,
nonuniform/changing coordinates, nonfinite values, and uncovered windows raise
errors rather than returning an accuracy fallback.

### Harmonic amplitudes and phase errors

The target alone determines the fundamental frequency: locate its spectral peak
in the fundamental band, then refine by joint harmonic least squares. This
avoids locking to the nearest FFT bin, particularly important for short records.
For speed, frequency estimation uses up to 16 spatial probes; the final fits
use **every** x point. The computed surface is fitted at that same frequency,
never at an independently optimized frequency or an aligned phase.
Consequently, a simulation frequency error remains as phase error and a
nonzero fit residual.

The model is

```text
eta(x,t) = mean(x) + Re[sum_h C_h(x) exp(-i h omega (t-t0))].
A_h(x) = |C_h(x)|
phase_error_h(x) = arg[C_computed,h(x) conj(C_target,h(x))]
```

Fits are unwindowed and simultaneous, including the mean, so non-integer-period
records do not leak one fitted harmonic into another for signals matching the
model. This does not remove noise, startup, free waves or nonlinear modulation;
the residual measures what a stationary harmonic model fails to explain.
There is no directional separation within these local harmonic coefficients:
their phases contain both incident and reflected contributions.

**Positive phase error means a temporal lag at a fixed x**, with the stated
negative-time-exponential convention. Errors are wrapped to [-180,180) degrees;
reported circular means use target-amplitude-squared spatial weights, not an
arithmetic mean of angles. Equivalent lag is phase_error/(h*omega), modulo that
harmonic's period; it is not an unwrapped cumulative travel-time error. Circular
resultant length reports phase coherence across x, while RMS and maximum
absolute phase errors show variation hidden by a mean.

Phase is undefined where either fitted amplitude is below **0.001 times the
spatial RMS target fundamental amplitude**. Such points are masked; unresolved
phase/error ratios are JSON `null` with an explicit status. NPZ phase arrays use
NaN and an accompanying validity mask. For example, an ideal linear target has
no meaningful phase reference for harmonics 2--5, even if the computed signal
contains those harmonics. Their measured amplitudes are still reported.
The floor is an amplitude screen, not a statistical confidence interval.
Compare small harmonics with fit residuals and subwindow sensitivity before
interpreting their phases.

JSON `harmonic_analysis` contains the fundamental frequency, phase convention,
threshold, residual norms, and a `harmonics` list. Each entry reports spatial RMS
amplitude (not RMS elevation), amplitude normalized by the target fundamental,
relative amplitude error where resolved, circular-mean/RMS/maximum phase error,
valid point count, phase resultant length and signed equivalent lag.

The NPZ additionally contains `harmonic_orders`, `harmonic_frequencies_hz`,
`harmonic_signal_coefficient_m`, `harmonic_target_coefficient_m`,
`harmonic_signal_amplitude_m`, `harmonic_target_amplitude_m`,
`harmonic_phase_error_rad` and `harmonic_phase_valid` with shape
`(number of harmonics, number of x points)`, plus the per-x fit residuals.
Orders/frequencies are 1-D. Complex coefficients retain the reference phase
at `time_origin_s`, shared between computed and target fits.

Use `--harmonics N` or `--phase-floor-ratio R` to change those choices. The
highest searched harmonic must stay below sampling Nyquist, and insufficient
samples, an ill-conditioned fit, a frequency-band-edge solution, or an absent
target fundamental raise explicit errors. `--plot` adds
`analysis/results_harmonics.png`: amplitude/phase by order and local phase error
against x. Matplotlib is optional unless plots are requested.

## Stored data and figures

The raw sampler output (up to about 2 GB per run) is not kept. Two compact
files in `data/` hold everything the figures need:

* `data/sweep_metrics.csv` (one row per run, 88 runs): case metadata,
  reflection coefficient, L2/Linf/bias over H, first- and second-harmonic
  amplitude and phase errors, `noise_<metric>` = |half1 - half2| / 2, and cost
  (time steps, median dt, evolve wall time, MPI ranks, nodes and node-hours).
  Two runs are distinguished only when their difference exceeds this noise.
* `data/run_profiles.npz` (float32): per run, the first- and second-harmonic
  amplitudes and first-harmonic phase error along the tank (561 points), the
  computed and prescribed surface elevation at mid-window over the last 8 s,
  and both surfaces along x at the last output.

They are produced from the run directories, which must mirror `input_files/`
(`RUNS/<family>/<case>` and `RUNS/options/<config>/<family>/<case>`), each with
its `run.log` and `post_processing/`:

```sh
python3 sweep_analysis.py RUNS --resources input_files/run_resources.csv
python3 extract_profiles.py RUNS
python3 plot_sweeps.py
```

`sweep_analysis.py` evaluates `analyze_case.analyze` over the full window and
both halves, caches the results in `<run>/analysis/{results,half1,half2}.*` and
writes the metrics table. `extract_profiles.py` reads those caches and a short
window of the sampler output. `input_files/run_resources.csv` lists the nodes
each run used (Kestrel, 104 cores per node; ranks per node varied, so
node-hours compare cost only roughly).

`plot_sweeps.py` needs only `data/` and writes PDF and PNG to
`plotting_outputs/`:

* `config_study`: Cr and L2/H against resolution for each stage-1-4 option
  against the reference configuration (linear and Stokes 5th).
* `sweep_resolution`, `sweep_cfl`, `sweep_aspect_ratio`: L2/H, first-harmonic
  phase and amplitude errors and Cr for the four families. In the
  aspect-ratio figure, dashed lines with hollow markers are the isotropic runs
  with the same dz.
* `sweep_cost`: node-hours against aspect ratio (stretched and isotropic at
  equal dz) and L2/H against node-hours.
* `surface_series`: computed against prescribed surface elevation at
  mid-window, each family at its converged resolution and at cph2.5.
* `harmonic_profiles`: first-harmonic amplitude ratio and phase error along
  the tank at each family's converged resolution.

## Tests

```sh
PYTHONPATH=reflection python3 -m unittest \
  test_regular_wave_cases test_reflection_coeff_komega test_harmonic_analysis
```

Tests check actual rendered mesh spacings and cell-height targets, lateral
isotropy, aspect ratios, CFL/dt scaling including the interface factor of two,
complete sweep membership with shared baselines, the pressure-solver smoothing
of stretched cells, the single-option changes of the configuration study,
reproducible generation,
paired surface/target analysis, known synthetic reflection ratios, off-bin joint
harmonic recovery, signed phase/lag, circular wrapping, weak-component masking,
retained signal-frequency error, harmonic exclusion, leakage, malformed
histories, and persistent output files. The plot smoke test runs when Matplotlib
is installed.
Solver execution is a separate validation step; these tests do not establish
measured CFL, stability or stationarity.
