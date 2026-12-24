# FLEKS Testing Reference

> Canonical: `tests/README.md` (catalogue and runner options). This page is the
> agent-oriented summary, including the build configurations each test needs and
> how to add a test case.

FLEKS has two independent test systems: **standalone tests** (no SWMF, under
`tests/`) and **SWMF coupled tests** (GM-PC / MHD-AEPIC, run from the SWMF
root). Use standalone tests for solver-level changes (fields, particles, BCs,
sources); use coupled tests for interface changes (`FleksInterface.cpp`,
`PC_wrapper.f90`, `GM_couple_pc.f90`).

## Standalone tests (`tests/`)

Standalone families are organized under `tests/<group>/<family>/` (plus top-level
`tests/particle_tracker/` and `tests/performance/`). Each family ships a
declarative `test.toml` manifest, `PARAM.in*` decks, a `README.md`, reviewed
two-line final-state references under `reference/*.ref`,
and (for most families) its own `validate.py`. The entry point
`tests/validate_tests.py` delegates to `tests/scripts/{build,selection,execute,logs,report}.py`
and dynamically loads only the `validate.py` for the active test. Shared helpers
and secondary test utilities also live in `tests/scripts/`.

| Test | Dir | Physics |
|---|---|---|
| Beam instability | `beam/` | Ion beam cyclotron instability; full PIC + hybrid |
| Whistler & Ohm's law | `whistler/` | Whistler–Alfvén wave, full generalized Ohm's law, and 4 hybrid timestepping schemes |
| Ion acoustic wave | `iaw/` | Electron-pressure branch + ion Landau damping |
| Free-stream | `freestream/` | 1D uniform equilibrium; full PIC + hybrid (Hall off) |
| Light wave | `lightwave/` | 3D vacuum transverse wave on a periodic AMR grid |
| PCAI | `pcai/` | Proton-cyclotron anisotropy instability (hybrid benchmark) |
| Reconnection | `reconnection/` | Fadeev current sheet, uniform grid |
| AMR reconnection | `reconnection_amr/` | Fadeev current sheet, two-level AMR grid |
| AMR div(E) + inflow | `amr_dive_inflow/` | Tight L0 inflow buffer with `#DIVE`, `#PRESPLITTING`, and clearance warning |
| Oblique shock | `shock/` | Magnetized shock; wall/inflow boundary study |
| Single-cell Hall | `singlecell/` | 1-cell periodic; curl B = 0 ⇒ Hall term exactly 0 |
| Zero-current wave | `zerocurrent/` | No particles (J = 0); Hall term vanishes |
| Hyper-resistivity | `hyper_resistivity/` | 4th-order `-eta_h ∇²J` Ohm term (smoke test) |
| Exosphere | `exosphere/` | Neutral exosphere models (Chamberlain, Chapman, exponential) & photoproduction |
| Reactions | `reactions/` | Reaction networks (charge exchange, recombination, electron impact, chemistry) |
| Open BC | `openboundary/` | Open particle boundary with thermal re-entry flux |
| Outflow BC | `bc_outflow/` | Vacuum sink particle outflow |
| Reflecting BC | `bc_reflecting/` | Specular reflecting particle wall |
| Absorbing BC | `bc_absorb/` | Grouped: EM-pulse absorber + particle absorber |
| Inflow BC | `bc_inflow/` | `#INFLOW`-driven inflow face |
| Wave injection BC | `bc_wave/` | Grouped: mono Bz wave + shear Alfvén wave via `#WAVEBC` |
| Coil fields | `coil_field/` | Grouped: `#COIL`, `#TOROIDALFIELD`, `#COILWAVEFORM` waveforms, `E0 = -dA0/dt`, and `tools/extract_probes.py` |
| Moment fluids | `moment_fluid/` | `#MOMENTFLUID`: waves, drifts, instabilities, current sheets, conservation |
| Restart | `restart/` | Checkpoint/restart continuity across implicit, explicit, and hybrid PIC solvers and moment fluids |
| Performance | `performance/` | Beam-based scaling benchmark (see `validate_performance.py`) |

- Directories may ship a `PARAM.in.hybrid` (or `PARAM.in.<suffix>`) variant; the
  runner executes the test once per variant and lists both in the summary
  (e.g. `BEAM` and `BEAM (HYBRID)`).
- Results are written to `tests/summary.md`.

### Build the test executable

```bash
./Config.pl -lev=2 -u=Exo     # Exo source (ionization tests) + 2 AMR levels
make -j4
./Config.pl -amrex2d -lev=2 -u=Exo   # true-2D AMReX build (optional)
make -j4
```

The runner auto-detects the AMReX dimension and skips tests that need the other
one (e.g. the true-3D `lightwave` under a 2D build). Use `-amrex3d` to switch
back.

### Run

```bash
python3 tests/validate_tests.py                                      # local uncapped default
python3 tests/validate_tests.py -n 2 -j 2 --suite regression --require-log-ref  # PR suite
python3 tests/validate_tests.py -n 2 -j 2 --suite all --require-log-ref         # full nightly suite
python3 tests/validate_tests.py --list --suite regression            # inspect PR selection
python3 tests/validate_tests.py --check-catalog                      # validate manifests & .ref integrity
python3 tests/validate_tests.py --test=beam                          # one family (or beam.hybrid)
python3 tests/validate_tests.py --group=basic                        # one logical group
python3 tests/validate_tests.py -n 2 --omp-threads 2 --no-log-ref    # OpenMP run
python3 tests/validate_tests.py -n 2 --test=singlecell --update-log-ref  # refresh .ref (2 ranks)
python3 tests/validate_tests.py --verbose                            # per-case diagnostics
python3 tests/scripts/validate_performance.py                        # scaling benchmark
```

With `-n 1` (or omitted) the executable is invoked directly as `./FLEKS.exe`;
with `-n N > 1` via `mpirun -n N ./FLEKS.exe` (or `mpirun --bind-to none -n N`
when `--omp-threads > 1`).

> **OpenMP Thread Binding Gotcha:** OpenMPI's `mpirun` binds each MPI rank to
> a single CPU core by default (`--bind-to core`). Whenever running
> `OMP_NUM_THREADS > 1` under `mpirun` (including `mpirun -np 1`), you **must**
> pass `--bind-to none` (or run `./FLEKS.exe` directly for single-rank runs);
> otherwise all OpenMP threads will be pinned to the same core and show no
> speedup.

### Ionization commands

- **`#PHOTOIONIZATION`** — per-component rates at the planet surface [s⁻¹],
  diluted as `(rPlanet / r)²`.
- **`#ELECTRONIMPACT`** — Voronov 1997:
  `σv(T) = A (T/EI)^K / [X + (T/EI)] · exp(-EI/T)` [cm³/s].
- **`#CHARGEEXCHANGE`** — constant cross-section `σv(u) = σ_CX |u_i|`; the
  matrix `σ_CX(neutral, ion)` is summed over ion species.

Architecture note: these parameters are stored in `SourceInterface` and read by
`UserSource::read_param()` (`userfiles/ExoSource.h`); `Domain` routes the
commands to the source object, keeping `FluidInterface` free of
ionization-specific data.

## Adding a test case / initial condition

Initial conditions are plug-ins resolved by name from `#TESTCASE` through the
`ICRegistry` (`include/InitialCondition.h`, `src/ic/RegisterAll.cpp`). An
unknown `#TESTCASE` name aborts loudly listing the registered names, so a typo
can never silently fall back to a uniform plasma.

Each test directory ships a `PARAM.in`, a `README.md` and (for most tests) its
own `validate.py`; the runner loads only that module for the test it runs.

- **Wave / sinusoidal tests need no C++.** All transverse and sinusoidal seeds
  are one parameterized plug-in (`WaveIC`), registered under the aliases
  `lightwave`, `hybridwave`, `convectionwave`, `ionacousticwave` and a generic
  `waveic`. Add a `#TESTCASE waveic` plus a `#WAVEIC` block in the test's
  `PARAM.in`; sub-parameters (`seedE`, `seedB`, `seedWeight`, `oblique`, `dir`,
  `waveLength`, `guideField`, `velKick`, `frac`, `pert`, `waveMode`) are all
  optional via `read_optional`.
- **Non-wave tests** (beam, tophat, fadeev) keep dedicated plug-ins: subclass
  `InitialCondition` (override `read_param`, `set_fields`, and the per-particle
  `modify_particle_weight` / `modify_particle_velocity` hooks, plus `name()`),
  register it in `src/ic/RegisterAll.cpp`, and add the `.cpp` to `SRCS` in
  `src/Makefile`.

## SWMF coupled tests (GM-PC / MHD-AEPIC)

Run from the **SWMF root**:

```bash
make test16_3d_compile
make test16_3d          # or: make test16_3d_rundir / _run / _check
```

- `test16_2d` and `test16_3d` are the Cartesian GM-PC regression tests.
- Default MPI is `mpiexec -n 2`; override with `NP=4`. Bless new reference
  results with `make test16_3d_check BLESS=YES`.
- Empty/near-empty `.diff` = PASS; results land in `run_test/RESULTS/3d/PC/`,
  references in `output/test16/`.
- Planetary coupled setups (e.g. Mars) use CON-level commands in `PARAM.in`
  (`#PLANET`, `#ROTATION`, `#STOP`, …); standalone-only commands
  (`#TIMEACCURATE`, `#SAVERESTART`, `#IDEALAXES`, …) are rejected inside
  `BEGIN_COMP GM`.
