# FLEKS Tests

This directory contains standalone tests for the FLEKS (Flexible Exascale Kinetic
Simulator) particle-in-cell (PIC) solver, independent of SWMF coupling.

## Directory Structure

Standalone families are organized under `tests/<group>/<family>/` (with `tests/particle_tracker/` and `tests/performance/` at top level). Each family contains a `test.toml` manifest, `PARAM.in*` decks, a `README.md`, reviewed two-line final-state references under `reference/*.ref`, and an optional `validate.py`.

Test framework and utilities:

- `tests/validate_tests.py` — main standalone test runner CLI.
- `tests/scripts/` — runner modules (`build.py`, `selection.py`, `execute.py`, `logs.py`, `report.py`), shared validator helpers (`hybrid.py`, `validators.py`, `run_dir.py`, `repo.py`), and standalone benchmark, profiling, and convergence utilities (`validate_performance.py`, `capture_memory.py`, `compare_memory.py`, `profiler.py`, `order_convergence.py`).
- `tests/runner_tests/` — unit and integration tests for the test framework itself (`python3 -m unittest discover -s tests/runner_tests -v`).

| Group | Family | Dir | Decks | Dim | Readme |
| :--- | :--- | :--- | ---: | :--- | :--- |
| amr | `amr_divb` | `amr/amr_divb/` | 7 | 3d | [README](amr/amr_divb/README.md) |
| amr | `amr_dive_inflow` | `amr/amr_dive_inflow/` | 2 | 3d | [README](amr/amr_dive_inflow/README.md) |
| amr | `amr_equilibrium` | `amr/amr_equilibrium/` | 4 | 2d/3d | [README](amr/amr_equilibrium/README.md) |
| amr | `constantppv` | `amr/constantppv/` | 1 | 3d | [README](amr/constantppv/README.md) |
| amr | `dynamic_amr` | `amr/dynamic_amr/` | 1 | 2d/3d | [README](amr/dynamic_amr/README.md) |
| amr | `wave_amr_3d` | `amr/wave_amr_3d/` | 2 | 3d | [README](amr/wave_amr_3d/README.md) |
| applications | `reconnection` | `applications/reconnection/` | 9 | 2d/3d | [README](applications/reconnection/README.md) |
| applications | `reconnection_amr` | `applications/reconnection_amr/` | 6 | 2d/3d | [README](applications/reconnection_amr/README.md) |
| applications | `shock` | `applications/shock/` | 6 | 2d/3d | [README](applications/shock/README.md) |
| basic | `adaptive_dt` | `basic/adaptive_dt/` | 2 | 2d/3d | [README](basic/adaptive_dt/README.md) |
| basic | `freestream` | `basic/freestream/` | 5 | 2d/3d | [README](basic/freestream/README.md) |
| basic | `moment_fluid` | `basic/moment_fluid/` | 24 | 2d/3d | [README](basic/moment_fluid/README.md) |
| basic | `resample_cfl` | `basic/resample_cfl/` | 4 | 2d/3d | [README](basic/resample_cfl/README.md) |
| basic | `restart` | `basic/restart/` | 8 | 2d/3d | [README](basic/restart/README.md) |
| basic | `singlecell` | `basic/singlecell/` | 1 | 2d/3d | [README](basic/singlecell/README.md) |
| basic | `zerocurrent` | `basic/zerocurrent/` | 1 | 2d/3d | [README](basic/zerocurrent/README.md) |
| boundary | `bc_absorb` | `boundary/bc_absorb/` | 4 | 2d/3d | [README](boundary/bc_absorb/README.md) |
| boundary | `bc_discontinuity` | `boundary/bc_discontinuity/` | 2 | 2d/3d | [README](boundary/bc_discontinuity/README.md) |
| boundary | `bc_inflow` | `boundary/bc_inflow/` | 1 | 2d/3d | [README](boundary/bc_inflow/README.md) |
| boundary | `bc_outflow` | `boundary/bc_outflow/` | 1 | 2d/3d | [README](boundary/bc_outflow/README.md) |
| boundary | `bc_reflecting` | `boundary/bc_reflecting/` | 6 | 2d/3d | [README](boundary/bc_reflecting/README.md) |
| boundary | `bc_wave` | `boundary/bc_wave/` | 9 | 2d/3d | [README](boundary/bc_wave/README.md) |
| boundary | `openboundary` | `boundary/openboundary/` | 2 | 2d | [README](boundary/openboundary/README.md) |
| hybrid | `electron_pressure` | `hybrid/electron_pressure/` | 14 | 2d/3d | [README](hybrid/electron_pressure/README.md) |
| hybrid | `hybrid_upwind` | `hybrid/hybrid_upwind/` | 7 | 2d/3d | [README](hybrid/hybrid_upwind/README.md) |
| hybrid | `hyper_resistivity` | `hybrid/hyper_resistivity/` | 2 | 2d/3d | [README](hybrid/hyper_resistivity/README.md) |
| instability | `beam` | `instability/beam/` | 5 | 2d/3d | [README](instability/beam/README.md) |
| instability | `counterstream` | `instability/counterstream/` | 1 | 2d/3d | [README](instability/counterstream/README.md) |
| instability | `pcai` | `instability/pcai/` | 1 | 2d/3d | [README](instability/pcai/README.md) |
| particle_tracker | `particle_tracker` | `particle_tracker/` | 4 | 3d | [README](particle_tracker/README.md) |
| planetary | `body` | `planetary/body/` | 13 | 2d | [README](planetary/body/README.md) |
| planetary | `body_rarefaction` | `planetary/body_rarefaction/` | 4 | 2d | [README](planetary/body_rarefaction/README.md) |
| planetary | `bodyreservoir` | `planetary/bodyreservoir/` | 2 | 2d/3d | [README](planetary/bodyreservoir/README.md) |
| planetary | `coil_field` | `planetary/coil_field/` | 5 | 2d/3d | [README](planetary/coil_field/README.md) |
| planetary | `intrinsic_field` | `planetary/intrinsic_field/` | 8 | 2d/3d | [README](planetary/intrinsic_field/README.md) |
| planetary | `ionosphereemission` | `planetary/ionosphereemission/` | 2 | 3d | [README](planetary/ionosphereemission/README.md) |
| planetary | `mi` | `planetary/mi/` | 1 | 3d | [README](planetary/mi/README.md) |
| sources | `exosphere` | `sources/exosphere/` | 7 | 3d | [README](sources/exosphere/README.md) |
| sources | `reactions` | `sources/reactions/` | 9 | 3d | [README](sources/reactions/README.md) |
| waves | `iaw` | `waves/iaw/` | 2 | 2d/3d | [README](waves/iaw/README.md) |
| waves | `langmuir` | `waves/langmuir/` | 6 | 2d/3d | [README](waves/langmuir/README.md) |
| waves | `lightwave` | `waves/lightwave/` | 2 | 3d | [README](waves/lightwave/README.md) |
| waves | `whistler` | `waves/whistler/` | 11 | 2d/3d | [README](waves/whistler/README.md) |
| performance | `performance` | `performance/` | 5 | 3d | — (see `scripts/validate_performance.py`) |

### Ionization Parameter Commands

Each ionization process is enabled via a dedicated command in PARAM.in:

- **`#PHOTOIONIZATION`**: per-component unattenuated rates [s^-1]. The
  production rate is `n_i(r) * nu0_i * A(r)`, where the attenuation `A(r)` is
  the `#SHADOWCYLINDER` mask (0 inside the cylinder, 1 outside) by default, or
  `exp(-tau/mu)` when `#OPTICALDEPTH` is used. The `nu0` values follow the
  BATSRUS `ModUserMars` `Rate_I` convention.
- **`#ELECTRONIMPACT`**: Voronov 1997 formula: `sigmav(T) = A*(T/EI)^K / [X+(T/EI)] * exp(-EI/T)` [cm^3/s], parameters per component
- **`#CHARGEEXCHANGE`**: constant cross-section: `sigmav(u) = sigmaCX * |u_i|` [cm^3/s], cross-section matrix `sigmaCX(neutral, ion)` [cm^2]; each neutral component exchanges with all ion species and the frequency is summed over ions
- **`#SHADOWCYLINDER`** / **`#OPTICALDEPTH`**: two mutually exclusive EUV
  attenuation models (FLEKS aborts if both are present). `#OPTICALDEPTH`
  implements the BATSRUS optical-depth model `exp(-tau/mu)` with
  `tau = sum_c n_c * sigma_c * H_c`, optionally with the curved-atmosphere
  Chapman function

### Units in the ionization decks

The two length conventions coexist and must not be mixed:

- **grid** — `#GEOMETRY` (and any other grid-oriented command such as
  `#REGION`) is in *code units*, i.e. multiples of `#NORMALIZATION lNormSI`
  metres. Standalone, the numbers are used verbatim as AMReX coordinates.
- **physics input** — `#PLANETRADIUS`, `#EXOSPHERE` (`n0`, `H0`, `T0`),
  `#PHOTOIONIZATION`, `#ELECTRONIMPACT`, `#CHARGEEXCHANGE`,
  `#SHADOWCYLINDER` and `#OPTICALDEPTH` are all **SI**.
  `UserSource` converts the code-unit cell position to metres (`No2SiL`) before
  it evaluates the neutral profile or the shadow/optical-depth geometry.

This is also what a GM-coupled run looks like: there `No2SiL` is the length
of one GM length unit (one planetary radius), so the deck of a coupled run and
the deck of a standalone run describe the same setup as long as each keeps to
its own convention. A validator must therefore use the plot unit of the
`PLANETARY` output, namely one `#PLANETRADIUS` radius, to turn plot coordinates
back into metres.

## Architecture

Ionization parameters are stored in `SourceInterface` and read by `UserSource::read_param()` in `userfiles/ExoSource.h`. The Domain routes specific commands to the source object rather than to `FluidInterface`. This keeps the MHD coupling layer uncluttered by ionization-specific data.

## Hybrid Dissipation Coverage

The hybrid solver damps grid-scale noise with the upwind dissipation of
`#HYBRIDUPWIND`, on by default (MC limiter with the grid-scale sensor
`upwindSensorFloor = 0.1`). Two alternatives remain: plain MC upwind
(`upwindSensorFloor = 1`) and grid-mode `#HYPERRESISTIVITY` (with
`#HYBRIDUPWIND F`). Rather than repeating every hybrid deck three times, each
scheme has exact operator tests plus a few stability guards chosen for the
failure they catch, and every other hybrid deck runs the default:

| Role | Default (MC + sensor) | Plain MC | Hyper-resistivity |
|---|---|---|---|
| Operator, exact | `hybrid_upwind.sensor_long`, `.sensor_grid`, `.whistler_sensor` | `hybrid_upwind` (upwind1), `.mc`, `.divb`, `.whistler` | `hyper_resistivity`, `.region` |
| Grid-scale instability (24 s) | `whistler.rk4` | `whistler.rk4_mc` | `whistler.rk4_hyper` |
| Discontinuity | `shock.hybrid`, `shock.hybrid_2d` | | `shock.hybrid_2d_hyper` |
| Obstacle | `body.hybrid_conducting` (`_insulating`, `_reflect`) | `body.hybrid_linetied_mc` | `body.hybrid_linetied` (expensive) |
| Reconnection, AMR | Fadeev, GEM, force-free, `reconnection_amr` GEM / lobe / force-free, `wave_amr_3d` | | `reconnection_amr.hybrid` |

Decks that isolate other physics may turn the default off; only
`bc_reflecting.hybrid.particles` does (on 8 cells the dissipation drains the
streaming ions' energy through the field noise). Frozen-plasma decks without
particles are unaffected, since the term acts only where the density is
positive.

## Building the Test Executable

### 3D AMReX build (default)

Most standalone tests run with a **single FLEKS executable** built with the
Exosphere user source (`-u=Exo`, needed by the ionization tests) and two grid
levels (`-lev=2`, needed by the AMR tests).  This is the default build and links
the **3D** AMReX library:

```bash
cd PC/FLEKS            # (or the FLEKS root)
./Config.pl -lev=2 -u=Exo
make -j4
```

### 2D AMReX build

The suite can also be built against the **true-2D AMReX library**
(`AMReX_SPACEDIM = 2`):

```bash
cd PC/FLEKS            # (or the FLEKS root)
./Config.pl -amrex2d -lev=2 -u=Exo
make -j4
```

The runner auto-detects the built AMReX dimension and skips any test that needs
the other one (e.g. the true-3D `lightwave` and the source-term /
hyper-resistivity tests under a 2D build).  Use `-amrex3d` to switch back to the
default 3D build.

## Running the Tests

### Standard Test Suite

A unified Python runner is provided to dynamically discover, run, and validate
the standalone tests:

```bash
# Run all tests in serial mode (no MPI):
python3 tests/validate_tests.py

# Run a single test or a comma-separated list of tests/variants:
python3 tests/validate_tests.py --test=beam
python3 tests/validate_tests.py --test beam
python3 tests/validate_tests.py --test=constantppv,wave_amr_3d.hybrid,dynamic_amr

# Run all families in a logical group:
python3 tests/validate_tests.py --group=basic

# Run a named suite (regression, verification, benchmark, all):
python3 tests/validate_tests.py -n 2 -j 2 --suite regression --require-log-ref
python3 tests/validate_tests.py -n 2 -j 2 --suite all --require-log-ref

# Inspect suite selection or validate all test.toml manifests and .ref files:
python3 tests/validate_tests.py --list --suite regression
python3 tests/validate_tests.py --check-catalog

# Generate or skip .ref log baselines (use --strict in CI when skipping .ref):
python3 tests/validate_tests.py -n 2 --test=singlecell --update-log-ref
python3 tests/validate_tests.py -n 2 --omp-threads 2 --strict --no-log-ref

# Run with N MPI processes:
python3 tests/validate_tests.py -n 2
python3 tests/validate_tests.py --nprocs 2

# Run with OpenMP threads (single-rank or mixed MPI+OpenMP):
python3 tests/validate_tests.py --omp-threads 4
python3 tests/validate_tests.py -n 2 --omp-threads 2

# Run tests concurrently across worker processes (-j / --jobs):
python3 tests/validate_tests.py -j 4             # 4 concurrent test workers (serial tests)
python3 tests/validate_tests.py -n 2 -j 2        # 2 concurrent tests, each with 2 MPI ranks (4 cores total)
python3 tests/validate_tests.py -n 2 -j auto     # auto-detect core count: max(1, cpu_count // nprocs)

# Partition tests across shards (e.g. for CI jobs):
python3 tests/validate_tests.py --shard 1/2      # run shard 1 of 2
python3 tests/validate_tests.py --shard 2/2      # run shard 2 of 2

# Output markdown results with custom path / heading:
python3 tests/validate_tests.py --summary-file my_summary.md --summary-title "My Test Run"

# Show detailed per-check diagnostics (energy numbers, ratios, etc.):
python3 tests/validate_tests.py --verbose
python3 tests/validate_tests.py -v

# Run unit and integration tests for the test framework itself:
python3 -m unittest discover -s tests/runner_tests -v
```

The runner itself needs only the Python standard library. Some validators
(e.g. `reconnection`, `reconnection_amr`, `langmuir`, `amr_equilibrium`,
`wave_amr_3d`, and the expensive `beam.instability` and `iaw.landau`) also need
`numpy`; in default local runs without `numpy`, those tests are reported as
SKIPPED ("needs the Python package 'numpy'") and the rest run normally. Under
strict mode (`--strict`, or implicitly with `--require-log-ref` /
`--update-log-ref`), missing Python dependencies, unexpected skips, or zero
executed tests fail the run instead of being skipped. The CI installs `numpy`
and runs in strict mode, so every test is validated.

When `-n 1` (or the flag is omitted), the executable is invoked directly as
`./FLEKS.exe` without `mpirun`. When `-n N` with `N > 1`, it uses
`mpirun -n N ./FLEKS.exe` (or `mpirun --bind-to none -n N` when
`--omp-threads > 1` so OpenMP threads are not pinned to one core).

The `--test NAME` (or `--test=NAME`) option selects a single test family from
the available families (`beam`, `singlecell`, `whistler`, `exosphere`,
`reactions`, ...), or a specific variant such as `--test=reconnection.forcefree`.
If the given name does not match any test, the script exits with an error listing
the available tests. When the flag is omitted, all standard tests are run (the default behavior).
The flag may be combined with `-n`/`--nprocs`.

When a test directory contains multiple `PARAM.in.<variant>` files, the runner can execute
each variant (e.g. `PARAM.in.hybrid`, `PARAM.in.forcefree`). Certain long-running or research
tests are designated as expensive and excluded from the default quick test run: all
`reconnection` variants except the force-free ones (`forcefree_pic`, `forcefree_hybrid`), plus
`beam.instability` and `iaw.landau`. They can be executed specifically via:
```bash
# Run a specific variant directly:
python3 tests/validate_tests.py --test=reconnection.gem_pic
python3 tests/validate_tests.py --test=beam.instability
python3 tests/validate_tests.py --test=iaw.landau

# Or include all expensive tests in the full suite:
python3 tests/validate_tests.py --include-expensive
# (or python3 tests/validate_tests.py --all)
```

### Performance Benchmark

```bash
# Absolute targets (a quick local check):
python3 tests/scripts/validate_performance.py

# Against a reference build on the same machine (what the CI does):
python3 tests/scripts/validate_performance.py --exe bin/FLEKS.exe \
    --base-exe /path/to/FLEKS_master.exe --base-decks /path/to/master/tests/performance
```

The script benchmarks the full-PIC beam test (`performance/PARAM.in`), the
hybrid-PIC whistler test (`performance/PARAM.in.hybrid`), the particle tracker
test (`performance/PARAM.in.pt`), the 2D reconnection test
(`performance/PARAM.in.reconnection2d`), and—when built with `./Config.pl -mi`—the
3D hybrid MI coupling test (`performance/PARAM.in.mi`) on 1 and 2 processes,
and writes the results to `tests/performance_summary.md`. When the candidate
binary is built with `./Config.pl -openmp`, it also benchmarks `1 MPI x 2 OpenMP`
threads (`--omp-threads 2`, disabled with `--omp-threads 1` or automatically
skipped for non-OpenMP builds). Non-`-mi` binaries automatically skip `--suite mi`
when running `--suite all`.

Absolute timings are not comparable across GitHub runners, whose hardware
differs by up to a factor of two between jobs. The CI therefore builds the
merge base as well, runs both executables in the same job, alternating run by
run, each on the decks of its own commit (`--base-decks`), and fails a metric
only if the PR is more than `--tolerance` (default 15 %) slower than the base.
Without `--base-exe` the script compares with the absolute targets in
`BASELINES`, which describe the slowest runner class.

### Memory Regression (master vs PR)

Every standalone run already reports memory, so no new instrumentation is
needed: the AMReX TinyProfiler report gives the allocation count and peak bytes
per `BL_PROFILE` region, and the FLEKS load-balance report gives process RSS.
Two scripts capture and compare them — timings are not compared:

```bash
python3 tests/scripts/capture_memory.py --out mine.json                # step 1: your tree
python3 tests/scripts/capture_memory.py --out base.json --ref master   # step 1: reference
python3 tests/scripts/compare_memory.py base.json mine.json            # step 2: compare
```

`compare_memory.py` prints a table and exits non-zero on a regression. Run
either script with `--help` for the options; the ones worth knowing are
`capture_memory.py --list` (which decks are captured — `beam.implicit`,
`performance.hybrid`, `reconnection.fadeev_pic`, `shock.implicit` and 2-rank
`beam.implicit`, ~25 s in total), `--timeout` (per-test wall-clock limit, 900 s by default: a deck that
diverges into an endless loop is killed and recorded as an error instead of
hanging the job), and `--verify`, which reports how reproducible memory is on
your machine and is what `--rss-tol` should be tuned from. The report
identifies the exact baseline and candidate commits, includes absolute and
relative changes, and warns if both profiles come from the same commit.

Arena counts and peak bytes are exact integers across runs, so any increase
fails (0 tolerance). RSS drifts naturally between runs due to OS page
allocation and allocator fragmentation, so it gets a tolerance (`--rss-tol`,
default 2 MB). An RSS increase above `--rss-tol` is treated as a warning unless
it is accompanied by arena allocation growth or exceeds a wider failure
margin (`--rss-fail-tol`, default 10 MB).

CI runs both steps on the same runner and comments on the PR:
`.github/workflows/memory_test.yml`.

Two notes:

* Do **not** enable `#MEMORY` to obtain the RSS series — it is not a reporting
  switch. Every `dnMemory` cycles it also calls `Pic::free_memory()`, which runs
  `CArena::freeUnused()`, `ShrinkToFit()` on every particle container and
  `malloc_trim(0)`, perturbing exactly what is being measured. The report is
  printed anyway whenever `doReport` is set.
* The arena profiler only sees `MultiFab`/`FArrayBox`/particle-tile traffic. RSS
  covers the rest (`std::vector`, `new`) but cannot attribute it to a function.

To inspect a single run report outside the regression workflow:

```bash
python3 tests/scripts/profiler.py prof.txt --top 10          # timing + arena memory
python3 tests/scripts/profiler.py run.log --load-balance     # RSS series
```

### PARAM Validity Check (CI)

The `param-check` job of `.github/workflows/standalone_test.yml` checks the
test decks against `PARAM.XML` with `SWMF/share/Scripts/CheckParam.pl` in
standalone mode:

```bash
# From the FLEKS root of an SWMF tree (the ../.. path is the SWMF share/):
../../share/Scripts/CheckParam.pl -S -p=double -s=nDim:3 -x=PARAM.XML \
    tests/<group>/<family>/PARAM.in
```

`CheckParam.pl` is *positional*: every documented parameter of a command that
the deck uses needs its own line, in the order given by `PARAM.XML`, even when
the value equals the documented default. That is how the SWMF `Param/PARAM.in*`
decks are written, but most standalone FLEKS decks leave defaulted parameters
out, so they cannot be checked as they stand. The CI job therefore validates a
curated list (`PARAM_FILES` in the workflow); decks are added to it as they are
put into `CheckParam.pl` form.

Two things to know when extending the list:

* `-s=nDim:3` feeds `$_Value{nDim}`, which drives the per-dimension `<for>`
  loops of `PARAM.XML` (`#FIELDBOXBOUNDARY`, `#PARTICLEBOXBOUNDARY`, ...). The
  dimension must match the number of entries the deck writes, which is three
  even for the 1D decks.
* A command owns exactly the lines of its own parameters, so nothing may follow
  them except a blank line: `#DESCRIPTION` takes one line, hence multi-line
  descriptions need a blank line after the first one (the rest of the prose is
  outside the command and ignored by the checker). Likewise for the described
  values of any other command.

The step fails only on reported errors, not on the exit status: `param_error()`
sets the status even while its message is suppressed, which happens for every
multi-part `strings` parameter, e.g. the `plotString` of `#SAVEPLOT`. SWMF's
`Scripts/TestParam.pl` judges `CheckParam.pl` by its output too.

## Suites, Dimension Splitting, Capping, and `.ref` Baselines

### Named suites

| Suite | Selection | Checks | Typical trigger |
| :--- | :--- | :--- | :--- |
| `default` (no `--suite`) | All non-benchmark cases compatible with active build, uncapped | Physics validators + optional `.ref` checks | Local dev |
| `regression` | `--split-by-dim` (1-cell decks on 2D, 3D decks + `smoke_3d` on 3D); slow cases capped at 50 steps (`max_steps`) | Mandatory `.ref` comparison (`--require-log-ref`); uncapped cases keep full physics validators | PR CI |
| `verification` | All compatible non-benchmark cases at full length | Full physics validators + full-length `.ref` | Local / manual |
| `benchmark` | Long research benchmarks at full length | Reviewed `.ref` + physics validators | Nightly / manual |
| `all` | Union of `verification` and `benchmark` at full length | Full-length checks + `.ref` | Nightly CI |

### Reviewing `.ref` diffs and diagnosing numerical differences

- Each `reference/*.ref` file has **exactly two lines**: the native diagnostic log header and the final nonblank row (verified against the driver's `FLEKS_FINAL_STATE` cycle and time).
- Default comparison tolerances are `rtol = 1e-6`, `atol = 1e-12` (with category scale floors computed from reference values only for energies, face fluxes, body charges, and PT momenta), and exact integer matching (`count_atol = 0`) for `nStep` and particle/body counts.
- On failure, the runner prints the exact case, dimension, profile, stream, column, expected value, actual value, error, and limit. Only relax per-case tolerances (`rtol`, `atol`, `col_atol`, `col_rtol`, `count_atol`, `count_rtol` in `test.toml`) after investigating the physical/numerical cause across platforms.

## Adding a New Test

### 1. Choose location and files

- **Adding a variant to an existing family:** add `PARAM.in.<variant>` inside `tests/<group>/<family>/` and add a `[cases.<variant>]` entry to its `test.toml`.
- **Creating a new family:** create `tests/<group>/<family>/` under one of the 10 valid groups (`basic`, `waves`, `instability`, `hybrid`, `amr`, `boundary`, `sources`, `planetary`, `particle_tracker`, `applications`) containing:
  - `PARAM.in` (maps to variant token `full`) and/or `PARAM.in.<variant>` decks,
  - `test.toml` manifest,
  - `README.md` describing the physics setup and expected behavior,
  - `reference/*.ref` baselines (generated by the runner in step 5),
  - `validate.py` (optional; see step 3).

### 2. Declare the family and cases in `test.toml`

Every deck in the directory must have a matching `[cases.<variant>]` entry. Family-level keys act as defaults and can be overridden per case:

```toml
group = "waves"          # required; one of the 10 valid groups
dim = "both"             # "2d", "3d", or "both" (default: "both")
requires = []            # optional build features: "amr", "exo", "mi"

[cases.full]
description = "Short summary of what PARAM.in tests"

[cases.hybrid]
description = "Hybrid variant (PARAM.in.hybrid)"
slow = true              # cap at max_steps (default 50) in --suite regression
max_steps = 50           # optional cap override
smoke_3d = false         # set true to also run a 2D-home case in 3D PR regression
```

Other supported case/family keys: `exclude_dim` (`["2d"]` or `["3d"]`), `streams` (`["pic"]`, `["pt"]`, or both), `postproc` (`true`/`false`), `cap_eligible` (`true`/`false`), `benchmark` (`true` for long nightly-only decks), and tolerance overrides (`rtol`, `atol`, `col_atol`, `col_rtol`, `count_atol`, `count_rtol`).

Dimension-routing and capping guidelines:

- Build constraints (`dim`, `exclude_dim`, `requires`) are honored first; otherwise `nCellZ > 1` routes to 3D and `nCellZ == 1` routes to 2D in `--suite regression` (use `smoke_3d = true` for selected 2D-home cases that should also smoke-test 3D).
- Mark a non-benchmark deck `slow = true` only when full runtime exceeds ~5 s and first-session steps exceed `max_steps` (default `50`) without restart or multi-session dependencies.

### 3. Add physics checks in `validate.py` (optional)

Every case automatically gets strict two-line `.ref` log comparison. Add a `validate.py` in the family directory when you also want analytical, conservation, dispersion, or plot-file checks. The runner dynamically loads `validate.py` and invokes any of these optional hooks:

- `validate_log(pic_diags, test_name) -> (bool, str)` — checks parsed PIC log diagnostics (`pic_diags` is a list of row dicts such as `[{"time": 0.0, "cycle": 0, "Etot": ...}, ...]`, parsed by `tests.scripts.logs.read_pic_log`; `test_name` is the lowercase internal base name, e.g. `"singlecell"` for `PARAM.in` or `"whistler_rk4"` for `PARAM.in.rk4`).
- `validate_plot(test_name) -> (bool, str)` — checks postprocessed plot outputs in the active run directory.
- `PARTICLE_TOL` — optional dict of tolerances enabling built-in test-particle log checks.

Shared helpers live in `tests/scripts/`:

- `tests.scripts.run_dir` (`RUN_DIR`, `set_run_dir(...)`, `plot_files(...)`, `load_first_out(...)`, `load_last_out(...)`) for reading plot frames from the active worker run directory,
- `tests.scripts.hybrid` (`validate_hybrid`, wave/dispersion helpers),
- `tests.scripts.validators` (`validate_frozen_field`, `validate_hybrid_energy_bounded`, `validate_ionisation_source`),
- `tests.scripts.repo.find_repo_root` for locating the repository root without hardcoded parent depths.

Minimal example `validate.py`:

```python
from tests.scripts import run_dir as _run_dir


def validate_log(pic_diags, test_name):
    if not pic_diags:
        return False, f"{test_name}: empty PIC log"
    e0 = pic_diags[0]["Etot"]
    e1 = pic_diags[-1]["Etot"]
    if abs(e1 - e0) > 1e-2 * abs(e0):
        return False, f"{test_name}: energy drift {e0:.4e} -> {e1:.4e}"
    return True, "Passed"


def validate_plot(test_name):
    vidx, rows = _run_dir.load_last_out()
    if not rows or "BX" not in vidx:
        return False, f"{test_name}: missing final plot output"
    return True, "Passed"
```

### 4. Custom initial conditions (if needed)

Initial conditions are plug-ins selected by `#TESTCASE` through `ICRegistry` (`include/InitialCondition.h`, `src/ic/RegisterAll.cpp`):

- **Wave / sinusoidal setups need no C++:** use `#TESTCASE waveic` with a `#WAVEIC` block in `PARAM.in`.
- **Dedicated setups:** subclass `InitialCondition` in `src/ic/`, register it in `src/ic/RegisterAll.cpp`, and add the `.cpp` file to `src/Makefile`.

### 5. Generate `.ref` baselines and verify

Generate references on **2 MPI ranks** (the standard reference rank count) and verify both the run and catalogue:

```bash
# 1. Generate full-length .ref on the current build (e.g. 3D):
python3 tests/validate_tests.py -n 2 --test=<family>.<variant> --update-log-ref

# 2. If slow = true, also generate & parity-verify the capped regression .ref:
python3 tests/validate_tests.py -n 2 --suite regression --test=<family>.<variant> --update-log-ref

# 3. Verify strict .ref comparison passes:
python3 tests/validate_tests.py -n 2 --test=<family>.<variant> --require-log-ref

# 4. Validate manifests, decks, and reference completeness:
python3 tests/validate_tests.py --check-catalog
```

For `slow = true` cases, `--update-log-ref` with `--suite regression` automatically compares the capped final row against the matching cycle of an unmodified run before accepting the capped `.ref` (to change the cap length, edit `max_steps` in `test.toml` rather than passing `--max-slow-steps`).

Note: Default local runs (`python3 tests/validate_tests.py` on 1 MPI rank or with `OMP_NUM_THREADS > 1`) skip `.ref` comparison automatically because references are generated at `-n 2` with `OMP_NUM_THREADS=1`; pass `--require-log-ref` to force `.ref` comparison.

If the case supports 2D (`dim = "2d"` or `"both"`), also configure a 2D build (`./Config.pl -amrex2d -lev=2 -u=Exo && make -j4`) and repeat steps 1–4 so both 2D and 3D `.ref` baselines are present. Finally, if you added a new family, add a row to the Directory Structure table at the top of `tests/README.md`.

### Retiring a test case

Confirm a surviving test covers the same solver path, observable, and failure sensitivity; delete the deck, its `test.toml` entry, its `reference/*.ref` files, and any dead validator branches; then verify `python3 tests/validate_tests.py --check-catalog` passes.
