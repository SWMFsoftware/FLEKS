# Semi-Implicit AMR Inflow + Div(E) + Co-Moving Boundary Tests (`tests/amr_dive_inflow`)

Regression suite for semi-implicit PIC AMR boundary, `div(E)`, `#BODY`, and
co-moving frame synchronization when `#PRESPLITTING`, `#RESAMPLING`, `#DIVE`,
and `#COMOVING` are active together:

1. **Inflow face `target_PPC` injection scaling (`src/ParticlesBC.cpp`)**:
   Injects inflow particles using per-cell `target_PPC(0)` (64 PPC inside the
   2-cell pre-splitting collar when base PPC is 8) with matching macroparticle
   weights so the inflow boundary does not drain or inject overweight particles.
2. **Unified `div(E)` boundary, body, & coarse-fine stencil guard (`include/GridUtility.h`, `src/ParticlesMover.cpp`, `src/ParticlesMoments.cpp`, `src/PicDivE.cpp`, `src/AmrexLinearSolver.cpp`)**:
   - Keeps `L0` physical `is_lev_edge` cells active in `div(E)` cleaning on
     non-coupled boundaries while preserving `is_lev_edge` skipping on
     MHD-coupled (`FieldBC::coupled` / `ParticleBC::coupled`) boundaries.
   - Applies a symmetric `0.25 * dx` proximity margin in
     `skip_particle_for_dive_cleaning()` on both the coarse
     (`is_refined_neighbour`) and fine (`iLev > 0` non-domain `is_lev_edge`)
     sides of interior coarse-fine interfaces, matching the mass-matrix assembly
     in `sum_to_center_amr()` and `divE_correct_position()`.
   - Pre-shift dual-cell guarding skips only `bit::is_domain_boundary` cells
     (when `iLev == 0 || !bc.has(ParticleBC::coupled)`), keeping interior
     coarse-fine edges and `#BODY`-adjacent cells active with a post-shift
     revert whenever a shift would cross into domain/level ghost cells or
     inside `#BODY`.
   - Unconditionally refreshes `AmrexDivESolver::ensure_mask()` contents so
     dynamic regrids on `iLev + 1` update `bit::is_refined` masking on `iLev`.
3. **Startup / regrid clearance warning (`src/Pic.cpp`)**:
   Emits `WARNING [Pic::SetTargetPPC]` when `L1` is placed fewer than 4 `L0`
   cells from a `ParticleBC::inflow` domain face (exercised by `PARAM.in` with
   2 `L0` cells, and clean in `PARAM.in.comoving_b0` with 4 `L0` cells).
4. **Co-moving frame `uBg`/`eBg` AMR sync & intrinsic `B0` (`src/Pic.cpp`)**:
   Pre-fills covered coarse `uBg` before smoothing, refreshes coarse-fine ghosts
   between `smooth_multifab` passes, restricts smoothed `uBg`/`eBg`
   fine-to-coarse onto covered coarse nodes (`bit::is_refined`), includes
   intrinsic `nodeB0` in `eBg = -uBg x (B1 + B0)` consistently with the
   particle mass matrix, and syncs coarse-fine ghosts without overwriting
   fine-interface midpoint `eBg`.
5. **`#PRESPLITTING` CoM-preserving symmetric dyadic subcell spread (`src/ParticlesResample.cpp`)**:
   In `amr_dive_inflow.full`, saves a final-step restart (`#SAVERESTART`) and
   bins `Level_1` particle positions from `PC/restartOUT/FLEKS1_particles{0,1}`
   onto the true 3D L1 grid (`x in [0.25, 1.0)`, `y, z in [-0.875, 0.875)`,
   `dx = 0.125`, 1,176 cells) to guard against cell starvation (`min >= 2`,
   `empty <= 2%`, `mean >= 6.0`) and clumping (`cv < 0.55`). Keeps a separate
   nodal `z=0` check on interpolated `ppcS0/S1` and density (`std < 0.45`).

## Variants

- **`PARAM.in` (`amr_dive_inflow.full`)**:
  - Domain `x in [-2.0, 1.5]`, `y, z in [-2.0, 2.0]` (`14 x 16 x 16`, `dx_0 = 0.25`,
    `y, z` periodic), `L1` `[-1.0, 1.0]^3` (only `2` `L0` cells upstream of `L1`),
    uniform field-aligned `B = (-2, 0, 0) nT`, `80` steps (`TimeMax = 8.0`).
- **`PARAM.in.comoving_b0` (`amr_dive_inflow.comoving_b0`)**:
  - Non-periodic 3D domain `[-2.0, 2.0]^3` (`16^3`, `dx_0 = 0.25`), `L1`
    `[-1.0, 1.0]^3` (`4` `L0` cells upstream of `L1`), `ambipolar`/`linetied`
    spherical `#BODY` (`r = 0.45`), `#DIPOLE` `30 nT`, solar wind `n = 2 /cc`,
    `u = (-300, 0, 0) km/s`, `By = 1.5 nT` (`Ez = +450 uV/m`), `50` steps
    (`TimeMax = 5.0`).
- **`PARAM.in.comoving_b0_single` (`amr_dive_inflow.comoving_b0_single`)**:
  - Same setup as `comoving_b0` with `#DIVE` `useSingleSolve = T`.
- **`PARAM.in.comoving_b0_implicit1` (`amr_dive_inflow.comoving_b0_implicit1`)**:
  - `#FIELDSOLVER implicit1` (`theta = 0.5`), `#CMAXE -1.0`, `#UPWINDB` `curl`
    with `fixedUpwindVel = 0.0`, `#DIVE` `useSingleSolve = T`, `#DIVB`
    `alwaysComputeDivB = T`, `#DIPOLE 0.0` (so `div(B)` is tested strictly to
    machine zero without the coarse 3.6-cell dipole truncation ring), and
    `TimeMax = 10.0` (`100` steps) so the evacuated wake behind `#BODY` sweeps
    across the nightside `L0/L1` refinement boundary at `x = -1.0`.
  - Validates machine-zero `|divB| * h / |B| < 1e-10`, genuine wake evacuation
    (`min(ne) < 0.1 /cc`), bounded nightside `L0/L1` seam `|B1|` and `|divBc|`,
    and clean dayside body-adjacent `|Ex|` on both `z=0` and `y=0`.

- **`PARAM.in.hybrid_presplit` (`amr_dive_inflow.hybrid_presplit`)**:
  - 3D 2-level hybrid AMR Mars Parker-spiral test (`L0`: `16 x 8 x 8` on
    `x in [-2, 6], y, z in [-2, 2]`, `dx_0 = 0.50 R_M`; `L1`:
    `[-1, 3] x [-1, 1]^2`, `dx_1 = 0.25 R_M`, `27` PPC, `#PRESPLITTING T`,
    `maxWeightRatio = 9.0`, `TimeMax = 25.0 s`).
  - Validates absence of `y=0` L1 coarse-face stripes (`|face - mid| < 0.45`),
    `z=0` equatorial density bias (`mean in [3.70, 4.30]`), L0 outer-collar
    face pile-up (`< 0.06`), and collar over-splitting (`z=0` collar PPC in
    `[190, 240]`, L0 inner collar `[3.0, 3.5)` `ppc in [190, 245]` and
    `frac_0.5x < 0.25`).

## Running

```bash
python3 tests/validate_tests.py --test=amr_dive_inflow -n 4 --omp-threads 2 -v
```
