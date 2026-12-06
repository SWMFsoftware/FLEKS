# Resampling Weight-Guard, `#VACUUM`, and Adaptive CFL Tests (`tests/resample_cfl`)

Regression tests for:

1. **`PARAM.in` (`resample_cfl`)**: Full-PIC `#BODY` + `#BODYRESERVOIR` (`n = 2 /cc`,
   `T = 1e5 K`) with `#UNIFORMSTATE` below `#VACUUM = 0.05 /cc`, `#RESAMPLING`, `open`
   `x-`/`x+` particle boundaries at `x = ±4.0`, and default `dtMode = auto` (physics-based
   adaptive `dt`). Verifies:
   - Cycle 1 starts with an empty sub-vacuum grid with finite positive `dt`, and
     `#BODYRESERVOIR` populates `n = 2 /cc > #VACUUM` while masking sub-vacuum halo nodes
     in `max(uth_e)` diagnostics.
   - `ParticleBC::open` injects zero dust mass (`mIn_xm_S1 == mIn_xp_S1 == 0`) on
     evacuated `< #VACUUM` boundary faces.
   - Electron particle weights in `PC/restartOUT/FLEKS1_particles1` stay bounded.

2. **`PARAM.in.accurate_merge` (`resample_cfl_accurate_merge`)**: 1D full-PIC
   reflecting-wall compression run (`#RESAMPLING`, `fastMerge = F`) that triggers
   `Pts::merge_particles_accurate` and verifies from restart weights that merging
   occurred (`max(|q|) > 1.05 * median(|q|)` for ions) while surviving ion and
   electron weights remain tightly bounded (`min(|q|) / median(|q|) > 1e-2`).

3. **`PARAM.in.legacy_vacuum` (`resample_cfl_legacy_vacuum`)**: Same `#BODY` +
   `#BODYRESERVOIR` + sub-vacuum `#UNIFORMSTATE` + `open` boundary setup with
   `dtMode = legacy`. Verifies Cycle 1 empty-grid fallback (`dt = cfl * dx / c_sim`),
   `#VACUUM` filtering + `#BODY` masking in `calc_max_thermal_velocity()`, upward
   `dtGrowthMax = 1.10` smoothing (`dt` ramps > `2x`), zero open-BC dust influx, and
   bounded electron weights.

4. **`PARAM.in.hybrid_vacuum` (`resample_cfl_hybrid_vacuum`)**: Hybrid-PIC `#BODY` +
   `#BODYRESERVOIR` (`n = 2 /cc`, `T = 1e5 K`) with `#UNIFORMSTATE` below
   `#VACUUM = 0.05 /cc` (`T = 5e7 K`), verifying `#VACUUM` floor filtering, `#BODY`
   active-node masking, empty-grid Cycle 1 fallback, and `1.10x` upward `dt` growth
   smoothing in `calc_hybrid_dt_and_subcycle()`.
