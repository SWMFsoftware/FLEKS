# Resampling Weight-Guard, `#VACUUM`, and `#CFLCONTROL` Tests (`tests/resample_cfl`)

Regression tests for:

1. **`PARAM.in` (`resample_cfl`)**: Full-PIC `#BODY` + `#BODYRESERVOIR` (`n = 2 /cc`,
   `T = 1e5 K`) with `#UNIFORMSTATE` below `#VACUUM = 0.05 /cc`, `#RESAMPLING`, `open`
   `x-`/`x+` particle boundaries at `x = ±4.0`, and `#CFLCONTROL`. Verifies:
   - Cycle 1 starts with an empty sub-vacuum grid without `DBL_MAX` overflow (`dt` bounded
     by `cfl * dx / c_sim`), then `#BODYRESERVOIR` populates `n = 2 /cc > #VACUUM` and `dt`
     ramps up smoothly under `dtGrowthMax = 1.10` while masking sub-vacuum halo nodes.
   - `ParticleBC::open` injects zero dust mass (`mIn_xm_S1 == mIn_xp_S1 == 0`) on
     evacuated `< #VACUUM` boundary faces.
   - Electron particle weights in `PC/restartOUT/FLEKS1_particles1` stay bounded.

2. **`PARAM.in.accurate_merge` (`resample_cfl_accurate_merge`)**: 1D full-PIC
   reflecting-wall compression run (`#RESAMPLING`, `fastMerge = F`) that actively calls
   `Pts::merge_particles_accurate` (`> 0` calls) and verifies surviving ion and electron
   macroparticle weights remain tightly bounded (`min(|q|) / median(|q|) > 1e-2`).

3. **`PARAM.in.fallback` (`resample_cfl_fallback`)**: Full-PIC uniform hot plasma
   (`T = 5e7 K`) where `cflDensityFloorRatio = 2.0` puts 100% of active nodes below
   `nFloor`, combined with `cflPercentile = 99.0` and `uMaxCap = 0.5`. Verifies the
   all-below-floor fallback keeps `dt` finite, positive, and locked to the `uMaxCap` limit.

4. **`PARAM.in.hybrid_cfl` (`resample_cfl_hybrid_cfl`)**: Hybrid-PIC run with
   `#CFLCONTROL` (`cflDensityFloorRatio = 0.01`, `dtGrowthMax = 1.15`, `uMaxCap = 2.0`),
   verifying the volume-weighted mean-density floor, active-node mask, and growth cap in
   `calc_hybrid_dt_and_subcycle()`.
