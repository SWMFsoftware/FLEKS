# Inner-Boundary Volume Plasma Reservoir Test (`#BODYRESERVOIR`)

## Description

Tests the finite-thickness, density-floor inner-boundary plasma reservoir
(`#BODYRESERVOIR`) in full PIC (`solveEM T`, `useHybridPIC F`, `m_i/m_e = 25`):

* `PARAM.in`: Spherical `#BODY` (`R = 1.5`) with `#BODYBOUNDARY ambipolar linetied`
  in near-vacuum (`B = 0`), replenished over `[1.5, 2.1]` to `nFloor = 2.0 /cc`
  at `T = 1000 K` with `#RESAMPLING T`. Verifies refill to `nFloor`, empty
  interior (`r < R`), injection self-regulation once filled, exact species
  charge neutrality, and bounded macroparticle count.
* `PARAM.in.dipole`: Magnetized 2D `line2d` dipole (`B_eq = -120 nT`,
  `R_body = 2.5`) with `#BODYBOUNDARY ambipolar linetied`, adaptive CFL
  (`cfl = 0.3`), `#RESAMPLING T`, and `#BODYRESERVOIR` over `[2.5, 3.2]`
  (`nFloor = 2.0 /cc`). Verifies equatorial closed field lines remain
  populated (no shadow cavity depletion) and electron thermal/RMS speeds stay
  well below `c`.
