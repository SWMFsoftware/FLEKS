# Restart Regression Tests (`tests/restart/`)

Standalone checkpoint/restart regression tests verifying bitwise/round-off
trajectory continuity across all three FLEKS field solvers and the moment fluids.
The decks with electrons and ions start charge neutral (equal number densities):

| Variant | Input Deck | Field Solver | Key Exercised Restart State |
| :--- | :--- | :--- | :--- |
| Body Implicit (3D) | `PARAM.in.body_implicit` | `#FIELDSOLVER implicit` + `#BODY` (`ambipolar`, `linetied`) + `absorb` on `x-/x+` | Nodal `E`/`B`, cell-centered `B`, `bodyNetCharge`, cumulative body & face tallies (`FLEKS1_tallies.dat`), multi-species particles |
| Implicit | `PARAM.in.implicit` | `#FIELDSOLVER implicit` | Nodal `E`/`B`, cell-centered `B`, multi-species particles |
| Explicit | `PARAM.in.explicit` | `#FIELDSOLVER explicit` (`leapfrog`) | Nodal `E`/`B`, cell-centered `B`, multi-species particles |
| Hybrid | `PARAM.in.hybrid` | `#FIELDSOLVER hybrid` (`rk4` + `#HALLTERM` + `#ELECTRONPRESSURE`) | Nodal `E`/`B`, cell-centered `B`, `nodeHybridMomentsPrev`, smoothed moments, `centerPeState`, ion particles |
| Moment fluid | `PARAM.in.momentfluid` | `#FIELDSOLVER implicit` + `#MOMENTFLUID` | Nodal `E`/`B`, cell-centered `B`, five- and ten-moment fluid states. After a change to particles, a restart with fluids must stop instead of reading the old fluid files |
| Six-moment fluid | `PARAM.in.momentfluid6` | `#FIELDSOLVER implicit` + `#MOMENTFLUID` | Nodal `E`/`B`, cell-centered `B`, mean pressure and anisotropy |
| Mixed species | `PARAM.in.momentfluid_mixed` | `#FIELDSOLVER implicit` + `#MOMENTFLUID` | Nodal `E`/`B`, cell-centered `B`, electron particles and a five-moment ion fluid |
| PIC region | `PARAM.in.momentfluid_region` | `#FIELDSOLVER implicit` + `#PICREGION` | Nodal `E`/`B`, cell-centered `B`, fluids outside and particles inside the region, balance of the exchange. A restart without `#PICREGION`, or without both `#PICREGION` and `#MOMENTFLUID`, must stop |
| Moving PIC region | `PARAM.in.momentfluid_region_move` | `#FIELDSOLVER implicit` + `#PICREGION` + `#DYNAMICREGION` | The same, and the map of the region (`FLEKS1_picRegion.txt`). The region changes before and after the checkpoint, and blocks wait for the end of their hold time. A restart without `#DYNAMICREGION` must stop as well |

## Validation Protocol

For each variant, `tests/validate_tests.py` runs an uninterrupted 10-step
simulation split across two sessions (`#STOP 5` with `#SAVERESTART T`, then `#RUN`
to `#STOP 10` with `#SAVERESTART F`). `validate.py` then:

1. Verifies the cycle-5 checkpoint header (`PC/restartOUT/FLEKS1_restart.H`,
   `FLEKS1_amrex_restart.H`), `FLEKS1_tallies.dat`, and solver MultiFab/particle
   checkpoint files (including `FLEKS1_bodyNetCharge` for body variants).
2. Copies `PC/restartOUT` to `PC/restartIN` and launches a fresh `FLEKS.exe`
   restart run driven by `#INCLUDE PC/restartIN/FLEKS1_restart.H` from cycle 5 to
   cycle 10 (matching the initial run's MPI rank count).
3. Asserts relative difference `< 1e-10` between the restarted and uninterrupted
   runs across overlapping diagnostic log energies (`Etot`, `Eb`, `Ee`, `Epart`)
   and the union of cumulative tally columns (`nBodyAbsorb`, `qBodyAbsorb`,
   `mBodyAbsorb`, `nBodyInject`, `mBodyInject`, `mIn_*`, `mOut_*`, `qBodyS*`)
   for cycles `5..10`, requiring nonzero body and `x-` face-absorption tallies,
   deterministically round-tripping all 35×2 `FLEKS1_tallies.dat` slots through
   a seeded 1-step restart (verifying untouched `bodyInject*`, `faceInMass`, and
   `y/z` face slots as well as exact body-absorb deltas and `x-` accumulation),
   and rejecting a truncated `FLEKS1_tallies.dat` in `body_implicit`, plus
   every field/moment variable in the cycle-10 `real8` plot output.
