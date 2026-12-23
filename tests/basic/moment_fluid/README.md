# Moment Fluid Tests (`tests/basic/moment_fluid/`)

Tests of `#MOMENTFLUID`, which replaces the particles of all species by five- or
ten-moment fluids coupled to the implicit Maxwell solver. The algorithm is
described in Section 2 of `docs/plans/2026-12-22-pic-multifluid.md`.

| Deck | State | Checks besides conservation |
| :--- | :--- | :--- |
| `PARAM.in` | Five-moment electrons and ions drift across B, `wpe*dt = 3`, 1000 steps | The electron energy changes by less than 1e-9 (no numerical heating) |
| `PARAM.in.wave5` | Standing ion acoustic wave, five moments, B = 0 | Frequency within 2% of `k sqrt((5/3)(pe + pi)/(rho_e + rho_i))` |
| `PARAM.in.wave10` | The same wave with ten moments | Frequency within 2% of `k sqrt(3 (pe + pi)/(rho_e + rho_i))` |
| `PARAM.in.sheet10` | Periodic double current sheet, ten moments, heat closure, active dissipation | The sheets release magnetic energy, `0.8 < Eb/Eb(0) < 1` |

Every case checks that total energy and the mass of each species are conserved
and that no particles are created. The frequency is fitted to the energy of the
ambipolar electric field in the log, which varies with twice the wave frequency.

The restart of the fluid state is tested by `tests/basic/restart/PARAM.in.momentfluid`.

## Run

```
python3 tests/validate_tests.py --test=moment_fluid
```
