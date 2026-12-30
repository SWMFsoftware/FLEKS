# Moment Fluid Tests (`tests/basic/moment_fluid/`)

Tests of `#MOMENTFLUID`, which replaces the particles of some or all species by five-,
six- or ten-moment fluids coupled to the implicit Maxwell solver. The algorithm is
described in Section 2 of `docs/plans/2026-12-22-pic-multifluid.md`.

| Deck | State | Checks besides conservation |
| :--- | :--- | :--- |
| `PARAM.in` | Five-moment electrons and ions drift across B, `wpe*dt = 3`, 1000 steps | The electron energy changes by less than 1e-9 (no numerical heating) |
| `PARAM.in.wave5` | Standing ion acoustic wave, five moments, B = 0 | Frequency within 2% of `k sqrt((5/3)(pe + pi)/(rho_e + rho_i))`. Reruns with 8 and 16 cells: the error falls with an order above 1.8 |
| `PARAM.in.wave10` | The same wave with ten moments | Frequency within 2% of `k sqrt(3 (pe + pi)/(rho_e + rho_i))` |
| `PARAM.in.wave6` | The same wave along B with six moments | Frequency within 2% of the ten-moment value: only the parallel pressure works |
| `PARAM.in.alfven6` | Standing Alfven wave, six moments, `p_perp = 2 p_par` | Frequency within 2% of `k vA sqrt(1 + 4 pi sum(p_perp - p_par)/B^2)` with the Hall correction. Five moments are 10% too slow. A rerun with 2 GMRES iterations must stop |
| `PARAM.in.aniso10` | The ten-moment wave with `p_perp = 0.05 p_par`, adaptive time step | The frequency does not change, and the largest pressure eigenvalue sets the time step |
| `PARAM.in.drift5` | The five-moment wave in a plasma that drifts by 0.3 cells per step | Same frequency, and the mean field energy stays within 3%. A rerun with `#COMOVING` gives the same log. Reruns with a single pass and with 1% net charge print their warnings |
| `PARAM.in.cross5` | A wave of 2.3 cells in a plasma that drifts across B, `wpe*dt = 10`, `Omega_e*dt = 2` | The largest fluctuation of Ey in the second half of 61 plots is below 0.95 times that in the first half. The code gives 0.83, and a growth of 0.02% per step fails. It would grow by 0.35% per step if the magnetic force used B without the average. In a rerun with `#UPWINDE` the field energy of the drift stays within 1e-5 |
| `PARAM.in.stiff5` | The drift of `PARAM.in` with `wpe*dt = 300`, 200 steps | The solver accepts a residual at the roundoff of the current, which is much larger than the right-hand side. The electron energy changes by less than 1e-9 |
| `PARAM.in.pair` | Standing sound wave in a pair plasma, one species with five and one with ten moments, no field at the start | The first residual of the first step is exactly zero, and the solver must still converge. Frequency within 2% of `k sqrt(((5/3) p1 + 3 p2)/(rho1 + rho2))`. Reruns with five moments for both species, whose currents cancel: the cell values in the restart files must show that a short wave at 1.95 cells per step and steep waves along x (1.5 cells), oblique in 2D (0.9 and 1.9) and in 3D (0.75, 3D program only) decay to less than half of their measured start. A small velocity in cells whose density alternates by 9:1 must not grow. Ten moments whose pressure along x is zero or negative by roundoff must run with floating point traps. 2.05 cells, or 1.05 cells with 4 or 10 passes, must stop. A change to particles must stop for charges of 2 and -2 |
| `PARAM.in.mirror6` | The Alfven wave state with `p_perp = 4 p_par`, limiter on | The anisotropy ends within 1% of the mirror threshold |
| `PARAM.in.firehose6` | The state of `mirror6` with `p_par = 5 p_perp` in a weaker field, limiter on | The anisotropy ends within 1% of the firehose threshold. In a rerun with the ions as particles, the distance of the electrons to the threshold must fall at the gyrofrequency of the ions within 5% |
| `PARAM.in.stream5` | Electrons stream through ions, five moments, adaptive time step | Some steps are retried, the fluid transport limits some steps, and Gauss's law holds in every cell to 1e-10 in 11 plots. A rerun with other boxes and processors, and one with the species in the opposite order, agree to 1e-6. A rerun with `pert = 0.03`, where several adjacent cells need energy, must finish. Reruns with `useDissipation = F`: with 32 cells a step is repaired and the run continues, with 64 cells the run must stop. Neither may retry |
| `PARAM.in.sheet6` | Periodic double current sheet, six-moment electrons and ten-moment ions, limiter on | `0.8 < Eb/Eb(0) < 1` |
| `PARAM.in.sheet10` | Periodic double current sheet, ten moments, heat closure, active dissipation | The sheets release magnetic energy, `0.8 < Eb/Eb(0) < 1`. A larger time step runs if the passes converge and stops if they do not |
| `PARAM.in.mixed5` | Electrons as particles and ions as a five-moment fluid in the same cells | The energy changes by less than 1e-9 of the thermal energy, and Gauss's law holds to 1% of the charge of a species. Without the charge of the fluid the error would be one |
| `PARAM.in.mixed10` | Electrons as a ten-moment fluid and ions as particles | The same |
| `PARAM.in.mixed_upwind` | Electrons as particles and five-moment ions in a plasma that drifts across B by 0.3 cells per step, `wpe*dt = 10`, with `#COMOVING`, `#UPWINDE` and `#UPWINDB` | The electron energy stays within 5% (a quarter of it is thermal) and Gauss's law holds to 1%. The same in reruns with the ions as particles and with the curl type of `#UPWINDB`. Without the options the electrons get several hundred times hotter |
| `PARAM.in.convert` | Five sessions: particles, ten moments, particles, only the electrons as a fluid, only the ions as a fluid | The same, and every change keeps mass, momentum and energy to 1e-11 and the charge density to 1e-9. The same in a rerun without `#RESAMPLING` where a fluid takes no time step. In a rerun with an adaptive time step and without `#DIVE`, the new fluid must limit the next step, and the plots must have no net charge |
| `PARAM.in.convert10` | Particles, ten- and six-moment fluids, particles, fluids in a drifting plasma with `p_perp = 4 p_par` | The phase of a density wave shows the positions to half of a half step. The parallel pressure and, for ten moments, the norm of the pressure tensor stay within 3% |
| `PARAM.in.region` | Flow along B through a fixed PIC region (`#PICREGION`) with a reentrant corner, five-moment electrons and ten-moment ions outside | See below |
| `PARAM.in.region_cross` | Drift across B through a PIC region at the periodic boundaries, ten-moment electrons and six-moment ions outside | See below |
| `PARAM.in.region_upwind` | The drift of `mixed_upwind` through a PIC region, five-moment electrons and ten-moment ions outside, with the three options | See below |
| `PARAM.in.region_edge` | Magnetized plasma at rest along the straight edges of two PIC regions, 25 particles per cell, Debye length of one cell, ten moments | The density of each species at the edges stays within 11% of the density three cells away, so the noise of the particles does not empty the cells there |
| `PARAM.in.region_move` | Drift across B while the PIC region moves through the plasma and the periodic boundaries, and its two parts merge and split (`#DYNAMICREGION`), ten-moment electrons and six-moment ions outside | See below |
| `PARAM.in.region_trigger` | Two current sheets that drift across the box. The drift of the electrons selects the PIC region, also at the start (`#DYNAMICREGION`), ten moments | See below |
| `PARAM.in.region3d` | Flow along B through a box in 12 x 12 x 12 cells, only in 3D | See below |

The decks `region`, `region_cross`, `region_upwind`, `region_move` and `region3d` check that the energy changes by less
than 1e-9 of the plasma energy (1e-3 with the diffusion in `region_upwind`), and that the number of particles matches the region at the start and stays
within -2% and +10%. Gauss's law must hold to 1% of the charge of a species where the
particles reach, and to 1e-9 in the fluid beyond. The density and velocity of the uniform
plasma must stay within 5% and the pressure within 10%, inside and outside the region. Two
reruns must give the same energies to 1e-10: one with another number of processes, and one
with two processes that balances the load in every step. A rerun of `region` with six
moments and `p_perp = 4 p_par` must give this ratio in the output up to the edge.
Another one on two processes has the region in the lower half of the domain only. Both
processes must get about half of the particles and half of the cells.

In `region_upwind`, the electron energy must stay within 5%, also with the scalar type of
`#UPWINDB` and in a region that moves across the flow. If all cells are PIC cells, the
energies must be those of full PIC with the same options and `#LAGGEDLIMITER` to 1e-10.
Without `#COMOVING` the electrons heat up until the run stops.

In `region_move`, more than 500 cells must change in each direction. The conversion may
change the electron density of a cell by up to 30%, and the charge of a part of the region
must match Gauss's law to 1e-12. Reruns have a region without cells, which must have no
particles, and a region with all cells, which must give the energies of full PIC to 1e-10.
With triggers and a region at rest, no block of this quiet plasma may change. With
`p_perp = 4 p_par` the anisotropy is 0.471, so a threshold of 0.46 must select all cells and
0.48 none. The special direction is across B. Fluids of six moments then have an anisotropy
of 0.236 and those of five have none, and the trigger must still fire in the PIC blocks.
With only six particles per cell and blocks of one cell, a threshold of 1.5 must never fire,
because no pressure tensor has an anisotropy above the square root of 2. Next to a fluid,
cells without any particles must not disturb the electric field. In
a faster region with `dnCheck = 5` and `nHold = 10`, cells must enter in the steps 6 and 11
and leave in step 11. A restart after step 5 must give the same. A restart
without the boxes must return all particles to the fluid. Bad input must stop the run.
A rerun of `region3d` moves its region in all three directions
and checks mass, energy and charge to 1e-9, and mass and charge again with `#COMOVING`,
`#UPWINDE` and `#UPWINDB`. The way of the electrons between two checks must
not depend on the thickness of a direction with one cell.

In `region_trigger`, the region must follow the sheets for 18 cells. No trigger may fire in
a fluid block after the start, because then the buffer would be too small. The random
positions of the first particles give each part of the region a small charge error, which the
later changes must not increase. The share of
the cells in the region must agree with `tools/replay_pic_region.py`, and the number of
blocks with a drift at the first check must be the same. A rerun with a fixed
region of the same first cells must give the same energies until the next check, to 1e-10,
because both start with the particles of the initial condition. Other reruns have another
number of processes, a temperature threshold that selects all cells, an adaptive time step,
for which the first report must contain the way of the electrons, and bad input. A restart
between two checks must report the same way of the electrons.

Every case checks that total energy and the mass of each species are conserved
and, without a PIC region, that a fluid species has no particles. NaN in a log or plot, a missing plot and a
rerun with an unexpected exit code fail the test. The frequency is fitted to the energy of the
ambipolar electric field (`alfven6`: the magnetic field) in the log, which varies
with twice the wave frequency.

The restart of the fluid state is tested by `PARAM.in.momentfluid`,
`PARAM.in.momentfluid6`, `PARAM.in.momentfluid_mixed`, `PARAM.in.momentfluid_region` and
`PARAM.in.momentfluid_region_move` in `tests/basic/restart/`.

## Run

```
python3 tests/validate_tests.py --test=moment_fluid
```
