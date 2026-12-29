# A PIC region that follows the plasma

December 26, 2026 · Plan for Phase 4 of [the PIC–fluid project](2026-12-22-pic-multifluid.md). All five stages are done. The region chosen by the triggers meets all limits (Decision 2).

## 1. Goal

`#PICREGION` selects a fixed set of cells for the particles. The user has to know before the run where kinetic physics will matter. This phase lets FLEKS choose the cells during the run: a block of cells changes from fluid to particles before hot or strongly driven plasma reaches it, and back to fluid when it is quiet again.

**Rules that stay in force**

- The PIC algorithm does not change. A conversion only adds or removes particles between two steps.
- AMReX does not change.
- Runs without a dynamic region give the same output as before, byte for byte. This includes runs with a fixed `#PICREGION`.

## 2. What to expect: a replay of full PIC runs

The five full PIC runs of the taller GEM box (128×256 cells of 0.2 $d_i$, plots every $\Omega_i^{-1}$) contain the density, velocity, and pressure tensor of both species. I applied possible rules to them offline: average over blocks of 4×4 cells, mark the blocks above a threshold, keep them marked for $2\,\Omega_i^{-1}$ after the last trigger, and add one block (0.8 $d_i$) on each side.

**The signals are far above the particle noise.** The first two columns are for blocks more than 8 $d_i$ from the sheets at $\Omega_it<10$.

| Quantity in a block | Inflow, median | Inflow, largest | Sheets at $\Omega_it=0$ / 20 / 40, median |
|---|---:|---:|---:|
| Electron drift $J/(en_ev_{te})$ | 0.016 | 0.08 | 0.85 / 0.45 / 0.33 |
| Electron anisotropy $\lVert\mathbf P-p\mathbf I\rVert/(\sqrt3\,p)$ | 0.040 | 0.11 | 0.04 / 0.32 / 0.08 |
| Electron temperature over its inflow value | 1.00 | 1.08 | 1.0 / 1.7 / 2.0 |

**The region would grow during the run.** PIC share of the cells in percent, mean of five runs:

| Rule: PIC where any of these holds | $\Omega_it=5$ | 20 | 35 | Mean, 0 to 40 |
|---|---:|---:|---:|---:|
| Drift > 0.15 or anisotropy > 0.15 | 19 | 32 | 46 | 31 |
| Drift > 0.3 or $T_e$ > 1.5 | 19 | 26 | 32 | **25** |
| $T_e$ > 1.5 only | 0 | 21 | 31 | 16 |
| Fixed region of 2.8 $d_i$, for comparison | 21.9 | 21.9 | 21.9 | 21.9 |

**So a dynamic region will not make this GEM problem faster.** The hot plasma spreads to about 4 $d_i$, and a region that contains it is larger on average than the fixed one. The gain here is accuracy: the hot electrons would stay in PIC. In the fixed region they reach the edge at $\Omega_it\approx23$, spread to 4.7 $d_i$ in place of 4.0, and the runs reconnect 3% too much flux.

**The speedup comes when the structure moves or its place is unknown.** If the same sheets drift by 12 $d_i$ during the run, a fixed region has to cover 69% of the box. The cost model below then gives no gain over full PIC, while a dynamic region stays near 25%.

| Problem | Region | PIC share | Step on one core, estimate | Speedup over full PIC |
|---|---|---:|---:|---:|
| GEM at rest | Fixed, 2.8 $d_i$ | 21.9% | 551 ms (measured) | 2.4 |
| GEM at rest | Dynamic | 25% | 600 ms | 2.2 |
| GEM drifting by 12 $d_i$ | Fixed, wide enough | 69% | 1,270 ms | 1.0 |
| GEM drifting by 12 $d_i$ | Dynamic | 25% | 600 ms | 2.2 |

The model is 216 ms plus 335 ms per 21.9% of PIC cells, from the measured cost at the start and the end of the fixed-region run. It leaves out the cost of the conversions and the particles that gather in the region.

**Limits of the replay.** It uses the plasma of full PIC. In a real run the blocks outside the region are fluid, whose electrons heat and drift differently, so the thresholds need a check in FLEKS. The rule with $T_e$ alone would start without any particles. Runs with fluids only reconnect too slowly from $\Omega_it\approx12$ on, so it is a variant to test, not the default.

## 3. Algorithm

### 3.1 Which cells are PIC

The region is a map of blocks of $n_b$ cells in each direction (4 by default). Every process keeps the whole map. It is small, and all processes then make the same decision without exchanging neighbors.

Every `dnCheck` steps:

1. Calculate the block averages of density, momentum, momentum flux, and $\mathbf J=\nabla\times\mathbf B/4\pi$. At this point in a step, `fill_pic_cells()` has already put the moments of the particles into the fluid arrays. One loop therefore treats PIC and fluid blocks the same way.
2. Mark the blocks in which a trigger fires, and combine the marks of all processes.
3. New region = marked blocks + `nBuffer` blocks on every side + the permanent region of `#PICREGION`.
4. A block leaves the region only if it has not been part of the new region for `nHold` steps. A block enters at once.
5. Convert the blocks that changed. If none changed, the step continues without any cost.

**Triggers.** Each can be switched off.

| Trigger | Fires if | Default |
|---|---|---:|
| Drift | $J/(en_ev_{te})$ > `maxDrift` | 0.3 |
| Anisotropy | $\lVert\mathbf P_e-p_e\mathbf I\rVert/(\sqrt3\,p_e)$ > `maxAnisotropy` | off |
| Hot electrons | $T_e$ > `maxTe` | off, set by the user in K |
| Motion | The permanent region moves with a given velocity | off |

- A five-moment fluid has no anisotropy, so that trigger can only keep a PIC block. It cannot start one.
- A temperature threshold depends on the problem. There is no general reference value to compare with.
- Other codes also tune their criterion for each problem. [Li et al.](https://arxiv.org/abs/2212.07980) place PIC in an MHD simulation where $J\Delta x/B$ exceeds 0.01, a value they chose by numerical experiments. [Lautenbach and Grauer](https://arxiv.org/abs/1805.05698) couple kinetic and fluid models by the electron velocity. They call this rule heuristic and were still investigating criteria based on the heat flux.

**Width of the buffer.** The electrons of a hot front must not cross the buffer between two checks. In GEM, hot electrons move about 3 cells in 10 steps, and one block is 4 cells. FLEKS will calculate this distance at every check and warn if it exceeds the buffer.

### 3.2 Time levels and who owns the mass

At the start of a step, the fluid state, $\mathbf E$, and the particle velocities are at $t^n$, and the particle positions are at $t^{n+1/2}$. The particle's stored position decides which cell owns it.

The fixed region keeps two exact properties, and a conversion must keep them too:

- **A.** The charge of every fluid cell equals $\nabla\cdot\mathbf E/4\pi$.
- **B.** The total charge of the particles in every connected part of the region equals the sum of $\nabla\cdot\mathbf E/4\pi$ over its cells.

B matters because the correction of Gauss's law only moves particles inside the region. It cannot repair a wrong total charge, and neither can the fluid. An error would stay until the end of the run.

### 3.3 Fluid to particles

1. Sample `#PARTICLES` particles per cell from the density, velocity, and pressure tensor of the cell, with the code that already converts whole species (`sample_fluid_state`). It reproduces mass, momentum, and energy of every cell exactly. Electrons and ions get the same positions, so the charge starts without noise.
2. Use these positions as those at $t^{n+1/2}$. Nothing leaves the cell, so A and B hold without a correction. The price is a shift of the density by half a step of the flow, about 0.02 cells in GEM.
3. If tests show that this shift matters, sample from the density advanced by half a step, with closed faces around the converted cells.

**Changed on 2026-12-28:** the first PIC cells are not converted. The triggers choose them from the initial condition, and they start with the same particles as full PIC. Converted particles have no noise in their mean velocity, which delayed the bending of current sheets in 3D ([results](2026-12-27-3d-reconnection.md)). The runs of Stages 3 to 5 below used converted particles at the start, except for those in "Stage 4 with the present start".

### 3.4 Particles to fluid

1. The fluid arrays already hold the moments of the particles in each cell. Keep them as the new state and delete the particles. Mass, momentum, and energy are exact.
2. **Restore A.** Change the electron density of every converted cell so that its charge equals $\nabla\cdot\mathbf E/4\pi$. Keep its velocity and temperature.
3. **Restore B.** For every connected part that remains, calculate the missing charge. Change the weights of the electrons in the cells next to the converted ones by a common factor. The sum of steps 2 and 3 is zero because B held before.
4. Steps 2 and 3 move a little electron momentum and energy. Add the difference back evenly over the converted cells, so that both totals stay exact.

The changes in steps 2 and 3 are of the size of the particle noise in a cell. I expect a few percent of the electron density and will measure it. If this noise starts visible waves in the fluid, smooth the converted moments with a conservative filter inside each group of converted cells.

### 3.5 After a conversion

- Rebuild the mask, the distance to the region, and the dissipation next to it. The dissipation follows the edge.
- Set the mass that is owed at the converted faces to zero. The weights of the particles already contain it. Keep the counters of the injected particles, so that no random sequence repeats.
- Recalculate the stored old charge from the new set of particles with `sum_to_center(false)`.
- Balance the load with the existing two-load split if the share of the busiest process in the PIC cells is 20% larger than after the last balance. A fixed limit would balance again and again when the boxes cannot be spread more evenly.

## 4. Input

```
#PICREGION
+sheet                  regionStr      permanent part of the region, or "none"

#DYNAMICREGION
T                       useDynamicRegion
4                       nCellBlock
10                      dnCheck        steps between two checks
1                       nBuffer        blocks
100                     nHold          steps
0.3                     maxDrift       0 switches a trigger off
0.0                     maxAnisotropy
0.0                     maxTe [K]
0.0                     uxRegion [km/s]
0.0                     uyRegion [km/s]
0.0                     uzRegion [km/s]
```

`nCellBlock` must divide the number of cells of the domain in each direction. A block can lie in several grid boxes. The other limits are those of `#PICREGION`: one periodic grid level, CPUs, and no coupling. A region that covers all cells or none is allowed here.

The log gets the PIC share, the number of converted blocks, and the largest change of the electron density in a conversion.

## 5. Changes in the code

| File | Change |
|---|---|
| `PicRegionMap.h/.cpp` (new) | The block map: marks, buffer, hold time, connected parts. No particles and no fields, so it can be tested alone |
| `MomentFluidRegion.cpp` | `define_mask()` asks for a cell instead of a shape. New: conversion of the fluid state |
| `ParticlesInterface.cpp` | Sample or delete the particles of selected cells, change the electron weights |
| `PicDynamicRegion.cpp` (new) | Triggers and the order of a conversion, called in `update_moment_fluid()` after `fill_pic_cells()` |
| `Grid.cpp` | The split over the processes reads the map |
| `PicIO.cpp`, `PicParam.cpp`, `PARAM.XML` | Restart files with the map and the hold counters, input, documentation |
| `GemIC` | An optional uniform flow with $\mathbf E=-\mathbf U\times\mathbf B$, for the drifting GEM test |

## 6. Stages and acceptance criteria

The criteria are fixed now, before any run. Each stage ends with its own commits after you approve them.

### Stage 1 — The region as a map, no change in behavior

- Fixed regions use the new interface.
- **Pass:** all moment fluid and restart tests, and the output of the 2D and 3D test decks identical byte for byte, with and without `#PICREGION`.

### Stage 2 — Conversion with a prescribed motion

The region moves with a given velocity through a plasma that needs no PIC, so every effect is an error of the method.

| Test, 100 particles per cell | Pass |
|---|---|
| Quiet plasma, region moves 0.1 cells per step, 2,000 steps, 5 and 10 moments, 2D | Density and temperatures within 2% of full PIC, inside and behind the region |
| The same with a flow along and across $\mathbf B$, and in 3D (400 steps) | Within 2% of the same run with a fixed region |
| Property A in the fluid cells | Error below $10^{-11}$ of the ion charge density |
| Property B in every connected part, also when a part splits or two merge | The same |
| Mass of each species; total energy | $10^{-13}$; $10^{-9}$ of the plasma energy |
| Electric noise after a conversion | Within 25% of full PIC, as for whole species in Phase 2 |
| Alfvén pulse that the region follows | Height within 2% of full PIC |
| 1, 2, and 4 processes, load balance, restart in the middle | Same result, to roundoff |

**Decision 1.** If a moving edge heats the plasma or loses mass beyond these limits, stop and solve this first. Triggers would only hide it.

**Results of stages 1 and 2 (2026-12-26).** Stage 1 passes: 224 of 226 cases in 2D and 220 of 226 in 3D give the same bytes as before, and the others stop with both programs. For Stage 2, the plasma is that of the GEM inflow with 100 particles per cell.

| Test | Result | Pass |
|---|---|---|
| Quiet plasma, 2,000 steps, 2D | Density and temperatures within 0.8% (10 moments) and 0.9% (5 moments) in the region, within 1.1% behind it | Yes |
| Flow along $\mathbf B$, across $\mathbf B$ | Within 0.5%, 0.8% | Yes |
| 3D, 400 steps, compared with a fixed region | Density and pressure within 0.5%, velocity within 1.7% | Yes |
| Property A; property B with parts that merge and split about 60 times | $10^{-14}$; $10^{-15}$ | Yes |
| Mass; energy | $10^{-14}$; $10^{-12}$ | Yes |
| 1, 2, and 4 processes, load balance, restart | Same energies to $3\times10^{-14}$; the restart to $10^{-10}$ | Yes |
| Electric noise | No burst after a conversion. $E^2$ in the region is 0.55 of full PIC, in a fixed region 0.62 | Not within 25%, but lower |
| Alfvén pulse, 1,200 steps, three seeds | The largest loss of height is 2.0 ± 0.3% if the region holds the whole pulse, and 3.8 ± 0.6% if the front of the pulse leaves it | At the limit; no |

The pulse has $\delta B/B=0.3$ and a plasma beta above one, so ions and electrons that stream along $\mathbf B$ matter, and outside the region the fluid replaces them. The loss is therefore not an error of the conversion alone. The projection of the magnetic field on full PIC has less noise than the height. At the end it is 3.5% low for a moving region of 104 cells, 2.4% for one of 152 cells, 1.4% for a fixed one of 215 cells that holds the pulse all the time without any conversion, and 3.2% for a fixed one of 104 cells that the pulse leaves. So a region must hold the whole structure with a margin, which the buffer of Stage 3 has to provide.

### Stage 3 — Triggers

- Replay tool for full PIC runs, so that thresholds can be chosen before a production run.
- **Pass:** no block converts in a quiet plasma with 100 and with 25 particles per cell in 2,000 steps. The region follows a drifting current sheet and never lets the marked blocks reach its edge.

**Results of Stage 3 (2026-12-26).** Both conditions hold. The region is checked every 10 steps, with one buffer block of 4 cells and a hold time of 100 steps.

| Test | Result |
|---|---|
| Quiet plasma of the GEM inflow with a fixed PIC part, 2,000 steps, 100, 30 and 24 particles per cell (24 with five moments). Drift > 0.3, anisotropy > 0.3, $T_e$ > 1.5 of its start value | No trigger fires, no block changes |
| Two current sheets (25.6 $d_i$ box, 128×128 cells) that drift by 18 cells across $\mathbf B$ at 0.3 $v_A$, 600 steps, start without particles. Drift > 0.3, $T_e$ > 1.5 of its start value | The region follows. No trigger fires in a fluid block after the first step. PIC share 26 to 38%, replay of the plots 33% |
| Conservation in this run | Mass $3\times10^{-15}$, energy $10^{-10}$ of the total |
| Drifting sheets in 3D (32×32×16 cells, 80 steps, 20 particles per cell, drift > 0.4) | No trigger fires in a fluid block. Mass $10^{-14}$, energy $5\times10^{-11}$ |
| 1, 2 and 3 processes, load balance in every step | Same energies to $4\times10^{-14}$ |
| Time for checks and conversions | 0.4% of the run |
| Balance of the load after changes of the region, region of 12.5% that crosses the box, 4 processes | 15% less time than without it |

- **What was measured at the edge.** A block where a trigger fires was always inside the region at the next check. It can be the outermost block for a moment, because the buffer is only renewed at a check.
- **Net charge at the start.** The two densities in the GEM input differ in the seventh digit, so the plasma has a net charge of $2\times10^{-7}$. The first version of the conversion repaired this error of Gauss's law with electrons and changed their mass. Now the error stays and is spread evenly over the part.
- **Grid boxes.** With triggers, `nCellBlock` must divide the size of every grid box, so that one process owns a whole block.
- **Not tested yet:** the accuracy of a run whose region the triggers choose (Stage 4), and the cost of the block list on large 3D grids.

### Stage 4 — Reconnection

Five random seeds per case, against five runs of full PIC. The limits are those of the fixed region: rate within 5% and electron share within 0.05, for the whole 95% interval.

| Case | Purpose |
|---|---|
| GEM at rest, drift > 0.3 or $T_e$ > 1.5 | Accuracy, also at late times: extent of the hot electrons and final flux closer to full PIC than with the fixed region |
| The same with half and twice the thresholds, and with two buffer blocks, one seed each | Sensitivity |
| GEM at rest, $T_e$ > 1.5 only | Can the early phase run without particles? |
| GEM drifting by 12 $d_i$ at 0.3 $v_A$ | Speed: at least 1.5 times faster than a fixed region that covers the path |

**Decision 2.** Keep the dynamic region only if it meets the limits of accuracy in both boxes and the limit of speed in the drifting one. Otherwise the fixed region stays the recommended way.

**Results of Stage 4 (2026-12-27).** All limits are met, so the dynamic region stays. Brackets are 95% intervals from five seeds per case. Every number compares with full PIC of the same problem.

| | Limit | GEM at rest | GEM drifting by 12 $d_i$ |
|---|---|---:|---:|
| Reconnection rate | 5% | +0.3% [−0.8, +1.3] | +0.5% [−2.2, +3.2] |
| Electron share of the heating | 0.05 | −0.014 [−0.025, −0.004] | −0.031 [−0.044, −0.018] |
| Extent of the hot electrons at the end, full PIC in brackets | – | 4.0 $d_i$ (4.0) | 4.7 $d_i$ (4.5) |
| Reconnected flux at the end, full PIC in brackets | – | 3.85–3.93 (3.81–3.88) | 4.25–4.38 (4.16–4.24) |
| Mean PIC share | – | 25% | 25.5% |

- **Better than the fixed region at late times.** At rest, the fixed region of 2.8 $d_i$ gives 4.7 $d_i$ for the hot electrons and a flux of 3.93–4.04.
- **Speed.** Whole drifting runs side by side on one core each took 1,501 s with triggers, 2,502 s with a fixed region that covers the path (69% PIC) and 2,858 s with full PIC. This is 1.67 times faster than the fixed region (limit 1.5) and 1.9 times faster than full PIC, less than the estimate of 2.2 in Section 2. The factor over full PIC falls from 2.5 in the first quarter to 1.5 in the last, because the region grows from 16% to 36%. The memory is 43% lower than in full PIC.

| Variant at rest | Seeds | Rate | Electron share | Mean PIC share |
|---|---:|---:|---:|---:|
| $T_e$ > 1.5 only | 5 | −29% [−31, −28] | −0.075 [−0.083, −0.066] | 14% |
| Half the limits: drift > 0.15, $T_e$ > 1.25 | 1 | +0.6% | −0.006 | 38% |
| Twice the limits: drift > 0.6, $T_e$ > 2 | 5 | −0.3% [−1.6, +1.0] | −0.017 [−0.028, −0.006] | 20.4% |
| Two buffer blocks | 1 | +1.3% | −0.010 | 32% |

- **The start needs particles in the sheets.** With $T_e$ alone the run starts as a fluid, reconnects too late and fails both limits.
- **The limits are not critical, but low ones are expensive.** With half the limits the region spreads into the inflow and covers up to 69% of the box, without a gain. Twice the limits also meet both criteria, with only 20% PIC cells, which is the target of the project. The hot electrons spread to 4.0 $d_i$, and the final flux is 3.90–3.99.
- **Twice the limits with drift** (5 seeds) also meet both criteria: rate +1.3% [−0.8, +3.4], electron share −0.032 [−0.042, −0.022], PIC share 22.4%, hot electrons to 4.6 $d_i$, final flux 4.20–4.32. The speed was not measured.
- **Buffer.** The code warned that electrons can cross the buffer of 4 cells: 2 to 5 times per run at rest (up to 4.3 cells) and 12 to 14 times per drifting run (up to 5.2 cells). A trigger fired in a fluid block 3 times in ten runs, and with twice the limits 33 times in ten runs, so the margin is smaller there. At rest, two buffer blocks change nothing beyond the scatter of the seeds. They were not tested with drift.

**Known differences from full PIC**

- **Electron heating** is 5% (rest) and 12% (drifting) too low. Most of the missing energy is within 4 $d_i$ of the sheets, where the cells are PIC, and not in the fluid. It is closer to full PIC in the three single runs with more PIC cells: −1% with half the limits, −2% with two buffer blocks, and −3% for the drifting case with the wide fixed region. So the width of the region may matter. But the runs with twice the limits, which have fewer PIC cells, are not worse: −5% [−8, −3] at rest and −8% [−11, −4] with drift.
- **Secondary islands** with a flux above 0.25 $B_0d_i$ form in 23 of 96 sheets with a PIC region, including the runs of the paper, and in 3 of 20 with full PIC. The chance of a difference at least this large without a cause is 56%, so these runs show no effect.
- **The sheets fall behind the flow** by 2.5 cells on a path of 60 cells, in full PIC as well. A sheet that crosses the grid loses momentum in the PIC method (5.3% in 10 time units, 5.2% with triggers, none with fluids only). The analysis follows the real position of the sheets.

**Stage 4 with the present start (2026-12-28).** Since commit `d3d049d4` the first PIC cells start with the same particles as full PIC. Five seeds of each problem were repeated with the same input files. Both limits of accuracy are met again, and the electrons now gain nearly as much energy as in full PIC.

| Difference from full PIC | Limit | GEM at rest | GEM drifting by 12 $d_i$ |
|---|---|---:|---:|
| Reconnection rate | 5% | +0.3% [−1.0, +1.6] | +0.1% [−3.0, +3.3] |
| Electron share of the heating | 0.05 | −0.006 [−0.016, +0.004] | −0.011 [−0.019, −0.002] |
| Electron heating at the end of the time window | – | −1% [−4, +1] | −3% [−6, +1] |
| Electron heating there with converted particles | – | −5% [−9, −1] | −12% [−23, −0.4] |
| Reconnected flux at the end | – | +2.8% [+1.8, +3.9] | +2.3% [+1.1, +3.5] |
| Extent of the hot electrons at the end, full PIC in brackets | – | 4.0 $d_i$ (4.0) | 4.6 $d_i$ (4.5) |
| Mean PIC share | – | 25% | 26% |

- **The start caused most of the missing heating.** With drift the gap was largest at $\Omega_it=20$: −21% [−28, −14] with converted particles and −3% [−11, +5] now. The two starts differ there by 18% [9, 27]. At the end of the time window they differ by 9% [−2, 21], which can be chance. Why the start changes the heating is not known.
- **The flux at the end is still too high.** At rest it is now about as high as with the fixed region of 2.8 $d_i$ (+3.1%), so the advantage at late times is only the smaller extent of the hot electrons.
- **Buffer.** Electrons crossed up to 4.5 cells at rest and 5.2 with drift between two checks. A trigger fired in a fluid block once in ten runs.
- **Secondary islands** above 0.25 $B_0d_i$ form in none of 10 sheets at rest and in 3 of 10 with drift. Together with the runs above this gives 26 of 116 sheets with a PIC region.
- **Not repeated:** the runs with other limits or a wider buffer, and the measurement of the speed. The PIC share is nearly the same as before.

**Corrected after a review (2026-12-28).** All runs above were made before these corrections.

- **Schedule.** The first check uses the initial state, and the next ones came after 9, 19, 29, ... finished steps instead of 10, 20, 30. The first interval and the first hold time were one step too short. This does not matter for the results above: the interval only got shorter, so the buffer was safer.
- **Anisotropy with six moments.** In the PIC cells the trigger used the pressures of the fluid model, which has only the difference along and across $\mathbf B$. It now uses the tensor of the particles, as with five moments. The GEM runs have ten moments and no anisotropy trigger.
- **Warning about the buffer.** With an adaptive time step the first check had no time step yet, so its warning was lost. The GEM runs have a fixed step.
- **Replay tool.** It read the wrong velocity unit if a plot had no density of the ions, overestimated the drift by the factor of `#SCALINGFACTOR`, and showed no anisotropy if the plot had no pressure tensor. The replays in Section 2 are not affected.
- **Stencil of the replay.** It took $\nabla\times\mathbf B$ from centered differences at the nodes. FLEKS uses the differences between opposite faces at the cell centers. In the test `region_trigger`, the drift of blocks above 0.1 was wrong by up to 66%, and the largest drift by 2–3%. The shares in Section 2 hardly change: 24.3% becomes 24.4% for the first GEM run with the chosen rule, and 33.3% becomes 32.5% for the first part of a drifting run.
- **Cells with a single particle.** Their pressure is only roundoff, which could fire the anisotropy trigger or stop the drift trigger. This needs blocks of one cell or nearly empty blocks. No run above has them.
- **Restart.** The warning about the buffer was missing from a restart until the next check. The speed of the electrons is now in the restart files.
- **Cells without particles.** Next to the region they had a density near zero in the stencils of the fluid. The pressure of their neighbors then accelerated them without a limit, and the electric field exploded in one step. They now take the mean state of the cells around them. This needs few particles: runs with 6 per cell failed after 23 to 58 steps, and none with 16 or 100 did in 400 steps. With 6 per cell, such runs now stop later with the message that a cell at the edge has too few particles.
- **Warning about the buffer in 3D.** It also counted a direction with one cell. If this cell is thin, the warning was wrong.
- **Region that vanishes.** The code failed in a debug build. Divisions by zero in cells or parts without electrons now give the message about too few particles.

**Not covered:** other problems than GEM. 3D reconnection on 6 processes has [its own plan and results](2026-12-27-3d-reconnection.md).

### Stage 5 — Documentation

`PARAM.XML`, `Algorithm.tex`, the test README files, and a section in the paper.

**Done (2026-12-27).** The algorithm is in Section "A PIC region that changes during the run" of [Algorithm.tex](../../doc/Algorithm.tex). The paper has its own repository, with the section, the scripts that repeat the runs of Stage 4, and their reduced data.

**Computing time on this laptop.** Stages 1 to 3 need test suites and short runs of a few minutes. Stage 4 needs about 30 minutes for five dynamic runs and about an hour for five full PIC runs, in total roughly 4 hours.

## 7. Risks

| Risk | Sign | Response |
|---|---|---|
| Each conversion to fluid loses the heat flux and beams. Blocks that switch back and forth would lose them repeatedly | Number of conversions per block in the log | Longer hold time, lower threshold for leaving than for entering |
| New particles start as a Gaussian. The distribution needs time before it matters | Rate or heating depends on the width of the buffer | Wider buffer |
| Particle noise in the converted cells becomes sound waves that the fluid does not damp | Noise behind the moving region in Stage 2 | Smoothing of Section 3.4 |
| The region grows until it covers most of the box | PIC share in the log | Report it. A limit on the share would silently give up accuracy, so there is none |
| Particles gather in the region (49% more in GEM) | Particle count | Blocks that return to fluid drop their particles. Resampling stays the option of the user |
| Cells without particles cost about 12% of a step now and more for small regions | Profile | Accept. It is in AMReX |

## 8. Not included

Mesh refinement, open boundaries, GPUs, coupling with SWMF, a different region for each species, and a choice between five and ten moments during a run.
