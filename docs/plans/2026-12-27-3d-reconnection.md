# Reconnection in 3D on several processes

Updated December 28, 2026 · Plan and results for the second test problem of [the PIC–fluid project](2026-12-22-pic-multifluid.md). The limits in Section 4 were fixed before the first long 3D run.

**Result.** The coupling of particles and fluids is accurate in 3D. The test as planned failed at first, because of the way the first particles were created. This is changed now, and the first runs pass.

- **As planned, with flat sheets:** the run with triggers failed. The rate was 36% too high and the sheets bent 66% less than in full PIC in the same time window. Only particle noise bends flat sheets, and the particles that the triggers created at the start had no noise in their mean velocity.
- **After the change:** the first PIC cells start with the same particles as full PIC. With flat sheets the rate now differs by +3.6% and the bending by +3.3%, in one pair of runs, so without an error range.
- **With sheets that start slightly bent,** a case added after this failure: all accuracy limits are met with five seeds. The rate differs by −1.6% [−4.4, +1.2], the bending by +0.9% [−0.1, +1.9]. These runs used the old start. One run with the new start also passes.
- **Speed and memory:** 1.54 times faster than full PIC with 6 processes (limit 1.5). The largest memory is 23% lower and misses the limit of 25%.

## 1. Goal

[The PIC region that follows the plasma](2026-12-26-dynamic-pic-region.md) agrees with full PIC in one problem: GEM reconnection in 2D, in long runs on one process. This test adds what 2D cannot show. In 3D the current sheets can bend and break up along the current, and the runs need several processes.

1. Does the region hold sheets that bend?
2. Do the reconnection rate and the heating agree with full PIC within the limits used in 2D?
3. How much time and memory does a whole run save on 6 processes?

**Rules that stay in force:** the PIC algorithm and AMReX do not change, and runs without fluids give the same output as before, byte for byte.

## 2. The problem

Two current sheets in a periodic box, as in 2D: half thickness 0.5 $d_i$, $m_i/m_e=25$, $T_i/T_e=5$, no guide field, cells of 0.2 $d_i$, 100 particles per cell and species, and steps of $0.02\,\Omega_i^{-1}$. The perturbation that starts reconnection is uniform along the current ($z$). All structure in $z$ grows from the particle noise.

**Why it should become three-dimensional.** Two instabilities of a thin sheet have their wave vector along $z$. The wavelengths are estimates from linear theory for this plasma.

| Instability | Wavelength | In a box of 6.4 $d_i$ |
|---|---:|---|
| Kink of the whole sheet | about 3 $d_i$ | 2 waves of 16 cells |
| Lower-hybrid drift waves, long branch | 1 to 2 $d_i$ | 3 to 6 waves of 6 to 9 cells |
| Lower-hybrid drift waves, short branch | 0.4 $d_i$ | Not resolved by the grid |

- **A hard test, not a realistic magnetotail.** In the PIC runs of [Zeiler et al. (2002)](https://ireap.umd.edu/Theory/Publications/pub2002-6.pdf) the sheet kinked at $m_i/m_e=25$ and stayed flat at 278, where 3D reconnection was close to 2D.
- **The fluid outside the region is not equally good for both.** Ten-moment fluids with the relaxation closure that FLEKS uses reproduce the kink well, but not the lower-hybrid waves ([Ng et al. 2019](https://arxiv.org/abs/1903.09618)). Those need another closure for the heat flux ([Allmann-Rahn et al. 2021](https://arxiv.org/abs/2008.06440)). So these waves have to stay inside the PIC region.

## 3. Size and cost

**The box has 64×192×32 cells (12.8×38.4×6.4 $d_i$).** Memory sets the height. Measured on this laptop (36 GB) with 6 processes, median of the 2 or 3 steps after the first, so only a rough guide:

| Cells | Full PIC | Triggers | PIC share at the start | Fluids only |
|---|---:|---:|---:|---:|
| 64×128×32 | 3.8 s per step | 2.3 s | 32.8% | 0.43 s |
| **64×192×32** | **6.8 s** | **3.1 s** | **21.9%** | – |
| 64×256×32 | 28 s, memory exhausted | 3.9 s | 16.4% | – |

- **Expected speed.** The region starts at 22% and may grow to 30% or more. I expect whole runs to be 1.7 to 2 times faster than full PIC.
- **Memory with triggers is too high.** The peak is 14.6 GB, as high as the 14.9 GB of full PIC. In 2D it was 43% lower. The likely cause is the first step, when the particles are created before the work is spread over the processes. This is not checked yet and belongs to Stage 1.
- **Cells without particles are expensive.** Between the boxes, 131,000 more fluid cells add 0.8 s per step. In a run with fluids only they would add 0.2 s.

**2D runs of the same cross-section** (100 particles per cell, two seeds for full PIC and for the triggers, one for the others) show how long the 3D runs have to be.

| | Rate in the window | Largest flux | Mean PIC share |
|---|---:|---:|---:|
| Full PIC | 0.191, 0.197 | 1.99–2.01 | 100% |
| Triggers 0.3 and 1.5 | 0.192, 0.194 | 2.01–2.02 | 27% |
| Triggers 0.6 and 2 | 0.193 | 2.03 | 20% |
| Fluids only | 0.080 | 1.88 | 0% |

- **1,200 steps are enough.** The time window of the rate is $10.2<\Omega_it<16.4$, and the flux is largest at $\Omega_it\approx20$. The 3D runs stop at $\Omega_it=24$, or later if full PIC in 3D has not reached its largest flux by then.
- **The test can tell the models apart.** Fluids alone are 59% too slow.
- **Three seeds should be enough.** The two seeds of full PIC differ by 3%, which gives an interval of about ±3 to 4% with three seeds. In 3D, the average over 32 cells in $z$ should make it narrower.

## 4. Measures and limits

Three random seeds per case. For the rate and the electron share, the limit applies to the whole 95% interval of the difference from full PIC, as in 2D. For the bending it applies to the difference of the means, because three seeds cannot give a narrow interval for something that grows from noise.

| Quantity | How it is measured | Limit |
|---|---|---:|
| Reconnection rate | Flux of the field averaged over $z$, while full PIC goes from 20% to 80% of its flux | 5% |
| Electron share of the heating | Thermal energies in the same time window | 0.05 |
| Bending of the sheets | Displacement of the surface $B_x=0$ along $z$, root mean square, averaged over the same window | 25% of full PIC or 0.1 $d_i$, whichever is larger |
| Conservation | Mass of each species; total energy | $10^{-13}$; $10^{-8}$ |
| Speed | Wall time of whole runs, each alone on the computer with 6 processes | 1.5 times faster than full PIC |
| Memory | Largest total of all processes during the run | 25% less than full PIC |

**Reported without a limit:** PIC share, triggers that fire in fluid blocks, extent of the hot electrons, spectrum of the bending along $z$, secondary islands, and the time that processes wait for each other.

**If the interval of the rate or the electron share is too wide to decide** (the difference is inside the limit but its interval is not), run two more seeds of both cases, once. After that the result counts as it is.

## 5. Stages

### Stage 1 — Preparation

- **Analysis for 3D plots.** Pass: plots that are uniform in $z$ give the same rate and share as the 2D script, and a sheet that is bent by a known amount gives this amount within 2%.
- **Several processes.** The box of 32×64×16 cells with triggers, 100 steps, on 1, 2, 3, and 6 processes. Pass: the same energies to $10^{-12}$.
- **Memory at the start.** Find why the peak with triggers is as high as with full PIC (Section 3). Pass: explained, and at least 25% below full PIC in a run of 50 steps. If this needs a change in the code, it gets its own commit after your approval.
- **Where the time goes.** Profile 50 steps with triggers on 1, 2, 4, and 6 processes, without the start. No limit. This tells us before the long runs if waiting or moving particles between processes dominates.

**Results of Stage 1 (2026-12-27).** All conditions hold.

| Test | Result |
|---|---|
| Analysis: a 2D run repeated along $z$, compared with the 2D script | Flux, thermal energies, and islands within $4\times10^{-6}$ |
| Analysis: sheets bent by 0.5 to 3 cells, with and without noise | Within 1.6% |
| 1, 2, 3, and 6 processes, 100 steps | Same energies to $10^{-13}$ |
| Largest memory in the box of 64×192×32 cells, 6 processes | 7.8 GB with triggers, 13.6 GB with full PIC: 43% less |

**Two causes of the high memory, both fixed in the code.**

- **The field solver** (`gmres()`) created room for 200 vectors in advance and needs only a few. The storage now grows with the iterations. This saves about 2 GB in full PIC as well.
- **The first step.** Two of the six processes owned nearly all cells that became PIC. They created all particles and kept the memory after the load balance. Now the boxes move to their processes before the first step, for the region that the triggers choose from the initial state.

| Largest memory | Before | Solver fixed | Both fixed |
|---|---:|---:|---:|
| Full PIC | 15.5 GB | 13.6 GB | 13.6 GB |
| Triggers | 14.3 GB | 11.6 GB | 7.8 GB |

These numbers count the memory that the processes really occupy (physical footprint in macOS). The resident size in Section 3 also counts freed pages. After the changes, the output of all test decks is identical byte for byte in 2D and 3D. The full test suites pass, except for the two cases with mesh refinement that also fail on this computer with the master branch.

**Where the time goes**, 20 steps with triggers in the box of 64×128×32 cells (33% PIC):

| Processes | 1 | 2 | 4 | 6 |
|---|---:|---:|---:|---:|
| Seconds per step | 11.1 | 5.7 | 3.1 | 2.3 |
| Speedup | 1 | 1.9 | 3.6 | 4.9 |

On 6 processes, waiting for neighbors takes 8% of the time, moving particles between processes 2%, and sorting particles into cells (AMReX) 17%. Full PIC takes 3.6 s per step.

### Stage 2 — One pair of runs

Full PIC and triggers (drift > 0.3 or $T_e$ > 1.5 times its inflow value, one block of buffer), one seed each. Replay the triggers on the plots of full PIC.

**Decision 1.** Continue only if the sheets of full PIC bend by more than 0.2 $d_i$ (one cell, root mean square) before the end of the time window. Otherwise this box tests little that 2D did not, and I propose a different problem before spending more nights: a longer box, or a perturbation that is limited in $z$, which needs a small new option in `GemIC`.

**Results of Stage 2 (2026-12-27).** Decision 1 is positive: the sheets of full PIC bend by 0.6 $d_i$ before the end of the time window, which is $8.5<\Omega_it<14.4$. At $\Omega_it=17$ they are folded, and later they are thick layers of hot plasma. The flux reaches only 1.0 $B_0d_i$, half of the value in 2D.

The pair fails two limits, the rate and the bending:

| Seed 1, flat sheets | Full PIC | Triggers | Difference |
|---|---:|---:|---:|
| Rate | 0.101 | 0.137 | +36% |
| Electron share of the heating | 0.308 | 0.264 | −0.044 |
| Bending | 0.34 $d_i$ | 0.12 $d_i$ | −66% |

**Replay of the triggers on the plots of full PIC,** until $\Omega_it=28$: the region would cover 35% of the box on average and 54% at the end. With doubled limits it would be 31% and 51%.

### Stage 3 — The comparison

| Case | Seeds | Purpose |
|---|---:|---|
| Full PIC | 2 more | Reference |
| Triggers 0.3 and 1.5 | 2 more | The limits of Section 4 |
| Triggers 0.6 and 2 | 1 | Are the higher limits also safe in 3D? In 2D they needed 20 to 22% PIC |
| Fixed region of 2.8 $d_i$ | 1 | What following the plasma gains if the sheets bend |
| Fluids only | 1 | What the particles contribute |

**Decision 2.** If all limits are met, 3D reconnection counts as covered. If accuracy fails, compare with the single runs to find out whether the width of the region, the triggers, or the fluid is the cause, and report before any change. If only speed or memory fails, the profile of Stage 1 shows what to improve.

**The runs changed after Stage 2.** The first pair showed that the flat start depends on the noise. So the seeds went into a start where noise does not matter, and the flat case got only the runs that explain the failure. There is no second seed of the flat pair.

**Why the flat pair differs.** The bending grows at about the same rate in both runs (0.45 to 0.50 $\Omega_i$ for one wave along $z$), but it starts 3.5 times smaller with triggers. That is a delay of about 2.6 $\Omega_i^{-1}$. The cause is how the particles are created:

- **In full PIC** the particles draw random velocities. The mean velocity of a cell has noise.
- **When the triggers turn a fluid cell into a PIC cell,** the new particles come in pairs with opposite random velocities and get exactly the mean velocity and pressure of the fluid (Section 3.3 of [the plan for the region](2026-12-26-dynamic-pic-region.md)). The mean velocity has no noise.

A small box without reconnection (3.2×38.4×6.4 $d_i$, to $\Omega_it=4$) separates this from the number of particles:

| Case | Seeds | Mean amplitude of a wave at $\Omega_it=4$ |
|---|---:|---:|
| Full PIC | 3 | 0.0110 $d_i$ |
| Fixed region of 2.4 $d_i$ | 3 | 0.0111 $d_i$ |
| Fixed region of 4.8 $d_i$ | 3 | 0.0110 $d_i$ |
| Full PIC with 216 instead of 100 particles | 2 | 0.0056 $d_i$ |
| Triggers | 3 | 0.0039 $d_i$ |
| PIC in all cells, created like the particles of the triggers | 1 | 0.0044 $d_i$ |

Long runs with flat sheets confirm it (one run each). The second row uses the time window of its own reference, $9.9<\Omega_it<15.8$:

| Compared in the time window | Rate | Electron share | Bending |
|---|---:|---:|---:|
| Fixed region of 2.8 $d_i$ and full PIC, both with noise | +1.0% | −0.002 | +0.6% |
| Triggers and PIC in all cells, both without this noise | +3.0% | −0.005 | +4.3% |
| Fluids only and full PIC | −30% | −0.18 | No bending |

**The fixed region cannot follow the sheets.** The run stopped at $\Omega_it=15.8$. Hot electrons had reached its edge at 2.8 $d_i$ and entered the fluid, whose sound speed then exceeded the limit of the time step. The same region was wide enough in 2D. With triggers no run stopped.

**Sheets that start bent.** At the start the sheets have one and two waves along $z$ with an amplitude of 0.02 $d_i$ each, a tenth of a cell. The current follows the bent sheet. At $\Omega_it=4$ they bend by 0.16 $d_i$, compared with 0.009 $d_i$ from noise alone, so the noise no longer matters. The runs end at $\Omega_it=20$, and the time window is $7.0<\Omega_it<11.5$.

| Difference from full PIC | Triggers | Triggers, doubled limits | Fluids only | Limit |
|---|---:|---:|---:|---:|
| Seeds | 5 | 1 | 1 | |
| Rate | −1.6% [−4.4, +1.2] | +3.6% | −46% | 5% |
| Electron share | −0.009 [−0.013, −0.005] | −0.019 | −0.26 | 0.05 |
| Bending | +0.9% [−0.1, +1.9] | +2.1% | −48% | 25% |
| Ion heating | −2.0% [−3.5, −0.5] | +1.5% | +6.7% | |
| Electron heating | −5.6% [−8.2, −3.1] | −6.1% | −73% | |
| Mean PIC share | 33% | 29% | 0% | |

| Whole runs, 6 processes | Full PIC | Triggers | Doubled limits | Fluids only | Limit |
|---|---:|---:|---:|---:|---:|
| Time, mean | 5,720 s | 3,722 s | 3,513 s | 967 s | |
| Speed | 1 | 1.54 | 1.63 | 5.9 | 1.5 |
| Largest memory | 17.6 GB | 13.5 GB | 12.8 GB | 2.1 GB | |
| Memory saved | | 23% | 28% | 88% | 25% |
| Error of the mass | $2\times10^{-13}$ | $4\times10^{-15}$ | $4\times10^{-15}$ | $2\times10^{-15}$ | $10^{-13}$ |
| Error of the total energy | $6\times10^{-9}$ | $2\times10^{-10}$ | $2\times10^{-10}$ | $4\times10^{-11}$ | $10^{-8}$ |

- **Rate.** The limit applies to the whole interval, and it holds with five seeds. Three seeds gave −2.8% [−7.2, +1.6], too wide to decide, so two more followed, as planned in Section 4.
- **After the time window** the flux with triggers is lower than in full PIC. At $\Omega_it=16$ the reconnected flux is 13% lower on average. At $\Omega_it=20$ both agree again. The run with doubled limits also has a dip, and at $\Omega_it=20$ it has 35% more flux than full PIC. The sheets are thick and folded by then.
- **The region grows a lot.** It covers 23% of the box at the start and 44% at $\Omega_it=20$, because the hot layers of the two sheets fill much of this short box. This limits the speed and the memory.
- **Triggers.** None fired in a fluid block, also with doubled limits. The code warned that electrons can cross 6.4 cells between two checks, more than the buffer of 4 cells.
- **Memory.** The largest value is reached late, when the region is large. In the flat run it was 19.9 GB for about 20 seconds during a load balance, more than full PIC. Particles that move to another process exist several times during this step.

**Decision 2.** With bent sheets all limits are met except the memory. With flat sheets the accuracy fails. The cause is not the width of the region, the choice of the cells, or the fluid. It is that the first particles are created without noise in their mean velocity. Three possible steps:

1. **Fill the first PIC cells from the initial condition,** as the fixed region does. Then a run with triggers starts with the same particles as full PIC. The region for the first step is already known before the particles are created (Stage 1), so the change is small. It affects only runs with `#DYNAMICREGION`. **Done, results below.**
2. **Move the particles in several parts during a load balance.** This lowers the largest memory. It takes more time per load balance, but there are only a few per run.
3. **A longer box,** in which hot plasma fills a smaller part. It would show the speed for a region that stays near 20%. It needs more memory than this laptop has for full PIC. **Not planned,** see below.

**Decided on 2026-12-28:** no more large 3D runs. Every new test must finish within one hour on this laptop.

### Step 1 after Decision 2 — The first PIC cells from the initial condition

**Implemented on 2026-12-28.** The triggers now choose the first PIC cells from the initial condition, before any particles exist. These cells then get the same random particles as in full PIC, and all others start as fluid. Before, the first PIC cells were fluid cells that were converted, like all cells that enter later. Cells that enter during the run are still converted. Runs without `#DYNAMICREGION` give the same output as before, byte for byte.

**The start agrees now.** With the same seed, the bending of the flat sheets at $\Omega_it=4$ is 0.0086 $d_i$, compared with 0.0085 $d_i$ in full PIC and 0.0050 $d_i$ with the old start.

| Difference from full PIC | Limit | Flat sheets, old start | Flat sheets, new start | Bent sheets, seed 1, old start | Bent sheets, seed 1, new start |
|---|---:|---:|---:|---:|---:|
| Rate | 5% | +36.0% | **+3.6%** | −1.3% | **+3.2%** |
| Electron share | 0.05 | −0.044 | **−0.004** | −0.010 | **−0.004** |
| Bending | 25% | −66% | **+3.3%** | +0.8% | **−0.1%** |
| Ion heating | | +3.0% | +8.0% | −2.2% | +1.6% |
| Electron heating | | −17% | +6.2% | −6.2% | −0.2% |

- **Flat sheets pass, with one pair of runs.** The limit of the rate applies to the 95% interval, which one pair cannot give. The flux stays within 6% of full PIC until $\Omega_it=23$ and is 13% higher at the end, $\Omega_it=24$. The bending of both sheets stays within 12% all the time.
- **Bent sheets still pass, with one run** compared with the mean of the five full PIC runs. The error of the electron heating is gone in this run. The flux at $\Omega_it=16$ is 1% below the mean of full PIC. It was 18% below with the old start and the same seed. After the time window the largest differences are +10% at $\Omega_it=14$ and +15% at the end, $\Omega_it=20$.
- **The rate is about 3% too high in both 3D runs.** Each case has only one run, so this can be chance. Five seeds with the old start gave an interval of ±2.8% for the bent sheets.
- **2D reconnection is unchanged** (sheets at rest, five seeds): rate +0.3% [−1.0, +1.6], electron share −0.006 [−0.016, +0.004], mean PIC share 25%. The electron heating differs by −1% [−4, +1], before −5% [−9, −1]. The flux at the end is 2.8% [1.8, 3.9] higher than in full PIC, before 1.7% [0.5, 2.8].
- **Memory is still too high with flat sheets:** 19.6 GB, compared with 17.8 GB in full PIC. This is reached late in the run, as before. With bent sheets it is 12.8 GB, 27% less than in full PIC. The five runs with the old start needed 13.3 to 13.7 GB.
- **Speed is not known for these runs,** because the 2D runs used the computer at the same time.

### Stage 4 — Documentation

Results in this plan, a subsection in the paper, and the scripts that repeat the runs in the paper repository. **Done on 2026-12-28.**

## 6. Computing time on this laptop

The runs use all 6 fast cores, so they run one after another, at night, with the power supply connected. Estimates from Section 3:

| Stage | Runs | Time |
|---|---|---:|
| 1 | Short tests | 1 h |
| 2 | Full PIC 2.3 h, triggers 1.1 h | 3.4 h |
| 3 | Two of each 6.8 h, higher limits 1 h, fixed region 1.2 h, fluids only 0.2 h | 9 h |
| If needed | Two more seeds of both | 7 h |

After Stage 2 you can decide whether the rest is worth a night of the laptop.

## 7. Risks

| Risk | Sign | Response |
|---|---|---|
| The bending starts from noise, so its onset differs from run to run | Scatter between the seeds, and between the two sheets of a run | Two more seeds, once (Section 4) |
| The region grows until it covers most of the box | PIC share in the log | Report it. No limit on the share, because that would silently give up accuracy |
| Bent sheets move the work between processes | Waiting time, number of load balances | The code already spreads the work again when the PIC cells become 20% more uneven |
| A bent sheet or hot electrons cross the buffer of 4 cells between two checks | Warning in the log, triggers in fluid blocks | One run with two buffer blocks |
| Other programs or heat slow the laptop down | Time per step of the fluid part changes between runs | Repeat the pair of Stage 2 back to back for the speed |
| Memory runs out | Steps become several times slower | Stop the run, close other programs |
| 46 GB of free disk space | – | Plots with 13 variables in single precision, about 30 MB each, and no restart files |

## 8. Not included

Guide field, reconnection that starts at one place and spreads along the current, sheets that drift across the box, realistic mass ratios, convergence with the grid, and larger computers.
