# Reconnection in 3D on several processes

December 27, 2026 · Plan for the second test problem of [the PIC–fluid project](2026-12-22-pic-multifluid.md). Only short timing tests and 2D runs are done (Section 3). The limits in Section 4 are fixed before the first long 3D run.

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

### Stage 2 — One pair of runs

Full PIC and triggers (drift > 0.3 or $T_e$ > 1.5 times its inflow value, one block of buffer), one seed each. Replay the triggers on the plots of full PIC.

**Decision 1.** Continue only if the sheets of full PIC bend by more than 0.2 $d_i$ (one cell, root mean square) before the end of the time window. Otherwise this box tests little that 2D did not, and I propose a different problem before spending more nights: a longer box, or a perturbation that is limited in $z$, which needs a small new option in `GemIC`.

### Stage 3 — The comparison

| Case | Seeds | Purpose |
|---|---:|---|
| Full PIC | 2 more | Reference |
| Triggers 0.3 and 1.5 | 2 more | The limits of Section 4 |
| Triggers 0.6 and 2 | 1 | Are the higher limits also safe in 3D? In 2D they needed 20 to 22% PIC |
| Fixed region of 2.8 $d_i$ | 1 | What following the plasma gains if the sheets bend |
| Fluids only | 1 | What the particles contribute |

**Decision 2.** If all limits are met, 3D reconnection counts as covered. If accuracy fails, compare with the single runs to find out whether the width of the region, the triggers, or the fluid is the cause, and report before any change. If only speed or memory fails, the profile of Stage 1 shows what to improve.

### Stage 4 — Documentation

Results in this plan, a subsection in the paper, and the scripts that repeat the runs in the paper repository.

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
