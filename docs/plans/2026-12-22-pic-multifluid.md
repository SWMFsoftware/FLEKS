# A shared Maxwell solver for local PIC and two-fluid regions in FLEKS

Updated December 30, 2026 · Design, reproducible tests, and status of the fluid mode in FLEKS

## Project goal

Reduce the time and memory required for large FLEKS simulations while retaining particle-in-cell (PIC) accuracy where kinetic effects influence the scientific results. FLEKS should switch regions dynamically between full PIC and a particle-free two-fluid model that evolves electrons and ions separately and retains the inertia of both species. Both models must use the same semi-implicit Maxwell solver across the entire domain.

For example, in a magnetic reconnection simulation, FLEKS should use fluids in the upstream plasma wherever the fluid closure is accurate, keep the electron diffusion region kinetic, and move the PIC region as the current sheet evolves. It should restore particles early enough for the velocity distribution to develop before it affects the reconnection dynamics.

**Success criteria.** Compare with full PIC on the same hardware over the same simulated time. The adaptive run should reduce wall time and peak memory while keeping key observables, such as reconnection rate and electron–ion energy partition, within agreed error tolerances. Track mass, charge, momentum, and energy through every switch and check for artificial heating, charge layers, and wave reflections at the interface.

## Constraint: do not change the PIC algorithm

**This project must not change the original FLEKS PIC algorithm.** The fluid solvers adapt to PIC, never the reverse. This rule applies to every phase and overrides any other statement in this plan.

- **Do not change** the particle mover, the current and mass-matrix deposition, the time levels of particles and fields, the magnetic field used to rotate particles, `rhoTheta`, or the Gauss's law correction of particles.
- **Do not implement an implicit PIC drift current.** This means replacing the convective part $\rho_q\mathbf U$ of the deposited PIC current by $\mathbf U\,\nabla\cdot\bar E/(4\pi)$, or by any other term that depends on the new electric field. Do not add it as an input option or as an experiment. An earlier draft proposed it to reduce heating in drifting plasma, and the proposal was rejected. It alters the PIC current, breaks the match between current and particle work, and loses exact energy conservation.
- **Allowed:** adding the fluid current and fluid response to the shared field solve, reading particle moments, adding or removing particles at an interface or during a mode switch, and choosing values of existing input parameters.
- **Test:** with no fluid cells, results must be identical to those of the code before this project, for the same input, build, and MPI layout.

## Current status

**Implemented.** FLEKS can replace the particles of some or all species by five-, six-, or ten-moment fluids that use the existing implicit Maxwell solver (Phase 1). Particles and fluids can share all cells, and a species can change from one to the other between sessions (Phase 2). With `#PICREGION`, all species are particles inside a fixed region and fluids outside (Phase 3, step 2). With `#DYNAMICREGION`, the code chooses this region during the run (Phase 4). The commands are documented in [PARAM.XML](../../PARAM.XML). It works on a periodic, uniform, single-level grid in 2D and 3D, with MPI and restart. PIC is unchanged.

| Phase | State |
|---|---|
| 0A, linear checks | Done, except the PIC heating with the intended production settings |
| 0B, nonlinear prototype | Main tests pass. PIC comparisons of shocks, mirror and firehose saturation, and mass ratios above 100 are open |
| 0C, profile | Done on a laptop for GEM decks, with the study of reduced particles per cell (Section 3.5). The target hardware is open |
| 1, full-domain fluid | Implemented and tested on CPUs |
| Six moments ($p_\parallel$, $p_\perp$) | Implemented and tested in FLEKS as `nMoment` = 6 (Section 2.11) |
| 2, mixed response, charge correction, conversion | Done for whole species in all cells in FLEKS (Section 6). Fixed regions are in phase 3 |
| 3, particle exchange across fixed interfaces | Fixed regions run in FLEKS in 2D and 3D (Section 6). The GEM comparison with 21.9% PIC passes. It is 1.9 to 2.3 times faster than full PIC and uses 45% less memory. Strong fields, shocks at the interface, and larger machines are open |
| 4, region that changes during the run | Done in [a plan of its own](2026-12-26-dynamic-pic-region.md). GEM with sheets at rest and drifting agrees with full PIC with 25% PIC cells. The drifting run is 1.67 times faster than with a fixed region on the path of the sheets, and 1.9 times faster than full PIC. [3D reconnection on 6 processes](2026-12-27-3d-reconnection.md) agrees with full PIC if the sheets start slightly bent. If only noise bends them, it agrees since the first PIC cells start with the same particles as full PIC (one pair of runs). Other problems are open |

**Where it is documented.**

| Content | Location |
|---|---|
| Algorithm as implemented | Section "Moment fluids" of [Algorithm.tex](../../doc/Algorithm.tex) |
| Input parameters and limits | `#MOMENTFLUID`, `#PICREGION` and `#DYNAMICREGION` in [PARAM.XML](../../PARAM.XML) |
| Derivation, prototype tests, results, open items | This plan |
| Problems found in review and their fixes | Phase 1 in Section 6 |
| Regression tests | [moment_fluid](../../tests/basic/moment_fluid/README.md) and [restart](../../tests/basic/restart/README.md) |

**Baseline and next step.** Production PIC runs start with about 100 particles per cell and species everywhere, so this is the baseline for the speedup. PIC with fewer particles upstream is not an alternative in practice. The target is a problem where PIC covers 20% of the cells. The costs of Section 3.5 gave an estimate of 4.1× (five moments) or 3.7× (ten) for such a run. **The first measurement in FLEKS gives 2.5× and 2.3×** on one core with 20.5% PIC, and 40% less memory (Phase 3 in Section 6). **A GEM run with 21.9% PIC and ten moments is 2.3× faster than full PIC at the start and 1.9× at the end** on one core, 2.2× on four, with 45% less memory on one core. Its reconnection rate agrees within 1% (step 3 of Phase 3). This is above the 1.3× threshold. The profile after step 3 shows where the rest of the estimated speedup is lost.

**The main numerical challenge is consistency across the grid.** A fluid moving across a magnetic field can develop spurious waves even when the implicit solve converges. A face current can preserve Gauss's law while those waves still grow. Sections 3.6–3.7 summarize the evidence and Appendix A reproduces the combined test. The scheme in Sections 2.6–2.10 passes charge continuity, field–matter work, and moving-plasma stability together. It also works next to a PIC region in the prototype and in FLEKS (Phase 3).

**Known limit of mixed runs.** The original PIC algorithm heats a plasma that drifts quickly across a magnetic field when the time step is large. A mixed run inherits this heating in its PIC regions. Section 2.8 gives the measurements and explains how to choose the operating range. PIC itself stays unchanged.

## 1. Design choices

Both regions contribute current to the existing GMRES electric field solver and share the nodal electric field and cell-centered magnetic field.

The first implementation assigns both species the same mode on fixed physical blocks. Store the mode separately from `activeRegion` and transfer it by physical location when AMReX repartitions boxes. Start with a single level, periodic boundaries, nonrelativistic motion, and no external sources. Target smooth magnetized waves and inflow far from reconnection sites. Keep shocks, sheaths, strong beams, and electron diffusion regions in PIC.

### Why these choices

| Choice | Reason | What would change the decision |
|---|---|---|
| One Maxwell system with massive electrons and ions | Both descriptions produce an affine current response to the same electric field. Adding those responses preserves electron inertia and displacement current and avoids matching two field equations at a moving boundary. | A shared solver still permits a jump in discrete susceptibility. Measure that jump before moving particles across the interface. |
| Five- and ten-moment models in one scheme | They differ only in the pressure equation. Five moments isolate errors in field coupling. Ten moments keep the pressure anisotropy that PIC delivers at an interface. | If heat flux or non-Maxwellian structure matters in the intended fluid region, retain PIC there. |
| Switch both species together on physical blocks | One ownership map reduces the number of interfaces, and the physical location survives MPI redistribution. | Allow independent species masks only if the savings justify the extra charge and timing checks. |
| Conservative finite volumes and adjoint field transfers | A shared face flux cancels exactly between neighbors. Adjoint transfers make the grid work equal to the material work. | Compare different placements of fluid variables if high-frequency modes decouple. Preserve both identities in each variant. |
| Centered midpoint with averaged B as a provisional reference | A common midpoint includes density transport in the current, couples pressure to the Lorentz force, and yields a checkable energy identity. | Outer iterations can be expensive and midpoint pressure can be biased. Compare with time-refined solutions and analytic equilibria before selecting an integrator. |

The first experiments use a fixed periodic grid so that boundary injection, AMR transfers, and time-step changes cannot hide errors in the material update. Measure throughput at equal physical accuracy before developing a moving interface.

Use FLEKS normalized units with $c=1$. Let $h=\Delta t$, $a_s=q_s/m_s$, $\rho_s$ denote mass density, and $\rho_q$ denote net charge density. A five-moment species stores

$$
U=(\rho,\mathbf m,\mathcal E),\qquad \mathbf m=\rho\mathbf u,\qquad
p=(\gamma-1)(\mathcal E-|\mathbf m|^2/(2\rho)).
$$

Start with $\gamma=5/3$ and three velocity components. This closure assumes isotropic pressure and negligible heat-flux divergence. In a weakly collisional plasma, parallel heat transport can invalidate the closure even when pressure is isotropic. A ten-moment species replaces the scalar pressure by a symmetric tensor $P$ with $\mathcal E=|\mathbf m|^2/(2\rho)+\tfrac12\mathrm{tr}P$. Sections 2.1–2.5 describe the five-moment reference scheme. Section 2.7 defines both pressure equations.

## 2. Provisional centered reference algorithm

### 2.1 Grid and finite-volume fluxes

Store conserved variables at cell centers. Let $W$ average nodal fields onto cells. Deposit with the volume-weighted adjoint $W^\dagger=V_g^{-1}W^TV_c$. Verify the adjoint identity with random vectors on a periodic single-level grid. Count only active directions and merge periodically equivalent nodes in FLEKS's one-cell-thick 2D configuration.

For a face with unit normal $\mathbf n$, use the Euler flux

$$
F_n(U)=(m_n,\ \mathbf m u_n+p\mathbf n,\ (\mathcal E+p)u_n).
$$

For smooth waves, average the two adjacent cell-centered physical fluxes. In 2D and 3D, then average each face flux with weights $[1,2,1]/4$ along every active transverse direction. Apply this to the mass, momentum, and energy fluxes, including pressure and pressure work, and set $L(U)=-\mathrm{div}_{FV}F$. The averaged flux is still shared by the two neighboring cells, so the update stays conservative. This gives second-order spatial accuracy without high-frequency damping. Use it first because its Fourier symbol separates field coupling errors from numerical viscosity. It leaves grid-scale modes undamped, so a successful smooth-wave test alone cannot qualify it for interface runs.

**The transverse average is required.** Without it, the divergence that moves charge differs from the divergence of the nodal current in Ampère's law. The table shows the maximum $\rho(G)-1$ for the converged midpoint update over 1,000 random wavevectors, drift directions, and field directions with $|U_0|h/\Delta x=0.3$, $c_{s,e}h/\Delta x=0.1$, $ch/\Delta x=10$, $\omega_{pe}h=10$, and $|\Omega_e|h=2$. There is no GL correction, which might reduce the growth but should not be needed for stability.

| Fluid operators | 1D | 2D | 3D |
|---|---:|---:|---:|
| Raw B, averaged flux | 0.0035 | 0.0083 | 0.020 |
| Averaged B, plain face flux | < 1e-10 | 0.38 | 0.49 |
| Averaged B, averaged flux | < 1e-10 | < 1e-10 | < 1e-10 |

With plain fluxes, 2D modes with at least eight cells per wavelength along each axis still grow by up to 0.065 per step. Section 3.6 explains why the last row is stable. Reproduce the table with [the magnetized drift test](check_magnetized_drift.py).

    python3 docs/plans/check_magnetized_drift.py

**Dissipation.** Section 2.9 gives the method for steep gradients. The reconstruction methods below are not qualified. Monotonized central (MC) reconstruction limits slopes near extrema, and local Rusanov dissipation uses the larger of the two values of $|u_n|+\sqrt{\gamma p/\rho}$ without a full characteristic decomposition. These are useful properties near sharp gradients. However, the unlimited MUSCL–Rusanov variant fails the moving-plasma tests in Section 3.7. Test the nonlinear limiter and any first-order fallback separately, including cells where the stencil changes. Reject and count steps with nonpositive density or pressure. Never reset energy silently.

### 2.2 Outer iteration

**Predict the midpoint.** Initialize $Y^{(0)}=U^n$ and $B_*^{(0)}=B^n$. Every iteration starts from the same state at $t^n$. Compute $L=L(Y^{(r)})$. For the fluid force only, form $\mathcal B^{(r)}=WW^\dagger B_*^{(r)}$ on the periodic uniform grid. This averages B from cells to nodes and back to cells, consistent with sampling the existing nodal B at a cell center. Recompute it from the current iterate each time. Keep the unfiltered cell field in Maxwell's equations and the field energy. Section 3.6 explains why the distinction matters.

$$
\rho_*=\rho^n+\tfrac h2 L_\rho,\qquad
\mathbf m_0=\mathbf m^n+\tfrac h2 L_m,\qquad
\mathbf b_s=\tfrac h2 a_s \mathcal B^{(r)}.
$$

Define $\alpha_b z=(z+z\times b+(z\cdot b)b)/(1+|b|^2)$. Applying the magnetic force to momentum gives

$$
\mathbf m_*=\mathbf m_0+\tfrac h2 a_s(\rho_* WE_*+\mathbf m_*\times \mathcal B^{(r)})
=\alpha_b(\mathbf m_0+\tfrac h2 a_s\rho_*WE_*).
$$

**Assemble the fluid response.** The tentative current and mass matrix are

$$
\hat J_f=\sum_s W^\dagger a_s\alpha_b\mathbf m_0,\qquad
M_f=\sum_s W^\dagger(\tfrac h2 a_s^2\rho_*\alpha_b)W .
$$

Each cell contributes a $3\times3$ block for each pair of corner nodes, matching the existing `nodeMM` stencil. Add the PIC contributions to form $\hat J$ and $M$. With $\theta=1/2$ and $C$ the node-to-cell curl, solve

$$
(I+\tfrac{h^2}{4}C^\dagger C+2\pi h M)E_*
=E^n+\tfrac h2 C^\dagger B^n-2\pi h\hat J .
$$

**Recover the midpoint state.** Substitute $E_*$ into the momentum equation, then update

$$
B_*^{(r+1)}=B^n-\tfrac h2 CE_*,
\qquad
\mathcal E_*=\mathcal E^n+\tfrac h2
[L_{\mathcal E}+a_s\mathbf m_*\cdot WE_*].
$$

Set $Y^{(r+1)}=(\rho_*,\mathbf m_*,\mathcal E_*)$. On convergence, advance each of $U,E,B$ by $X^{n+1}=2X_*-X^n$. For the reference calculation evaluate pressure from the midpoint conserved variables. Section 2.4 tests when this choice fails. Reject any step with nonpositive endpoint density or pressure.

**Mixed runs.** Cache PIC deposits once per step at the native $x^{n+1/2},v^n,B^n$. Push particles only when accepting the step. The fluid uses the spatially averaged midpoint magnetic field. Measure mixed-mode accuracy with a time-varying magnetic field, since the two magnetic forces use different time levels. PIC keeps its own rotation with $B^n$.

**Stopping rule.** Substitute the candidate state into the complete midpoint equations. Monitor dimensionless residuals for each species and the fields, and track charge continuity separately. Normalize by background density, thermal momentum, energy, and field scales to avoid division by zero. Start reference runs with an outer tolerance of $10^{-10}$ and a relative linear tolerance of $10^{-12}$. Repeat with both tightened tenfold. Keep the per-step solution error below the local truncation error, scaling at least as $O(h^3)$ in smooth regions. On persistent failure, roll back the full step, halve $h$, and reconstruct half-step particle positions. Report failure directly in fixed-step tests.

### 2.3 Energy balance and field matrix

With periodic boundaries, fluxes through shared faces cancel. Using the same coefficients in assembly and recovery gives a fluid energy increment of $h\langle E_*,\hat J_f+M_fE_*\rangle_g$. Use a matching gather and deposition pair for PIC. Taking the inner product of Maxwell's update with the midpoint fields cancels the curl terms and gives

$$
\Delta\left[\frac{\|E\|^2+\|B\|^2}{8\pi}
+\sum_{s,c}V_c\mathcal E_{s,c}+K_{PIC}\right]=0 .
$$

This identity assumes complete interface accounting, exact linear solves, and no extra filtering, resampling, or energy repairs. It can hold even before outer convergence if the last iteration uses consistent work and current. **Energy conservation alone cannot establish stability.** Check combined field and material momentum separately. Exact total momentum conservation is not assumed for ECSIM.

Since $\mathrm{sym}(\alpha_b)=(I+bb^T)/(1+|b|^2)$ is positive definite, positive densities give a periodic field matrix whose symmetric part is bounded below by the identity. The Hall term makes the matrix nonsymmetric, so this bound does not predict GMRES iteration counts. Initially disable `coefDiff`, smoothing, field upwinding, and the comoving formulation. Verify the actual settings. Track energy changes separately when restoring defaults.

### 2.4 Pressure bias when the time step underresolves gyromotion

Consider a source-only test with constant density, prescribed uniform B, zero E, and no transport. A magnetic kick preserves endpoint kinetic energy. With $b=|\Omega_c|h/2$, the midpoint of the two endpoint velocities satisfies $|u_{\perp,*}|^2=|u_\perp^n|^2/(1+b^2)$. The midpoint total energy is unchanged, so the inferred pressure is

$$
p_*-p^n=(\gamma-1)\frac{\rho |u_\perp^n|^2}{2}\frac{b^2}{1+b^2}.
$$

At $b=1$ the midpoint equation of state assigns half the perpendicular bulk kinetic energy to internal energy. At $b=10$ it assigns about 99%. This is a stage pressure error. The isolated rotation leaves the endpoint pressure unchanged. A uniform test hides the effect on fluxes because the error has no gradient.

Compare three treatments on the same mesh and time steps.

1. Keep the conserved midpoint pressure as a control because it follows directly from the reference scheme.
2. Use $(p^n+p^{n+1})/2$ in both pressure and pressure-work fluxes. It is second-order for smooth resolved motion and exact in the pure rotation test. Recompute the endpoint inside each iteration and recheck convergence.
3. Predict pressure from a separate internal-energy equation including compression work. This avoids subtracting large kinetic energies in cold flows. Retain conservative total energy and measure disagreement with the auxiliary pressure, including across compressions.

First check pure rotation. Then prescribe a smooth transverse velocity amplitude varying along the field and uniform initial pressure. Compare the induced parallel force, density, and heating against a time-resolved reference through several gyroperiods. Sweep $b$ from 0.1 to 100. Reject any treatment that introduces appreciable pressure-driven transport in the intended operating range. Establish the error budget from the target wave and heating measurements before selecting a closure.

### 2.5 Why test a single field solve?

Repeated global Krylov solves can cost more than the particles they replace. A Strang composition gives the transport solver two half steps around one shared electromagnetic update. It also keeps magnetic rotation out of the pressure calculation during transport. Let $H$ and $S$ denote the dimensionless linear operators defined in Section 3.1. The comparison uses

$$
T(z)=I+z+z^2/2+z^3/6,\qquad
G_{\rm split}=T(H/2)(I-S/2)^{-1}(I+S/2)T(H/2).
$$

Here $T$ is the linear stability polynomial of three-stage SSPRK3. It is inexpensive, explicit, and admits a finite interval of stability along the imaginary axis. A two-stage explicit second-order update would already amplify undamped acoustic waves. For the nonlinear prototype, transport all Euler fluxes including pressure and pressure work in the half steps. Hold density fixed in the central electromagnetic step. Use the transported momentum in the current and pair the field work with the same midpoint momentum. One linear solve requires a prescribed magnetic coefficient, for example $B^n-hCE^n/2$ in a resolved smooth regime. Validate this predictor separately in stiff fields.

The composition is formally second-order for smooth, resolved dynamics. Pressure and magnetic forces act at different stages, so equilibria and charge continuity need independent checks. **The centered variant above fails the drift test in Section 3.3.** Keep it as a diagnostic control. A revised one-solve scheme must account for the difference between time-integrated transport current and the current used in Ampère's law, then pass the full stability tests before nonlinear development.

### 2.6 Implemented scheme: one implicit scheme for both moment models

Five- and ten-moment species use the same time step and differ only in the pressure equation (Section 2.7). Like a PIC species, each one returns a current that is affine in the unknown midpoint field $\bar E$, so any mix of five-moment, ten-moment, and PIC species shares one field equation. The scheme is implicit midpoint with products of two midpoint unknowns linearized about known data. Every stored fluid variable, $E^n$, and $B^n$ sits at an integer step, so startup, restart, and a change of $h$ need no extra data.

**Notation.** $\mathbf G=DW^\dagger$ is the centered cell gradient with the transverse averaging of Section 2.1, where $D$ is the node-to-cell gradient. $\mathcal B=WW^\dagger B$ is the averaged magnetic field and $a=q_s/m_s$. $P$ is the pressure tensor, equal to $pI$ for five moments. Bars mark midpoint values and species subscripts are dropped. For a mass flux $\mathbf M$ and a vector $\mathbf v$ define

$$
A(\mathbf M,\mathbf v)=\tfrac12[\mathbf G\cdot(\mathbf M\mathbf v)+\mathbf M\cdot\mathbf G\mathbf v-\mathbf v\,\mathbf G\cdot\mathbf M],\qquad
\Pi(\mathbf M,\mathbf v)=A(\mathbf M,\mathbf v)+\mathbf v\,\mathbf G\cdot\mathbf M .
$$

$A$ approximates $\mathbf M\cdot\nabla\mathbf v$. Summed over all cells, $\mathbf v\cdot A=-\tfrac12|\mathbf v|^2\,\mathbf G\cdot\mathbf M$, as for the continuous operator, so advection only moves kinetic energy. $\Pi$ is the divergence of a shared face momentum flux.

**Step 1. Predict the density** used to linearize the momentum equation, $\tilde\rho=\rho^n-\tfrac h2\mathbf G\cdot\mathbf m^n$.

**Step 2. Solve for the midpoint.** The unknowns are $\bar E$ and, for each species, $\bar{\mathbf u}$, $\bar\rho$, and $\bar P$.

$$
\bar{\mathbf u}=\mathbf u^n-\frac{h}{2\tilde\rho}[N(\bar{\mathbf u})+\mathbf G\cdot\bar P]
+\frac{ha}2[W\bar E+\bar{\mathbf u}\times\mathcal B^n+\mathbf u^n\times(\bar{\mathcal B}-\mathcal B^n)],
$$

$$
N(\mathbf v)=A(\tilde\rho\mathbf u^n,\mathbf v)+A(\tilde\rho\mathbf v,\mathbf u^n)-A(\tilde\rho\mathbf u^n,\mathbf u^n),
$$

$$
\bar{\mathbf M}=\tilde\rho\bar{\mathbf u}+\mathbf u^n(\bar\rho-\tilde\rho),\qquad
\bar\rho=\rho^n-\tfrac h2\mathbf G\cdot\bar{\mathbf M},
$$

$$
\bar B=B^n-\tfrac h2C\bar E,\qquad
\bar E=E^n+\theta h\Big(C^\dagger B^n-\theta h\,C^\dagger C\bar E-4\pi\sum_sa_sW^\dagger\bar{\mathbf M}_s-4\pi\bar J_{PIC}\Big),
$$

together with the pressure equation of Section 2.7. As in the existing PIC solver, $\bar E$ stands for $E^{n+\theta}$. Use $\theta=1/2$ (Section 2.8).

**Solving Step 2 in passes.** The code alternates transport and field solves a fixed number of times, `nPass`, 6 by default. Start with $\bar E=E^n$ and the fluid state at $t^n$. Each pass does the following.

1. **Transport.** Evaluate $N$, $\mathbf G\cdot\bar P$, $\mathbf G\cdot\bar{\mathbf M}$, the pressure terms, and $\bar B-B^n=-\tfrac h2C\bar E$ from the last pass. Apply the local rotations, with $\alpha_b$ and $\mathbf b=\tfrac h2a\mathcal B^n$ for the velocity. Leave out the force $W\bar E$. This gives new $\bar\rho$ and $\bar P$, a velocity $\mathbf u^*$, and the current $J^*$ for $\bar E=0$.
2. **Field solve.** Solve for $\bar E$ with GMRES. The matrix holds the field terms, `nodeMM`, and the local fluid response $\delta J=\tfrac h2a^2W^\dagger[\tilde\rho\,\alpha_bW\bar E]$. The response is a stored $3\times3$ matrix per cell, summed over species, so a product needs no transport and no extra ghost exchange.
3. **Kick.** Set $\bar{\mathbf u}=\mathbf u^*+\tfrac h2a\,\alpha_bW\bar E$.

Each solve starts from the last $\bar E$. All passes are solved to the same absolute error, so later passes need fewer iterations. This error is the solver tolerance times the largest residual so far, normally the first, but at least 100 times the machine precision times the largest of the right-hand side, the current term, and the current that the species would carry at their flow plus sound speed, without cancellation. The first residual alone is not a safe scale. In a pair plasma at rest whose species have different closures, the currents cancel exactly in the first pass but not in later ones. The right-hand side alone is too small for the roundoff at large $\omega_{pe}h$, where the current and the fluid response to $\bar E$ nearly cancel. The third scale matters where the currents of the species cancel, as in a sound wave of a pair plasma. Without it GMRES spent all its iterations on roundoff, and the code could stop because the passes seemed not to converge. The error of the passes shrinks by a factor of roughly $\tfrac h2(|\mathbf u|+c_{\rm fast})\|\mathbf G\|$, with $\|\mathbf G\|\le(\sum_d\Delta x_d^{-2})^{1/2}$.

An earlier draft put a fixed number of transport sweeps inside every matrix–vector product. Both forms converge to the same step. The passes are simpler and move the ghost exchanges out of GMRES, at the price of several cheaper solves. The tables call the older form *joint sweeps*.

**Step 3. Accept.** Use the state after the last pass. Let $\mathbf L=2(\bar{\mathbf u}-\mathbf u^n)+\tfrac h{\tilde\rho}[N(\bar{\mathbf u})+\mathbf G\cdot\bar P]$ be the Lorentz impulse per unit mass and $\bar e$ the midpoint internal energy, $\bar p/(\gamma-1)$ or $\tfrac12\mathrm{tr}\bar P$. Then

$$
\rho^{n+1}=\rho^n-h\,\mathbf G\cdot\bar{\mathbf M},\qquad
\mathbf m^{n+1}=\mathbf m^n+\bar\rho\,\mathbf L-h[\Pi(\bar{\mathbf M},\bar{\mathbf u})+\mathbf G\cdot\bar P],
$$

$$
\mathcal E^{n+1}=\mathcal E^n+ha\,\bar{\mathbf M}\cdot W\bar E
-h[K+\bar{\mathbf u}\cdot(\mathbf G\cdot\bar P)+\bar P:\mathbf G\bar{\mathbf u}+\mathbf G\cdot(\bar e\bar{\mathbf u})],
$$

with $B^{n+1}=B^n-hC\bar E$. Let $r$ be the residual of the field equation for the accepted current, including the diffusive current of Section 2.9. Then $E^{n+1}=[\bar E+r-(1-\theta)E^n]/\theta$. Adding $r$ makes Ampère's law, and with it Gauss's law, exact for any solver tolerance. Every term is known, so no further solve is needed. If $\mathbf G_{ij}$ are the antisymmetric coefficients of $\mathbf G$, the kinetic energy flux divergence is

$$
K_i=\sum_j\mathbf G_{ij}\cdot(\bar{\mathbf M}_i+\bar{\mathbf M}_j)\,\tfrac14(\mathbf u_i^n\cdot\mathbf u_j^n+\mathbf u_i^{n+1}\cdot\mathbf u_j^{n+1}).
$$

The new internal energy is $e^{n+1}=\mathcal E^{n+1}-|\mathbf m^{n+1}|^2/(2\rho^{n+1})$.

**Properties.**

- **Charge.** The same $\bar{\mathbf M}$ updates density and enters Ampère's law, and $\mathbf G\cdot=D_EW^\dagger$. The fluid Gauss residual is preserved to roundoff for any number of passes and any solver tolerance.
- **Energy.** All fluid energy fluxes are shared between cells, and the work $a\bar{\mathbf M}\cdot W\bar E$ is exactly what the field loses at $\theta=1/2$. Fluid plus field energy is conserved for any number of passes, up to the solver tolerance. Time errors in kinetic energy appear as heat, so monitor the energy partition.
- **Momentum.** Fluid momentum changes only through the Lorentz force. Total fluid plus field momentum is not exactly conserved.
- **Stability.** With converged passes the linearized step equals the midpoint update of the full operator to 3e-14. By Section 3.6 it adds no instability in a uniform plasma with isotropic pressure. The linear tests found no limit from the sound speed or from the plasma, cyclotron, or light-wave frequencies. The passes must still converge, which limits the flow and thermal speeds (Section 2.9), and accuracy requires resolving the modes of interest.
- **Gyration.** Pressure has its own equation and is never taken from a partly cancelled midpoint velocity, so the bias in Section 2.4 does not arise.

**Linear tests.** The table gives the largest growth per step over random wavevectors, drifts, and field directions in 1D–3D at $\omega_{pe}h=1$, 10, and 100, with the other parameters of Section 2.1. Reproduce it with [the magnetized drift test](check_magnetized_drift.py).

| Variant | Five moments | Ten moments |
|---|---:|---:|
| Transport solved | < 1e-11 | < 1e-11 |
| Transport solved, five times the sound speed | < 1e-11 | < 1e-11 |
| Ten joint sweeps | 7e-10 | 4e-9 |
| Eight joint sweeps | 2e-6 | 2e-6 |
| Six joint sweeps | 9e-7 | 2e-6 |
| Four joint sweeps | 1e-3 | 1e-3 |
| Eight passes | 1e-7 | 4e-7 |
| **Six passes, the default** | 9e-6 | 9e-6 |
| Four passes | 2e-4 | 3e-4 |
| Three passes | 1e-3 | 1e-3 |
| Two passes | 2e-2 | 2e-2 |
| Known $B^n$ in the fluid force | 0.12 | 0.12 |
| Pressure force from an explicit half step | < 1e-11 | 3e-4 |
| $\theta=0.51$ | 7e-5 | 7e-5 |

Six passes leave a growth of at most 9e-6 per step, or 1% in 1,000 steps. Use eight for much longer runs, with the lower limit of the time step in Section 2.9. Test the count again whenever the largest flow or thermal Courant number rises. The explicit half-step pressure of an earlier draft works only for five moments. Taking the drift current from half-step density also fails, with growth up to 0.04.

### 2.7 Pressure equations

**Five moments.** With $p^n$ known, solve in the same passes

$$
\bar p=p^n-\tfrac h2[Q(\mathbf u^n,\bar p)+Q(\bar{\mathbf u},p^n)-Q(\mathbf u^n,p^n)],\qquad
Q(\mathbf u,p)=\mathbf u\cdot\mathbf Gp+\gamma p\,\mathbf G\cdot\mathbf u .
$$

After Step 3 set $p^{n+1}=(\gamma-1)e^{n+1}$. Electric and magnetic forces do not enter because they do not change an isotropic pressure.

**Ten moments.** Store $(\rho,\mathbf m,P)$ with six components $P_{ij}=m\int(v_i-u_i)(v_j-u_j)f\,d^3v$. Transport and magnetic rotation of the tensor are

$$
F(\mathbf u,P)_{ij}=\mathbf u\cdot\mathbf GP_{ij}+P_{ij}\mathbf G\cdot\mathbf u+P_{ik}\mathbf G_ku_j+P_{jk}\mathbf G_ku_i,\qquad
R(P,\mathbf B)_{ij}=\epsilon_{jkl}P_{ik}B_l+\epsilon_{ikl}P_{jk}B_l .
$$

The midpoint tensor satisfies

$$
\bar P=P^n-\tfrac h2[F(\mathbf u^n,\bar P)+F(\bar{\mathbf u},P^n)-F(\mathbf u^n,P^n)]
+\tfrac{ha}2[R(\bar P,\mathcal B^n)+R(P^n,\bar{\mathcal B}-\mathcal B^n)]
-\tanh\big(\tfrac{h\nu}2\big)\big(\bar P-\tfrac13\mathrm{tr}(\bar P)I\big).
$$

In each pass, evaluate $F$ from the last pass and solve for the terms with $\mathcal B^n$ and $\nu$ in each cell. Section 2.10 gives the $6\times6$ system. The rotation keeps the trace and needs no resolution of the gyroperiod for stability. After Step 3 restore the conservative energy without changing the shape of the tensor,

$$
P^*=2\bar P-P^n,\qquad P^{n+1}=P^*\,\frac{2e^{n+1}}{\mathrm{tr}P^*} .
$$

**Heat-flux closure.** The last term of the midpoint equation relaxes the tensor toward isotropy at $\nu=v_{th}|k_0|$. The hyperbolic tangent makes the anisotropy decay by exactly $e^{-\nu h}$ per step without overshoot at large $\nu h$. This is the local closure of [Wang et al.](https://arxiv.org/abs/1409.0262). It preserves the trace, so it does not affect total energy. The wavenumber $k_0$ is a model parameter. The input `closureK0` sets $k_0d_s$ with the local inertial length $d_s$, and 0 switches the closure off. Start from 1, calibrate it for each species against PIC, and report the sensitivity. With $\nu=0$ the model reduces to the double-adiabatic response in strong fields. A large $\nu$ gives the five-moment model.

**Which model to use.** Use five moments where collisions or mixing keep the pressure isotropic, and as the reference for testing. Use ten moments where magnetized compression, shear, or flow into a reconnection region drives anisotropy, and as the layer next to PIC. Neither model describes beams or wave–particle resonance. The six-moment model of Section 2.11 lies between the two. Select the model per species with an input option and share one implementation of Section 2.6.

**Positivity.** Without the method of Section 2.9, reject the step if $\rho^{n+1}$ or $e^{n+1}$ is not positive, or if $P^{n+1}$ has a nonpositive eigenvalue. Strong shear, or unresolved gyration of a nearly singular tensor, can violate it. Section 2.9 replaces rejection by retries and conservative repairs.

**Nonlinear tests.** [The 1D prototype](check_moment_solvers.py) advances any mix of five-moment, ten-moment, and PIC species with one field solve in one spatial dimension and three velocity components. It runs its tests in parallel in about two minutes. Unless noted, the tables use converged or ten joint sweeps. The pass solver gives the same orders, and its $\bar E$ differs from the converged one by 1e-4, 1e-7, and 1e-10 after 2, 4, and 6 passes.

    python3 docs/plans/check_moment_solvers.py

| Test | Five moments | Ten moments |
|---|---|---|
| Nonlinear waves with oblique drift, 200 steps | Mass, energy, and Gauss residual change by less than 1e-14 | Same, also with only four sweeps |
| Translation of a 50% neutral density variation, 100 steps | Pressure error 3e-12 | 4e-12 |
| Time refinement at fixed grid | Orders 1.91 and 2.00 | 1.91 and 2.00 |
| Cross-field drift with noise, 1,000 steps, uniform and 50% density variation | No growth, also with ten sweeps | Same |
| One step with $\lvert\Omega_e\rvert h=20$, relative pressure change | 7e-10. Section 2.4 predicts a midpoint error of 5.0 | 1e-7 |
| GMRES products at tolerance 1e-6, relative to a local mass matrix without drift and pressure | 1.00–1.02 | 1.00–1.02 |

The last test compresses electrons across a strong field in a fast wave and measures $d\ln P/d\ln n$. It shows the physics that ten moments add.

| Model | Perpendicular | Parallel |
|---|---:|---:|
| Double-adiabatic theory | 2 | 1 |
| PIC, 1,024 particles per cell | 2.02 | 0.98 |
| Ten moments | 2.00 | 1.00 |
| Five moments | 1.67 | 1.67 |

**Limits.**

- The equations above have no dissipation. Section 2.9 adds it for steep gradients.
- The equal GMRES counts exclude transport. Section 3.5 gives the measured cost.
- For $p_\parallel/p_\perp=1.5$ and 3 at rest, ten moments grow by 5e-5 and 2e-4 per step. This is the growth of the ten-moment equations themselves, reproduced to all printed digits, and not a numerical error (Phase 0A). Whether the kinetic plasma grows equally fast has not been checked.
- The heat-flux closure was tested for linear stability, for its exact decay rate, and in current sheets, but not against PIC. Preconditioning is untested.

### 2.8 Compatibility with the PIC solver

**One field solve.** All species use the same $\bar E=E^{n+\theta}$, the same nodal $E$, and the same cell-centered $B$. The field matrix is the existing one plus the local fluid response. The right-hand side is $\hat J_{PIC}$ plus the fluid current for $E=0$. A mixed step deposits PIC once and repeats only the field solve in each pass.

| Quantity | PIC species, as in FLEKS | Fluid species |
|---|---|---|
| Stored state | $\mathbf x^{n+1/2}$, $\mathbf v^n$ | $\rho^n,\mathbf m^n$, and $p^n$ or $P^n$ |
| Electric force | $\bar E$ gathered by the shape function | $W\bar E$ |
| Magnetic rotation | Nodal $B^n$ | $\mathcal B^n$, which is the same nodal field averaged to cells, plus $\mathbf u^n\times(\bar{\mathcal B}-\mathcal B^n)$ |
| Current | $\bar{\mathbf v}$ deposited at $\mathbf x^{n+1/2}$ | $aW^\dagger\bar{\mathbf M}$ |
| Response to $\bar E$ | Mass matrix `nodeMM` | Local response and passes of Section 2.6 |
| Field work | Same gather and deposit weights | $W$ and $W^\dagger$ |

The adjoint pairs in the last row make the work on each material equal to the energy the field loses. The responses to one $\bar E$ still differ at short wavelengths (Section 3.4).

**Use $\theta=1/2$ in mixed and fluid runs.** The FLEKS default of 0.51 makes drifting fluids grow by up to 7e-5 per step, or about 7% in 1,000 steps. The growth is absent at rest. This is an existing input parameter. Pure PIC runs keep their own setting.

**Known limit: fast drift across the magnetic field.** The table shows the gain in electron energy, relative to the initial thermal energy, in the unmodified FLEKS 2D executable. The plasma is uniform with 64 particles per cell. Unless noted, $\omega_{pe}h=10$, $Uh/\Delta x=0.3$, and $ch/\Delta x=10$. The peak is over output at steps 25, 100, 250, 500, and 1,000. Reproduce it with [the drift decks](check_pic_drift_fleks.py) in about one minute. The last two rows replace the particles by the fluids of Phase 1.

    python3 docs/plans/check_pic_drift_fleks.py path/to/2D/FLEKS.exe work_dir

| FLEKS run | $\theta$ | GL | Peak gain | Gain at step 1,000 |
|---|---:|---|---:|---:|
| At rest | 0.5 | off | −0.01 | −0.01 |
| Drifting | 0.5 | off | 330 | 330 |
| Drifting | 0.5 | on | 325 | 320 |
| Drifting | 0.51 | on | 121 | 47 |
| Drifting, $\omega_{pe}h=1$ | 0.51 | on | 9.2 | 9.2 |
| Drifting at $Uh/\Delta x=0.03$ | 0.51 | on | 2.5 | 2.0 |
| Drifting, comoving frame only | 0.51 | on | 25 | 25 |
| Drifting, `#UPWINDB` only | 0.51 | on | 63 | 37 |
| Drifting, comoving frame and `#UPWINDB` | 0.51 | on | −0.04 | −0.04 |
| Drifting, comoving frame, `#UPWINDE`, `#UPWINDB`, and current smoothing | 0.51 | on | 0.04 | 0.03 |
| Drifting, five-moment fluids, no particles | 0.5 | | < 1e-11 | < 1e-11 |
| Drifting, ten-moment fluids, no particles | 0.5 | | < 1e-11 | < 1e-11 |

The original PIC algorithm stays as it is, so treat this as a limit on where and how to run it.

- Run full PIC with the intended settings first. Use a mixed run only where that PIC run has acceptable heating.
- Compare every mixed run with full PIC at the same settings. The PIC region must not heat more than it does in full PIC.
- The existing comoving, upwinding, and smoothing options control the heating in these runs. **The comoving frame together with `#UPWINDB` is enough.** Neither works alone, and `#UPWINDE` is not needed.
- `#COMOVING`, `#UPWINDE` and `#UPWINDB` work in mixed runs and with a PIC region, see the next paragraphs. `#SMOOTHE` and `#SMOOTHJ` are refused because they are untested with fluids. None of the options conserves the total energy.
- Reducing the time step helps slowly. Heating was still about nine times the thermal energy at $\omega_{pe}h=1$.

**The options in PIC–fluid runs.** [Algorithm.tex](../../doc/Algorithm.tex) describes the changes, which only act in runs with fluids.

- `#UPWINDE` in its original form changes $\nabla\cdot\mathbf E$ and makes drifting fluids grow by up to 0.04 per step. In and next to fluid cells only the part $\nabla\times(\kappa\nabla\times\mathbf E)$ is used, with growth below 6e-6.
- `#COMOVING` leaves out the current of the net charge of all species. An earlier version left out $\rho_s\mathbf U_0$ of the particles only, which made the heating worse. At the edge of a PIC region the electrons that enter are reduced by the same current.
- The curl type of `#UPWINDB` acts on the new $B$. The original one acts on the old $B$ and is unstable for $ch\gg\Delta x$ with $\theta=1/2$, also in full PIC.

The runs below have the drift of the table with $\theta=0.5$, GL on, and 32 × 4 cells. The numbers are the peak gain in electron energy relative to the initial thermal energy. In the last column half of the cells are PIC cells.

| Options | Full PIC | Particle electrons, fluid ions | Fluid electrons, particle ions | PIC region |
|---|---:|---:|---:|---:|
| None | 332 | 337 | 4.1 | stops at step 75 |
| `#UPWINDE` | 274 | 321 | 3.5 | stops at step 75 |
| `#COMOVING` | 34 | 15 | −0.015 | 14 |
| `#COMOVING`, `#UPWINDB` | 0.08 | −0.10 | −0.010 | −0.09 |
| `#COMOVING`, `#UPWINDB`, `#UPWINDE` | −0.08 | −0.10 | −0.010 | −0.08 |

A second comparison is the drifting double current sheet of `PARAM.in.region_trigger`, 200 steps. With all three options, the total energy falls by 2.97% in full PIC and 2.99% with the dynamic region, and the magnetic energy by 4.0% and 4.1%.

The prototype couples each fluid model to the original PIC algorithm, with each species split equally between the two in every cell. Heating is measured over 600 steps with $\omega_{pe}h=10$. The energy error comes from a separate 200-step wave test at rest.

| Prototype run | Final / initial thermal energy, at rest | Drifting at $Uh/\Delta x=0.3$ | Energy error / thermal, at rest |
|---|---:|---:|---:|
| PIC | 0.996 | 86 | not run |
| Five moments + PIC | 0.998 | Fluid fails at step 374 | 6e-15 |
| Ten moments + PIC | 0.998 | Fluid fails at step 358 | 2e-14 |

At rest the coupling conserves energy to roundoff and adds no heating. In fast drift the heating from PIC eventually makes the fluid fail as well, even with the dissipation of Section 2.9.

**Conversion between models.** FLEKS already deposits density, momentum, and all six pressure components, so the PIC moments define a ten-moment state directly and a five-moment state through the trace. Bin particles at $\mathbf x^{n+1/2}-\tfrac h2\mathbf v^n$ so that positions and velocities are both at $t^n$. Compute this position for the conversion only and leave the stored one unchanged. In the other direction, draw velocities from a Gaussian with mean $\mathbf u$ and covariance $P/\rho$, that is $\mathbf v=\mathbf u+L\boldsymbol\xi$ with $LL^T=P/\rho$, and then advance positions by $\tfrac h2\mathbf v$. Section 5 gives the constraints on both. Ten to five moments keeps the trace, and five to ten starts from $P=pI$.

**Tested.** The conversion rules and particles together with fluids in the same cells are implemented in FLEKS and tested in Phase 2 of Section 6. FLEKS moves the particles themselves to $t^n$, corrects their charge there, and then takes the moments. The exchange of particles across a fixed interface is in Phase 3 of Section 6.

### 2.9 Dissipation and positivity

The scheme of Section 2.6 has no damping, so steep gradients produce oscillations and then negative pressure. The method below adds damping where the flow is steep and repairs the few cells that still fail. It acts only on fluid species. PIC particles, deposits, and time levels are untouched.

**Rules it must satisfy.** Mass, energy, and charge stay conserved to roundoff. Any extra charge flux enters Ampère's law. Uniform velocity and pressure stay uniform. The drift tests that rejected the MUSCL–Rusanov variant in Section 3.7 must pass.

**Step A. Find steep regions.** From the state at $t^n$, compute for every species and along every direction

$$
\sigma_f=\frac{|f_{i+1}-2f_i+f_{i-1}|}{f_{i+1}+2f_i+f_{i-1}},\quad f\in\{\rho,\tfrac13\mathrm{tr}P\},\qquad
\sigma_u=\frac{\max(u_i-u_{i+1},0)}{\min(c_i,c_{i+1})},
$$

$$
\phi=\mathrm{clip}\Big[\max\Big(\frac{\sigma_f-0.02}{0.08},\ \sigma_u-1\Big),0,1\Big].
$$

Here $c=\sqrt{\gamma p/\rho}$ for five moments and $\sqrt{3P_{dd}/\rho}$ along direction $d$ for ten. Give each face the largest $\phi$ of its two cells and of all species. Give each node the largest $\phi$ of the faces along $d$ that touch it. In smooth flow $\phi$ is exactly zero and the scheme of Section 2.6 is recovered. Particle noise can raise $\phi$ next to PIC, so record how often the sensor fires there.

**Step B. Set the diffusivities** at each node and along each direction $d$, at upwind strength when $\phi=1$. Take the largest speed of the cells around the node:

$$
\kappa_d=\phi\,\tfrac{\Delta x_d}2\Big[\max_s|u_{s,d}|+\Big(\frac{\sum_s\rho_sc_s^2}{\sum_s\rho_s}\Big)^{1/2}\Big],\qquad
\kappa_{s,d}=\phi\,\tfrac{\Delta x_d}2(|u_{s,d}|+c_s).
$$

The passes amplify a diffusion that is too strong. So limit the diffusivities of every node together. Let

$$
b=h\Big(\sum_d\frac{\kappa_d}{\Delta x_d^2}+\max_d\frac{\kappa_d}{\Delta x_d^2}\Big)
$$

and let $C$ be the largest number of cells that the flow plus sound speed crosses per step, over all species and the cells around the node. If $b>\min(1,C^{-2})$, multiply all $\kappa_d$ of the node by $\min(1,C^{-2})/b$. Do this for $\kappa$ and for every $\kappa_s$, after a retry and next to a PIC region too. "Time step" below gives the reason. At $\phi=1$ and at rest the limit acts above $C=1$ in 1D, $2/3$ in 2D and $1/2$ in 3D.

The first is for mass and **must be the same for electrons and ions**. The second is for the momentum and pressure of species $s$. With separate mass diffusivities the linear drift test grows by up to 5e-3 per step. With a common one it does not grow, because a neutral density gradient then carries no current.

**Which cells exchange.** The dissipation works node by node. Along direction $d$, half of the $2^D$ cells around a node lie on each side of it. A cell $i$ exchanges with the mean of the cells on the **opposite** side:

$$
(L_\kappa f)_i=\sum_{g\ni i}\sum_d\frac{\kappa_{g,d}}{2^{D-1}\Delta x_d^2}\big(\langle f\rangle_{\rm opposite}-f_i\big).
$$

In a uniform medium its symbol along $d$ is $-(2\kappa/\Delta x_d^2)\,[1-\cos\xi_d\prod_{t\ne d}\cos^2(\xi_t/2)]$, with $\xi=k\Delta x$. All weights between cells are nonnegative, no mode is invisible, and in 1D it is the usual second difference.

An earlier draft used plain face differences. That fails in 2D and 3D, because the transport terms of Section 2.6 couple cells across corners and face differences do not. Cold streams at Mach 24 along the grid diagonal then reached negative density.

**Step C. Diffuse mass.** Split $L_\kappa\bar\rho$ into two parts.

- **The part that carries current.** Let $\nabla_g$ be the cell-to-node gradient, minus the adjoint of $D_E$. The extra mass flux and its charge current are

$$
\bar{\mathbf M}^d_g=-\kappa\nabla_g\bar\rho,\qquad
\bar\rho=\rho^n-\tfrac h2(\mathbf G\cdot\bar{\mathbf M}+D_E\cdot\bar{\mathbf M}^d-S),\qquad
\bar J^d=\sum_sa_s\bar{\mathbf M}^d_s .
$$

  Add $\bar J^d$ to the fluid current in Ampère's law. The same nodal flux then moves the charge and appears in the field equation, so Gauss's law holds exactly.
- **The neutral part $S$.** What remains of $L_\kappa$ is an exchange among the cells on the **same** side, with weight $\langle\bar\rho\rangle_{\rm own}-\bar\rho_i$. It is absent in 1D. The lightest charged species does not use its own density here. It moves the number of particles that cancels the charge moved by the other species, so this part carries no current. The density is the one from the last pass, which makes the exchange implicit. Each pair of cells exchanges its mean momentum, and the kinetic energy lost becomes heat. With a single charged species no neutral exchange exists, so $S=0$. Where charges are strongly separated, the exchange of the lightest species can also drain a cell that holds few of its own particles. Step E detects this, but no repair of the density exists.

**Step D. Diffuse momentum and pressure** with $L$ and the diffusivity $\kappa_s$ of each species. Let $V\mathbf v$ be the exchange $L$ of $\mathbf v$ with $\kappa_s$ weighted by a density $\tilde\rho_g$ of the node of each pair: the mean $\tilde\rho$ of the cells around the node, but at most $\min(1,C^{-2})/b_s$ times the smallest of them, with the limited $b_s$ of Step B. "Time step" below gives the reason. Add the following to the equations of Sections 2.6 and 2.7.

- In $N(\mathbf v)$, add $A_g(\tilde{\mathbf M}^d,\mathbf v)-V\mathbf v$, where $\tilde{\mathbf M}^d=-\kappa\nabla_g\tilde\rho$.
- In the pressure equation, add $\tfrac h2(L_{\kappa_s}\bar P+H)$. $H$ is the viscous heat of each pair, half to each cell. For ten moments it is the outer product of the velocity difference at $t^n$ with itself, which is never negative definite.
- In Step 3, add $D_E\cdot\bar{\mathbf M}^d-S$ to the mass flux, $\Pi_g(\bar{\mathbf M}^d,\bar{\mathbf u})-V\bar{\mathbf u}$ to the momentum flux, and the pair kinetic flux of $\bar{\mathbf M}^d$ to $K$.
- In the energy equation, also add the exchange of $\tfrac12|\bar{\mathbf u}|^2$, weighted like $V$, the exchange $L_{\kappa_s}\bar e$, and the field work $h\,\bar J^d\cdot\bar E$. Average the work from nodes to cells and share it among species in proportion to their pressure at $t^n$. Sharing the total avoids spurious heating of one species and cooling of the other in a drifting plasma.

$A_g$ and $\Pi_g$ use a pair form of the nodal flux. For a node with corner cells $i$ and shares $q_i=D_{ig}\cdot\mathbf M_g$, where $\sum_iq_i=0$, cell $i$ receives

$$
\Pi_{g,i}=\tfrac12\big[q_i\mathbf v_i+q_i\langle\mathbf v\rangle-\langle q\mathbf v\rangle\big],\qquad
A_{g,i}=\Pi_{g,i}-q_i\mathbf v_i,
$$

where $\langle\cdot\rangle$ averages the corner cells. The pair kinetic flux replaces $q_i\mathbf v_i+q_i\langle\mathbf v\rangle-\langle q\mathbf v\rangle$ by $\mathbf v_i\cdot(q_i\langle\mathbf v\rangle-\langle q\mathbf v\rangle)$. These fluxes conserve momentum. Summed over the corner cells, $\mathbf v_i\cdot A_{g,i}=-\tfrac12q_i|\mathbf v_i|^2$, as in Section 2.6.

**Step E. Check and retry.** After the field solve, form the fluid result without storing it. Mark cells with $\rho^{n+1}\le0$ or internal energy below $10^{-3}$ of its value at $t^n$. If there are any, set $\phi=1$ in those cells and two layers around them, one layer more on each retry, and repeat the step from $t^n$. Allow three retries. If the dissipation is switched off, a retry would change nothing, so go directly to Step F. In a mixed run, reuse the PIC deposits and push particles only after the step is accepted. A retry then repeats the field solves and never touches PIC.

**Step F. Repair what is left without losing conservation.**

- **Energy.** If a cell is still below the energy floor, move internal energy of the same species into it from the surrounding cells. Let $x$ be the energy above the floor. A region starts with the cells that are short. In every iteration, each pair of neighbors with at least one cell in the region exchanges $(x_j-x_i)/(2n)$, where $n$ is the number of neighbors of a cell, and then the region grows by one cell. The growth lets cells farther away refill the donors. An earlier version let donors give only down to their floor. Energy then moved by one cell, and the middle of three short cells never received any. After 400 iterations, which move energy by about 10 cells, the code stops with an error, because a wider shortfall means that the solution is wrong. End the repair when the shortfall is below $10^{-9}$ of the floor, which is roundoff.
- **Tensor.** If the smallest eigenvalue $\lambda$ of $P/p$, with $p=\tfrac13\mathrm{tr}P$, is below $\epsilon=10^{-3}$, replace $P$ by $(1-s)P+s\,pI$ with $s=(\epsilon-\lambda)/(1-\lambda)$. The trace is unchanged, so energy is conserved. Do this directly, without a retry.
- **Density.** There is no repair, because moving mass would change the charge. Stop with an error after the last retry. Halving $h$ would continue the run, but it is not implemented.

Count retries, energy moved, and mixed tensors for every species, and report them. Frequent repairs mean the region belongs in PIC.

**Why it keeps positivity.** With frozen velocity, the diffusion makes the density operator upwind-like, and the midpoint update then keeps density positive when $h\sum_d(|u_d|+c)/\Delta x_d\lesssim1$. This argument does not cover the coupled system, which is why Steps E and F exist.

**Time step.** The passes converge only if the transport rate is resolved. Per species and cell, use

$$
\Lambda_i=\sum_d\frac{\max_j|\rho_ju_{j,d}|}{\rho_i\Delta x_d}
+\Big(\sum_d\Delta x_d^{-2}\Big)^{1/2}\Big(\frac{\max_jC_j}{\min_j\rho_j}\Big)^{1/2},
$$

with the extremes over cell $i$ and its neighbors. $C$ is $\rho c^2$ of the fastest pressure wave: $\gamma p$ for five moments, $3\max(p_\parallel,p_\perp)$ for six, and 3 times the largest eigenvalue of $P$ for ten. The prototype uses $\mathrm{tr}P$ for ten moments, which is lower for an anisotropic tensor. The table and the tests below use that value. The density ratio matters. Without it, a dense cell flowing into a light one made the iteration diverge. The table gives the largest number of joint sweeps needed for a relative change of 1e-13 in 12 random rough 1D states per model.

| $h\max\Lambda$ | Five moments | Ten moments |
|---:|---:|---:|
| 0.5 | 20 | 22 |
| 1.0 | 31 | 33 |
| 1.5 | 43 | 47 |
| 2.0 | 63 | 62 |

With an adaptive step the code limits $h$ to 0.8 of $1/\max\Lambda$. With a fixed step it first stopped above 1. In the GEM runs of Phase 3 this limit was too strict: $\Lambda$ reached 2 while the flow and sound speed crossed about half a cell per step, and 6 and 12 passes differed by at most 0.5% in the reconnected flux. The code now uses two numbers, $\Lambda$ and the same number without the extremes, $C=h\max_i(\sum_d|u_d|/\Delta x_d+c/\min_d\Delta x_d)$. It stops if $C$ exceeds the limit below, if $\Lambda$ exceeds 3, or if $\Lambda$ exceeds 1 and the last pass still changes the field equation by more than 1%. In three GEM runs with the narrow and the wide region of Section 6, $\Lambda$ reached 1.62 and $C$ at most 0.94. Aim for 0.5 or less where accuracy matters. If the time step chosen for PIC is larger, reduce the step for the whole domain or keep the region in PIC. Conservation holds for any number of passes, but accuracy and stability do not.

**Limit for waves without a current.** The field equation only contains the total current. If the currents of the species cancel, as in a sound wave of a pair plasma, it does not show that the passes diverge. For a wave with wavenumber $k$, a pass multiplies the last change by $M=-\tfrac i2C\sin k\Delta x-\phi q\sin^2\tfrac{k\Delta x}2$, and the conservative update after $n$ passes multiplies the wave by $2\sum_{m=0}^{n+1}M^m-1$. The largest modulus for any $k$ is:

| Passes | $C=0.5$ | 0.7 | 1.0 | 1.5 | 2.0 | 2.5 |
|---:|---:|---:|---:|---:|---:|---:|
| 1 | 1.008 | 1.030 | 1.118 | 1.51 | 2.24 | 3.28 |
| 2, 3 | 1 | 1 | 1 | 1 | 1 | 2.5, 3.1 |
| 4 | 1.0005 | 1.003 | 1.025 | 1.24 | 2.24 | 5.4 |
| 5 | 1.0000 | 1.0004 | 1.006 | 1.14 | 2.24 | 6.8 |
| 6, 7 | 1 | 1 | 1 | 1 | 1 | 6.9, 8.6 |

This table is for one dimension without diffusion. In 2D and 3D the averages over the corners damp oblique waves, so the sound speed counts once, with the smallest cell size.

**Limit on the diffusion.** With diffusion $M=-ia-b$, where $a$ is the transport part above and the symbol of Step B gives

$$
b=\sum_d\frac{h\kappa_d}{\Delta x_d^2}\Big[1-\cos\xi_d\prod_{t\ne d}\cos^2\frac{\xi_t}2\Big].
$$

The bracket is linear in every $\cos^2(\xi_t/2)$, so $b$ is largest where each of them is 0 or 1. The worst wave alternates from cell to cell along the direction with the largest $\kappa_d/\Delta x_d^2$ and is uniform along the others. It gives the $b$ of Step B. **The directions add up in this wave**, although the transport does not see it at all. With $\phi=1$ and $C=1$ it gives $b=1$, 1.5, and 2 in 1D, 2D, and 3D. A step is stable only for $b\le1$: six passes amplify the wave by 4 in 2D and by 33 in 3D at $C=0.8$. For variable $\kappa$ the bound holds if it holds at every node, because every node exchanges among its own cells only.

The first version limited each direction for itself, by $1/q^3$ for $q>1$. That is enough in 1D only. FLEKS showed the growth: in 3D at $C=0.75$ an alternating density wave of 11% grew to 67% in two steps, 2.47 per step as predicted, and the density became negative in the third. With the limit of Step B it decays.

[The stability scan](check_pass_stability.py) samples random waves, flows, grid ratios, and switches in 1D to 3D, in a few seconds:

    python3 docs/plans/check_pass_stability.py

| Passes, with the limit | Largest growth per step in 1D–3D |
|---|---|
| 2, 6 | None up to $C=2$ |
| 10 | None up to $C=1.8$, 0.5% at $C=2$ |
| 14, 18 | None up to $C=1.5$, 4% at $C=1.8$, 49% and 91% at $C=2$ |
| 3, 7, 11 | None up to $C=1$, 7% with 3 passes at $C=1.5$, 26% to 33% at $C=1.8$ |
| 1, 4, 5, 8, 9 | At $C=1$ 12%, 2.5%, 0.6%, 0.15%, and 0.04% |

So the code allows $C\le2$ for 2 and 6 passes and $C\le1$ for all other numbers. An earlier version also allowed 2 for 10, 14, ... passes, which is wrong with diffusion. With 1, 4, 5, 8, or 9 passes waves still grow slowly below $C=1$, so use 6.

Runs of a pair plasma agree. A short wave grows from $C=2.05$ on and does not grow at 1.95. Steep waves decay in 1D at $C=1.5$, in 2D at 0.9 and 1.9, and in 3D at 0.75 and 1.

**Density contrasts.** The scan assumes a uniform density. For the velocity the viscous force of a node is divided by $\tilde\rho_i$ of the cell, so $b$ grows by up to $\tilde\rho_g/\tilde\rho_i$ in a light cell. The first version used the mean density for $\tilde\rho_g$. A 2D checkerboard with density and pressure 9:1 and a small alternating $u_z$ at $C=2/3$ then has $M=-1.85$, and FLEKS amplified $u_z$ by 21 in one step. An earlier statement here, that ratios up to 10 are harmless, was wrong. It came from tests of a single density step only.

With the bound of Step D, $b_s\tilde\rho_g/\min\tilde\rho\le\min(1,C^{-2})$ at every node, so $\tilde\rho^{-1}V$ keeps the limit for any density. Where $b_s$ is small enough nothing changes. FLEKS runs with small random velocities, growth of $(\sum\rho u_z^2)^{1/2}$ in the first step:

| Density, uniform pressure | $C$ | Mean density | With the bound |
|---|---:|---:|---:|
| Random up to 10:1, 2D | 0.98 | 6.0 | 0.58 |
| Random up to 100:1, 2D | 0.98 | 1,200 | 0.83 |
| Random up to 10:1, 3D | 0.66 | 38 | 0.60 |
| Random up to 100:1, 3D | 0.3 | 67,000 | 0.89 |
| One step of 30:1, 1D | 0.98 | 7.9 | 0.98 |
| One step of 100:1, 1D | 0.8 | 500 | 5.0 |
| One step of 100:1, 1D | 0.98 | 9,500 | 47 |

So one limit remains: next to a single step of 100:1 between neighboring cells, noise still grows in the first step at $C\ge0.8$ and decays afterwards.

**Unconverged field solves.** Mass, charge, and Gauss's law do not depend on the solver tolerance, but the energy error of a step is proportional to the residual of the last pass. Later passes correct the residuals of earlier ones. Before it accepts a step, the code computes the residual of the final $\bar E$ directly, not from the GMRES estimate. It warns above the tolerance and stops above 100 times the tolerance. The estimate and the direct value agreed to 0.02% in all test decks, except where both are far below the tolerance. In tests with a fixed step and 1 to 8 GMRES iterations, runs that continued regardless changed the total energy by factors up to 7,000. With the stop, the energy error of every accepted step stayed below 1e-10.

**Linear tests.** With $\phi=1$ and $\phi=0.1$, converged, the largest growth per step was below 1e-12 for both models in 1D–3D at $\omega_{pe}h=1$, 10, and 100. With six passes and $\phi=1$ it was 1.4e-6 in 1D and below 1e-12 in 2D and 3D. Four passes gave 4e-4. A separate check confirms the identities of the nodal pair flux on a 3D grid to roundoff.

**Nonlinear 1D tests.** Shock tubes use a neutral fluid. Ten moments use fast isotropization so that both models share the exact solution for $\gamma=5/3$. The error is the mean density error over the domain.

| Shock tube | Model | 128 cells | 256 | 512 | Order | Retries at 512 |
|---|---|---:|---:|---:|---:|---:|
| Sod | Five | 0.0146 | 0.0090 | 0.0057 | 0.68 | 0 |
| | Ten | 0.0161 | 0.0094 | 0.0058 | 0.73 | 0 |
| Pressure ratio $10^4$ | Five | 0.118 | 0.080 | 0.048 | 0.65 | 0 |
| | Ten | 0.123 | 0.084 | 0.050 | 0.65 | 0 |
| Near vacuum | Five | 0.069 | 0.034 | 0.019 | 0.94 | 0 |
| | Ten | 0.077 | 0.037 | 0.020 | 0.98 | 0 |
| Cold streams, Mach 24 | Five | 0.109 | 0.059 | 0.039 | 0.74 | 1 |
| | Ten | 0.123 | 0.065 | 0.041 | 0.79 | 1 |

| Electron–ion test | Without dissipation | With dissipation |
|---|---|---|
| Ion compression at twice the sound speed | Fails near time 244 | Reaches the end, 400, at both step sizes without retries |
| Smooth waves, time refinement | Orders 1.91 and 2.00 | Same, because the sensor stays off |
| Cross-field drift with $\phi=1$ everywhere, 1,000 steps | | Noise decays |
| Random states, density ratio up to 100, 8 per model, $h\max\Lambda\le1$ | | All finish 100 steps. Energy and Gauss errors below 1e-13, no retries, 11 mixed tensors for ten moments |
| Same states without the step limit, ten sweeps | | All finish with the same conservation. 3 retries for five moments, 6 for ten |

**Shock tubes in 2D.** FLEKS gives the errors of the table above when the tubes lie along an axis. The next table is for tubes along the grid diagonal, five moments, with a flow and thermal Courant number of 0.3. The Mach 24 streams stopped at this step with 128 cells and ran at 0.15. The solution stays uniform along the front.

| Shock tube at 45° | 64 cells | 128 | Retries |
|---|---:|---:|---:|
| Sod | 0.035 | 0.023 | 0 |
| Pressure ratio $10^4$ | 0.165 | 0.112 | 0 |
| Near vacuum | 0.195 | 0.104 | 0 |
| Cold streams, Mach 24 | 0.296 | 0.174 | 1 |

**Limits.**

- The method is first order at shocks and smears them over several cells.
- **It widens thin current sheets.** A sheet with a half width of 1.9 cells lost 3.7% of its magnetic energy early on because the sensor fired there. At twice the resolution the loss was 0.2% for five moments and 0.4% for ten. Use at least about 4 cells per half width, keep the sheet in PIC, or set `useDissipation` to F.
- The thresholds 0.02, 0.08, and 1 were tuned in 1D only.
- Plasma shocks and their energy partition between electrons and ions have not been compared with PIC.
- It does not cure heating that comes from PIC.

### 2.10 Implementation summary

This section fixes the details that the equations leave open.

**Stencils.** With $\omega_{-1,0,1}=(\tfrac14,\tfrac12,\tfrac14)$ and cell indices $(i,j,k)$,

$$
(\mathbf G_xf)_{ijk}=\sum_{m,n=-1}^{1}\omega_m\omega_n\frac{f_{i+1,j+m,k+n}-f_{i-1,j+m,k+n}}{2\Delta x},\qquad
\mathcal B_{ijk}=\sum_{l,m,n=-1}^{1}\omega_l\omega_m\omega_nB_{i+l,j+m,k+n}.
$$

The other directions follow by permutation. $W$ averages the 8 corner nodes of a cell, and $W^\dagger$ averages the 8 cells around a node. $D_x$ takes the mean of the 4 nodes on the right side of a cell minus the mean of the 4 on the left, divided by $\Delta x$. $\nabla_g$ does the same from cells to a node. In 2D, drop the sums over the inactive direction. In 1D, $\mathbf G_xf=(f_{i+1}-f_{i-1})/(2\Delta x)$. One ghost layer is enough for each pass without dissipation. $A$, $\Pi$, and $K$ use the $\mathbf G$ stencil.

**Local solves in a pass.** With $\mathbf b=\tfrac h2a\mathcal B^n$ and a known right-hand side $\mathbf z$, the velocity is $\alpha_b\mathbf z=(\mathbf z+\mathbf z\times\mathbf b+(\mathbf z\cdot\mathbf b)\mathbf b)/(1+|\mathbf b|^2)$. For ten moments, let $\beta=\tanh(\tfrac12h\nu)$ and let $Z$ be the right-hand side. Solve in every cell

$$
(1+\beta)P_{ij}-\tfrac\beta3\delta_{ij}\mathrm{tr}P-R_{ij}(P,\mathbf b)=Z_{ij},
$$

$$
\begin{aligned}
R_{xx}&=2(P_{xy}b_z-P_{xz}b_y),& R_{xy}&=(P_{yy}-P_{xx})b_z+P_{xz}b_x-P_{yz}b_y,\\
R_{yy}&=2(P_{yz}b_x-P_{xy}b_z),& R_{xz}&=(P_{xx}-P_{zz})b_y+P_{yz}b_z-P_{xy}b_x,\\
R_{zz}&=2(P_{xz}b_y-P_{yz}b_x),& R_{yz}&=(P_{zz}-P_{yy})b_x+P_{xy}b_y-P_{xz}b_z .
\end{aligned}
$$

$R(\cdot,\mathbf b)$ has the eigenvalues $0$, $\pm i|\mathbf b|$, and $\pm2i|\mathbf b|$, so the inverse is a polynomial of degree 4 in $R$. The code evaluates it directly and stores no $6\times6$ matrices.

**Passes.** Start from $(\mathbf u^n,\rho^n,P^n)$. A transport step uses only values of the last pass. The number of passes is fixed, so mass, energy, and Gauss's law do not depend on a convergence test. The matrix of the field solve is the same in all passes of a step.

In the momentum equation, use $\tilde\rho=\max(\rho^n-\tfrac h2[\mathbf G\cdot\mathbf m^n-D_E\cdot(\kappa\nabla_g\rho^n)],\tfrac12\rho^n)$. It is only a linearization weight, so the lower bound does not affect conservation.

**One time step from $t^n$ to $t^{n+1}$.** PIC operations are the existing ones and are marked **PIC**.

1. Compute $\Lambda$ and check the time step.
2. **PIC:** deposit $\hat J$ and `nodeMM` from $\mathbf x^{n+1/2}$, $\mathbf v^n$, and nodal $B^n$. Keep them for the whole step.
3. For each fluid species, fill ghost cells, average $B^n$ to $\mathcal B^n$, and compute the sensor, $\kappa$, $\kappa_s$, $\tilde\rho$, $H$, and the local response.
4. Set $\bar E=E^n$, also on a retry.
5. Repeat `nPass` times: transport, add the fluid current to $\hat J$, solve for $\bar E$ with GMRES from its last value, and kick the velocities.
6. Form $\rho^{n+1}$, $\mathbf m^{n+1}$, and $\mathcal E^{n+1}$ for all fluid species.
7. If a cell fails the check of Step E, raise $\phi$ there and return to step 3. After three retries, apply the repairs of Step F.
8. Accept the fluid state. For ten moments, rescale and check the tensor.
9. **PIC:** update velocities with $\bar E$ and $B^n$ and push positions.
10. Update $E^{n+1}$ with the residual of Step 3 in Section 2.6, update $B^{n+1}$, exchange ghost cells, and apply the existing Gauss's law correction to PIC particles only.
11. Record conservation, sensor use, retries, and repairs.

Phase 1 implements all steps except the PIC ones.

**Start and restart.** Set the fluid state, $E$, and $B$ at the same time level. Make $E$ satisfy the discrete Gauss's law for the initial charge, because the scheme preserves any initial error. A restart needs only $(\rho,\mathbf m,p\text{ or }P)$, $E$, $B$, and the particles.

**Scope.** This is a complete algorithm for a periodic, uniform, single-level grid. The code refuses anything else with a message. Inflow, outflow, and wall boundaries, coupling to the MHD model, the PIC–fluid interface, mesh refinement, and the existing smoothing options still need their own design.

### 2.11 Six moments: parallel and perpendicular pressure (implemented)

A six-moment species stores $(\rho,\mathbf m,p_\parallel,p_\perp)$. It keeps the anisotropy along the magnetic field and drops the off-diagonal pressure of ten moments. It fits the scheme of Sections 2.6–2.10 without changes to the field equation, the current, the passes, or PIC. Only the pressure equation and the pressure force are new.

**Variables.** Use the mean pressure and the anisotropy,

$$
p=\tfrac13(p_\parallel+2p_\perp),\qquad \Delta=p_\parallel-p_\perp,\qquad
P=pI+\chi\Delta\,S,\qquad S=\mathbf b\mathbf b-\tfrac13I,\qquad \mathbf b=\mathbf B/|\mathbf B| .
$$

The internal energy is $\tfrac32p$, as for five moments. The switch $\chi$ is 1 where the species is magnetized and 0 where it is not. With $\chi=0$ the model is the five-moment one.

**Pressure equations.** Let $D=\mathbf G\cdot\mathbf u$ and $s=S:\mathbf G\mathbf u=\mathbf b\cdot(\mathbf b\cdot\mathbf G)\mathbf u-\tfrac13D$. Then

$$
\begin{aligned}
\partial_tp&=-Q_p,& Q_p&=\mathbf u\cdot\mathbf Gp+\tfrac53pD+\tfrac23\chi\Delta\,s,\\
\partial_t\Delta&=-Q_\Delta-\nu\Delta,& Q_\Delta&=\mathbf u\cdot\mathbf G\Delta+\tfrac53\Delta D+\chi(3p+\Delta)\,s .
\end{aligned}
$$

For $\chi=1$ these are the double-adiabatic equations for $p_\parallel$ and $p_\perp$. Two facts keep them simple.

- **A turning field adds no term.** $\dot{\mathbf b}$ is perpendicular to $\mathbf b$ and $P\cdot\mathbf b$ is parallel to it, so $\dot{\mathbf b}\cdot P\cdot\mathbf b=0$. The magnetic rotation also vanishes. The $6\times6$ solve of ten moments disappears.
- **The strain that heats is the strain that works.** $P:\mathbf G\mathbf u=pD+\chi\Delta s$ holds on the grid, so the energy equation of Step 3 is unchanged.

**One pass.** Replace the pressure part of the transport step by the following. $q$ stands for $(p,\Delta)$.

1. Average the midpoint field of the last pass to cells, $\bar{\mathcal B}=\mathcal B^n-\tfrac h2WW^\dagger C\bar E$, and form $\bar S$ from $\bar{\mathbf b}=\bar{\mathcal B}/|\bar{\mathcal B}|$. Set $\bar S=0$ if $\bar{\mathcal B}=0$.
2. Form the six components of $\bar P=\bar pI+\chi\bar\Delta\bar S$ in every cell. Use the ten-moment code for the force $\mathbf G\cdot\bar P$.
3. Advance the pressures. $Q$ is linear in $\mathbf u$ and in $q$, so

$$
\bar q^*=q^n-\tfrac h2[Q(\mathbf u^n,\bar q)+Q(\bar{\mathbf u},q^n)-Q(\mathbf u^n,q^n)],\qquad
\bar p=\bar p^*,\qquad \bar\Delta=\frac{\bar\Delta^*}{1+\tanh(h\nu/2)} .
$$

The matrix of the field solve and the velocity kick stay as they are, because the pressure does not enter them.

**Accepting the step.** Form $\bar P$ once more from the last $\bar q$ and use it in both the momentum and energy equations of Step 3. The new energy then gives

$$
p^{n+1}=\tfrac23e^{n+1},\qquad
\Delta^{n+1}=p^{n+1}\,\frac{2\bar\Delta-\Delta^n}{2\bar p-p^n} .
$$

Both pressures are positive when $-\tfrac32<\Delta/p<3$. Clip the ratio to $[-\tfrac32(1-\epsilon),3(1-\epsilon)]$ with $\epsilon=10^{-3}$. This does not change the energy. It replaces the eigenvalue repair of Section 2.9.

**Where the species is not magnetized.** The direction $\mathbf b$ has no meaning at a null, and the gyrotropic form fails where particles cross the field structure within one gyration. Compare the gyrofrequency $\Omega=|a||\mathcal B|$ with the frequency of the unmagnetized motion,

$$
\omega_w^2=|a|\sqrt{p/\rho}\;|\mathbf G\mathcal B|+|\mathbf G\mathbf u|^2,\qquad
\chi=\frac{\Omega^4}{\Omega^4+\omega_w^4},\qquad
\nu=k_0v_{th}+(1-\chi)\,\omega_w .
$$

The first term of $\omega_w^2$ is the bounce frequency in a field reversal. Compute $\chi$ and $\nu$ once per step from the state at $t^n$. Near a null $\chi\mathbf b\mathbf b$ goes smoothly to zero and the species behaves like five moments. This choice of $\chi$ is a model. It is not derived from kinetic theory and needs calibration against PIC. The term $k_0v_{th}$ is the existing `closureK0` closure.

**Limiter for firehose and mirror.** Without gyroradius effects the firehose grows faster at shorter waves, so the model needs a limiter. After the step is accepted, check in every cell

$$
\sum_s(p_{\parallel}-p_{\perp})_s\le\frac{B^2}{4\pi},\qquad
\sum_sp_{\perp s}\Big(\frac{p_{\perp s}}{p_{\parallel s}}-1\Big)\le\frac{B^2}{8\pi}.
$$

If one is violated, find by bisection the common factor $\lambda<1$ for which $\lambda\Delta_s$ is marginal, and multiply every $\Delta_s$ by $1-(1-\lambda)(1-e^{-\nu_ih})$. Here $\nu_i$ is `limiterRate` times the smallest gyrofrequency of all charged species. The default is 1. The sums include only the six-moment species. A ten-moment or PIC species next to them follows its own dynamics and is not limited. The trace does not change, so energy is conserved exactly.

**Dissipation, sensor, and time step.** Diffuse $p$ and $\Delta$ with $L_{\kappa_s}$ of Section 2.9. The viscous heat tensor $H$ adds $\tfrac13\mathrm{tr}H$ to $p$ and $\tfrac32\chi H:S$ to $\Delta$. The fastest pressure wave has the speed

$$
c=\sqrt{3\max(p_\parallel,p_\perp)/\rho},
$$

which is reached for waves along $\mathbf b$. A scan over direction, $\chi$, and $p_\parallel/p_\perp$ from 0.01 to 100 confirmed the bound and found only real wave speeds. Use $c$ in the sensor, the diffusivities, and $\Lambda$.

**Exchange with other models.** From PIC or ten moments, $p_\parallel=\mathbf b\cdot P\cdot\mathbf b$ and $p_\perp=\tfrac12(\mathrm{tr}P-p_\parallel)$. This drops the nongyrotropic part and keeps the energy. In the other direction, start ten moments from $P=pI+\Delta S$ and draw particles from a bi-Maxwellian along $\mathbf b$. FLEKS does this when a species changes between particles and six moments, and the test `convert10` covers it. A fluid cannot change its number of moments, so the exchange with ten moments does not exist in FLEKS.

**Prototype tests.** [The six-moment prototype](check_six_moments.py) runs in about half a minute. The linear scan is part of [the magnetized drift test](check_magnetized_drift.py).

    python3 docs/plans/check_six_moments.py
    python3 docs/plans/check_magnetized_drift.py 6

| Test | Result |
|---|---|
| Uniform drift in 1D–3D, isotropic, solved | Growth below 1e-11 per step |
| The same with six passes | Below 9e-6, as for five and ten moments |
| Nonlinear waves, $p_\parallel/p_\perp=1.3$, 200 steps | Mass, energy, and Gauss's law to 1e-14 |
| Time refinement | Orders 1.9 and 2.0 |
| $\chi=0$ against five moments | Same to 5e-14 |
| Electron pressure against ten moments, $\Omega_eh=0.3$ to 3 | Within 3% of the pressure variation |
| Compression across $\mathbf B$, $d\ln p/d\ln n$ | 2.00 perpendicular, 1.00 parallel. Theory gives 2 and 1 |
| Alfvén waves with $4\pi\sum\Delta/B^2$ from −0.5 to 0.9 | Frequencies equal two-fluid theory on the same grid within the 0.5% steps of the fit |
| Firehose growth at $4\pi\sum\Delta/B^2=1.5$ | 0.00937 per step. Theory on the grid gives 0.00938 |
| The same with the limiter | Settles at the threshold |
| Drift across $\mathbf B$, 50% density variation, 1,000 steps | No growth, also for $p_\parallel/p_\perp=1.5$ |
| Eight violent random states with field reversals, 100 steps | All finish, also with five and ten moments |
| Current sheet through $B=0$, 400 steps, no closure | Stays in balance, $\delta B/B_0=0.004$ |

**Limits.**

- **No gyroradius effects.** In the firehose test, with $k\rho_i\approx1.3$, ten moments are stable while six moments grow. Six moments are for scales well above the gyroradius of the species.
- **Drifting anisotropic plasma grows slowly.** For $p_\parallel=3p_\perp$ at $Uh/\Delta x=0.3$ and $ch/\Delta x=10$ the growth is 2e-5 per step, or 2% in 1,000 steps. It is proportional to $\Delta U/c^2$ and absent at rest. The six-moment equations themselves grow about twice as fast, so the grid does not cause it. The ten-moment equations grow over 100 times more slowly. The growing waves are faster than the electron gyration, where the pressure cannot really follow $\mathbf b$ at once.
- **No reconnection physics from off-diagonal pressure.** In kinetic reconnection the off-diagonal terms $P_{xz}$ and $P_{yz}$ support much of the electric field at the X-line. Six moments do not have them and leave electron inertia and the grid to do this. Keep ten moments or PIC there.
- **Larger time step limit.** The bound $c^2=3\max(p_\parallel,p_\perp)/\rho$ is above the five-moment $\tfrac53p/\rho$, so the largest step is up to 1.3 times smaller at the same isotropic pressure. In the 96² sheet below, a fixed step that suited five and ten moments exceeded the limit at $t=28$, and the code stopped. Use the adaptive step, or a smaller one.
- **Little is known about the limiter in FLEKS runs.** It matches the prototype, but the sheet below stays under the thresholds almost everywhere and the limiter hardly changes the result. Saturation of the firehose and mirror instabilities has not been compared with PIC.

**Which species.** Six moments suit magnetized electrons upstream and in the inflow, where ten moments mainly carry a gyrotropic tensor. For ions near the current sheet use ten moments, because their gyroradius is not small.

**In FLEKS.** Set `nMoment` to 6 in `#MOMENTFLUID`, separately for each species. `limiterRate` follows the `nMoment` lines. [MomentFluid.cpp](../../src/MomentFluid.cpp) stores $(\rho,\mathbf u,p,\Delta)$ per species. `calc_gyration` computes $\chi$ and $\nu$, `pressure_tensor` forms $\bar P$ for the ten-moment force and work, and `limit_anisotropy` runs after the magnetic field update. The initial $\Delta$ comes from the thermal speeds of the initial condition along and across $\mathbf B$. The output has the tensor $pI+\chi\Delta S$ that acts on the fluid, and restart files have $p$ and $\Delta$.

| Check of the FLEKS code | Result |
|---|---|
| Against the prototype, waves along each axis in 2D and 3D, mixed six- and ten-moment species, closure, 1 to 4 ranks | Same to 3e-12 |
| Against the prototype, one step from 240 random states with $B=0$ cells, limiter, retries, repairs, and clipping | Same to 5e-12. Both codes stop for the same 21 states. Measured before the energy repair was changed in both (Section 6) |
| Different boxes and ranks, axes permuted, 3D code with one cell in $z$ | Same to 2e-14 |
| Long nonlinear runs in 2D and 3D | Energy to 1e-10 or better with a solver tolerance of 1e-8. Mass and Gauss's law to roundoff |
| Two-dimensional flow in a strong field against ten moments, no dissipation | $\Delta$ of the electrons agrees within 0.1% at $\Omega_eh=2.7$. The nongyrotropic part falls as $1/\Omega_e$ |
| Standing Alfvén wave with $p_\perp=2p_\parallel$ | Frequency within 0.1% of two-fluid theory. Five moments are 10% too slow |
| Acoustic wave along $\mathbf B$ | Frequency 0.6% below theory with $\gamma=3$, as for ten moments |
| Drift across an oblique field in 2D and 3D, $\omega_{pe}h=10$, $p_\parallel/p_\perp$ of 1, 1.5, and 3, 1,000 steps | Fluctuations of $\mathbf E$ stay below 4e-4 of the mean, as for five and ten moments. No electron heating (below 1e-8) |
| Five and ten moments | Bitwise the same as before |

The Alfvén wave, the acoustic wave, a mirror-unstable state with the limiter, a current sheet with six-moment electrons and ten-moment ions, and a restart are in the [repository tests](../../tests/basic/moment_fluid/README.md).

**Current sheet against PIC.** The double sheet has $m_i/m_e=25$ and a half width of 0.5 $d_i$. PIC uses 96² cells and 64 particles per cell. Time is in $1/\Omega_i$.

| Run | Magnetic energy 10% lower at, 96² | Energy left at $t=30$ | The same at, 192² | Energy left |
|---|---:|---:|---:|---:|
| PIC | 18.8 | 75% | | |
| Five moments | 18.4 | 67% | 19.2 | 70% |
| Six, `closureK0` = 0 | 18.2 | 69% | 19.2 | 69% |
| Six, `closureK0` = 1 | 18.0 | 68% | 19.2 | 70% |
| Six-moment electrons, ten-moment ions, `closureK0` = 1 | 20.2 | 75% | 22.6 | 70% |
| Ten, `closureK0` = 1 | 20.4 | 75% | 23.0 | 70% |
| Ten, `closureK0` = 0 | 23.6 | 88% | 27.6 | 86% |

Six moments behave like five in this problem. The ion model sets the timing: six-moment electrons with ten-moment ions follow the ten-moment run. The fluids diffuse the sheet early at 96² because it is only 1.9 cells half-wide, so the agreement of the 96² times with PIC is partly accidental. At 192² this diffusion is gone, and five and six moments follow PIC closely until $t\approx23$.

The anisotropy is not right for the ions. PIC reaches a mean ion $p_\parallel/p_\perp$ of 1.3 to 1.8 after reconnection starts. Six moments stay near 1.0. The mass-weighted mean of $\chi$ is only 0.4 to 0.6 for the ions, against 0.85 to 0.9 for the electrons, and the anisotropy relaxes where $\chi$ is small. Ion beams, which no fluid here describes, may also contribute in PIC. The electrons without closure reach a mean of 1.2 to 2.0 against 1.1 to 1.4 in PIC. Their 95th percentile reaches 5.4 against 2.5. `closureK0` = 1 removes nearly all electron anisotropy, so values below 1 should be tested. The agreement of the energy curve is therefore no proof that the model is right.

**Cost.** Six moments cost 5.2 µs per cell and step in 3D, between five (4.2) and ten (5.6) in the same measurement, and 2.9 µs in 2D, the same as ten (2.9) and above five (2.1). The transport takes 70 to 80% of the ten-moment time. In 2D, the anisotropic start state needed more GMRES iterations and used up the gain.

## 3. Stability, accuracy, and computational cost

### 3.1 Scope of the stability proof

Consider small adiabatic perturbations about a uniform plasma at rest with no background current. Scale the variables as

$$
(\delta p_s/(\sqrt{\rho_s}c_s),\sqrt{\rho_s}\delta u_s,\delta E/\sqrt{4\pi},\delta B/\sqrt{4\pi}),
\qquad c_s^2=\gamma p_s/\rho_s .
$$

The entropy mode is stationary. Let $H$ be the centered acoustic operator multiplied by $h$. Let $S$ include magnetic rotation, matter–field coupling, and Maxwell curls, also multiplied by $h$. Periodic centered differences and adjoint interpolation and deposition give $H^\dagger=-H$ and $S^\dagger=-S$. In one dimension the acoustic off-diagonal entries are $-i c_sh\sin(k\Delta x)/\Delta x$. The matter–field blocks are negative adjoints with coupling coefficient $\mathrm{sgn}(q_s)\omega_{ps}h\cos(k\Delta x/2)$.

At convergence, $G=(I-(S+H)/2)^{-1}(I+(S+H)/2)$ is unitary. The nondissipative linear problem is stable in this norm at any step size. Adding constant-coefficient negative semidefinite dissipation to $H$ makes the converged update nonexpansive. The proof excludes drift instabilities, nonuniform backgrounds, pressure limiting, switching, Gauss's law (GL) correction, and adaptive mesh refinement (AMR).

The outer iteration has error matrix $R=(I-S/2)^{-1}H/2$. Since $\|(I-S/2)^{-1}\|_2\le1$,

$$
\|R\|_2\le\frac{h}{2}\max_s c_s
\sqrt{\sum_d\Delta x_d^{-2}} .
$$

A right-hand side below one suffices for convergence of the centered linear iteration. The converged midpoint solution has its own stability result above. For a one-dimensional first-order Rusanov acoustic flux, the symbol gains $-\nu(1-\cos k\Delta x)$ with $\nu=c_sh/\Delta x$, giving an iteration bound of $\nu$. Recompute the bound when changing fluxes.

Start with $h\max_s\sum_d (|u_{s,d}|+c_s)/\Delta x_d\le0.4$ and adjust from measurements. Even a contraction factor of 0.2 gives a conservative estimate of 15 iterations to reduce the error by ten orders of magnitude.

### 3.2 Fixed iteration counts

For a purely acoustic eigenvalue $ix$, starting each step from the old state gives

$$
G_1=1+ix,\qquad G_2=1+ix-x^2/2,\qquad G_3=G_2-ix^3/4 .
$$

Two iterations are second-order accurate but amplify every nonzero acoustic mode because $|G_2|^2=1+x^4/4$. Three iterations give $|G_3|^2=1-x^4/4+x^6/16$, which does not grow for $|x|\le2$. This scalar argument does not extend to noncommuting magnetized operators.

The resting scan used the local NumPy script below.

    python3 docs/plans/check_multifluid.py

The script constructs a 14-variable Fourier system with one spatial dimension and three velocity components, independent of FLEKS. It uses a mass ratio of 100, equal background temperatures, $ch/\Delta x=10$, 33 uniformly spaced wavenumbers, and field angles of 0°, 45°, and 90°. Both $\omega_{pe}h$ and $|\Omega_e|h$ independently take values 0, 1, 10, and 100. Including zero-coupling controls gives 1,584 cases per electron acoustic CFL number.

The first four result columns show maximum spectral radii. The last two give maximum operator norms after one and 100 time steps with three iterations per step.

| Electron acoustic CFL | 1 iteration | 2 iterations | 3 iterations | Converged | 1-step norm | 100-step norm |
|---:|---:|---:|---:|---:|---:|---:|
|0.4|1.077033|1.003195|1.000000|1.000000|1.002493|1.001677|
|0.8|1.280625|1.049952|1.000000|1.000000|1.017804|1.012778|
|1.2|1.562050|1.232234|1.000000|1.000000|1.056934|1.033785|

The maximum converged defect was $\|G^\dagger G-I\|_2<2\times10^{-15}$. Three iterations allow transient amplification. The resting equilibrium omits a density contribution to the perturbed current that becomes important in moving plasma.

For the time refinement test, use $k\Delta x=0.7$ and a field angle of 45°. Over the unit time interval, the dimensionless acoustic, light-wave, plasma, and cyclotron parameters are 0.4, 2, 3, and 1. Compare against the matrix exponential of the same semidiscrete system. Refining from 64 to 128 steps yielded orders of 1.011, 1.999, 1.999, 1.999, and 1.999 for one through four iterations and the converged solution, respectively. This test does not measure spatial convergence, nonlinear behavior, or PIC noise.

### 3.3 Common drift changes the decision

A uniform translation of a neutral plasma creates no electron–ion streaming free energy. It isolates a term absent at rest, $\delta J_s=q_s(n_{s0}\delta u_s+U_0\delta n_s)$. This makes it a stronger regression test for the intended inflow regions. Run the local longitudinal drift test from the repository root.

    python3 docs/plans/check_drift.py

The test uses a periodic unmagnetized isentropic plasma with $h=\Delta x=1$, equal background temperatures, mass ratio 100, common speed 0.3, sound speeds 0.1 and 0.01, and $\omega_{pe}h=1$. The total electron acoustic CFL is 0.4. The initial electron velocity perturbation has unit scaled amplitude and satisfies discrete Gauss's law. There is no GL correction. The table gives measured spectral radii.

| Cells per wavelength | Three iterations | Converged midpoint | Split, Section 2.5 |
|---:|---:|---:|---:|
| 32 | 1.00002255 | 1.00000000 | 1.00000017 |
| 16 | 1.00016966 | 1.00000000 | 1.00000255 |
| 8 | 1.00106135 | 1.00000000 | 1.00003149 |
| 4 | 1.00267999 | 1.00000000 | 1.00014996 |

At four cells per wavelength, after 2,000 steps the scaled electric field amplitudes are 103.888, 0.873, and 0.614, respectively. A single final amplitude can miss an unstable mode. If $\ell$ maps the perturbation to its Gauss residual, the corresponding one-step defects $\|\ell G-\ell\|_2$ are 0.02035, below $10^{-15}$, and 0.05143. These are operator defects in the script's scaling, not relative errors in the electric field.

Reject both shortcuts in their tested forms. The result concerns these discretizations and does not rule out all splitting methods. For each replacement, check spectral growth, transient amplification, and the Gauss defect over a wavenumber sweep. Test physically unstable equilibria against their expected growth rates separately. Reopen the iteration-count comparison after changing the flux, current, or force operators. For the original centered common-drift test, six iterations still give a maximum spectral excess of about $2.5\times10^{-6}$ over 64 modes. Enforce residual and long-time growth criteria rather than a universal pass count.

### 3.4 Resolved scales

For smooth solutions at fixed physical frequency, the local midpoint error is $O(h^3)$ and the centered spatial error is $O(\Delta x^2)$. A mode of frequency $\omega$ advances at $\omega_h=2\arctan(\omega h/2)/h$, with relative error approximately $-(\omega h)^2/12$. For about 1% temporal phase-speed error, start with $|\omega|h\lesssim0.35$. At $|\omega|h=100$, the numerical phase approaches $\pi$ per step. Such steps cannot resolve the Langmuir oscillation itself. Use them only after verifying the low-frequency branches and bounding fast-mode excitation. Uniform accuracy in the quasineutral limit remains unproven.

The one-dimensional acoustic spatial frequency ratio is $\sin\xi/\xi$, where $\xi=k\Delta x$. A 1% spatial error budget alone requires about 26 cells per wavelength. The cold longitudinal frequency with cell-centered coupling is $\sqrt{\sum_s\omega_{ps}^2}|\cos(\xi/2)|$. Coupling vanishes at Nyquist in any active direction. Track energy in the highest 10% of wavenumbers along each axis and inject single-axis and multidirectional alternating perturbations. If noise accumulates, compare compatible charge fluxes, controlled filtering, and a nodal dual-grid fluid discretization. Measure energy loss, phase error, and interface reflection separately.

**Why test the interface before particle exchange?** Even identical homogeneous material has different discrete responses. For a one-dimensional uniform continuum of CIC particles with constant rotation coefficients, average the products of the two linear weights over one cell. The assembled normalized stencil is $[1/6,2/3,1/6]$. The cell-centered fluid stencil is $[1/4,1/2,1/4]$. Their symbols are

$$
m_{\rm PIC}(\xi)=2/3+\cos(\xi)/3,\qquad
m_{\rm fluid}(\xi)=\cos^2(\xi/2).
$$

At Nyquist, the responses are $1/3$ and zero. A mode switch can change the field response without changing any fluid moment. Compare the baseline with nodal fluid control volumes, which collocate current and E, and deterministic subcell quadrature, which can match the CIC weight products. Nodal volumes require a compatible charge map. Quadrature requires a consistent subcell velocity response and energy update. Changing matrix weights alone can break the work identity.

### 3.5 Performance decision

**Measured cost.** One CPU core of a laptop, double precision, two species, smooth flow, six passes. PIC costs about 0.5 µs in 2D and 1 µs in 3D per cell, step, and particle pair, where a pair is one particle of each species.

| | 2D, five moments | 2D, ten | 3D, five | 3D, ten |
|---|---:|---:|---:|---:|
| µs per cell and step | 2.6 | 3.4 | 4.7 | 6.1 |
| Same cost as this many particles per cell and species | 5 | 7 | 5 | 6 |
| µs with dissipation in every cell, the worst case | | | 14 | 23 |

GMRES takes about half of the fluid time, with 15 to 17 products in the first pass and fewer later. Boxes without dissipation skip its terms. With jumps in 2% of the cells of a 2D run, transport costs about the same as in smooth flow, but the jumps double the GMRES products of the first pass, and a step costs 4.2 µs instead of 2.1 µs for five moments. A double current sheet ran 7 to 10 times faster than PIC with 64 particles per cell.

**Profile of PIC.** In GEM decks on one core, particle work takes about 98% of the time. In 2D with 64 particles per cell the Gauss's law correction takes 51%, the mover 21%, the mass matrix 18%, moments 5%, and the electric field update 1.2%. In 3D with 27 particles per cell the field update takes 2.3%. The estimates below assumed 27% and are therefore too pessimistic about extra field solves. They are kept for runs in which the field solve does dominate, for example at large MPI counts.

**What this means.** Let 10% of the particle work remain in PIC, and use the 3D ten-moment cost of 6.1 pairs. Against 64 particles per cell and species, the mixed run costs $0.1+0.9\times6.1/64=0.19$ of full PIC, about 5 times less. Reducing the upstream particles by a factor $\kappa$ costs $0.1+0.9/\kappa$. The mixed run reaches the 1.3× threshold below only for $\kappa\lesssim6$, that is if PIC needs more than about 10 particles per cell upstream. These numbers exclude interface work, load imbalance, and MPI scaling.

**Study of reduced particles per cell.** GEM deck `gem_pic` with 128 × 64 cells of 0.2 $d_i$, $m_i/m_e=25$, $\theta=0.51$, a step of $0.02/\Omega_i$, no resampling, until $t=40/\Omega_i$. Cells within 2 $d_i$ of the midplane start with 64 particles per species and the others with the number in the table. 10 seeds each, 5 for 32. The criteria of Section 6 were fixed before the runs. The rate is the mean between 20% and 80% of the largest reconnected flux of the reference. Brackets are 95% intervals.

| Upstream particles | Reconnection rate | Electron share of the heating | Both criteria | Energy lost at $t=40$ | Upstream $T_e/T_{e0}$ at $t=40$ |
|---:|---:|---:|---|---:|---:|
| 64 | reference | 0.308 | | 1.3% | 0.93 |
| 32 | −1.4% [−4.2, 1.4] | −0.006 [−0.022, 0.009] | pass | 1.7% | 0.86 |
| 16 | 0.3% [−2.6, 3.1] | −0.003 [−0.012, 0.007] | pass | 2.2% | 0.74 |
| 12 | 1.9% [−0.8, 4.7] | −0.012 [−0.022, −0.002] | pass | 2.6% | 0.69 |
| 6 | 0.8% [−2.2, 3.8] | −0.020 [−0.031, −0.010] | pass | 3.5% | 0.52 |

With 5 seeds the rate of 16, 12, and 6 was undecided, so seeds were added as planned. The last two columns use the first 5 seeds. They did not enter the criteria, but they show the cost of few particles: the damping of $\theta=0.51$ acts on the noise and cools the electrons. In 3 runs each with $\theta=0.5$ the energy is constant, and the electrons gain 0.085 with 16 upstream particles against 0.087 with 64.

**Measured cost per cell.** Same grid and step, double current sheet with 128² cells, one core, the particle number equal in all cells.

| | Five moments | Ten | PIC, 1 | 6 | 12 | 16 | 32 | 64 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| µs per cell and step | 2.1 | 3.5 | 4.0 | 6.8 | 10.1 | 12.1 | 17.6 | 27.9 |

PIC has a fixed cost per cell, so few particles save less than the estimate above assumes. With these costs, the mixed run is 1.3× faster than PIC with fewer upstream particles only if PIC with 64 particles covers less than this share of the cells:

| Upstream particles in the alternative | 6 | 12 | 16 | 32 |
|---|---:|---:|---:|---:|
| Five-moment fluid | 33% | 47% | 53% | 64% |
| Ten-moment fluid | 21% | 40% | 47% | 61% |

In the GEM run the closed field lines reach 1.6 $d_i$ from the midplane at $t=12$ and 3.8 $d_i$ at $t=40$. PIC in that region and 1 $d_i$ around it covers 22% of the box at the start, 75% at the end, and 55% on average. The mixed run then gains 1.13× (five moments) or 1.09× (ten) over 6 particles, without interface work, load imbalance, and MPI. A larger box or a PIC region that covers only the electron diffusion region changes this, but the accuracy of such a small region is unknown.

**Limits of the study.** One 2D problem without upstream drift, at one resolution and mass ratio. Integral quantities only. Costs in 3D and on the target hardware were not measured this way.

The rest of this section is the original estimate.

Let $P,F,O$ be the fractions of baseline PIC step time spent on particles, fields, and other work. Let $f$ be the remaining fraction of particle work, $r$ the cost of all field solves relative to one baseline solve including preconditioning and warm starts, and $D$ the extra fluid, interface, GL, and communication cost normalized by the baseline step time. Estimate wall-clock speedup as

$$
S_{\rm wall}\simeq(h_{\rm mix}/h_{\rm PIC})/(fP+rF+O+D).
$$

For $P=0.8$, $F=0.2$, $f=0.1$, and $O=D=0$, field costs equivalent to three and six baseline solves give optimistic speedups of 1.47× and 0.78× at equal step sizes. These are cost examples only. For $F>0$, break-even requires

$$
r < \frac{h_{\rm mix}/h_{\rm PIC}-fP-O-D}{F}.
$$

Measure $r$ with warm starts and preconditioner setup included. If the bound fails, try caching fixed PIC contributions or preconditioning the coupled equations. Any cheaper integrator must pass the accuracy and stability checks again.

#### Comparison with reduced particles per cell

The November laptop runs spent 21.06–27.95% of elapsed time in the inclusive electric-field update. This includes more than GMRES. Use these quasi-1D figures to illustrate sensitivity and measure production costs separately.

Assume $P=0.73$, $F=0.27$, $O=D=0$, equal steps, and 90% of original particle work in the proposed fluid region. Reducing upstream particles per cell (PPC) fivefold leaves $0.10+0.90/5=0.28$ of particle work. The mixed solver leaves 0.10. Assuming linear particle cost gives the following optimistic estimates.

| Method | Time per step relative to full PIC | Speedup |
|---|---:|---:|
| Fivefold upstream PPC reduction | 0.4744 | 2.11× |
| Mixed, one equivalent field update | 0.343 | 2.92× |
| Mixed, two equivalent field updates | 0.613 | 1.63× |
| Mixed, three equivalent field updates | 0.883 | 1.13× |

The mixed solver beats this reduced-PPC case only if $r<(0.4744-0.073)/0.27\approx1.49$ under these assumptions. This motivates a target of **one effective global field update per step**. If reduced PPC fails the noise or heating criteria, compare against the fastest PIC configuration that passes. Compare actual simulated time per wall second. Fluid acoustic CFL and PIC thermal CFL use different velocities and dimensional factors, so their nominal values do not determine the step ratio.

More generally, let the PIC region retain a fraction $f$ of the particle work and let the alternative reduce PPC by a factor $\kappa$ elsewhere. At equal steps the mixed solver wins only if

$$
r+\frac DF<1+\frac{(1-f)P}{\kappa F}.
$$

The table keeps $P=0.73$, $F=0.27$, $O=D=0$ and gives the mixed solver its best case, $r=1$.

| PIC fraction $f$ | PPC reduction $\kappa$ | Speedup, reduced PPC | Speedup, mixed | Extra gain | Largest $r+D/F$ |
|---:|---:|---:|---:|---:|---:|
| 0.1 | 5 | 2.11× | 2.92× | 1.38× | 1.49 |
| 0.1 | 10 | 2.45× | 2.92× | 1.19× | 1.24 |
| 0.5 | 5 | 1.41× | 1.57× | 1.11× | 1.27 |
| 0.5 | 10 | 1.49× | 1.57× | 1.06× | 1.14 |

Overhead $D$ and a smaller fluid region both shrink an already limited gain. **Proposed threshold.** Continue past Phase 0C only if the projected speedup over the fastest acceptable alternative is at least 1.3× with $D$ included. Under these assumptions, an acceptable tenfold PPC reduction would end the project.

#### Cost of outer passes

[The pass-cost test](check_pass_cost.py) counts GMRES matrix–vector products for the centered midpoint scheme with averaged B in a linear 1D problem with 50% density variation. The baseline is one solve at relative tolerance $10^{-6}$. The ranges cover four combinations of $\omega_{pe}h$ from 1 to 30 and $ch/\Delta x$ of 3 or 10.

    python3 docs/plans/check_pass_cost.py

| Initial guess for each pass | Tolerance | Passes | Equivalent field solves $r$ |
|---|---:|---:|---:|
| $E^n$ | 1e-6 | 7–8 | 7.0–8.0 |
| Previous pass | 1e-6 | 7–8 | 2.5–3.0 |
| $E^n$ | 1e-10 | 11–12 | 13–19 |
| Previous pass | 1e-10 | 11–12 | 5.6–7.6 |

The counts exclude rebuilding the fluid matrix, transport, and communication. The test has no preconditioner, so FLEKS ratios may differ. Even with warm starts, simple outer iteration exceeds the limits above. Treat converged midpoint as the accuracy reference and do not plan production around it unless a coupled preconditioner or an accelerated iteration brings $r$ below the limit. The pass solver of Section 2.6 also repeats the field solve, with warm starts and one absolute tolerance. Its cost is acceptable because the field solve is a small part of the PIC time, not because $r$ is close to one.

#### Memory budget

The implemented fluid stores 93 (five moments), 109 (six) or 153 (ten) doubles per cell for two species, that is 0.7, 0.9 or 1.2 kB, without ghost layers. With them, five and ten moments need about 122 and 200 doubles per cell in 3D boxes of $16^3$ cells, and 160 and 262 in boxes of $8^3$. A full-domain fluid run does not allocate `nodeMM`.

In a 3D double-precision build, [the nodeMM layout](../../include/Array1D.h#L91) uses $243\times8=1{,}944$ bytes per allocated node. This allocation survives a switch to fluid in the baseline design. At an illustrative 72 bytes per particle, two species with 64 PPC each require 9,216 bytes per cell for particle records alone. At eight PPC each they require 1,152 bytes. Measure the actual particle record size and allocated capacity, including spare capacity after conversion.

Estimate net savings from released particle storage minus added fluid states, iteration copies, masks, and interface buffers. Report peak resident memory per rank and in aggregate, including ghost nodes, communication buffers, and temporary overlap during conversion. A later matrix-free fluid action $W^\dagger M_c W$ could store just nine response coefficients per fluid cell, but only a new mixed storage layout would free the existing nodal arrays. Do not credit this optimization in the baseline.

### 3.6 Cross-field drift exposes a spatial instability

At rest the linearized magnetic force contains $\delta u\times B_0$. With drift it also contains $U_0\times\delta B$. The original method averaged E to the cell but used the raw cell B for this second term. Solving the midpoint equations more accurately cannot suppress an unstable semidiscrete eigenmode.

Use wavevector along x, drift along y, background B along z, and $E_0=-U_0\times B_0$ in normalized units. For the scaled test in Appendix A, $U_0h/\Delta x=0.3$, $ch/\Delta x=10$, $\omega_{pe}h=10$, and $|\Omega_e|h=2$. The original centered spatial operator had maximum real eigenvalue about $0.0125/h$. The continuum symbol showed no corresponding instability. The converged midpoint spectral radius reached 1.003577. In a separate 32-cell nonlinear small-step RK4 check of the spatial operator, the sum of the spatial standard deviations of $E_x,E_y$ reached about 0.057 at time 1,000 with raw B and remained near $3\times10^{-6}$ with averaged B. The RK4 check isolates spatial behavior and does not validate the nonlinear midpoint implementation.

The provisional average in Section 2.2 has symbol $\cos^2(\xi/2)$ for $\xi=k\Delta x$. It removed observed growth in the centered test but halves the magnetic perturbation at four cells per wavelength. Check magnetic force balance, low-frequency phase speeds, and equilibrium drift against mesh refinement before using it for inflow.

**Why the average works.** Let $w$ be the Fourier symbol of $W$ and $i\mathbf d$ that of the node-to-cell gradient. With the averaged B and the averaged fluxes of Section 2.1, define $\mathbf K=w\mathbf d$, $E'=wE$, and $B'=w^2B$. The linearized spatial operator then equals the continuum two-fluid Maxwell operator at wavevector $\mathbf K$, with light speed $c/w$ and the current in Ampère's law multiplied by $w^2$. The magnetized drift test confirms this to roundoff for 500 random 3D cases. For a uniform plasma and $w\ne0$, the averaged operators therefore add no instability that is absent from that rescaled continuum system. The argument excludes nonuniform equilibria, limiters, dissipation, and interfaces.

**Outer convergence is a separate question.** The contraction estimate in Section 3.1 applies at rest. For flow along x perpendicular to B, $U_0h/\Delta x=0.3$, $c_{s,e}h/\Delta x=0.1$, $ch/\Delta x=10$, and $|\Omega_e|/\omega_{pe}=0.2$, the original outer iteration reached spectral radius 0.78 at electron skin depth $d_e/\Delta x=0.1$ and 2.25 near 0.033. Averaging B reduced the first value to about 0.15. Sweep the iteration matrix and the converged physical update independently.

### 3.7 Charge continuity alone does not ensure stability

In the unmagnetized drift case of Section 3.3, unlimited MUSCL reconstruction with Rusanov dissipation and the original momentum current gave a peak $\rho(G)-1$ of about 0.0135. Replacing only the dissipative part of the current gave about 0.116. Using the full face charge flux in the longitudinal Ampère equation reduced the converged excess to roundoff. Three passes still left about $1.3\times10^{-7}$ excess and a maximum scaled Gauss defect near 0.21. Reconstruction and diffusion must be analyzed together.

Now combine the face current with magnetic averaging in the transverse drift geometry of Section 3.6. The table shows maximum $\rho(G)-1$ over 64 modes for the converged midpoint update. Appendix A specifies the linear equations and runnable test. Normal current follows the face mass flux. Transverse current retains the original nodal momentum deposit.

| Spatial operators | $\omega_{pe}h=10$ | $\omega_{pe}h=100$ |
|---|---:|---:|
| Centered, raw B | 0.003577 | 0.02524 |
| Centered, averaged B | < 1e-13 | < 1e-13 |
| Unlimited MUSCL–Rusanov, averaged B, face current | 0.001266 | 0.03516 |
| Experimental modified B and common dissipation speed | < 1e-13 | < 1e-13 |

In the third row the scaled Gauss defect at the fastest growing mode was below $10^{-12}$ in both cases. That row fails the stability test. The last row multiplies the averaged magnetic symbol by the reconstruction factor $1+\sin^2(\xi/2)$ and uses the larger species acoustic speed for both dissipative fluxes in this zero-normal-flow example. Treat this as a clue. It could overdamp ions. Vary the two changes independently and check oblique geometry, work, dispersion, finite drift, the actual limiter, and nonlinear equilibria before considering it for production.

## 4. Gauss's law and compatible charge transport

Prefer compatible transport because correcting charge after every step redistributes material and can change local temperature. A small residual after correction can hide a persistent interface current error. Always report the uncorrected residual as well.

**Work constraint on any face-current replacement.** Suppose the nodal current gains a correction $\delta J_g$ while the fluid energy source stays unchanged. Under the assumptions of Section 2.3 the resulting unbalanced work per step is

$$
\Delta W_{\rm total}=-h\langle E_*,\delta J_g\rangle_g .
$$

This term has no fixed sign. A candidate must specify how every species receives the corresponding work, including the part from numerical diffusion, and test its effect on thermal energy. In multiple dimensions the normal face flux fixes a divergence, leaving transverse freedom in the nodal current. Derive the nodal map, its paired force and work, and its implicit E response together. Check whether the resulting operator still fits the existing GMRES stencil. A small corrected Gauss residual cannot qualify this step.

Define $R=D_E E-4\pi\rho_q$. When $D_E C^\dagger=0$ and no additional field operators are active,

$$
R^{n+1}-R^n=4\pi h(D_F J_{\rm face}-D_E J_{\rm Ampere}).
$$

The first divergence comes from the face flux that actually transports charge. On the particle side, use the deposited charge change directly. Verify the discrete curl identity first. Report the raw residual, transport mismatch, iteration error, boundary contribution, and corrected residual separately. Investigate any net charge in a periodic domain before solving. Subtracting the mean can hide lost charge.

In one dimension, converged centered fluid fluxes give $J_{i+1/2}=(J_i+J_{i+1})/2$, exactly the nodal current. This preserves the initial Gauss residual. With a finite iteration count the face flux uses the preceding iterate, so measure the mismatch.

In multiple dimensions let $T$ average the normal nodal current over each face's corners. The standard node-to-cell divergence satisfies $D_F T=D_E$. Use $T W^\dagger \mathbf m_s$ as each species' mass flux and apply the same transverse averaging to the momentum and energy fluxes. On a uniform periodic grid this is the $[1,2,1]/4$ average required in Section 2.1. It remains second order for smooth data. The additional factor $\prod_{j\ne d}\cos^2(\xi_j/2)$ in each directional acoustic symbol cannot increase the contraction bound, but it weakens high-frequency coupling. Verify the actual 2D and 3D operators. Rusanov dissipation, switching, and PIC deposition can break compatibility.

Test corrections in this order.

1. Disable GL correction for the compatible fluid-only scheme. Verify that the change from the initial residual falls as linear and outer tolerances tighten. Measure the additional error from dissipation separately.
2. If needed, use the integrated electron number displacement flux $\Gamma_f=-G_f\phi/(4\pi q_e)$ with $D_FG\phi=R$. Then $\delta\rho_q=-q_eD_F\Gamma=R/(4\pi)$. Do not multiply by $h$ again. Transfer the donor's mass, momentum, and energy per particle together. Limit total outflow and recompute the residual. Closed boundaries preserve global material totals, but mixing can heat cells locally. Log transfers per step and cumulatively.
3. Retain the existing PIC position response without changes. With a common potential, define $A=\partial(\delta\rho_q)/\partial\phi$. Check the signs, units, time weights, and null spaces of the PIC, fluid, and interface contributions by columnwise finite differences before solving $4\pi A\phi=R$. Account for the existing `centerMM` sign and scaling before combining operators. Initially forbid correction across the interface and measure the integrated residual in each region. If the regional problems are incompatible, add paired conservative transfers across the face. Verify by redeposition. Adjusting particle weights in one cell cannot establish this balance. Resolve this issue before enabling dynamic switching.

## 5. Spatial coupling and switching

### 5.1 Fixed interfaces

**Replaced in part.** The prototype of Phase 3 uses a simpler rule than the midpoint ownership below: the stored half-step position decides who owns a particle, and the mass flux through the interface is the one in Ampère's law. Section 6 describes it. The original proposal stays here for its tests and open questions.

Freeze the mode mask before permitting any crossings. This separates the susceptibility and GL operator tests in Phase 2 from errors introduced by particle transfer. Once those tests pass, use midpoint ownership because the material that receives the electromagnetic impulse must also supply the current used for field work.

Start with two planar interfaces in a periodic domain. Test transport without fields before enabling electromagnetic forces. Keep the original particle mover, with stored positions at $t^{n+1/2}$. To classify crossings, compute the integer-time position $\mathbf x^{n+1}=\mathbf x^{n+1/2}+\tfrac h2\mathbf v^{n+1}$ separately and never store it in the particle. Adapt the fluid side of the exchange to these time levels. Particles that stay in PIC must follow the same trajectories as with the original mover. Recheck this with GL correction, injection, resampling, variable steps, and restarts.

Maintain one signed, integrated transfer $(\Delta M,\Delta\mathbf P,\Delta\mathcal E)$ per shared face. Use each crossing macroparticle's actual mass, momentum, and kinetic energy. Add particles leaving PIC to the fluid balance and subtract particles entering PIC. Remove the entire Euler flux on this face, including pressure and pressure work. For a stationary Maxwellian the net mass flux should vanish while the normal momentum flux equals $p$. Test repeated crossings, simultaneous edge and corner events, MPI ownership, and multicell motion.

**Proposed midpoint ownership rule.** Integrate the fluid distribution over velocity to obtain the half-step outflow. Generate particles only for the fraction entering PIC. For a normal pointing into PIC, sample from $(v_n)_+ f$ and locate particles using their crossing times. Begin with uniform weak fields and displacements below one cell. No fluid volume particles contribute to deposition. Strong tangential fields require separate tests of return trajectories and velocity distributions.

**Validity of injection.** Five moments do not determine the half-space integral $\int_{v_n>0}v_n f\,d^3v$. Start with a drifting Maxwellian because it needs only the available density, velocity, and scalar pressure. Compare outgoing half-space mass, momentum, and energy fluxes with full PIC samples. Include a non-Maxwellian case with identical low moments to measure the closure error. If the error exceeds the target budget, move the interface into a more nearly thermal region.

A particle entering fluid can return to PIC within a gyroperiod. Resampling loses the correlation between its entry and return velocities. Measure return fraction, return time, gyrophase, magnetic moment, cross-field diffusion, heat flux, and effective resistivity against full PIC. A stationary density profile can coexist with artificial scattering.

1. Exchange first-half crossings at their crossing velocities. A particle that enters PIC before the midpoint contributes to PIC assembly and leaves the fluid inventory. Apply the reverse rule for particles entering the fluid.
2. Replace the predicted half-step interface flux with the measured first-half transfer. Only the midpoint owner supplies the full-step current and electromagnetic work. PIC shape functions may still cover nodes across the interface. Keep their full support.
3. After the solve, exchange second-half crossings at post-kick velocities. Material leaving the fluid during this half has already received its electromagnetic impulse. Do not kick it again. Update interface cells from the initial state, full internal-face fluxes, both actual transfers, and one midpoint electromagnetic source. The shortcut $2Y_*-U^n$ need not hold there. Check donor mass and internal energy, reject infeasible steps, and reuse random samples on retries.

These rules specify integrated transfers. Boundary distributions, local charge accuracy, and second-order convergence remain open questions. If magnetized return flux, tail truncation, or reflection fails to converge, test an extended PIC layer with explicit ownership and count it in the PIC cost. Never deposit two complete responses for the same material.

For each face, compare the signed crossing charge, the time integral of the face-normal Ampère current, and the change in CIC charge over a control volume spanning the shape-function support. Include all other boundary fluxes in that balance. A correct global sum can conceal a local charge layer. Track instantaneous discrepancies and cumulative drift separately.

**When five moments are inadequate.** A nearly Maxwellian upstream state can develop electron pressure anisotropy before it reaches the diffusion region. Compare direct five-moment coupling, direct ten-moment coupling, and a wider PIC region. A ten-moment layer can also separate PIC from a five-moment region. It keeps the pressure tensor but needs the heat-flux closure and cannot recover lost gyrophase or beams. For ten moments, sample injected particles from $(v_n)_+f$ with the Gaussian of covariance $P/\rho$. Its normal mass flux depends on $P_{nn}$, and its tangential velocities must keep their correlation with $v_n$ through $P_{nt}$. Charge the extra cells and interface to the mixed budget.

### 5.2 Whole-block conversion

Switch at synchronized step boundaries. For PIC-to-fluid conversion, sum macroparticle mass, momentum, and kinetic energy by species. Subtract bulk motion to obtain $P$ for ten moments, or the scalar pressure from its trace for five. Save grid charge and nodal current before and after conversion. Binning by particle location preserves totals but may change cloud-in-cell (CIC) charge. Track shape-function contributions across blocks and compare conservative remapping with local constrained projection.

For fluid-to-PIC conversion, stratify positions, draw paired velocity samples, subtract the sample mean, and transform the covariance to match $pI/\rho$ or $P/\rho$ before adding the bulk velocity. Require full-rank sample covariance in each cell. Verify positive weights, kinetic energy, and discrete charge. FLEKS does this for whole species in the full domain (Phase 2 in Section 6): the moments use the CIC weights of the charge density, so the conversion keeps the charge of every cell, and a correction of the positions replaces the local projection. Defer and log switches that cannot meet all constraints. Repeated conversion discards higher moments even if a single transfer conserves global totals.

### 5.3 Calibrating the switching criteria

Use asymmetric triggers because PIC can measure higher moments directly while a fluid cannot. A ten-moment region can also trigger on its own anisotropy and off-diagonal pressure. A premature switch to fluid discards information that later sampling cannot recover. Early activation costs computation but gives kinetic structure time to develop.

Replay full PIC runs offline. For each species and block, record the norm of deviatoric pressure relative to scalar pressure, normalized heat flux, closure residuals, and noise confidence intervals. Compare short PIC and fluid runs from the same state. Label blocks by errors in the target observables. Use separate time windows or cases for calibration and validation. Prioritize avoiding premature PIC deactivation.

Fluid blocks can use local gradients, $\rho_{L,s}/L_B$, $d_s/L$, relative drifts, current, and known hazard regions. Keep magnetic nulls, shocks, and beam sources in PIC by default. Calibrate thresholds from replay data. These proxies can miss kinetic processes.

Require several consecutive windows below a stricter threshold before leaving PIC. Activate PIC immediately when a trigger fires. Allow room for stencil support, a high percentile of particle displacement, and $v_{\rm front}(T_{\rm check}+T_{\rm relax})$. Count tail events beyond the chosen percentile and repeat with twice the buffer width. Expand the permanent PIC region if the distribution cannot recover before reaching the region of interest.

## 6. Implementation stages and acceptance criteria

**Execution order.** Start 0C and 0A together. Both must support a viable candidate before 0B. Phase 3 is the end of the current scope. The numbering preserves the earlier phase labels.

**Proposed scientific acceptance targets.** Freeze the observable definitions, comparison windows, and tolerances before tuning. For a first GEM comparison, require the time-averaged reconnection rate during a prescribed active interval to agree within 5% of the full PIC mean. Measure the change in species internal energy in the same domain over that interval, accounting for boundary fluxes. For net positive heating, require the electron share $\Delta U_e/(\Delta U_e+\Delta U_i)$ to agree within 0.05 absolute. Report both changes separately if total heating is indistinguishable from zero. Use independent PIC seeds and require the 95% interval for each difference to fit inside its tolerance. If the baseline uncertainty is too large, gather more samples before drawing a conclusion. These are proposed project thresholds, not established physics limits.

**Common diagnostics.** Track electron and ion bulk and internal energies, electric and magnetic energies, species-resolved $J_s\cdot E$, minimum density and pressure, and the high-wavenumber field energy. For smooth adiabatic fluid runs monitor the material entropy proxy $\log(p_s/\rho_s^\gamma)$ along trajectories or its mass-weighted integral. Separate physical entropy generation in shocks from numerical heating in smooth flow. Record raw and corrected Gauss residuals, total material plus field momentum, and cumulative energy changes from switching, correction, and filtering. These measurements distinguish a correct total energy from a compensating error in its partition.

### Phase 0C — Profile full PIC and alternatives first (partly done)

**Done.** Serial GEM profiles and the particle-count study on a laptop (Section 3.5). **Open.** The target hardware and MPI layout, and a production deck. The target is 20% PIC with 100 particles per cell and species. The cost of 100 particles is extrapolated from 64.

Profile a representative 2D or 3D case on the intended MPI layout. Separate particle push, moment deposition, matrix assembly and reduction, GMRES setup and iterations, GL correction, redistribution, and communication. Avoid double-counting nested timers. Record the slowest rank, memory high-water marks, and wall time per unit simulated time.

Run upstream PPC reductions by factors of 2, 5, and 10 where feasible. Measure changes in field noise, heating, reconnection, and energy partition. Include the existing hybrid mode and MHD-coupled adaptive PIC where their electron and field models suit the use case. Flag differences in retained physics. Run the PPC study first because it can end the project cheaply. Set the budget in Section 3.5 from the fastest acceptable alternative and apply the proposed 1.3× threshold there before funding interface work.

### Phase 0A — Verify the coupled discretization (done except production settings)

Results of [the Phase 0A checks](check_phase0.py), which run in seconds:

    python3 docs/plans/check_phase0.py

| Check | Result |
|---|---|
| Electrons drifting along B relative to ions | No growth below the threshold of the fluid model. Above it, 0.020 per step against 0.019 in the model for five moments, 0.023 against 0.022 for ten |
| Phase speeds at 26 cells per wavelength | Errors up to 1.0% |
| Anisotropic ten moments at rest | Same growth as the ten-moment equations |
| Firehose threshold | Unstable for $\beta_\parallel-\beta_\perp$ between 1.95 and 2.05. Theory gives 2 |
| Field upwinding with drifting fluids | `#UPWINDE` unstable in its original form, up to 0.04 per step. Below 6e-6 if only the part with a curl is damped. `#UPWINDB` below 2e-7 |

**Open.** Measure the PIC heating with the intended production settings. The rest of this section is the original task list.

Use the failures in Sections 3.2, 3.3, 3.6, and 3.7 as regression controls. Keep the averaged-B centered midpoint as the reference. Make the scheme of Sections 2.6–2.10 the lead candidate for both moment models. Its solver structure, work identity, uniform-drift stability, one constant-pressure drifting equilibrium, and coupling to the original PIC algorithm in shared cells at rest are done in the prototype. Test differential drift, magnetic force balance, low-frequency phase speeds, and anisotropic ten-moment backgrounds next.

**Set the PIC operating range.** Run the original PIC algorithm with the intended production settings and record its heating. Then test the fluid scheme linearly with the existing comoving, upwinding, and smoothing options. Do not modify PIC to widen the range.

**Remaining checks.** If the grid placement prevents compatible coupling, compare nodal control volumes and subcell quadrature. Reevaluate pass counts for each new operator. Require stable physical modes, convergent iterations where needed, consistent work, and compatible charge transport on the same update.

Random drift, field, and propagation directions are now covered in 1D–3D for uniform common drift. Rerun that test whenever an operator changes. Extend it to differential electron–ion drift in a consistent equilibrium. Check strong-field limits and phase errors on low-frequency branches. Use a periodic variable-density equilibrium with constant pressure and zero flow to test the assembled linear operator where independent Fourier modes no longer apply. Compare growth to the linearized physical model and a time-refined solution. Reject unexplained growth in stable equilibria even when the total CFL is below 0.4.

### Phase 0B — Compare nonlinear prototypes after 0A and 0C (main tests done)

**Done** in the 1D prototype: conservation, second order in time, translation, gyration, compression against PIC, shock tubes, rough states, Harris pressure balance, and the accuracy of the pass solver. Shocks at 45°, nonlinear flow, and current sheets in 2D and 3D were run in FLEKS (Phase 1). **Open:** plasma shocks and energy partition against PIC, firehose and mirror saturation, the scan of $k_0$, and mass ratios other than 100. The rest of this section is the original task list.

Build a standalone finite-volume prototype with one spatial dimension and three velocity components for both moment models. Compare the three pressure treatments in Section 2.4 for the midpoint reference. Use averaged-B converged midpoint only within its verified range. Check it against time and space refinement. Start from [the existing prototype](check_moment_solvers.py) and carry it forward only after it passes the remaining Phase 0A tests. Use identical initial states, grids, physical durations, and error budgets. Test uniform-field gyromotion, nonuniform rotation, neutral density advection, warm longitudinal waves, low-frequency ion acoustic waves, and whistlers. Then test oblique waves in two dimensions, Harris equilibrium, and Nyquist noise.

- Refine time and space independently at three or more resolutions. Target an asymptotic order of at least 1.8 for smooth solutions and less than 2% phase-speed error on the low-frequency branches of interest.
- Compare fast-mode frequency times step size of 0.1, 1, 10, and 100 over equal physical durations. Exclude parameter ranges that fail. Check low-pressure errors. Separate errors reduced by tighter solver tolerances from discretization errors that require mesh or time refinement.
- Repeat the shock and rough-state tests of Section 2.9 in 2D, including oblique shocks and shear layers. Compare plasma shocks and electron–ion energy partition with PIC. Report sensor use and repairs.
- For an exact translation test, use zero fields, common electron and ion velocity, constant pressure for each species, and densities varying in charge-neutral proportions. This exposes missing midpoint advection.
- For ten moments, compare anisotropy growth and saturation with PIC for magnetized compression, shear, and a firehose or mirror unstable state. Scan $k_0$ and record where the tensor loses positivity.
- Compare $B^n$ and iterated midpoint magnetic forces in time-varying fields. Sweep mass ratios 25, 100, and 1836 at fixed $h$. Report the electron acoustic CFL to distinguish changes in time resolution from closure errors.

### Phase 1 — Full-domain fluid mode in FLEKS (implemented)

Both moment models are implemented in [MomentFluid.cpp](../../src/MomentFluid.cpp) and [PicMomentFluid.cpp](../../src/PicMomentFluid.cpp). Add this to a deck with periodic boundaries and `#SOLVEEM`:

    #MOMENTFLUID
    T                       useMomentFluid
    6                       nPass
    0.0                     closureK0
    T                       useDissipation
    5                       nMoment     Species 0
    10                      nMoment     Species 1
    1.0                     limiterRate

| Check | Result |
|---|---|
| One step from the same state as the prototype, both models, all axes, $\omega_{pe}h$ up to 100 | Agrees to 2e-10 or better, limited by the solver tolerance |
| Random 2D and 3D states | Energy to 2e-15 and mass to 2e-16 per step, Gauss's law to about 1e-15 |
| Different boxes and 1, 3, or 4 MPI ranks | Same result to 4e-14 |
| Drift across B, 1,000 steps, $\omega_{pe}h=1$ and 3 | Energies constant to about 1e-13 |
| Ion acoustic wave | Frequency 0.6% below theory |
| Shock tubes along an axis | Same errors as the prototype |
| Rough and shocked flow in 2D and 3D, up to 800 steps | All finish, energy to 1e-10 |
| Streaming instability with adaptive steps, 18 retries and 2 energy repairs in 200 steps | Energy to 1e-10 and Gauss's law to 1e-13 |
| Ion acoustic wave with 8, 16, and 32 cells | Order in space above 1.8 |
| The wave in a drifting plasma, 0.3 cells per step, $\omega_{pe}h=2.2$, 5% amplitude | Same frequency error. Mean field energy constant within 1.5% |
| Uniform drift across B with $\omega_{pe}h=300$, 200 steps | Electron energy constant to 1e-13 |
| Short wave of 2.3 cells in a drift across B, $\omega_{pe}h=10$, 1,500 steps | No growth. With $B$ in place of $\mathcal B$ it grows by 0.35% per step |
| Sound wave in a pair plasma, one species with five and one with ten moments | Frequency 0.6% below theory |
| Restart | Passes in 2D and 3D |
| Pure PIC against the code before this project | Bitwise identical output in all 296 comparisons of test decks that run, 2D and 3D, one rank. Another 22 stop in both versions. Two long 3D decks were compared over 40 steps. GPU, performance, particle tracker, and application decks were not compared |

**Problems found in review.** Several reviews of the first version found the following problems. All are fixed, and none changed the scheme of Sections 2.6–2.11. The fourth column names the regression test that covers the fix, or "none".

| Problem | Effect | Fix | Test |
|---|---|---|---|
| Unconverged field solves were accepted | Energy errors up to a factor of 7,000 | Compute the residual of the final $\bar E$. Warn above the tolerance, stop above 100 times | `alfven6` |
| The tolerance scaled with the first residual only | Pair plasma at rest with mixed closures stopped in the first step | Scale with the largest residual so far | `pair` |
| The roundoff floor ignored the current | A uniform drift with $\omega_{pe}h=300$ stopped | Include the current term in the floor | `stiff5` |
| Ten-moment step limit used the mean pressure | Step up to $\sqrt3$ too large for a strongly anisotropic tensor | Use the largest eigenvalue of $P$ | `aniso10` |
| Retries without dissipation repeated the same step | Wasted work before the repair | Go directly to the repair | `stream5` |
| The repair could accept NaN | NaN in the state without a stop | Count cells that are not finite | none |
| Six-moment output used another tensor than the solver | Wrong anisotropy near nulls | Write $pI+\chi\Delta S$ | none |
| Dissipation ran in all boxes if one cell needed it | Up to four times the cost | Decide for each box | none |
| Net charge and $\nabla\cdot E$ were missing in the output | No check of Gauss's law | Fill both before output, also after a restart | `stream5` |
| A later session ignored changed parameters | Old and new values mixed | Update `nPass`, `closureK0`, and `limiterRate`. Stop for other changes | none |
| Mistyped input, cold plasma, source terms, and invalid solver settings were accepted | Wrong or undefined runs | Stop with a message | none |
| NaN and missing plots passed the test validator | Failures could go unnoticed | Reject both | none |
| The energy repair reached only the direct neighbors of a cell | Runs stopped although the domain held 30 to 12,000 times the missing energy: 13 of 32 variations of `stream5` | Exchange energy in a region that grows. All 32 finish | `stream5` |
| A species used densities that others had already updated in the same pass | The neutral mass exchange carried charge within a pass, and the result depended on the order of the species, by 1e-3 in `stream5` | Replace the densities after all species have moved. Now 2e-10 | `stream5` |
| No test reached the firehose limit | An error there would go unnoticed | New deck | `firehose6` |
| Restart decks had 25 times more ions than electrons | Unphysical but valid comparison | Equal number densities, also in the two older PIC decks | `restart` |
| The limit of an adaptive step changed the step that the particles were already pushed for | The particles ran ahead of the fields, by 1.5 to 2.8 steps after 300 steps with a PIC region. The reconnection runs are not affected, because they have fixed steps | Limit only the step after it. For a new fluid, move the particles back | `convert` |
| `#PARTICLES` of a later session was ignored | New particles had the number per cell of the first session | Use the new value when a fluid becomes particles | `convert` |

Four claims were checked and rejected, so do not repeat them. Plain lambdas inside a device lambda need no annotation, and CUDA forbids nested annotated ones. `std::setprecision` in `amrex::Print` does not affect later output. The tensor rotation is accurate to roundoff up to $|\mathbf b|=10^6$. A missing `#EFIELDSOLVER` command is safe, because the defaults are a tolerance of 1e-6 and 200 iterations.

Repository tests are in [tests/basic/moment_fluid](../../tests/basic/moment_fluid/README.md) and [tests/basic/restart](../../tests/basic/restart/README.md). **Not tested:** GPU and OpenMP builds, and real mass ratios. The coupling with SWMF is refused until it is tested.

### Phase 2 — Static mixed response, charge correction, and conversion

**Done.** Tests 1 and 2 are in [check_interface.py](check_interface.py), a NumPy prototype with a fixed mask that runs in seconds. Test 3 and the mixed species are in FLEKS, in the decks `mixed_upwind`, `convert`, and `convert10`.

    python3 docs/plans/check_interface.py

The plan was to separate the following tests before any physical particle exchange, each with five and with ten moments. The response to $E$ depends only on density and $B$, so tests 1 and 2 are the same for both.

1. **Frozen response.** Apply prescribed field modes to a homogeneous state across a fixed mask. Measure $\hat J$, $ME$, and work against the pure PIC and pure fluid responses in Section 3.4. Repeat with varying particles per cell and mask positions to separate sampling noise from stencil mismatch.
2. **Static GL solve.** Prescribe globally neutral charge errors without advancing time. Include opposite regional means, disconnected patches, nearly empty cells, and errors concentrated at the interface. Measure null-space dimension, symmetry defect, singular values and conditioning on the solvable subspace, residual reduction, and particle clamps. Verify charge by redeposition and track changes in mass, momentum, and energy. Resolve unexplained null modes or incompatible regional means before enabling crossings.
3. **Conversion.** Test periodic PIC → fluid → PIC round trips both with and without time advancement. Run a separate mixed-species case throughout the domain to isolate matrix addition. Initially require double-precision conversion errors in global mass, momentum, and energy below $10^{-11}$ times characteristic scales. Compare charge and electrostatic transients against unswitched PIC runs with multiple random seeds.

**Results.**

| Test | Result |
|---|---|
| 1. Uniform $E$ across the interface | Same current as in pure PIC and pure fluid, to roundoff |
| 1. Work and symmetry of the mixed matrix | Both to roundoff. The energy drifts by 2e-13 in 1,000 steps with fixed positions |
| 1. Mismatch of the two responses, whistler and ion cyclotron waves | Reflects 0.12% at 26 cells per wavelength and 1.4% at 8. The limit is 2% |
| 1. The same for light waves without $\mathbf B$ | 0.25% for an electron inertial length of 3 cells, 2.8% for 1 cell, 18% for 0.3 cells. Light waves are not resolved there |
| 1. Particle noise with 100 per cell | Scatters about 1.2% at 26 cells per wavelength in PIC and in the mixed run, ten times the mismatch |
| 2. Moving only the particles | Removes any charge error in the PIC cells (1e-9 in three iterations, no clamps). It cannot remove an error in the fluid or the net charge of a region: 73% to 94% remains |
| 2. Moving also the fluid, nothing through the interface | Removes all errors. One null mode, condition number 90, shifts below 0.04 cells, density changes below 3% |
| 3. Every change of mass, momentum, and energy | Below 4e-15, also for 10 round trips without time steps, for five, six, and ten moments |
| 3. Charge density after a change | Error below 1e-13 |
| 3. Position and pressure tensor in a drift of 0.25 cells per step | A third of a half step after 40 steps, mostly the dispersion of the fluid. Pressure within 1%, the particle noise |
| Mixed species, 200 steps | Energy to 1e-11 of the thermal energy, mass to 1e-14. The same with adaptive steps |
| Restart of a mixed run, change after a restart | Same as without a restart |
| Pure PIC against the code before this project | Bitwise identical for 188 test decks. 2 more stop in both |

**Electrostatic noise after a round trip.** Uniform plasma, 100 particles per cell, 8 seeds, energy of $E$ over the thermal energy in steps 151 to 200:

| Run | $10^4\,W_E/W_{th}$ |
|---|---:|
| PIC, evenly spread particles at the start | 17.4 ± 0.2 |
| PIC, random positions at the start | 25.7 |
| PIC, fluid, and PIC again at the same time | 21.5 ± 0.3 |
| PIC, fluid for 50 steps, PIC | 18.4 ± 0.2 |
| The same for the electrons only, without fluid steps | 21.3 ± 0.2 |

A change does not start plasma oscillations beyond the noise of random particles. The energy of the electrons changes by less than 0.06% of the thermal energy. The noise is higher than in the unswitched run because that run keeps the memory of its evenly spread start. It still is at step 800.

**What Phase 3 has to solve.** (Solved in the prototype, see Phase 3.) With the particle correction alone, a fluid region keeps its charge error forever, and the net charge of a PIC region cannot be corrected. So the exchange must carry charge exactly as Ampère's law does, or the correction must move the fluid as well.

**Problems found.** Copies of the same node in two boxes differed by roundoff in a mixed run, and the fluid mass drifted exponentially. The new $E$ is now made equal on shared nodes. The drift was visible after 30 steps at 1e-10.

**Limits.** Particles require species with a charge of 1 or −1. The change is not available on GPUs. New particles need an even number of at least 6 per cell. A fluid cannot change its number of moments. Heat flux and all higher moments are lost.

### Phase 3 — Particle exchange across fixed interfaces

**State.** Step 1, the prototype [check_crossing.py](check_crossing.py), is done. Step 2, a fixed PIC region in FLEKS, is implemented and tested on CPUs with the limits below. The code refuses it on GPUs. Step 3, the GEM comparison, passes in two boxes with 43.8% and 21.9% PIC. It first found a loss of electrons at the edge of the region, which is fixed.

**Step 1, prototype.** It has one dimension, three velocity components, two interfaces in a periodic domain, and 100 particles per cell and species. It takes about 3 minutes.

    python3 docs/plans/check_crossing.py

**Algorithm.** The mover, the deposition, and the time levels of PIC are unchanged. A cell is either PIC or fluid.

1. The particles of each PIC cell give their moments to the fluid arrays, as neighbors for the fluid fluxes. These cells carry no fluid current.
2. One field solve includes the particles and the fluid cells.
3. The original mover pushes the particles. A particle whose stored half-step position is in a fluid cell is removed there, before it can deposit.
4. The mass flux of a species through the interface is its nodal current in Ampère's law, from the fluid cells and the particles. So the charge of the fluid itself follows $\nabla\cdot E$ exactly.
5. The mass that enters PIC is this flux plus the mass that left. It enters as whole particles, drawn from the half-space flux $(v_n)_+f$ of the fluid cell with its full pressure tensor. The weights of the particles in the cell at the interface hold the remainder. A running balance pays it back with later particles.
6. The fluid cell gains and loses exactly the momentum and energy of these particles, in place of its own flux.
7. The existing correction of Gauss's law shifts particles. The charge that crossed must also be added to the stored old charge, because the correction uses $0.51\,\rho^{n+1/2}+0.49\,\rho^{n-1/2}$.
8. The four fluid cells next to PIC use 30% of upwind dissipation, based on the mean flow through them. Without it a zigzag from cell to cell grows in a flow through the interface. At rest it nearly vanishes.

**Results of the prototype.** Fluids with five and ten moments. Temperatures are relative to the start, and $n$ is the electron density in the PIC cells.

| Test | Result |
|---|---|
| Mass of each species, total energy | Errors below 1e-15 and 1e-12 in all runs |
| Charge in 2D, corners and two patches, one step | Fluid cells exact to 2e-16, net error of each patch 3e-15. Particle shifts remove the rest |
| At rest, $\omega_{pe}h$ = 1, 3, 10, 1,500 steps | Temperatures within 2% of full PIC, $n$ within 2% |
| Drift across $\mathbf B$, and $\omega_{ce}h$ = 2 | Within 2% |
| Flow through the interface, $U$ = 0.03 to 0.3 cells per step, $v_{te}$ = 0.3 | Within 3%, except the electrons at $U$ = 0.3: they stay cold (1.00) while full PIC heats them to 1.05 |
| The same with $v_{te}$ = 0.1, $U$ = 0.03 | 0.99, full PIC 1.08 |
| $v_{te}$ = 0.1, $U$ = 0.1, scratch run | Heats to 1.5. Full PIC heats to 5.7, its known limit (Section 2.8) |
| Gyration radius of 2 cells | With six seeds, $T_e$ is 2% (five moments) and 3% (ten) below full PIC. $T_{e\parallel}$ is 1.01 and 1.06 ± 0.02, full PIC 1.03 |
| $P_\perp=2P_\parallel$ in an oblique field, ten moments, 500 steps | $T_e$ within 2%, but $T_{e\parallel}$ is 0.68 in the PIC cells and 0.82 in full PIC, which relaxes faster. The fluid has 0.62 |
| Whistler, 26 cells per wavelength, scratch run | Reflects 0.2% ± 0.2% from the fluid side and 0.6% ± 0.6% from the PIC side. The limit is 2% |
| Compressional wave across $\mathbf B$, scratch run | Adds 0.5% ± 0.2% from the fluid side. From the PIC side 1.6% ± 1.5%, which does not settle the 2% limit |

**Slow drift at rest.** After 5,000 steps with three seeds, the density in the PIC cells is 1.6% (five moments) and 2.0% (ten) too high, and the ions there are 2% colder than in full PIC. Earlier versions of the prototype, without dissipation or with little, reached 4% to 5% for the ions after 6,000 steps. The pressure stays balanced. The density error falls with more particles per cell: in such a version about 3% with 25 and 1% with 100 after 2,500 steps. The cause is a slow exchange of energy driven by the particle noise. It is not understood in detail. The PIC region of the test has only 12 cells, so this is close to the worst case.

**Is the flux of Ampère's law needed?** With the plain fluid flux at the interface instead, the fluid cell there gets a charge error of about 1e-2 in each step. The test at rest still gives the same temperatures, because the clouds of the nearest particles reach into this cell. Their own charge there is noisy by about the same amount, and the existing correction removes both. The net charge of a region stays right as long as both sides use the same flux. So this flux keeps the error of the fluid at roundoff, but it is not strictly necessary in one dimension.

**Problems found.**

- Constant dissipation next to the interface turned the particle noise into heat. The electrons there reached 1.4 times their temperature with 25 particles per cell. It now follows the mean flow.
- Mass that was too small for a particle first went to the weights for good. The weights then spread by 15% to 80%. The running balance keeps the spread near 1%.
- If the plasma leaves PIC faster than three thermal speeds, nearly nothing should come back. There the injected mass is limited to three times the physical flux, or the noise returns as a hot tail. The weights take the rest for good.

**Step 2, FLEKS.** `#PICREGION` selects the cells with the shapes of `#REGION`. The region can have several parts and can cross periodic boundaries. It cannot change during a run. The algorithm is the one of the prototype, with these differences:

- The dissipation next to PIC acts on the faces 1 to 4 layers away from the region, with a coefficient of $0.3\cdot\tfrac12\Delta x\,|\bar u|$. For the mass, the thermal speed is added to $|\bar u|$ (see step 3). The dissipation is zero on nodes that touch a PIC cell.
- The correction of Gauss's law may not move a particle out of its cell, so it cannot carry particles across the interface.
- The mass still owed to PIC is stored per face and written to the restart files.

| Test in FLEKS, 100 particles per cell and species | Result |
|---|---|
| Mass of each species | Errors up to 5e-15, for 5, 6, and 10 moments, an L-shaped region, two boxes, a region across the periodic boundary, 3D, and 4 ranks |
| Total energy in the same runs | 1e-13 to 1e-9 of the plasma energy |
| 1, 2, and 4 ranks, 200 steps | Agree to about 1e-12 |
| With load balancing in every step, 2 to 6 ranks | Same as without, to roundoff, after the second fix below |
| Flow along $\mathbf B$, 1,000 steps | Density 2.6% above full PIC. $T_e$ = 1.045, full PIC 1.163 |
| Drift across $\mathbf B$, 1,000 steps | $T_e$ = 1.025 and $T_i$ = 1.14, full PIC 1.36 and 2.09, its known limit (Section 2.8) |
| Ion acoustic wave, 1,000 steps | Within about 1% of full PIC |
| At rest, $\Omega_e h$ = 6, 4,000 steps | Density within 0.2%, temperatures within 1% |
| At rest, weaker fields, 2,000 steps | Density within 0.3%. $T_i$ is 2.6% lower in one case |
| 3D with flow, 400 steps | Density 1.6% above full PIC. $T_e$ = 1.003, full PIC 1.13 |
| Without a region, 205 decks | Output identical byte for byte to the code before step 2. Two more decks stop in both versions |
| Deliberate errors in the code | The tests catch 13 of 14. The last one was in a line without effect, which was removed |

In the runs with flow, full PIC itself heats, so the difference in temperature is not a measure of the error of the region.

**First measurement of cost.** Uniform plasma with flow, 128×128 cells, 20 steps, one core of a laptop, two runs each. The time includes the start of the run.

| Run | Time (s) | Speedup | Peak memory (MB) |
|---|---:|---:|---:|
| Full PIC | 14.0 | 1 | 707 |
| 20.5% PIC, five moments | 5.6 | 2.5 | 423 |
| 20.5% PIC, ten moments | 6.1 | 2.3 | 434 |
| Five moments everywhere | 0.55 | 25 | 287 |

The sum of its parts, 20.5% of full PIC plus the fluid run, would be 3.4 s, a speedup of 4.1. In the five-moment run, `RedistributeCPU` takes 0.6 s more than its share of the cells. The six field solves per step act on all cells and need more iterations with particles present (818 products with the matrix in place of 260). None of this has been optimized. The profile after step 3 below breaks down a GEM run. With 32×32 cells, 25% PIC, and 100 steps the speedup is 2.0. With MPI the region must be spread evenly over the ranks, which has not been measured.

**Limit in strong fields.** At rest, the electric field at the edge of the region grows slowly if $\Omega_e h$ is too large. Over 4,000 steps, 6 is nearly stable, and 8 and 10 grow. FLEKS prints a warning above 5. The cause is not known.

**Step 3, GEM comparison, first box.** Periodic double Harris sheet, 128×128 cells of 0.2 $d_i$, sheets 12.8 $d_i$ apart, $m_i/m_e$ = 25, $T_i/T_e$ = 5, $\Omega_i h$ = 0.02 up to $\Omega_i t$ = 40, 100 particles per cell and species, no resampling. The narrow region extends 1.4 $d_i$ to each side of a sheet and the wide region 2.8 $d_i$. The runs of a case differ only in the random numbers.

The criteria were fixed before the runs. The mean reconnection rate must be within 5% of full PIC while the flux of full PIC grows from 20% to 80% of its maximum ($\Omega_i t$ = 14.4 to 25.8). The electron share of the heating must be within 0.05. A case passes only if the whole 95% interval of the difference is inside the limit.

| Case | PIC cells | Runs | Rate ($B_0v_A$) | Difference of the rate | Difference of the electron share | Flux at $\Omega_i t$ = 40 ($B_0d_i$) |
|---|---:|---:|---:|---|---|---:|
| Full PIC | 100% | 5 | 0.201 | – | – | 3.80 |
| Wide, ten moments | 43.8% | 3 | 0.205 | +2.2% [+0.9, +3.5], **pass** | −0.004 [−0.012, +0.003], **pass** | 3.92 |
| Narrow, ten moments, $\Omega_i h$ = 0.01 | 21.9% | 5 | 0.191 | −4.8% [−6.1, −3.6], undecided | −0.020 [−0.028, −0.012], pass | 4.24 |
| Narrow, five moments | 21.9% | 5 | 0.189 | −5.9% [−8.0, −3.9], undecided | −0.033 [−0.047, −0.019], pass | 4.32 |
| Five moments everywhere | 0 | 1 | 0.181 | −10% | −0.003 | 4.58 |
| Ten moments everywhere | 0 | 1 | 0.160 | −20% | −0.095 | 4.63 |

- **The width of the region matters most.** In full PIC the hot electrons reach 3.4 $d_i$ from the sheet at $\Omega_i t$ = 26. The wide region follows full PIC in the rise, the peak, and the drop of the rate near $\Omega_i t$ = 28. With the narrow region the rate does not drop far enough, and the final flux is 11% to 13% too high.
- **Fluids alone are not enough.** Their rate peaks 6 to 7 $\Omega_i^{-1}$ late, and their islands are round instead of long.
- **Two of five runs with the narrow region and ten moments stopped** near $\Omega_i t$ = 23 with $\Omega_i h$ = 0.02. A fluid cell at the edge of the outflow, 1.8 $d_i$ from the sheet, lost its internal energy and the passes did not converge. All five runs were repeated with half the step and finished, so this case differs from full PIC in the time step too. The time step is probably not the cause, see the next item.
- **Particle noise heats the fluid electrons at the edge of the region.** The first fluid cell outside then slowly loses electrons, while its ions stay. In a quiet plasma with the parameters of the inflow, it loses 9.2%, 2.3%, and 0.4% of its electrons by $\Omega_i t$ = 4 with 25, 100, and 400 particles per cell. Half the time step gives the same loss, and so does no upwind dissipation. The runs with a wide region here show it too (7% at the edge nodes at $\Omega_i t$ = 10), although they pass the criteria. The fix is described below, with the results after it.
- **Conservation.** The mass of each species is constant to about 1e-14 and the total energy to about 1e-9.
- **More particles.** Without resampling, plasma that flows into the region adds particles. Their number grows by 31% (narrow, five moments) and 38% (wide) until $\Omega_i t$ = 40.
- The runs needed two changes of the code. The limit of the time step was too strict (Section 2.9), and the check of the particle count stopped runs with a region and without resampling.

**Step 3, taller box, before the fix for the edge: failed.** With 128×256 cells and the same physics, the sheets are 25.6 $d_i$ apart and the wide region covers 21.9% of the cells. The five runs of full PIC finish (rate 0.206 $B_0v_A$, flux 3.84 $B_0d_i$ at $\Omega_i t$ = 40). With the region and ten moments, 4 of 5 runs stop at $\Omega_i t$ = 24.2 to 24.6, and with half the time step all 5 stop at 22.7 to 23.8. In the replayed runs the first fluid cell outside the region has only 5% to 20% of its electrons when the hot outflow arrives, because of the heating at the edge described above.

**Fix for the edge.** The particles that cross change the mass and the momentum of the first fluid cell at random. On average this pushes the electrons away from the region. Magnetized electrons cannot flow back across the field, so the loss adds up. It falls with more particles and does not depend on the time step or on the number of moments. The diffusion of mass in the four fluid layers next to the region now follows the mean flow plus the thermal speed, with the same coefficient of 0.3. The diffusion of momentum and pressure still follows the mean flow only, because at rest it would turn the noise into heat. Coefficients that differ by a factor of ten give similar results. Only the fluid changes, not the particles.

| Electron density in the first fluid cell, quiet plasma, $\Omega_i t$ = 8 | Before | After |
|---|---:|---:|
| 100 particles per cell | 0.93 | 0.98 |
| 25 particles per cell | 0.72 | 0.95 |

The test `region_edge` covers this with 25 particles per cell. The results of step 2 and all GEM runs above are from before this fix.

**Step 3, after the fix: passed in both boxes.** The runs with the wide region and ten moments were repeated with the same criteria, seeds, and time step as full PIC ($\Omega_i h$ = 0.02). All eight finish.

| Box | PIC cells | Runs, region / full PIC | Rate, region / full PIC ($B_0v_A$) | Difference of the rate | Difference of the electron share | Flux at $\Omega_i t$ = 40, region / full PIC ($B_0d_i$) |
|---|---:|---:|---:|---|---|---:|
| 128×128 cells | 43.8% | 3 / 5 | 0.202 / 0.201 | +0.8% [−0.9, +2.6], **pass** | −0.007 [−0.015, +0.001], **pass** | 3.95 / 3.80 |
| 128×256 cells | 21.9% | 5 / 5 | 0.207 / 0.206 | +0.9% [−1.1, +2.8], **pass** | −0.014 [−0.026, −0.002], **pass** | 3.97 / 3.84 |

- The final flux is 3% to 4% too high in both boxes, more than the spread of the runs. It was not one of the criteria.
- In the taller box the electrons get slightly less of the heating (0.267 in place of 0.282). This is inside the limit but not zero.
- In the taller box the mass is constant to 4e-15 and the total energy to 4e-10, and the number of particles grows by 46% to 50% until $\Omega_i t$ = 40.

**Speed and memory in the taller box.** Time per step without the start of the run, on a laptop. Two measurements of each case agree within 2%. The memory is the peak of the largest process.

| Run | 1 core, start | 1 core, $\Omega_i t$ = 40 | 4 ranks, start | Memory, 1 core, start / $\Omega_i t$ = 40 | Memory per rank, 4 ranks |
|---|---:|---:|---:|---:|---:|
| Full PIC | 1,341 ms | 1,422 ms | 352 ms | 1,193 / 1,370 MB | 332 MB |
| 21.9% PIC, ten moments | 575 ms | 739 ms | 158 ms | 652 / 757 MB | 201 MB |
| Ten moments everywhere | 103 ms | – | 27 ms | 358 MB / – | 123 MB |
| **Speedup of the region** | **2.3** | **1.9** | **2.2** | | |

- The speedup falls during the run because the region gains particles. These runs do not use resampling.
- 21.9% of full PIC plus the fluid run would be 396 ms at the start, a speedup of 3.4. The profile below breaks down the other 180 ms.
- Balancing the load every 2 steps costs both runs about the same factor (425 ms and 190 ms, speedup 2.2). It is not needed here: without it the run with a region is 3.6 times faster on 4 ranks than on one, and full PIC 3.8 times.

**Profile of the taller box.** One core at the start of the run, ms per step. The expected time is 21.9% of full PIC plus the fluid run.

| Task | Full PIC | 21.9% PIC | Fluid only | Expected | Excess |
|---|---:|---:|---:|---:|---:|
| Moving particles to their new cells (AMReX) | 427 | 162 | 0 | 93 | 69 |
| Exchange at the edges of the region | 0 | 27 | 0 | 0 | 27 |
| Fluid step | 0 | 86 | 69 | 69 | 17 |
| Electric field solve | 9 | 27 | 12 | 15 | 13 |
| Correction of the positions for Gauss's law | 255 | 69 | 0 | 56 | 13 |
| Potential for Gauss's law | 16 | 17 | 2 | 5 | 12 |
| Charge on the cells | 221 | 58 | 0 | 48 | 9 |
| Ghost cells | 8 | 19 | 11 | 13 | 6 |
| Mass matrix and current | 253 | 60 | 0 | 55 | 5 |
| Mover, moments, and the rest | 153 | 51 | 8 | 41 | 10 |
| **Sum** | **1,342** | **576** | **102** | **396** | **180** |

- The largest excess is in `RedistributeCPU` of AMReX. FLEKS keeps the particles of each cell in a separate list, and every call creates and deletes buffers for all cells, also for those without particles. A fit to runs with 4, 25, and 100 particles per cell gives about 3 µs per cell and step, or 100 of the 162 ms. A change of this routine was tried and not adopted, because AMReX stays unmodified.
- The other items are small, and none of them stands out.
- At $\Omega_i t$ = 40 the additional particles cost another 160 ms per step.

**Split over the processes.** A step alternates between loops over the particles and loops over all cells, and the processes wait for each other after both. The default split of AMReX gives every process the same number of cells, so some get most of the region. `FleksDistributionMap::make_two_load_map` gives every process an equal part of the region and of all cells. It works with whole boxes along the space-filling curve of AMReX, at every regrid and without `#LOADBALANCE`. Balancing one combined load per cell cannot do this: a process with many particles and few cells still waits.

Time per step at the start of the run in the taller box, before and after this change and a clean-up of the fluid solver, on a laptop with 6 fast cores. Medians of 2 to 8 runs.

| Processes | 21.9% PIC, before | 21.9% PIC, after | Fluid only, before | Fluid only, after |
|---:|---:|---:|---:|---:|
| 1 | 571 ms | 553 ms | 102 ms | 93 ms |
| 4 | 158 ms | 154 ms | 29 ms | 26 ms |
| 5 | 162 ms | 130 ms | – | – |
| 6 | 135 ms | 117 ms | 24 ms | 22 ms |

- On 4 processes the default split was already even in this box. On 5 processes the largest part of the particle work was 1.44 times the mean, and is now 1.06 times.
- Full PIC takes 249 ms on 6 processes, so the region is 2.1 times faster there.
- More processes are only an estimate from the split itself. The time over the ideal one would fall from 1.7 to 1.0 on 16 processes in the small GEM box, and from 4.1 to 1.1 on 128 processes with a ball in 3D. Communication is not included.

**Problems found with load balancing.** When the boxes move to other ranks, `distribute_FabArray` also copies ghost cells of the old net charge that were never filled over valid cells. The correction of Gauss's law then starts from a wrong charge. Runs with mixed species failed Gauss's law after a load balance. Full PIC had the same flaw with a smaller effect. It is fixed in `master` by pull request 277, which copies the valid cells last, so they always win. This branch uses that fix.

The second problem was in the fluid code only. Two small arrays per box (`LayoutData`) were defined again on the new maps. AMReX does not release the old maps then and keeps their communication data. A later map at the same memory address used these data, and the run crashed, for example after 5 balances on 4 ranks. The arrays are now replaced. The tests had missed it: with two ranks they repeated the run on one rank, where a load balance does nothing. They now balance two ranks in every step, which crashes without the fix.

**Open.**

- Ion cyclotron waves have not been run, and wave reflection has been measured in the one-dimensional prototype only.
- Shocks at the interface. A compressional wave with an amplitude of 40% of $B_0$ made a fluid cell fail in the prototype, which has no shock dissipation.
- Convergence with mesh spacing, step size, and the width of the dissipative strip.
- The return of particles within a gyroperiod has been tested through temperatures only, not through return times or the correlation of velocities.
- Wall time on more than 6 ranks, and GPU builds.

**Requirements for step 3.** Test a uniform thermal plasma, normal drift, strong tangential fields, and waves incident from both sides. Require at least 1,000 steps without persistent depletion, interface charge layers, or heating outside the baseline statistical range. Separate physical dispersion mismatch from numerical reflection. Where the models agree on dispersion, target reflected amplitudes below 2% of incident amplitudes. Check convergence with particles per cell, mesh spacing, step size, and buffer width. Require the half-space and return-trajectory tests in Section 5.1 to meet the target transport error budget. If strong-field memory loss dominates, widen the PIC region and re-evaluate the cost. Finish with a fixed-interface GEM comparison against full PIC with about 100 particles per cell and species. Require the scientific targets above, a measured wall-time benefit over that run, and lower peak memory than full PIC before proposing dynamic switching.

### Future proposal, Phase 4 — Moving and adaptive interfaces

*Done on December 27, 2026. The design, the tests and the comparison with full PIC are in [a plan of its own](2026-12-26-dynamic-pic-region.md). The original proposal follows.*

Translate a prescribed mask before applying the calibrated triggers to GEM reconnection and the target workload. Compare reconnection rate, energy partition, distributions away from the interface, and total wall time with full PIC. Report uncertainty, memory use, the slowest MPI rank, rollback cost, and GL cost. Retain fixed regions if adaptive switching offers no reliable benefit.

### Future proposal, Phase 5 — Extensions driven by measured limitations

Prioritize AMR, load balancing, nonlocal heat-flux closures, or independent species selection according to measured bottlenecks. AMR requires shared-face refluxing, interlevel adjoint tests, and a composite GL check.

## 7. FLEKS integration points and references

- [MomentFluid.h](../../include/MomentFluid.h) holds the fluid state and all fluid operators. [MomentFluid.cpp](../../src/MomentFluid.cpp) has the step and the output, [MomentFluidDissipation.cpp](../../src/MomentFluidDissipation.cpp) the dissipation and the energy repair, and [MomentFluidRegion.cpp](../../src/MomentFluidRegion.cpp) the fixed PIC region. [PicMomentFluid.cpp](../../src/PicMomentFluid.cpp) checks the input, runs the passes, and accepts the step. The fluid replaces the particle step in `Pic::update`, and the local response enters `update_E_M_dot_E`. Restart files add one fluid file per species.
- [ParticlesInterface.cpp](../../src/ParticlesInterface.cpp) removes and injects particles at the edge of a PIC region and gives their fluxes to the fluid. [ParticlesFluid.cpp](../../src/ParticlesFluid.cpp) gives the particle moments to the fluid and samples particles from its state.
- [PicRegionMap.cpp](../../src/PicRegionMap.cpp) knows which cells are PIC, and [PicDynamicRegion.cpp](../../src/PicDynamicRegion.cpp) has the triggers and changes the cells. [PicFluidUpwind.cpp](../../src/PicFluidUpwind.cpp) has `#UPWINDE` and `#UPWINDB` with fluids.

- [Pic.cpp](../../src/Pic.cpp) multiplies `jHat` by inverse volume before reduction and uses a dedicated reduction for `nodeMM`. Verify both conventions with a known single-cell response. Remove particle dependencies such as `parts[0]` from fluid-only boundary handling. Provide fluid paths for time-step selection, output, and initialization. Prevent accumulation or repeated `SumBoundary` calls on previously reduced data across iterations.
- Keep the existing matrix-vector product in [PicFieldSolver.cpp](../../src/PicFieldSolver.cpp). Separate trial solves from committing the accepted state so iterations do not repeatedly advance B, apply smoothing, or overwrite old fields. [Algorithm.tex](../../doc/Algorithm.tex) describes the additional divergence term.
- Check GL response and limiting in [PicDivE.cpp](../../src/PicDivE.cpp), [ParticlesMoments.cpp](../../src/ParticlesMoments.cpp), and [ParticlesMover.cpp](../../src/ParticlesMover.cpp). [Grid.cpp](../../src/Grid.cpp) manages the computational domain. Migrate and restart the fluid state and mode mask together. Preserve `FluidInterface` for external coupling.
- Use [Wang et al. on multifluid Maxwell source terms](https://arxiv.org/abs/1909.04125) for uniform-source comparisons, [Chen and Tóth on GL-ECSIM](https://arxiv.org/abs/1808.05745) for particle corrections, and [Wang et al. on five-moment, ten-moment, and PIC models](https://arxiv.org/abs/1409.0262) for reconnection diagnostics. The coupled iteration, parameter scan, and interface experiments are specific to this proposal. These papers do not validate the combined method.

- [Lautenbach and Grauer](https://arxiv.org/abs/1805.05698) and [muphyII](https://arxiv.org/abs/2305.01487) motivate testing a hierarchy of closures and adaptive model boundaries. [Markidis et al.](https://arxiv.org/abs/1306.1089) provide a related implicit particle–multifluid approach. Compare their model assumptions and field coupling before transferring interface rules to FLEKS.

## Appendix A. Reproduce the combined drift test

Run this block with Python 3 and NumPy. It constructs the linearized isentropic system in one spatial dimension with two velocity perturbations per species. It uses $h=\Delta x=1$, absorbs $4\pi$ into the field and charge scaling, and sets $|\Omega_e|h=0.2\omega_{pe}h$. Each species has background number density one. The scaled magnetic field is in units for which the magnetic force is $q u\times B$ and the Maxwell curl in Ampère's law carries $c^2$. The equilibrium electric field cancels the drift force. The two scans keep $ch/\Delta x=10$ and change the plasma and cyclotron frequencies together.

Each line reports the maximum excess spectral radius and the Gauss defect at that mode. The test omits the entropy mode, out-of-plane perturbations, nonlinear limiters, PIC noise, and interface corrections. It reproduces the table in Section 3.7 only. The separate nonlinear RK4 figures in Section 3.6 are observations from review scratch runs. Archive those drivers and initial conditions before treating them as repository regression tests.

```python
"""Common drift along y, B0 along z, Fourier k along x. NumPy only.
h=dx=1, 4pi absorbed into fields and charge. Primitive isentropic
linearization about E0=-U cross B0. No corrections or limiters.
State per species: fractional density, ux, uy. Fields: Ex, Ey, Bz.
"""

import numpy as np

def check(k, wp, smooth, muscl, trial=False):
    U, B, c = 0.3, 0.2, 10.0
    w, t = np.cos(k / 2), np.sin(k / 2)
    d = 2j * t
    rec = 1 + t * t if muscl else 1.0
    mag = w * w if smooth else 1.0
    if trial:
        mag *= rec
    A = np.zeros((9, 9), complex)
    eye = np.eye(9)
    gauss = np.zeros(9, complex)
    gauss[6] = d
    A[7, 8] = -c * c * d
    A[8, 7] = -d
    for j, q, m, cs in [(0, -wp, 1.0, 0.1), (3, wp, 100.0, 0.01)]:
        a = q / m
        diff = 2 * (0.1 if trial else cs) * t**4 if muscl else 0.0
        A[j : j + 3, j : j + 3] -= diff * np.eye(3)
        A[j, j + 1] = -d * w * rec
        A[j + 1, j] = -d * w * rec * cs**2
        A[j + 1, j + 2] = a * B
        A[j + 2, j + 1] = -a * B
        A[j + 1, 6] = A[j + 2, 7] = a * w
        A[j + 1, 8] = a * U * mag
        # Longitudinal Ampere current exactly from face charge flux.
        A[6, :] += q * A[j, :] / d
        # Transverse nodal current from cell momentum, as in plan.
        A[7, j + 2] = -q * w
        A[7, j] = -q * w * U
        gauss[j] = -q
    G = np.linalg.solve(eye - A / 2, eye + A / 2)
    return max(abs(np.linalg.eigvals(G))) - 1, np.linalg.norm(gauss @ G - gauss)

for wp in [10, 100]:
    for smooth, muscl, trial in [
        (False, False, False),
        (True, False, False),
        (True, True, False),
        (True, True, True),
    ]:
        sweep = [
            (*check(k, wp, smooth, muscl, trial), k)
            for k in np.arange(1, 65) * np.pi / 65
        ]
        growth, defect, k = max(sweep)
        print(f"{wp=} {smooth=} {muscl=} {trial=} {growth=:.7g} {defect=:.3e} {k=:.6f}")
```
