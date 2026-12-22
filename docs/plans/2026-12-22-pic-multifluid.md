# A shared Maxwell solver for local PIC and two-fluid regions in FLEKS

December 22, 2026 · Design proposal and reproducible linear analysis

## Project goal

Reduce the time and memory required for large FLEKS simulations while retaining particle-in-cell (PIC) accuracy where kinetic effects influence the scientific results. FLEKS should switch regions dynamically between full PIC and a particle-free two-fluid model that evolves electrons and ions separately and retains the inertia of both species. Both models must use the same semi-implicit Maxwell solver across the entire domain.

For example, in a magnetic reconnection simulation, FLEKS should use fluids in the upstream plasma wherever the fluid closure is accurate, keep the electron diffusion region kinetic, and move the PIC region as the current sheet evolves. It should restore particles early enough for the velocity distribution to develop before it affects the reconnection dynamics.

**Success criteria.** Compare with full PIC on the same hardware over the same simulated time. The adaptive run should reduce wall time and peak memory while keeping key observables, such as reconnection rate and electron–ion energy partition, within agreed error tolerances. Track mass, charge, momentum, and energy through every switch and check for artificial heating, charge layers, and wave reflections at the interface.

## Current status

**Decision.** Keep the shared Maxwell solver and develop a standalone prototype. Use the converged implicit midpoint update as a reference. The production integrator remains open. A common-drift test rules out both three fixed midpoint iterations and the particular one-solve split update tested below. Phase 0A is open. The nonlinear, interface, switching, and performance tests are pending.

## 1. Design choices

Both regions contribute current to the existing GMRES electric field solver and share the nodal electric field and cell-centered magnetic field.

The first implementation switches both species together on fixed physical blocks. Store the mode separately from `activeRegion` and transfer it by physical location when AMReX repartitions boxes. Start with a single level, periodic boundaries, a fixed time step, nonrelativistic motion, and no external sources. Target smooth magnetized waves and inflow far from reconnection sites. Keep shocks, sheaths, strong beams, and electron diffusion regions in PIC.

### Why these choices

| Choice | Reason | What would change the decision |
|---|---|---|
| One Maxwell system with massive electrons and ions | Both descriptions produce an affine current response to the same electric field. Adding those responses preserves electron inertia and displacement current and avoids matching two field equations at a moving boundary. | A shared solver still permits a jump in discrete susceptibility. Measure that jump before moving particles across the interface. |
| Five moments for the first fluid model | Mass, momentum, and total energy can be transferred directly from particles. This isolates errors in field coupling from the extra closure needed for a pressure tensor. | If anisotropy or heat flux matters in the intended fluid region, retain PIC there or validate a higher-moment closure. |
| Switch both species together on physical blocks | One ownership map reduces the number of interfaces, and the physical location survives MPI redistribution. | Allow independent species masks only if the savings justify the extra charge and timing checks. |
| Conservative finite volumes and adjoint field transfers | A shared face flux cancels exactly between neighbors. Adjoint transfers make the grid work equal to the material work. | Compare different placements of fluid variables if high-frequency modes decouple. Preserve both identities in each variant. |
| Converged implicit midpoint as the reference | A common midpoint includes density transport in the current, couples pressure to the Lorentz force, and yields a checkable energy identity. | Outer iterations can be expensive and midpoint pressure can be biased. Compare with time-refined solutions and analytic equilibria before selecting an integrator. |

The first experiments use a fixed periodic grid so that boundary injection, AMR transfers, and time-step changes cannot hide errors in the material update. Measure throughput at equal physical accuracy before developing a moving interface.

Use FLEKS normalized units with $c=1$. Let $h=\Delta t$, $a_s=q_s/m_s$, $\rho_s$ denote mass density, and $\rho_q$ denote net charge density. Each species stores five conserved quantities,

$$
U=(\rho,\mathbf m,\mathcal E),\qquad \mathbf m=\rho\mathbf u,\qquad
p=(\gamma-1)(\mathcal E-|\mathbf m|^2/(2\rho)).
$$

Start with $\gamma=5/3$ and three velocity components. This closure assumes isotropic pressure and negligible heat-flux divergence. In a weakly collisional plasma, parallel heat transport can invalidate the closure even when pressure is isotropic.

## 2. Reference algorithm for one time step

### 2.1 Grid and finite-volume fluxes

Store conserved variables at cell centers. Let $W$ average nodal fields onto cells. Deposit with the volume-weighted adjoint $W^\dagger=V_g^{-1}W^TV_c$. Verify the adjoint identity with random vectors on a periodic single-level grid. Count only active directions and merge periodically equivalent nodes in FLEKS's one-cell-thick 2D configuration.

For a face with unit normal $\mathbf n$, use the Euler flux

$$
F_n(U)=(m_n,\ \mathbf m u_n+p\mathbf n,\ (\mathcal E+p)u_n).
$$

For smooth waves, average the two adjacent cell-centered physical fluxes and set $L(U)=-\mathrm{div}_{FV}F$. This gives second-order spatial accuracy without high-frequency damping. Use it first because its Fourier symbol separates field coupling errors from numerical viscosity. It leaves grid-scale modes undamped, so a successful smooth-wave test alone cannot qualify it for interface runs.

Expand the PIC region as steep gradients develop. If switching lags, test monotonized central (MC) reconstruction with a local Rusanov flux. Use the larger of the two values of $|u_n|+\sqrt{\gamma p/\rho}$ as the wave-speed bound. Fall back to first order for invalid reconstructions. Reject and retry steps with nonpositive density or pressure, and count retries. This procedure has no unconditional positivity guarantee under stiff sources. Never reset energy silently. Measure equilibrium drift caused by dissipative fluxes. MC limits reconstructed slopes near extrema. The local Rusanov flux adds dissipation using the fastest local acoustic speed without a full characteristic decomposition. Track its extra charge flux separately because it changes the continuity identity in Section 4.

### 2.2 Outer iteration

**Predict the midpoint.** Initialize $Y^{(0)}=U^n$ and $B_*^{(0)}=B^n$. Every iteration starts from the same state at time $t^n$. Compute $L=L(Y^{(r)})$ in each fluid cell and form

$$
\rho_*=\rho^n+\tfrac h2 L_\rho,\qquad
\mathbf m_0=\mathbf m^n+\tfrac h2 L_m,\qquad
\mathbf b_s=\tfrac h2 a_s B_*^{(r)}.
$$

Define $\alpha_b z=(z+z\times b+(z\cdot b)b)/(1+|b|^2)$. Applying the magnetic force to momentum gives

$$
\mathbf m_*=\mathbf m_0+\tfrac h2 a_s(\rho_* WE_*+\mathbf m_*\times B_*^{(r)})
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

**Mixed runs.** Cache PIC deposits once per step at the native $x^{n+1/2},v^n,B^n$. Push particles only when accepting the step. The fluid uses the iterated midpoint magnetic field. Measure mixed-mode accuracy with a time-varying magnetic field, since the two magnetic forces use different time levels. Any change to the PIC magnetic predictor requires separate validation and reassembly.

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

Run [the NumPy verification script](check_multifluid.py) from the repository root.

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

A uniform translation of a neutral plasma creates no electron–ion streaming free energy. It isolates a term absent at rest, $\delta J_s=q_s(n_{s0}\delta u_s+U_0\delta n_s)$. This makes it a stronger regression test for the intended inflow regions. Run [the longitudinal drift test](check_drift.py) from the repository root.

    python3 docs/plans/check_drift.py

The test uses a periodic unmagnetized isentropic plasma with $h=\Delta x=1$, equal background temperatures, mass ratio 100, common speed 0.3, sound speeds 0.1 and 0.01, and $\omega_{pe}h=1$. The total electron acoustic CFL is 0.4. The initial electron velocity perturbation has unit scaled amplitude and satisfies discrete Gauss's law. There is no GL correction. The table gives measured spectral radii.

| Cells per wavelength | Three iterations | Converged midpoint | Split, Section 2.5 |
|---:|---:|---:|---:|
| 32 | 1.00002255 | 1.00000000 | 1.00000017 |
| 16 | 1.00016966 | 1.00000000 | 1.00000255 |
| 8 | 1.00106135 | 1.00000000 | 1.00003149 |
| 4 | 1.00267999 | 1.00000000 | 1.00014996 |

At four cells per wavelength, after 2,000 steps the scaled electric field amplitudes are 103.888, 0.873, and 0.614, respectively. A single final amplitude can miss an unstable mode. If $\ell$ maps the perturbation to its Gauss residual, the corresponding one-step defects $\|\ell G-\ell\|_2$ are 0.02035, below $10^{-15}$, and 0.05143. These are operator defects in the script's scaling, not relative errors in the electric field.

Reject both shortcuts in their tested forms. The result concerns these discretizations and does not rule out all splitting methods. For each replacement, check spectral growth, transient amplification, and the Gauss defect over a wavenumber sweep. Test physically unstable equilibria against their expected growth rates separately.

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

Let $P,F,O$ be the fractions of baseline PIC step time spent on particles, fields, and other work. Let $f$ be the remaining fraction of particle work, $r$ the cost of all field solves relative to one baseline solve including preconditioning and warm starts, and $D$ the extra fluid, interface, GL, and communication cost normalized by the baseline step time. Estimate wall-clock speedup as

$$
S_{\rm wall}\simeq(h_{\rm mix}/h_{\rm PIC})/(fP+rF+O+D).
$$

For $P=0.8$, $F=0.2$, $f=0.1$, and $O=D=0$, field costs equivalent to three and six baseline solves give optimistic speedups of 1.47× and 0.78× at equal step sizes. These are cost examples only. For $F>0$, break-even requires

$$
r < \frac{h_{\rm mix}/h_{\rm PIC}-fP-O-D}{F}.
$$

Measure $r$ with warm starts and preconditioner setup included. If the bound fails, try caching fixed PIC contributions or preconditioning the coupled equations. Any cheaper integrator must pass the accuracy and stability checks again.

## 4. Gauss's law and compatible charge transport

Prefer compatible transport because correcting charge after every step redistributes material and can change local temperature. A small residual after correction can hide a persistent interface current error. Always report the uncorrected residual as well.

Define $R=D_E E-4\pi\rho_q$. When $D_E C^\dagger=0$ and no additional field operators are active,

$$
R^{n+1}-R^n=4\pi h(D_F J_{\rm face}-D_E J_{\rm Ampere}).
$$

The first divergence comes from the face flux that actually transports charge. On the particle side, use the deposited charge change directly. Verify the discrete curl identity first. Report the raw residual, transport mismatch, iteration error, boundary contribution, and corrected residual separately. Investigate any net charge in a periodic domain before solving. Subtracting the mean can hide lost charge.

In one dimension, converged centered fluid fluxes give $J_{i+1/2}=(J_i+J_{i+1})/2$, exactly the nodal current. This preserves the initial Gauss residual. With a finite iteration count the face flux uses the preceding iterate, so measure the mismatch.

In multiple dimensions let $T$ average the normal nodal current over each face's corners. The standard node-to-cell divergence satisfies $D_F T=D_E$. Test $T W^\dagger \mathbf m_s$ as each species' mass flux. Apply the same transverse averaging to the corresponding physical momentum and energy fluxes. On a uniform periodic grid this applies $[1,2,1]/4$ along each transverse direction. It remains second order for smooth data. The additional factor $\prod_{j\ne d}\cos^2(\xi_j/2)$ in each directional acoustic symbol cannot increase the contraction bound, but it weakens high-frequency coupling. Verify the actual 2D and 3D operators. Rusanov dissipation, switching, and PIC deposition can break compatibility.

Test corrections in this order.

1. Disable GL correction for the compatible fluid-only scheme. Verify that the change from the initial residual falls as linear and outer tolerances tighten. Measure the additional error from dissipation separately.
2. If needed, use the integrated electron number displacement flux $\Gamma_f=-G_f\phi/(4\pi q_e)$ with $D_FG\phi=R$. Then $\delta\rho_q=-q_eD_F\Gamma=R/(4\pi)$. Do not multiply by $h$ again. Transfer the donor's mass, momentum, and energy per particle together. Limit total outflow and recompute the residual. Closed boundaries preserve global material totals, but mixing can heat cells locally. Log transfers per step and cumulatively.
3. Retain the existing PIC position response. With a common potential, define $A=\partial(\delta\rho_q)/\partial\phi$. Check the signs, units, time weights, and null spaces of the PIC, fluid, and interface contributions by columnwise finite differences before solving $4\pi A\phi=R$. Account for the existing `centerMM` sign and scaling before combining operators. Initially forbid correction across the interface and measure the integrated residual in each region. If the regional problems are incompatible, add paired conservative transfers across the face. Verify by redeposition. Adjusting particle weights in one cell cannot establish this balance. Resolve this issue before enabling dynamic switching.

## 5. Spatial coupling and switching

### 5.1 Fixed interfaces

Freeze the mode mask before permitting any crossings. This separates the susceptibility and GL operator tests in Phase 2 from errors introduced by particle transfer. Once those tests pass, use midpoint ownership because the material that receives the electromagnetic impulse must also supply the current used for field work.

Start with two planar interfaces in a periodic domain. Test transport without fields before enabling electromagnetic forces. Split PIC motion into a half drift, full electromagnetic kick, and half drift. Store integer-time positions at step boundaries. At fixed $h$ without corrections or boundary events, adjacent half drifts combine into the original full drift. Recheck equivalence after enabling GL, injection, resampling, variable steps, or restarts. Revisit the original `rhoTheta` weighting. Compare trajectories and deposits against the original mover without interfaces.

Maintain one signed, integrated transfer $(\Delta M,\Delta\mathbf P,\Delta\mathcal E)$ per shared face. Use each crossing macroparticle's actual mass, momentum, and kinetic energy. Add particles leaving PIC to the fluid balance and subtract particles entering PIC. Remove the entire Euler flux on this face, including pressure and pressure work. For a stationary Maxwellian the net mass flux should vanish while the normal momentum flux equals $p$. Test repeated crossings, simultaneous edge and corner events, MPI ownership, and multicell motion.

**Proposed midpoint ownership rule.** Integrate the fluid distribution over velocity to obtain the half-step outflow. Generate particles only for the fraction entering PIC. For a normal pointing into PIC, sample from $(v_n)_+ f$ and locate particles using their crossing times. Begin with uniform weak fields and displacements below one cell. No fluid volume particles contribute to deposition. Strong tangential fields require separate tests of return trajectories and velocity distributions.

**Validity of injection.** Five moments do not determine the half-space integral $\int_{v_n>0}v_n f\,d^3v$. Start with a drifting Maxwellian because it needs only the available density, velocity, and scalar pressure. Compare outgoing half-space mass, momentum, and energy fluxes with full PIC samples. Include a non-Maxwellian case with identical low moments to measure the closure error. If the error exceeds the target budget, move the interface into a more nearly thermal region.

A particle entering fluid can return to PIC within a gyroperiod. Resampling loses the correlation between its entry and return velocities. Measure return fraction, return time, gyrophase, magnetic moment, cross-field diffusion, heat flux, and effective resistivity against full PIC. A stationary density profile can coexist with artificial scattering.

1. Exchange first-half crossings at their crossing velocities. A particle that enters PIC before the midpoint contributes to PIC assembly and leaves the fluid inventory. Apply the reverse rule for particles entering the fluid.
2. Replace the predicted half-step interface flux with the measured first-half transfer. Only the midpoint owner supplies the full-step current and electromagnetic work. PIC shape functions may still cover nodes across the interface. Keep their full support.
3. After the solve, exchange second-half crossings at post-kick velocities. Material leaving the fluid during this half has already received its electromagnetic impulse. Do not kick it again. Update interface cells from the initial state, full internal-face fluxes, both actual transfers, and one midpoint electromagnetic source. The shortcut $2Y_*-U^n$ need not hold there. Check donor mass and internal energy, reject infeasible steps, and reuse random samples on retries.

These rules specify integrated transfers. Boundary distributions, local charge accuracy, and second-order convergence remain open questions. If magnetized return flux, tail truncation, or reflection fails to converge, test an extended PIC layer with explicit ownership and count it in the PIC cost. Never deposit two complete responses for the same material.

For each face, compare the signed crossing charge, the time integral of the face-normal Ampère current, and the change in CIC charge over a control volume spanning the shape-function support. Include all other boundary fluxes in that balance. A correct global sum can conceal a local charge layer. Track instantaneous discrepancies and cumulative drift separately.

### 5.2 Whole-block conversion

Switch at synchronized step boundaries. For PIC-to-fluid conversion, sum macroparticle mass, momentum, and kinetic energy by species. Infer scalar pressure from the trace after subtracting bulk kinetic energy. Save grid charge and nodal current before and after conversion. Binning by particle location preserves totals but may change cloud-in-cell (CIC) charge. Track shape-function contributions across blocks and compare conservative remapping with local constrained projection.

For fluid-to-PIC conversion, stratify positions, draw paired velocity samples, subtract the sample mean, and rescale the covariance to match target moments before adding the bulk velocity. Require full-rank sample covariance in each cell. Verify positive weights, kinetic energy, and discrete charge. Defer and log switches that cannot meet all constraints. Repeated conversion discards higher moments even if a single transfer conserves global totals.

### 5.3 Calibrating the switching criteria

Use asymmetric triggers because PIC can measure higher moments directly while five-moment fluid cannot. A premature switch to fluid discards information that later sampling cannot recover. Early activation costs computation but gives kinetic structure time to develop.

Replay full PIC runs offline. For each species and block, record the norm of deviatoric pressure relative to scalar pressure, normalized heat flux, closure residuals, and noise confidence intervals. Compare short PIC and fluid runs from the same state. Label blocks by errors in the target observables. Use separate time windows or cases for calibration and validation. Prioritize avoiding premature PIC deactivation.

Fluid blocks can use local gradients, $\rho_{L,s}/L_B$, $d_s/L$, relative drifts, current, and known hazard regions. Keep magnetic nulls, shocks, and beam sources in PIC by default. Calibrate thresholds from replay data. These proxies can miss kinetic processes.

Require several consecutive windows below a stricter threshold before leaving PIC. Activate PIC immediately when a trigger fires. Allow room for stencil support, a high percentile of particle displacement, and $v_{\rm front}(T_{\rm check}+T_{\rm relax})$. Count tail events beyond the chosen percentile and repeat with twice the buffer width. Expand the permanent PIC region if the distribution cannot recover before reaching the region of interest.

## 6. Implementation stages and acceptance criteria

The numerical thresholds below are initial engineering targets. Calibrate them against the scientific observables, PIC sampling uncertainty, and target hardware.

**Common diagnostics.** Track electron and ion bulk and internal energies, electric and magnetic energies, species-resolved $J_s\cdot E$, minimum density and pressure, and the high-wavenumber field energy. For smooth adiabatic fluid runs monitor the material entropy proxy $\log(p_s/\rho_s^\gamma)$ along trajectories or its mass-weighted integral. Separate physical entropy generation in shocks from numerical heating in smooth flow. Record raw and corrected Gauss residuals, total material plus field momentum, and cumulative energy changes from switching, correction, and filtering. These measurements distinguish a correct total energy from a compensating error in its partition.

### Phase 0A — Expand linear verification (reopened)

The resting scan and longitudinal common-drift counterexample are complete. Exclude fixed one-, two-, and three-pass centered updates and the tested split variant. Keep them as regression controls. Retain converged midpoint as the reference for resolved cases.

Extend the sweep to common drift in a magnetic field with a force-balanced background E, oblique propagation, and differential electron–ion drift in a consistent equilibrium. Check strong-field limits and phase errors on low-frequency branches. Use a periodic variable-density equilibrium with constant pressure and zero flow to test the assembled linear operator where independent Fourier modes no longer apply. Compare growth to the linearized physical model and a time-refined solution. Reject unexplained growth in stable equilibria even when the total CFL is below 0.4.

### Phase 0B — Compare nonlinear prototypes

Build a standalone finite-volume prototype with one spatial dimension and three velocity components. Compare the three pressure treatments in Section 2.4. Use converged midpoint and time refinement as controls. Admit a revised single-solve candidate only after it passes Phase 0A. Use identical initial states, grids, physical durations, and error budgets. Test uniform-field gyromotion, nonuniform rotation, neutral density advection, warm longitudinal waves, low-frequency ion acoustic waves, and whistlers. Then test oblique waves in two dimensions, Harris equilibrium, and Nyquist noise.

- Refine time and space independently at three or more resolutions. Target an asymptotic order of at least 1.8 for smooth solutions and less than 2% phase-speed error on the low-frequency branches of interest.
- Compare fast-mode frequency times step size of 0.1, 1, 10, and 100 over equal physical durations. Exclude parameter ranges that fail. Check low-pressure errors. Separate errors reduced by tighter solver tolerances from discretization errors that require mesh or time refinement.
- For an exact translation test, use zero fields, common electron and ion velocity, constant pressure for each species, and densities varying in charge-neutral proportions. This exposes missing midpoint advection.
- Compare $B^n$ and iterated midpoint magnetic forces in time-varying fields. Sweep mass ratios 25, 100, and 1836 at fixed $h$. Report the electron acoustic CFL to distinguish changes in time resolution from closure errors.

### Phase 0C — Profile full PIC and decide whether to proceed

Run alongside Phases 0A and 0B. Profile representative full PIC cases on the intended MPI layout. Separate particle push, moment deposition, matrix assembly and reduction, GMRES setup and iterations, GL correction, redistribution, and communication. Avoid double-counting communication inside timed kernels. Record the slowest rank and wall time per unit simulated time. Estimate the allowable field cost from Section 3.5 across realistic PIC fractions and time steps. Report uncertainty in the unmeasured mixed costs.

Proceed to integration only with an accurate candidate and a credible path to break-even. If the optimistic bound already fails, revise the solver before building the interface. Confirm the estimate with actual mixed timings once they are available.

### Phase 1 — Full-domain fluid mode in FLEKS

Use a single level with zero particle allocations and pushes. Compare against a direct matrix solve and repeat with one box, multiple boxes, MPI, and restarts. Run pure PIC regressions. From identical initial data, compare $J$, $ME$, the fields, work, and mass fluxes individually. Measure simulated time per wall-clock second and estimate the benefit at the expected PIC coverage. If the design cannot break even, optimize solve cost or reconsider the method before proceeding.

### Phase 2 — Static mixed response, charge correction, and conversion

Separate the following tests before any physical particle exchange.

1. **Frozen response.** Apply prescribed field modes to a homogeneous state across a fixed mask. Measure $\hat J$, $ME$, and work against the pure PIC and pure fluid responses in Section 3.4. Repeat with varying particles per cell and mask positions to separate sampling noise from stencil mismatch.
2. **Static GL solve.** Prescribe globally neutral charge errors without advancing time. Include opposite regional means, disconnected patches, nearly empty cells, and errors concentrated at the interface. Measure null-space dimension, symmetry defect, singular values and conditioning on the solvable subspace, residual reduction, and particle clamps. Verify charge by redeposition and track changes in mass, momentum, and energy. Resolve unexplained null modes or incompatible regional means before enabling crossings.
3. **Conversion.** Test periodic PIC → fluid → PIC round trips both with and without time advancement. Run a separate mixed-species case throughout the domain to isolate matrix addition. Initially require double-precision conversion errors in global mass, momentum, and energy below $10^{-11}$ times characteristic scales. Compare charge and electrostatic transients against unswitched PIC runs with multiple random seeds.

### Phase 3 — Particle exchange across fixed interfaces

Start without fields, then test a uniform thermal plasma, normal drift, strong tangential fields, and waves incident from both sides. Require at least 1,000 steps without persistent depletion, interface charge layers, or heating outside the baseline statistical range. Separate physical dispersion mismatch from numerical reflection. Where the models agree on dispersion, target reflected amplitudes below 2% of incident amplitudes. Check convergence with particles per cell, mesh spacing, step size, and buffer width. Require the half-space and return-trajectory tests in Section 5.1 to meet the target transport error budget. If strong-field memory loss dominates, keep a wider PIC region and re-evaluate the cost before dynamic switching.

### Phase 4 — Moving and adaptive interfaces

Translate a prescribed mask before applying the calibrated triggers to GEM reconnection and the target workload. Compare reconnection rate, energy partition, distributions away from the interface, and total wall time with full PIC. Report uncertainty, memory use, the slowest MPI rank, rollback cost, and GL cost. Retain fixed regions if adaptive switching offers no reliable benefit.

### Phase 5 — Extensions driven by measured limitations

Prioritize AMR, load balancing, ten-moment closure, or independent species selection according to measured bottlenecks. AMR requires shared-face refluxing, interlevel adjoint tests, and a composite GL check. Validate heat-flux closure and pressure-tensor positive definiteness separately for the ten-moment model.

## 7. FLEKS integration points and references

- [Pic.cpp](../../src/Pic.cpp#L2217) multiplies `jHat` by inverse volume before reduction and uses a dedicated reduction for `nodeMM`. Verify both conventions with a known single-cell response. Remove particle dependencies such as `parts[0]` from fluid-only boundary handling. Provide fluid paths for time-step selection, output, and initialization. Prevent accumulation or repeated `SumBoundary` calls on previously reduced data across iterations.
- Keep the existing matrix-vector product in [PicFieldSolver.cpp](../../src/PicFieldSolver.cpp#L514). Separate trial solves from committing the accepted state so iterations do not repeatedly advance B, apply smoothing, or overwrite old fields. [Algorithm.tex](../../doc/Algorithm.tex#L308) describes the additional divergence term.
- Check GL response and limiting in [PicDivE.cpp](../../src/PicDivE.cpp#L202), [ParticlesMoments.cpp](../../src/ParticlesMoments.cpp#L90), and [ParticlesMover.cpp](../../src/ParticlesMover.cpp#L631). [Grid.cpp](../../src/Grid.cpp#L166) manages the computational domain. Migrate and restart the fluid state and mode mask together. Preserve `FluidInterface` for external coupling.
- Use [Wang et al. on multifluid Maxwell source terms](https://arxiv.org/abs/1909.04125) for uniform-source comparisons, [Chen and Tóth on GL-ECSIM](https://arxiv.org/abs/1808.05745) for particle corrections, and [Wang et al. on five-moment, ten-moment, and PIC models](https://arxiv.org/abs/1409.0262) for reconnection diagnostics. The coupled iteration, parameter scan, and interface experiments are specific to this proposal. These papers do not validate the combined method.
