# FLEKS Architecture Reference

> Canonical: `doc/Algorithm.tex` (mathematics); the class hierarchy is mirrored
> in `references/file-layout.md`. This page adds the solver comparison that
> decides which path a run takes.

## Class hierarchy

```
Domain                         — Top-level simulation manager; owns grid construction settings,
 │                              coupling state, counters, and named shapes
 ├── Grid                     — The one simulation AMR hierarchy (AmrCore);
 │                              owned by Domain via std::unique_ptr, with
 │                              compiled refinement policy owned by Grid and
 │                              shared by reference with every component
 ├── Pic : GridAccess         — PIC solver (fields + particle push on AMR grid)
 ├── ParticleTracker : GridAccess — Test particle tracker
 ├── FluidInterface : GridAccess, FluidInterfaceParameters
 │                            — MHD/fluid state on grid (coupling data)
 │    ├── SourceInterface     — Source terms for coupling
 │    │    └── UserSource     — User-defined source (selected from userfiles/)
 │    └── OHInterface         — Outer-heliosphere coupling data
 └── TimeCtr                  — Time stepping, event control, plot scheduling
      ├── EventCtr            — Periodic event trigger (dn or dt based)
      └── PlotCtr             — Plot scheduling (combines EventCtr + PlotWriter)
```

`GridAccess` (`include/GridAccess.h`) is a header-only, **non-owning query
facade**: it stores the single `Grid&` once and exposes the const mesh queries
(`n_lev`, `Geom(iLev)`, `DistributionMap`, `cell_status`, `node_status`,
`get_base_grid`, `lev_string`, `get_finest_lev`, ...) that Pic, FluidInterface
and ParticleTracker all need. It deliberately carries no mesh mutation, no
ownership, no virtual hooks and no default constructor, so the AMR hierarchy is
still changed only through Domain's orchestration path. Body/domain/cost
queries, both `Geom` overloads, `refRatio()`, and coordinate-to-rank lookups
also live in GridAccess. Consumer implementations query `grid` directly
instead of storing persistent aliases to mesh state. PIC keeps its own
physics state and accesses mutable Grid-owned costs only when calculating
load-balancing weights.

`Domain` stores the inputs needed before constructing the AMReX
hierarchy. After construction, Domain queries Grid's geometry for active-region
bounds, restart headers, and plot extents. Domain's `initialRegridPending` forces
the first orchestration pass, including an initially empty region; Grid's
`isNewGrid` tracks hierarchy initialization. Grid also retains refinement
modifications through consumer updates and particle filling before Domain
clears them. A transient compiled refinement replacement does not modify the
persistent parameter selectors or Domain's immutable named-shape registry.

Design rule: ionization parameters live in **SourceInterface** (physics in
`UserSource`), never in `FluidInterface`, so the MHD coupling layer stays
uncluttered.

## Core classes

| Class | Header | Purpose |
|---|---|---|
| `Domain` | `Domain.h` | Top-level orchestrator: owns the simulation `Grid`, `Pic`, `FluidInterface`, `TimeCtr` |
| `GridAccess` | `GridAccess.h` | Non-owning shared mesh-query facade for Pic/FluidInterface/ParticleTracker |
| `Pic` | `Pic.h` | PIC solver: field solve, particle push, moments, I/O |
| `Grid` | `Grid.h` | AMR grid management (inherits `AmrCore`) |
| `Particles` | `Particles.h` | Templated particle container (`PicParticles`, `PTParticles`) |
| `TestParticles` | `TestParticles.h` | Test particle class (trajectory recording, I/O) |
| `FluidInterface` | `FluidInterface.h` | Fluid/MHD state variables on the PIC grid |
| `MomentFluid` | `MomentFluid.h` | Five-, six- and ten-moment fluid state and operators (`#MOMENTFLUID`) |
| `LinearSolver` | `LinearSolver.h` | GMRES Krylov solver for the implicit E field |
| `TimeCtr` | `TimeCtr.h` | Time step management, CFL, event scheduling |
| `PlotWriter` | `PlotWriter.h` | Output formatting (IDL, AMReX, HDF5, VTK, Tecplot) |
| `DataContainer` | `Converter/DataContainer.h` | Data reading (IDL, AMReX formats) — converter only, not used by the solver |
| `GridUtility` | `GridUtility.h` | Discrete operators (curl, div, grad, averaging) |
| `BC` | `BC.h` | Boundary condition types |

## Field solvers

FLEKS provides three simulation field solver modes selected via `#FIELDSOLVER` (plus static field mode `none`). By default, `#FIELDSOLVER implicit` is active:

### Full (implicit) PIC (default: `#FIELDSOLVER implicit`)

- Kinetic ions *and* electrons, semi-implicit θ-scheme (default θ = 0.51) with
  a Boris mover.
- The implicit electric field is solved every step by the GMRES
  `LinearSolver`.
- Most robust for strongly kinetic phenomena: reconnection, shock surfing,
  light waves with dt larger than explicit CFL.
- Key files: `src/PicFieldSolver.cpp`, `src/PicDivE.cpp`.
- Configured by `#DISCRETIZATION` and `#EFIELDSOLVER`.

### Hybrid PIC (`#FIELDSOLVER hybrid`)

- **Kinetic ions + massless fluid electrons**: electrons are a
  charge-neutralizing fluid governed by a generalized Ohm's law (Hall term,
  electron pressure, resistivity, hyper-resistivity), removing the electron
  time-scale.
- Fields advance explicitly with an **RK4/SSPRK3 Faraday advance** — no GMRES
  solve.
- Enabled by `#FIELDSOLVER hybrid` (legacy `#HYBRIDPIC` deprecated); tuned with
  `#HALLTERM`, `#RESISTIVITY`, `#HYPERRESISTIVITY`, `#ELECTRON*`,
  `#FIELDINTEGRATOR` (`rk4`, `ssprk3`, `rk4-pc`, `ssprk3-pc`),
  `#FIELDSUBCYCLE` (legacy `#BSUBCYCLE` deprecated), `#MINIMUMDENSITY`,
  `#SMOOTHMOMENTS`, `#DIVE`/`#DIVB`.
- Key file: `src/PicHybrid.cpp`. Standalone tests ship a `PARAM.in.hybrid`
  variant; the runner reports all solver variants when present.

### Explicit Full PIC (`#FIELDSOLVER explicit`)

- **Kinetic ions and kinetic electrons**: resolves full kinetic physics including
  electron scales without requiring matrix inversions or Krylov solvers.
- **Explicit Maxwell evolution**: discrete dual staggering where `nodeE` (vertices)
  and `centerB` (cell centers) are evolved explicitly via discrete curl operators
  `curl_node_to_center` (Faraday) and `curl_center_to_node` (Ampere).
- **Exact discrete divergence preservation**: $\nabla \cdot \mathbf{B} = 0$ is
  preserved to machine precision by construction across all AMR levels.
- **Integrator options**: `#FIELDINTEGRATOR`
  * `leapfrog` (default): Subcycled, time-staggered Boris-Maxwell leapfrog.
  * `pc` / `rk2`: 2nd-order predictor-corrector with intermediate particle push.
- **Subcycling**: `#FIELDSUBCYCLE` sets the number of explicit Maxwell subcycles
  per particle time step dt.
- **Current**: Ampere's law takes the charge-conserving (Esirkepov) current
  `nodeJexpl`, deposited inside the particle push
  (`Particles::mover(..., currentMF, trialOnly)`,
  `Pic::push_and_deposit_explicit_current`). It keeps
  div_node_to_center(E) - 4 pi rho_c constant to round-off, with rho_c the
  node charge averaged to the cell centers; E is gathered with the transpose
  of the deposit. The div(E) correction is therefore off by default
  (`#DIVE` turns it on). Leapfrog: one pass kicks v^{n+1/2}, drifts to
  x^{n+1} and deposits J^{n+1/2}. Predictor-corrector: a trial push deposits
  J* without moving the particles (no particle backup), then the corrector
  push deposits J^{n+1/2}; each field advance holds its J fixed.
  `tests/langmuir` checks energy, the Langmuir branch and the Gauss residual;
  `tests/whistler/PARAM.in.explicit` checks the full cold-plasma R-mode.
- **Zero regression / minimal footprint**: bypasses allocation of GMRES scratch
  MultiFabs and mass matrices when active, leaving semi-implicit and hybrid
  allocations and performance untouched.
- Enabled by `#FIELDSOLVER explicit`; key file: `src/PicExplicit.cpp`. Standalone
  tests ship a `PARAM.in.explicit` variant.

### Moment fluids (`#MOMENTFLUID`, with `#FIELDSOLVER implicit`)

- Replaces the particles of some or all species by five-, six- (p_par, p_perp) or
  ten-moment fluids, chosen per species. A species can change between particles and
  a fluid in a later session.
- `#PICREGION` keeps particles in a fixed region with the fluids outside. The two
  exchange mass, momentum and energy across the edge.
- `#DYNAMICREGION` changes this region during the run, in blocks of cells: triggers on
  the electrons (drift, anisotropy, temperature) or shapes that move.
  `Pic::update_pic_region` converts the cells at the start of a step. It must keep the
  charge of every fluid cell and of every connected part of the region equal to
  div(E)/(4 pi), because nothing later in the step can repair it.
- Shares the implicit Maxwell operator. `Pic::update_moment_fluid` alternates
  explicit transport and GMRES solves `nPass` times. The fluid response is a 3x3
  matrix per cell, applied in `update_E_M_dot_E`.
- Uses theta = 0.5 and ratioDivC2C = 0. Energy is conserved to the solver
  tolerance; mass and Gauss's law to round-off.
- Refuses AMR, non-periodic boundaries, bodies, sources, SWMF coupling and
  several field options. `Pic::check_moment_fluid_options` has the list.
- `#COMOVING`, `#UPWINDE` and `#UPWINDB` work in every mix of particles and fluids
  (`src/PicFluidUpwind.cpp`). In fluid cells the diffusion of E must not change div(E).
- With an adaptive step, `Pic::limit_fluid_dt` must not change the step that the
  particles were already pushed for. `positionLead_` is how far they are ahead.
- **Constraint:** the fluid adapts to PIC. Do not change the mover, the deposits,
  the time levels or the Gauss's law correction for it. Without the command,
  results must stay identical.
- Key files: `src/MomentFluid*.cpp`, `src/PicMomentFluid.cpp`,
  `src/PicFluidUpwind.cpp`,
  `src/ParticlesInterface.cpp`, `src/ParticlesFluid.cpp`, `src/PicRegionMap.cpp`,
  `src/PicDynamicRegion.cpp`;
  algorithm in `doc/Algorithm.tex`; design and results in
  `docs/plans/2026-12-22-pic-multifluid.md` and
  `docs/plans/2026-12-26-dynamic-pic-region.md`; tests in
  `tests/basic/moment_fluid/`.

## Algorithm summary

- **Time stepping:** CFL-based or fixed Δt (`#TIMESTEPPING`, typical CFL 0.1–0.4).
- **Divergence cleaning:** accurate div(E) correction via particle position
  adjustment (semi-implicit; the explicit solver conserves charge instead);
  optional hyperbolic div(B) cleaning.
- **Particle management:** splitting, merging, fast merge with Lagrange
  multipliers (`#RESAMPLING`, `#FASTMERGE`).
- **AMR:** block-structured AMR via AMReX, configurable levels and regions
  (`./Config.pl -lev=N`, `#REGION`, `#AMR`); dynamic load balancing through
  `FleksDistributionMap`.
- **Coupling:** bi-directional GM↔PC exchange (MHD-AEPIC); see
  `references/coupling.md`.
- Mathematical foundations for both solvers: `doc/Algorithm.tex`.
