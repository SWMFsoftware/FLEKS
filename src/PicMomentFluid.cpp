#include <algorithm>
#include <cmath>
#include <iomanip>
#include <limits>

#include "GridUtility.h"
#include "Pic.h"
#include "Timer.h"

using namespace amrex;

//==========================================================
// Stop if an option does not work with #MOMENTFLUID.
void Pic::check_moment_fluid_options() const {
  auto reject = [](bool isBad, const std::string& what) {
    if (isBad)
      Abort("#MOMENTFLUID does not support " + what + ".");
  };
  if (!usePIC || !solveEM || fieldSolverMode != PicSolverMode::Implicit)
    Abort("#MOMENTFLUID needs the implicit field solver (#SOLVEEM T).");
  reject(n_lev_max() > 1 && has_refinement_regions(), "mesh refinement");
  reject(use_body(), "#BODY");
  reject(intrinsicB_ && intrinsicB_->is_active(),
         "an intrinsic magnetic field");
  reject(fi->is_init_from_swmf(), "the coupling with SWMF");
  reject(source != nullptr || stateOH != nullptr, "source terms");
  reject(ionoEmission.use || bodyReservoir.use, "particle sources");
  reject(doSmoothE, "#SMOOTHE");
  reject(doSmoothJ, "#SMOOTHJ");
  reject(fsolver.solverBackend != ESolverBackend::LegacyGMRES,
         "the AMReX E solver");
  for (int d = 0; d < nDim; ++d)
    reject(!Geom(0).isPeriodic(d), "non-periodic boundaries");
  reject(ic_ && ic_->name() == "beam", "the beam initial condition");
  if (!(eSolver.get_tol() > 0.0 && eSolver.get_tol() < 1.0) ||
      eSolver.get_nIter() < 1)
    Abort("Invalid #EFIELDSOLVER: #MOMENTFLUID needs 0 < EFieldTol < 1 and "
          "EFieldIter >= 1.");
  if (momentFluidParam.nPass < 1)
    Abort("Invalid #MOMENTFLUID: nPass must be at least 1.");
  if (momentFluidParam.closureK0 < 0.0)
    Abort("Invalid #MOMENTFLUID: closureK0 must not be negative.");
  if (momentFluidParam.limiterRate < 0.0)
    Abort("Invalid #MOMENTFLUID: limiterRate must not be negative.");

  // The energy balance and the stability of a drifting fluid need the centered
  // field solve.
  if (hasDiscretization_ && (fsolver.theta != 0.5 || fsolver.coefDiff != 0.0))
    Abort("#MOMENTFLUID needs theta = 0.5 and ratioDivC2C = 0 in "
          "#DISCRETIZATION.");
}

//==========================================================
// Stop if an option does not work with #PICREGION or #DYNAMICREGION.
void Pic::check_pic_region_options() const {
  // The exchange of particles with the fluid runs on the host.
  if (fleksUseGpu)
    Abort("#MOMENTFLUID does not support #PICREGION on GPUs.");
  if (particlesInitialized && !has_pic_region())
    Abort("#PICREGION cannot start in a later session.");
  if (!momentFluidParam.useDissipation)
    Abort("#PICREGION needs useDissipation = T in #MOMENTFLUID.");
  if (!doCorrectDivE)
    Abort("#PICREGION needs the correction of div(E) (#DIVE).");
  const int nPart = product(pInfo.nPartPerCell);
  if (momentFluidParam.dynamicRegion.use && (nPart < 6 || nPart % 2 != 0))
    Abort("#DYNAMICREGION needs an even number of at least 6 particles per "
          "cell in #PARTICLES.");
  for (int i = 0; i < nSpecies; ++i)
    if (momentFluidParam.n_moment(i) == 0)
      Abort("#PICREGION needs an nMoment that is not 0 for every species.");
}

//==========================================================
// Check the options and create the fluids. A later session can change species
// from particles to fluids or back.
void Pic::init_moment_fluid() {
  const bool useRegion = !momentFluidParam.picRegion.empty();
  if (useRegion && !momentFluidParam.use)
    Abort("#PICREGION needs #MOMENTFLUID.");
  if (!useRegion && momentFluidParam.dynamicRegion.use)
    Abort("#DYNAMICREGION needs #PICREGION. Its regionStr can be \"none\".");
  if (!momentFluidParam.use) {
    if (!momentFluid)
      return;
    if (!hasDiscretization_) {
      fsolver.theta = thetaInput_;
      fsolver.coefDiff = coefDiffInput_;
    }
    if (particlesInitialized)
      convert_species(nullptr);
    else
      momentFluid.reset();
    return;
  }

  check_moment_fluid_options();
  if (useRegion)
    check_pic_region_options();
  if (!momentFluid) {
    thetaInput_ = fsolver.theta;
    coefDiffInput_ = fsolver.coefDiff;
  }
  fsolver.theta = 0.5;
  fsolver.coefDiff = 0.0;

  bool isSame = bool(momentFluid);
  bool hasParticles = useRegion;
  for (int i = 0; i < nSpecies; ++i) {
    const int nOld = n_fluid_moment(i);
    const int nNew = momentFluidParam.n_moment(i);
    if (particlesInitialized && nOld != nNew && nOld != 0 && nNew != 0)
      Abort("#MOMENTFLUID: nMoment of a fluid species can only change to 0 in "
            "a later session.");
    isSame = isSame && nOld == nNew;
    hasParticles = hasParticles || nNew == 0 || (particlesInitialized && !nOld);
  }
  if (hasParticles)
    check_particle_charge();

  if (isSame) {
    momentFluid->update_param(momentFluidParam);
    return;
  }
  hasUsedFluid_ = true;
  auto newFluid = std::make_unique<MomentFluid>(momentFluidParam, *fi);
  if (particlesInitialized)
    convert_species(std::move(newFluid));
  else
    momentFluid = std::move(newFluid);
}

//==========================================================
// The particle files of a run with a PIC region hold the region only. Without
// this check a restart as full PIC would lose the fluid outside. A restart with
// fluids after they have become particles would read old fluid files.
void Pic::check_restart_species() const {
  if (savedMoment_.empty())
    return;
  const std::string text = " does not match the restart files: ";
  if (static_cast<int>(savedMoment_.size()) != nSpecies)
    Abort("#MOMENTFLUID" + text + "they have " +
          std::to_string(savedMoment_.size()) + " species.");
  auto name = [](int nMoment) {
    return nMoment > 0 ? "a fluid with " + std::to_string(nMoment) + " moments"
                       : std::string("particles");
  };
  for (int i = 0; i < nSpecies; ++i)
    if (savedMoment_[i] != n_fluid_moment(i))
      Abort("#MOMENTFLUID" + text + "species " + std::to_string(i) + " is " +
            name(savedMoment_[i]) + " there and " + name(n_fluid_moment(i)) +
            " in the input. A later session can change it.");
  if (savedRegion_ != has_pic_region())
    Abort("#PICREGION" + text + "they were written " +
          (savedRegion_ ? "with" : "without") + " a PIC region.");
}

//==========================================================
// The charge of a particle is its number weight.
void Pic::check_particle_charge() const {
  for (int i = 0; i < nSpecies; ++i)
    if (std::abs(fi->get_species_charge(i)) != 1.0)
      Abort("#MOMENTFLUID does not support particles together with species "
            "whose charge is not 1 or -1.");
}

//==========================================================
// Largest number of cells that the flow plus sound speed may cross per step.
//
// A pass multiplies a wave by M. Without diffusion |M| <= C / 2 where C is this
// number, so the passes converge for C < 2. The step then multiplies the wave
// by 2 (1 + M + ... + M^(nPass + 1)) - 1. For 2 and 6 passes this is at most 1
// up to C = 2, also with the diffusion of MomentFluid::limit_diffusion(). For
// 10 or more passes diffusion makes some waves grow near C = 2, and for 4, 5,
// 8, 9... passes waves grow with C also without it. If the currents of the
// species cancel, the field equation does not show this. See Section 2.9 of the
// plan.
Real Pic::max_transport_number() const {
  const int nPass = momentFluidParam.nPass;
  return nPass == 2 || nPass == 6 ? 2.0 : 1.0;
}

//==========================================================
Real Pic::fit_particle_charge(const std::vector<int>& iSpecies,
                              const MultiFab& target) {
  const int iLev = 0;
  const Periodicity period = Geom(iLev).periodicity();
  const Real tol = divESolver.get_tol();
  const int nIter = divESolver.get_nIter();
  divESolver.set_tol(1e-4);
  divESolver.set_nIter(100);

  MultiFab& charge = centerNetChargeNew[iLev];
  MultiFab error(target.boxArray(), target.DistributionMap(), 1, 0);
  const Real nCell = static_cast<Real>(target.boxArray().numPts());
  Real last = std::numeric_limits<Real>::max();
  constexpr int nIterMax = 10;
  for (int iIter = 0;; ++iIter) {
    charge.setVal(0.0);
    centerMM[iLev].setVal(RealCMM(0.0));
    Real total = 0.0;
    for (int i : iSpecies) {
      parts[i]->sum_to_center(charge, centerMM[iLev], false, iLev);
      MultiFab one(target.boxArray(), target.DistributionMap(), 1,
                   charge.nGrow());
      one.setVal(0.0);
      parts[i]->sum_to_center(one, centerMM[iLev], true, iLev);
      total += std::abs(one.sum(0, true)) / nCell;
    }
    ParallelDescriptor::ReduceRealSum(total);
    charge.SumBoundary(period);
    centerMM[iLev].SumBoundary(period);
    MultiFab::LinComb(error, 1.0, target, 0, -1.0, charge, 0, 0, 1, 0);
    // Moving particles cannot change the total charge.
    error.plus(-error.sum(0) / nCell, 0, 1);
    const Real size = total > 0.0 ? error.norm0() / total : 0.0;
    // Stop at roundoff, or if the correction does not help any more.
    if (size < 1e-13 || size > 0.5 * last || iIter == nIterMax) {
      divESolver.set_tol(tol);
      divESolver.set_nIter(nIter);
      return size;
    }
    last = size;

    // calculate_phi() solves for div(E)/(4 pi) - centerNetChargeN, over
    // rhoTheta.
    MultiFab::LinComb(centerNetChargeN[iLev], 1.0 / fourPI, centerDivE[iLev], 0,
                      -rhoTheta, error, 0, 0, 1, 0);
    calculate_phi(divESolver, iLev, false);
    for (int i : iSpecies) {
      parts[i]->divE_correct_position(centerPhi, iLev);
      parts[i]->redistribute_particles();
    }
  }
}

//==========================================================
// Moments of the particles at the cell centers, at the positions x + shift * v.
MultiFab Pic::particle_center_moments(int i, Real shift) {
  const int iLev = 0;
  MultiFab moments(boxArray(iLev), DistributionMap(iLev),
                   PicParticles::nFluidState, 2);
  moments.setVal(0.0);
  parts[i]->add_center_moments(moments, shift, iLev);
  moments.SumBoundary(Geom(iLev).periodicity());
  return moments;
}

//==========================================================
// Mass, momentum (3) and energy of a species, which is a fluid or particles.
GpuArray<Real, 5> Pic::total_species_moments(int i) {
  if (fluid_index(i) >= 0)
    return momentFluid->total_moments(fluid_index(i));
  const auto local = parts[i]->total_moments(true);
  GpuArray<Real, 5> total;
  for (int c = 0; c < 5; ++c)
    total[c] = local[c];
  ParallelDescriptor::ReduceRealSum(total.data(), 5);
  return total;
}

//==========================================================
// Replace the particles of some species by the new fluid. Their charge density
// becomes target. shift moves their positions to the time of E and B. Returns
// the largest relative error of the charge density.
Real Pic::convert_to_fluid(const std::vector<int>& iSpecies,
                           MomentFluid& newFluid, const MultiFab& target,
                           Real shift) {
  for (int i : iSpecies)
    parts[i]->drift(shift);
  const Real error = fit_particle_charge(iSpecies, target);
  for (int i : iSpecies) {
    if (newFluid.set_from_moments(newFluid.index_of(i), nodeB[0],
                                  particle_center_moments(i, 0.0)) > 0)
      Abort("#MOMENTFLUID: a cell has no density or pressure when species " +
            std::to_string(i) + " changes from particles to a fluid.");
    parts[i]->release_particle_backup();
    parts[i]->clearParticles();
  }
  return error;
}

//==========================================================
// Create the particles of some species that are fluids now. They take over the
// charge density. shift moves them from the time of E and B to the time of
// their positions. Returns the largest relative error of the charge density.
Real Pic::convert_to_particles(const std::vector<int>& iSpecies, Real shift) {
  const int iLev = 0;
  const BoxArray& ba = boxArray(iLev);
  const DistributionMapping& dm = DistributionMap(iLev);
  MultiFab target(ba, dm, 1, 0);
  target.setVal(0.0);
  for (int i : iSpecies) {
    const int iFluid = fluid_index(i);
    MultiFab::Saxpy(target, momentFluid->charge_per_mass(iFluid),
                    momentFluid->get_state(iFluid)[iLev], 0, 0, 1, 0);
    MultiFab state(ba, dm, PicParticles::nFluidState, 0);
    momentFluid->get_tensor_state(iFluid, nodeB[iLev], state);
    // #PARTICLES can differ from the one of the first session.
    parts[i]->set_ppc(pInfo.nPartPerCell);
    parts[i]->sample_fluid_state(state, iLev);
  }
  const Real error = fit_particle_charge(iSpecies, target);
  for (int i : iSpecies)
    parts[i]->drift(shift);
  return error;
}

//==========================================================
// One line with the relative changes of the total moments of a species that has
// changed.
void Pic::report_species_change(int i, const GpuArray<Real, 5>& before) {
  const GpuArray<Real, 5> after = total_species_moments(i);
  // Momentum of a flow with the total energy.
  const Real scale = std::sqrt(2.0 * before[0] * before[4]);
  Real momentum = 0.0;
  for (int c = 1; c < 4; ++c)
    momentum = std::max(momentum, std::abs(after[c] - before[c]) / scale);
  Print() << printPrefix << "species " << i << " changed from "
          << (fluid_index(i) >= 0 ? "particles to a fluid"
                                  : "a fluid to particles")
          << ". Relative change of mass " << std::setprecision(3)
          << after[0] / before[0] - 1.0 << ", momentum " << momentum
          << ", energy " << after[4] / before[4] - 1.0 << std::endl;
}

//==========================================================
// Change species between particles and fluids at the time of E and B.
//
// A fluid takes its moments from the particles with the weights of the charge
// density, so the change keeps the net charge. The particles then have to
// match div(E) at the same time. In both directions the existing correction of
// Gauss's law shifts the particles that appear or disappear. Particles of the
// other species do not change.
void Pic::convert_species(std::unique_ptr<MomentFluid> newFluid) {
  timing_func("Pic::convert_species");
  if (n_lev() > 1)
    Abort("#MOMENTFLUID does not support mesh refinement.");
  if (fleksUseGpu)
    Abort("#MOMENTFLUID cannot change a species between particles and a fluid "
          "on GPUs.");
  if (!newFluid)
    check_particle_charge();
  const int iLev = 0;
  const BoxArray& ba = boxArray(iLev);
  const DistributionMapping& dm = DistributionMap(iLev);
  const Periodicity period = Geom(iLev).periodicity();
  if (newFluid)
    newFluid->define(ba, dm, Geom(iLev));

  // Particles are half a step ahead of their velocity, except before the first
  // step.
  const Real dtNow = tc->get_cycle() > 0 ? std::max(tc->get_dt(), 0.0) : 0.0;
  if (positionLead_ < 0.0 || !has_particle_species())
    positionLead_ = 0.5 * dtNow;

  nodeE[iLev].FillBoundary(period);
  nodeB[iLev].FillBoundary(period);
  div_node_to_center(nodeE[iLev], centerDivE[iLev], Geom(iLev).InvCellSize());

  // Charge density of the particles that become fluids: what div(E) needs
  // without the charge of all others.
  MultiFab target(ba, dm, 1, 0);
  MultiFab::Copy(target, centerDivE[iLev], 0, 0, 1, 0);
  target.mult(1.0 / fourPI);
  std::vector<int> toFluid, toParticles;
  Vector<GpuArray<Real, 5> > before(nSpecies);
  for (int i = 0; i < nSpecies; ++i) {
    before[i] = total_species_moments(i);
    const Real qom = fi->get_species_charge(i) / fi->get_species_mass(i);
    const int iOld = fluid_index(i);
    const int iNew = newFluid ? newFluid->index_of(i) : -1;
    if (iOld >= 0) {
      const MultiFab& state = momentFluid->get_state(iOld)[iLev];
      MultiFab::Saxpy(target, -qom, state, 0, 0, 1, 0);
      if (iNew >= 0)
        MultiFab::Copy(newFluid->get_state(iNew)[iLev], state, 0, 0,
                       state.nComp(), 0);
      else
        toParticles.push_back(i);
    } else if (iNew >= 0) {
      toFluid.push_back(i);
    } else {
      MultiFab::Saxpy(target, -qom, particle_center_moments(i, -positionLead_),
                      0, 0, 1, 0);
    }
  }

  Real chargeError = 0.0;
  if (!toFluid.empty())
    chargeError = convert_to_fluid(toFluid, *newFluid, target, -positionLead_);
  if (!toParticles.empty())
    chargeError =
        std::max(chargeError, convert_to_particles(toParticles, positionLead_));
  momentFluid = std::move(newFluid);

  if (has_particle_species())
    distribute_FabArray(nodeMM[iLev], node_box_array(iLev), dm, 1, 1, false);
  else
    nodeMM[iLev].clear();
  nodeMM_comm_data[iLev].is_initialized = false;

  sum_moments(false);
  // The particles have chosen the next steps without the limit of a new fluid.
  limit_fluid_dt(true);
  if (has_particle_species()) {
    sum_to_center(false);
    // The first call averages the charge before and after the change.
    sum_to_center(false);
  }

  for (const auto& list : { toFluid, toParticles })
    for (int i : list) {
      report_species_change(i, before[i]);
      // The number of particles changes, but not the mass.
      if (!logCount0_.empty())
        logCount0_[i] = -1.0;
    }
  if (!has_particle_species())
    check_moment_fluid_charge();
  Print() << printPrefix << "largest error of the charge density after the "
          << "change: " << std::setprecision(3) << chargeError << std::endl;
}

//==========================================================
// Advance the moment fluids, the particles of the other species, E and B by one
// step. The particle part is the same as without fluids: one deposit of the
// current and the mass matrix, and one push with the final E.
void Pic::update_moment_fluid() {
  timing_func("Pic::update_moment_fluid");

  if (n_lev() > 1)
    Abort("#MOMENTFLUID does not support mesh refinement.");
  const int iLev = 0;
  const Periodicity period = Geom(iLev).periodicity();
  const Real dt = tc->get_dt();
  MomentFluid& fluid = *momentFluid;

  const bool hasRegion = has_pic_region();
  if (hasRegion)
    fill_pic_cells();
  nodeB[iLev].FillBoundary(period);
  nodeE[iLev].FillBoundary(period);
  if (hasRegion)
    update_pic_region();
  const Real courant =
      check_transport_number(fluid.begin_step(nodeB[iLev], dt));
  if (hasRegion && doReport)
    check_gyration_number();
  calc_fluid_upwind_E(iLev);

  // Right-hand side of the field equation with the current of the particles
  // only. The passes use jHat for the current of the fluids.
  MultiFab& rhsMF = solverRhsNode2[iLev];
  if (has_particle_species())
    calc_mass_matrix();
  else
    jHat[iLev].setVal(0.0);
  update_E_rhs(rhsMF, iLev);

  const Real tolerance = solve_moment_fluid(rhsMF, iLev);
  constexpr Real maxPassChange = 0.01;
  if (courant > 1.0 && !(lastESolverMaxRelErr <= maxPassChange))
    Abort(printPrefix + " #MOMENTFLUID: the time step is too large. dt * " +
          "(flow + sound speed) / dx = " + std::to_string(courant) +
          " and the passes do not converge.");

  // Check the residual of the final E itself, not the estimate of GMRES. The
  // energy error of a step is proportional to it.
  MultiFab& residual = solverRhsNode1[iLev];
  calc_moment_fluid_residual(rhsMF, residual, iLev);
  Real norm2 = load_moment_fluid_rhs(residual, iLev);
  ParallelDescriptor::ReduceRealSum(norm2);
  check_moment_fluid_residual(std::sqrt(norm2), tolerance);

  if (hasRegion)
    set_interface_flux();
  else
    fluid.accept();

  // Ampere's law with the accepted current. Its right-hand side, not the
  // iterative solution, sets the new E, so the solver tolerance does not enter
  // Gauss's law.
  MultiFab& newE = nodeE[iLev];
  const Real c0 = 1.0 / fsolver.theta;
  MultiFab::LinComb(newE, 1.0 - c0, newE, 0, c0, nodeEth[iLev], 0, 0, nDim3, 0);
  MultiFab::Saxpy(newE, c0, residual, 0, 0, nDim3, 0);
  // Two boxes store the nodes between them. The mass matrix of the particles
  // makes their residuals differ by roundoff, and the difference would grow.
  newE.OverrideSync(period);
  newE.FillBoundary(period);

  // The push needs the old B.
  if (has_particle_species()) {
    div_node_to_center(newE, centerDivE[iLev], Geom(iLev).InvCellSize());
    if (hasRegion)
      advance_particles_and_interface();
    else
      advance_particles_and_sources(0);
  }

  update_B();
  fluid.limit_anisotropy(centerB[iLev]);

  fluid.record_pass_change(lastESolverMaxRelErr);
  if (doReport) {
    fluid.report(printPrefix);
    if (grid.pic_region().is_dynamic())
      report_pic_region();
  }
}

//==========================================================
// Limit an adaptive time step, because the fluid transport is explicit.
void Pic::limit_fluid_dt(bool isNewFluid) {
  if (!momentFluid || tc->get_cfl() <= 0.0)
    return;
  const Real rate = momentFluid->max_transport_rate().bound;
  const Real dtFluid =
      rate > 0.0 ? 0.8 / rate : std::numeric_limits<Real>::max();
  if (tc->get_next_dt() > dtFluid) {
    maxCFL *= dtFluid / tc->get_next_dt();
    dtLimitingReason = "fluid transport";
    tc->set_next_dt(dtFluid);
  }
  const Real dt = tc->get_dt();
  // The particles have moved for half of the coming step already, so it stays.
  // It was limited one step ago, and the rate can grow by a quarter since then.
  // The step can be much too long only for a new fluid. Then the particles have
  // to move back.
  const bool isPushed = has_particle_species() && tc->get_cycle() > 0;
  if (dt <= dtFluid || (isPushed && !isNewFluid))
    return;
  tc->set_dt(dtFluid);
  if (!isPushed)
    return;
  const Real shift = 0.5 * (dtFluid - dt);
  positionLead_ += shift;
  for (int i = 0; i < nSpecies; ++i)
    if (has_particles(i))
      parts[i]->drift(shift);
  sum_moments(false);
}

//==========================================================
// Stop if the fluids cross too many cells in this step. Returns the number of
// cells with the extreme values of the neighbors.
Real Pic::check_transport_number(const MomentFluid::TransportRate& rate) const {
  const Real dt = tc->get_dt();
  // The passes converge fast if the bound is at most 1. It uses the extremes
  // over the neighbors of a cell and is often twice the actual number, for
  // example in noise next to a PIC region. So a larger bound is allowed as long
  // as the passes converge and the actual number keeps all waves stable.
  const Real actual = dt * rate.actual, courant = dt * rate.bound;
  const Real maxActual = max_transport_number();
  if (!(actual <= maxActual))
    Abort(printPrefix + " #MOMENTFLUID: the time step is too large. dt * " +
          "(flow + sound speed) / dx = " + std::to_string(actual) +
          " must not exceed " + std::to_string(static_cast<int>(maxActual)) +
          " with nPass = " + std::to_string(momentFluidParam.nPass) + ".");
  constexpr Real maxCourant = 3.0;
  if (!(courant <= maxCourant))
    Abort(printPrefix + " #MOMENTFLUID: the time step is too large. dt * " +
          "(flow + sound speed) / dx with the extreme values of neighbor " +
          "cells = " + std::to_string(courant) + " must not exceed 3.");
  if (courant > 1.0 && doReport)
    Print() << printPrefix
            << " #MOMENTFLUID: dt * (flow + sound speed) / dx = " << actual
            << ", and " << courant
            << " with the extreme values of neighbor cells, is above 1. The "
               "passes may converge slowly.\n";
  return courant;
}

//==========================================================
// Warn if a step takes many gyrations at the edge of the PIC region.
void Pic::check_gyration_number() const {
  const int iLev = 0;
  const Real dt = tc->get_dt();
  // The particles that leave the region do not return after half a gyration.
  // If a step takes many gyrations, the noise of this exchange feeds the
  // electric field at the interface.
  Real qomMax = 0.0, b2 = 0.0;
  for (int i = 0; i < nSpecies; ++i)
    qomMax = std::max(
        qomMax, std::abs(fi->get_species_charge(i) / fi->get_species_mass(i)));
  for (int c = 0; c < nDim3; ++c)
    b2 += std::pow(nodeB[iLev].norm0(c), 2);
  const Real angle = dt * qomMax * std::sqrt(b2);
  constexpr Real maxAngle = 5.0;
  if (angle > maxAngle)
    Print() << printPrefix << " #PICREGION: warning: the time step times the "
            << "largest gyrofrequency is up to " << angle << ". Above "
            << maxAngle
            << " the edge of the region is not stable in long runs.\n";
}

//==========================================================
// Solve for E at the midpoint together with the fluids. Returns the tolerance
// of the residual.
Real Pic::solve_moment_fluid(const MultiFab& rhsMF, int iLev) {
  MomentFluid& fluid = *momentFluid;
  // A retry repeats the step with dissipation around the failed cells. Without
  // dissipation it would only repeat the same step.
  const bool useRetry = momentFluidParam.useDissipation;
  const int nTryMax = useRetry ? 4 : 1;
  Real tolerance = 0.0;
  std::string reason;
  for (int iTry = 0; iTry < nTryMax; ++iTry) {
    fluid.prepare();
    tolerance = solve_moment_fluid_passes(rhsMF, iLev);
    if (fluid.make_candidate(nodeEth[iLev]) == 0)
      break;
    if (iTry + 1 < nTryMax) {
      fluid.force_dissipation(2 + iTry);
    } else if (!has_pic_region() && !fluid.borrow_energy(reason)) {
      // With a region the final step below repairs the energy.
      Abort(printPrefix + " #MOMENTFLUID: " + reason +
            (useRetry ? " after three retries. Reduce"
                      : ". Set useDissipation to T, reduce") +
            " the time step or refine the grid.");
    }
  }
  return tolerance;
}

//==========================================================
void Pic::check_moment_fluid_residual(Real norm, Real tolerance) {
  // The negated comparisons also catch NaN.
  lastESolverFailed = !(norm <= tolerance);
  if (lastESolverFailed) {
    const std::string text = " the residual of the E solver is " +
                             std::to_string(norm / tolerance) +
                             " times its tolerance.";
    constexpr Real maxRatio = 100.0;
    if (!(norm <= maxRatio * tolerance))
      Abort(printPrefix +
            " #MOMENTFLUID: the E solver did not converge:" + text +
            " Increase the number of iterations in #EFIELDSOLVER or reduce the "
            "time step.");
    Print() << printPrefix << " #MOMENTFLUID: warning:" << text << "\n";
  }
}

//==========================================================
// The mass flux of every species through the interface is the one in the solved
// field equation.
void Pic::set_interface_flux() {
  const int iLev = 0;
  MomentFluid& fluid = *momentFluid;
  auto get_flux = [&](int s, const MultiFab& field, const MultiFab* flow) {
    MultiFab nodeFlux(nodeE[iLev].boxArray(), nodeE[iLev].DistributionMap(),
                      nDim3, 1);
    nodeFlux.setVal(0.0);
    parts[fluid.species_id(s)]->add_interface_flux(nodeFlux, fluid.fluid_mask(),
                                                   field, nodeB[iLev],
                                                   tc->get_dt(), iLev, flow);
    nodeFlux.SumBoundary(Geom(iLev).periodicity());
    return nodeFlux;
  };

  // #COMOVING leaves the current of the net charge at the speed of the plasma
  // out of the field equation. Then this charge must not cross the interface
  // either. The electrons, as the lightest species, make up for it: they enter
  // and leave together with the noise in the density of the ions.
  const int iElectron = fluid.neutralizer();
  MultiFab skippedFlux;
  if (solveFieldInCoMov) {
    skippedFlux.define(nodeE[iLev].boxArray(), nodeE[iLev].DistributionMap(),
                       nDim3, 1);
    skippedFlux.setVal(0.0);
    for (int s = 0; s < fluid.n_species(); ++s)
      MultiFab::Saxpy(skippedFlux, fluid.charge_per_mass(s),
                      get_flux(s, eBg[iLev], &uBg[iLev]), 0, 0, nDim3, 1);
    skippedFlux.mult(1.0 / fluid.charge_per_mass(iElectron), 1);
  }

  for (int s = 0; s < fluid.n_species(); ++s) {
    MultiFab nodeFlux = get_flux(s, nodeEth[iLev], nullptr);
    if (solveFieldInCoMov && s == iElectron)
      MultiFab::Subtract(nodeFlux, skippedFlux, 0, 0, nDim3, 1);
    fluid.set_particle_flux(s, nodeFlux);
  }
}

//==========================================================
void Pic::fill_pic_cells() {
  const int iLev = 0;
  for (int s = 0; s < momentFluid->n_species(); ++s) {
    MultiFab moments(boxArray(iLev), DistributionMap(iLev),
                     PicParticles::nFluidState, 0);
    moments.setVal(0.0);
    parts[momentFluid->species_id(s)]->add_cell_moments(moments, iLev);
    momentFluid->fill_particle_cells(s, nodeB[iLev], moments);
  }
}

//==========================================================
// The original mover, then the exchange, then the end of the fluid step. The
// fluid gains and loses exactly what the crossing particles carry.
void Pic::advance_particles_and_interface() {
  timing_func("Pic::advance_particles_and_interface");
  const int iLev = 0;
  const Periodicity period = Geom(iLev).periodicity();
  const BoxArray& ba = boxArray(iLev);
  const DistributionMapping& dm = DistributionMap(iLev);
  MomentFluid& fluid = *momentFluid;
  const MultiFab& isFluid = fluid.fluid_mask();
  const Real dt = tc->get_dt();
  const Real dtMove = 0.5 * (dt + tc->get_next_dt());

  particle_mover(0);

  for (int s = 0; s < fluid.n_species(); ++s) {
    auto& part = *parts[fluid.species_id(s)];
    MultiFab& gain = fluid.interface_gain(s);
    MultiFab lost(ba, dm, 2 * nDim, gain.nGrow());
    MultiFab state(ba, dm, PicParticles::nFluidState, 1);
    lost.setVal(0.0);
    gain.setVal(0.0);
    part.absorb_at_interface(isFluid, dtMove, lost, gain, iLev);
    lost.SumBoundary(period);
    fluid.get_interface_state(s, state);
    part.inject_at_interface(isFluid, fluid.total_node_flux(s), state, lost, dt,
                             dtMove, fluid.exchange_memory(s)[0], gain,
                             centerNetChargeOld[iLev], iLev);
    gain.SumBoundary(period);
  }

  finish_particle_push();

  // The final fluid step. The noise of the crossing particles is part of it, so
  // a cell can still run out of energy and then takes some from its neighbors.
  fluid.use_exchange();
  std::string reason;
  if (fluid.make_candidate(nodeEth[iLev]) > 0 && !fluid.borrow_energy(reason))
    Abort(printPrefix + " #PICREGION: " + reason +
          " next to the PIC region. Reduce the time step or use more particles "
          "per cell.");
  fluid.accept();
}

//==========================================================
Real Pic::sum_moments_with_fluid(int i) {
  const int iFluid = fluid_index(i);
  MultiFab& sumMF = nodePlasma[i][0];
  if (!has_particles(i))
    return momentFluid->fill_node_moments(iFluid, nodeB[0], sumMF);
  Real energy = parts[i]->sum_moments(nodePlasma[i], nodeB, tc->get_dt());
  if (iFluid < 0)
    return energy;
  // Add the fluid outside the PIC region to the moments of the particles, which
  // are not converted yet.
  MultiFab fluidMF(sumMF.boxArray(), sumMF.DistributionMap(), sumMF.nComp(),
                   sumMF.nGrow());
  energy += momentFluid->fill_node_moments(iFluid, nodeB[0], fluidMF, true);
  const Real sign = parts[i]->get_charge() < 0.0 ? -1.0 : 1.0;
  fluidMF.mult(sign / parts[i]->get_mass(), fluidMF.nGrow());
  MultiFab::Add(sumMF, fluidMF, 0, 0, sumMF.nComp(), sumMF.nGrow());
  return energy;
}

//==========================================================
void Pic::update_moment_fluid_charge() {
  const int iLev = 0;
  momentFluid->fill_net_charge(centerNetChargeN[iLev]);
  nodeE[iLev].FillBoundary(Geom(iLev).periodicity());
  div_node_to_center(nodeE[iLev], centerDivE[iLev], Geom(iLev).InvCellSize());
}

//==========================================================
// The fluid step keeps the error of Gauss's law of the initial state forever.
// Warn if it is not small compared with the charge of the species.
void Pic::check_moment_fluid_charge() {
  const int iLev = 0;
  update_moment_fluid_charge();
  MultiFab error(centerDivE[iLev].boxArray(),
                 centerDivE[iLev].DistributionMap(), 1, 0);
  MultiFab::LinComb(error, 1.0, centerDivE[iLev], 0, -fourPI,
                    centerNetChargeN[iLev], 0, 0, 1, 0);
  const Real total = fourPI * momentFluid->sum_absolute_charge();
  const Real ratio = total > 0.0 ? error.norm1() / total : 0.0;
  if (ratio > 1e-3)
    Print() << printPrefix
            << "moment fluid: warning: div(E) and the net charge "
            << "of the initial state differ by " << ratio
            << " of the charge of the species. The difference stays constant."
            << std::endl;
}

//==========================================================
// residual = right-hand side - 4 pi theta dt J - A(E) for E = nodeEth. The
// current for E = 0 of the last pass is in jHat, and the response of the fluid
// to E is part of the matrix A.
void Pic::calc_moment_fluid_residual(const MultiFab& rhsMF, MultiFab& residual,
                                     int iLev) {
  MultiFab& matvecMF = solverMatvecMF[iLev];
  update_E_matvec(nodeEth[iLev], matvecMF, iLev, false);
  MultiFab::LinComb(residual, 1.0, rhsMF, 0, -1.0, matvecMF, 0, 0, nDim3, 0);
  MultiFab::Saxpy(residual, -fourPI * fsolver.theta * tc->get_dt(), jHat[iLev],
                  0, 0, nDim3, 0);
}

//==========================================================
// Load the solver with a vector. Returns the local sum of its squares, which
// counts every node once.
Real Pic::load_moment_fluid_rhs(const MultiFab& rhsMF, int iLev) {
  eSolver.reset(get_local_node_or_cell_number(nodeE[iLev]));
  convert_3d_to_1d(rhsMF, eSolver.rhs, iLev);
  Real sum = 0.0;
  for (int i = 0; i < eSolver.get_nSolve(); ++i)
    sum += eSolver.rhs[i] * eSolver.rhs[i];
  return sum;
}

//==========================================================
// Alternate transport and field solves. Every solve starts from the last E and
// only has to reduce the change that the last transport caused.
Real Pic::solve_moment_fluid_passes(const MultiFab& rhsMF, int iLev) {
  const Periodicity period = Geom(iLev).periodicity();
  const Real tol = eSolver.get_tol();
  MultiFab& nodeEmid = nodeEth[iLev];
  MultiFab::Copy(nodeEmid, nodeE[iLev], 0, 0, nDim3, nodeEmid.nGrow());

  lastESolverMaxIter = 0;
  lastESolverMaxRelErr = 0.0;

  // Local sums of squares, which one reduction per pass adds up.
  enum { iResidual, iCurrent, iRhs, iFlow, nSum };
  Real sums[nSum];
  sums[iRhs] = load_moment_fluid_rhs(rhsMF, iLev);

  // The largest term of the equation sets the roundoff of the residual. The
  // current can be much larger than the right-hand side: the response of the
  // fluid to E balances it.
  Real maxTerm = 0.0;
  const Real jCoef = fourPI * fsolver.theta * tc->get_dt();

  // The first residual is usually the largest, but it can vanish: the currents
  // of two species can cancel in the first pass and not in the later ones.
  Real maxNorm = 0.0;
  Real tolerance = 0.0;
  constexpr Real eps = std::numeric_limits<Real>::epsilon();
  for (int iPass = 0; iPass < momentFluidParam.nPass; ++iPass) {
    jHat[iLev].setVal(0.0);
    momentFluid->transport(nodeEmid, jHat[iLev], comoving_flow(iLev));
    sums[iCurrent] = load_moment_fluid_rhs(jHat[iLev], iLev);
    MultiFab& residual = solverRhsNode1[iLev];
    calc_moment_fluid_residual(rhsMF, residual, iLev);
    sums[iResidual] = load_moment_fluid_rhs(residual, iLev);
    // If the currents of the species cancel, the total current is only
    // roundoff, so the first pass adds the currents without the cancellation.
    if (iPass == 0)
      sums[iFlow] = momentFluid->sum_current2();
    ParallelDescriptor::ReduceRealSum(sums, iPass == 0 ? nSum : iRhs);
    const Real norm = std::sqrt(sums[iResidual]);
    maxNorm = std::max(maxNorm, norm);
    maxTerm = std::max(maxTerm, jCoef * std::sqrt(sums[iCurrent]));
    if (iPass == 0)
      maxTerm = std::max(
          { maxTerm, std::sqrt(sums[iRhs]), jCoef * std::sqrt(sums[iFlow]) });

    // Solve to an absolute error relative to the largest residual so far, but
    // not below roundoff. The relative tolerance is never less than tol.
    tolerance = std::max(tol * maxNorm, 100.0 * eps * maxTerm);
    if (norm > tolerance) {
      eSolver.set_tol(tolerance / norm);
      BL_PROFILE_VAR("Pic::E_iterate", eSolverPass);
      eSolver.solve(iLev, doReport && iPass == 0);
      BL_PROFILE_VAR_STOP(eSolverPass);
      eSolver.set_tol(tol);

      lastESolverMaxIter =
          std::max(lastESolverMaxIter, eSolver.get_actual_nIter());

      MultiFab& change = solverTempNode3[iLev];
      change.setVal(0.0);
      convert_1d_to_3d(eSolver.xLeft, change, iLev);
      change.SumBoundary(period);
      MultiFab::Add(nodeEmid, change, 0, 0, nDim3, 0);
      nodeEmid.FillBoundary(period);
    }
    momentFluid->add_field_kick(nodeEmid);
    if (iPass + 1 < momentFluidParam.nPass)
      continue;
    // Change of the equation since the last pass: an estimate of its error.
    // Changes below the solver tolerance do not count.
    lastESolverMaxRelErr = norm > tolerance ? norm / maxNorm : 0.0;
  }
  return tolerance;
}
