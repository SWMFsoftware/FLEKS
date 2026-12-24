#include <algorithm>
#include <cmath>
#include <limits>

#include "GridUtility.h"
#include "Pic.h"
#include "Timer.h"

using namespace amrex;

//==========================================================
// Check that the options work with #MOMENTFLUID and create the fluids.
void Pic::init_moment_fluid() {
  // A later session cannot turn particles into fluids or back.
  if (particlesInitialized && momentFluidParam.use != bool(momentFluid))
    Abort("#MOMENTFLUID cannot be switched on or off in a later session.");
  if (!momentFluidParam.use)
    return;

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
  reject(solveFieldInCoMov, "#COMOVING");
  // Damping E in the grid frame feeds the waves of a drifting fluid.
  reject(useUpwindE, "#UPWINDE");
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
  fsolver.theta = 0.5;
  fsolver.coefDiff = 0.0;

  // There are no particles to correct, and the fluid conserves charge.
  doCorrectDivE = false;

  if (momentFluid)
    momentFluid->update_param(momentFluidParam);
  else
    momentFluid = std::make_unique<MomentFluid>(momentFluidParam, *fi);
}

//==========================================================
// Advance the moment fluids, E and B by one step. Particles are not involved.
void Pic::update_moment_fluid() {
  timing_func("Pic::update_moment_fluid");

  if (n_lev() > 1)
    Abort("#MOMENTFLUID does not support mesh refinement.");
  const int iLev = 0;
  const Periodicity period = Geom(iLev).periodicity();
  const Real dt = tc->get_dt();
  MomentFluid& fluid = *momentFluid;

  const Real rate = fluid.max_transport_rate();
  if (dt * rate > 1.0)
    Abort(printPrefix + " #MOMENTFLUID: the time step is too large. dt * " +
          "(flow + sound speed) / dx = " + std::to_string(dt * rate) +
          " must not exceed 1.");

  nodeB[iLev].FillBoundary(period);
  nodeE[iLev].FillBoundary(period);
  fluid.begin_step(nodeB[iLev], dt);

  // Right-hand side of the field equation without a current.
  MultiFab& rhsMF = solverRhsNode2[iLev];
  jHat[iLev].setVal(0.0);
  update_E_rhs(rhsMF, iLev);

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
    } else if (!fluid.borrow_energy(reason)) {
      Abort(printPrefix + " #MOMENTFLUID: " + reason +
            (useRetry ? " after three retries. Reduce"
                      : ". Set useDissipation to T, reduce") +
            " the time step or refine the grid.");
    }
  }

  // Check the residual of the final E itself, not the estimate of GMRES. The
  // energy error of a step is proportional to it.
  MultiFab& residual = solverRhsNode1[iLev];
  calc_moment_fluid_residual(rhsMF, residual, iLev);
  const Real norm = set_moment_fluid_solver_rhs(residual, iLev);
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
  fluid.accept();

  // Ampere's law with the accepted current. Its right-hand side, not the
  // iterative solution, sets the new E, so the solver tolerance does not enter
  // Gauss's law.
  MultiFab& newE = nodeE[iLev];
  const Real c0 = 1.0 / fsolver.theta;
  MultiFab::LinComb(newE, 1.0 - c0, newE, 0, c0, nodeEth[iLev], 0, 0, nDim3, 0);
  MultiFab::Saxpy(newE, c0, residual, 0, 0, nDim3, 0);
  newE.FillBoundary(period);

  update_B();
  fluid.limit_anisotropy(centerB[iLev]);

  if (doReport)
    fluid.report(printPrefix);
}

//==========================================================
void Pic::update_moment_fluid_charge() {
  const int iLev = 0;
  momentFluid->fill_net_charge(centerNetChargeN[iLev]);
  nodeE[iLev].FillBoundary(Geom(iLev).periodicity());
  div_node_to_center(nodeE[iLev], centerDivE[iLev], Geom(iLev).InvCellSize());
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
// Load the solver with a vector. Returns the norm of the vector, which counts
// every node once.
Real Pic::set_moment_fluid_solver_rhs(const MultiFab& rhsMF, int iLev) {
  eSolver.reset(get_local_node_or_cell_number(nodeE[iLev]));
  convert_3d_to_1d(rhsMF, eSolver.rhs, iLev);
  Real sum = 0.0;
  for (int i = 0; i < eSolver.get_nSolve(); ++i)
    sum += eSolver.rhs[i] * eSolver.rhs[i];
  ParallelDescriptor::ReduceRealSum(sum);
  return std::sqrt(sum);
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

  // The largest term of the equation sets the roundoff of the residual. The
  // current can be much larger than the right-hand side: the response of the
  // fluid to E balances it.
  Real maxTerm = set_moment_fluid_solver_rhs(rhsMF, iLev);
  const Real jCoef = fourPI * fsolver.theta * tc->get_dt();

  // The first residual is usually the largest, but it can vanish: the currents
  // of two species can cancel in the first pass and not in the later ones.
  Real norm0 = 0.0;
  Real maxNorm = 0.0;
  Real tolerance = 0.0;
  for (int iPass = 0; iPass < momentFluidParam.nPass; ++iPass) {
    jHat[iLev].setVal(0.0);
    momentFluid->transport(nodeEmid, jHat[iLev]);
    maxTerm = std::max(maxTerm,
                       jCoef * set_moment_fluid_solver_rhs(jHat[iLev], iLev));

    MultiFab& residual = solverRhsNode1[iLev];
    calc_moment_fluid_residual(rhsMF, residual, iLev);
    const Real norm = set_moment_fluid_solver_rhs(residual, iLev);
    if (iPass == 0)
      norm0 = norm;

    maxNorm = std::max(maxNorm, norm);

    // Solve to an absolute error relative to the largest residual so far, but
    // not below roundoff. The relative tolerance is never less than tol.
    constexpr Real eps = std::numeric_limits<Real>::epsilon();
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
    // Change of the equation since the last pass: an estimate of its error.
    if (norm0 > 0.0)
      lastESolverMaxRelErr = norm / norm0;
  }
  return tolerance;
}
