#include "AmrexLinearSolver.h"
#include "Bit.h"
#include "GridUtility.h"
#include "Pic.h"

namespace amrex {

void AmrexLinearSolver::ensure_mask() {
  const BoxArray& ba = m_pic->node_box_array(m_iLev);
  const DistributionMapping& dm = m_pic->DistributionMap(m_iLev);
  if (!m_dotMask.empty() && m_dotMask.boxArray() == ba &&
      m_dotMask.DistributionMap() == dm) {
    return;
  }

  m_dotMask.define(ba, dm, 1, 0);
  const bool skipAllBody =
      m_pic->is_body_linetied() || m_pic->is_body_ionosphere();
  const bool skipInterior = m_pic->is_body_conducting();
  const auto& statusMF = m_pic->node_status(m_iLev);

  for (MFIter mfi(m_dotMask, doTiling); mfi.isValid(); ++mfi) {
    const Box& bx = mfi.tilebox();
    const Array4<int>& mskArr = m_dotMask[mfi].array();
    const Array4<int const>& nodeArr = statusMF[mfi].const_array();
    ParallelFor(bx, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
      const int st = nodeArr(i, j, k);
      const bool isActive = bit::is_owner(st) &&
                            !(skipAllBody && bit::is_body(st)) &&
                            !(skipInterior && bit::is_body_interior(st));
      mskArr(i, j, k) = isActive ? 1 : 0;
    });
  }
}

void AmrexLinearSolver::mask_inactive_nodes(MultiFab& mf) const {
  if constexpr (fleksUseGpu) {
    for (MFIter mfi(mf, doTiling); mfi.isValid(); ++mfi) {
      const Box& bx = mfi.tilebox();
      const Array4<Real>& arr = mf[mfi].array();
      const Array4<int const>& msk = m_dotMask[mfi].const_array();
      ParallelFor(bx, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
        const Real m = static_cast<Real>(msk(i, j, k));
        arr(i, j, k, 0) *= m;
        arr(i, j, k, 1) *= m;
        arr(i, j, k, 2) *= m;
      });
    }
  } else {
    const int nFabs = mf.local_size();
    for (int li = 0; li < nFabs; ++li) {
      Real* AMREX_RESTRICT p0 = mf.atLocalIdx(li).dataPtr(0);
      Real* AMREX_RESTRICT p1 = mf.atLocalIdx(li).dataPtr(1);
      Real* AMREX_RESTRICT p2 = mf.atLocalIdx(li).dataPtr(2);
      const int* AMREX_RESTRICT pM = m_dotMask.atLocalIdx(li).dataPtr();
      const Long nPts = mf.atLocalIdx(li).box().numPts();
#pragma omp simd
      for (Long i = 0; i < nPts; ++i) {
        const Real m = static_cast<Real>(pM[i]);
        p0[i] *= m;
        p1[i] *= m;
        p2[i] *= m;
      }
    }
  }
}

void AmrexLinearSolver::define(Pic* pic, int iLev, EPrecondType precondType,
                               int precondIters, Real smootherWeight,
                               FieldSolverMode mode) {
  m_pic = pic;
  m_iLev = iLev;
  m_precondIters = std::max(1, precondIters);
  m_smootherWeight = smootherWeight;
  m_mode = mode;

  if (precondType == EPrecondType::Auto) {
    if (m_mode == FieldSolverMode::NewtonKrylov || m_lastIters < 5) {
      m_precondType = EPrecondType::None;
    } else {
      m_precondType = EPrecondType::BlockJacobi;
    }
  } else {
    m_precondType = precondType;
  }

  ensure_mask();

  if (m_precondType != EPrecondType::None) {
    m_pic->build_E_preconditioner(m_invDiagMF, m_iLev, m_precondType);
  }

  if (m_precondType == EPrecondType::Smoother && m_precondIters > 1) {
    const BoxArray& ba = m_pic->node_box_array(m_iLev);
    const DistributionMapping& dm = m_pic->DistributionMap(m_iLev);
    if (m_smoothAx.empty() || m_smoothAx.boxArray() != ba ||
        m_smoothAx.DistributionMap() != dm) {
      m_smoothAx.define(ba, dm, 3, 0);
      m_smoothAx.setVal(0.0);
      m_smoothRes.define(ba, dm, 3, 0);
      m_smoothRes.setVal(0.0);
    }
  }

  if (!m_gmresDefined) {
    m_gmres.define(*this);
    m_gmresDefined = true;
  }
}

void AmrexLinearSolver::set_newton_base(const MultiFab& baseE,
                                        const MultiFab& baseMatvec) {
  const BoxArray& ba = m_pic->node_box_array(m_iLev);
  const DistributionMapping& dm = m_pic->DistributionMap(m_iLev);
  if (m_nkBase.empty() || m_nkBase.boxArray() != ba ||
      m_nkBase.DistributionMap() != dm) {
    m_nkBase.define(ba, dm, 3, 0);
    m_nkBaseMatvec.define(ba, dm, 3, 0);
  }
  MultiFab::Copy(m_nkBase, baseE, 0, 0, 3, 0);
  mask_inactive_nodes(m_nkBase);
  m_nkNormBase = norm2(m_nkBase);

  MultiFab::Copy(m_nkBaseMatvec, baseMatvec, 0, 0, 3, 0);
  mask_inactive_nodes(m_nkBaseMatvec);
}

void AmrexLinearSolver::solve(MultiFab& sol, const MultiFab& rhs, Real tolRel,
                              Real tolAbs, int maxIters, int restartLen,
                              int verbose, int& outIters, Real& outResNorm) {
  const BoxArray& ba = m_pic->node_box_array(m_iLev);
  const DistributionMapping& dm = m_pic->DistributionMap(m_iLev);
  if (m_sol0.empty() || m_sol0.boxArray() != ba ||
      m_sol0.DistributionMap() != dm) {
    m_sol0.define(ba, dm, 3, 0);
    m_rhs0.define(ba, dm, 3, 0);
  }
  setToZero(m_sol0);
  MultiFab::Copy(m_rhs0, rhs, 0, 0, 3, 0);
  mask_inactive_nodes(m_rhs0);

  m_gmres.setRestartLength(std::min(restartLen, maxIters));
  m_gmres.setMaxIters(maxIters);
  m_gmres.setVerbose(verbose);
  m_gmres.solve(m_sol0, m_rhs0, tolRel, tolAbs);
  outIters = m_gmres.getNumIters();
  outResNorm = m_gmres.getResidualNorm();
  m_lastIters = outIters;

  sol.setVal(0.0);
  MultiFab::Copy(sol, m_sol0, 0, 0, 3, 0);
}

void AmrexLinearSolver::apply_linear_matvec(V& Ax, V const& x) {
  m_pic->update_E_matvec(x, Ax, m_iLev, true);
  mask_inactive_nodes(Ax);
}

void AmrexLinearSolver::apply(V& Ax, V const& x) {
  if (m_mode == FieldSolverMode::NewtonKrylov) {
    const Real normDir = norm2(x);
    const Real eps =
        fleks_jfnk::finite_difference_epsilon(m_nkNormBase, normDir);
    if (eps == 0.0) {
      setToZero(Ax);
      return;
    }
    // Use Ax temporarily to hold perturbed state base + eps * x (0-ghost,
    // masked on inactive nodes), then evaluate nonlinear F(base + eps * x).
    linComb(Ax, 1.0, m_nkBase, eps, x);
    m_pic->update_E_matvec(Ax, Ax, m_iLev, false);
    mask_inactive_nodes(Ax);
    // Subtract before scaling: linComb(Ax, invEps, Ax, -invEps, base) allows
    // FMA contraction to leave non-zero rounding error when Ax == base (e.g.,
    // on Dirichlet boundary nodes), stalling GMRES and corrupting Newton-Krylov
    // iterations.
    increment(Ax, m_nkBaseMatvec, Real(-1.0));
    scale(Ax, Real(1.0) / eps);
  } else {
    apply_linear_matvec(Ax, x);
  }
}

MultiFab AmrexLinearSolver::makeVecRHS() {
  MultiFab mf(m_pic->node_box_array(m_iLev), m_pic->DistributionMap(m_iLev), 3,
              0);
  setToZero(mf);
  return mf;
}

MultiFab AmrexLinearSolver::makeVecLHS() {
  MultiFab mf(m_pic->node_box_array(m_iLev), m_pic->DistributionMap(m_iLev), 3,
              0);
  setToZero(mf);
  return mf;
}

void AmrexLinearSolver::apply_point_precond(V& dst, V const& src,
                                            Real scaleFactor) const {
  if constexpr (fleksUseGpu) {
    if (m_precondType == EPrecondType::Jacobi) {
      for (MFIter mfi(dst, doTiling); mfi.isValid(); ++mfi) {
        const Box& bx = mfi.tilebox();
        const Array4<Real>& d = dst[mfi].array();
        const Array4<Real const>& s = src[mfi].const_array();
        const Array4<Real const>& inv = m_invDiagMF[mfi].const_array();
        ParallelFor(
            bx, 3, [=] AMREX_GPU_DEVICE(int i, int j, int k, int c) noexcept {
              d(i, j, k, c) = scaleFactor * inv(i, j, k, c) * s(i, j, k, c);
            });
      }
    } else {
      for (MFIter mfi(dst, doTiling); mfi.isValid(); ++mfi) {
        const Box& bx = mfi.tilebox();
        const Array4<Real>& d = dst[mfi].array();
        const Array4<Real const>& s = src[mfi].const_array();
        const Array4<Real const>& inv = m_invDiagMF[mfi].const_array();
        ParallelFor(bx, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
          const Real sx = s(i, j, k, 0);
          const Real sy = s(i, j, k, 1);
          const Real sz = s(i, j, k, 2);
          d(i, j, k, 0) =
              scaleFactor * (inv(i, j, k, 0) * sx + inv(i, j, k, 1) * sy +
                             inv(i, j, k, 2) * sz);
          d(i, j, k, 1) =
              scaleFactor * (inv(i, j, k, 3) * sx + inv(i, j, k, 4) * sy +
                             inv(i, j, k, 5) * sz);
          d(i, j, k, 2) =
              scaleFactor * (inv(i, j, k, 6) * sx + inv(i, j, k, 7) * sy +
                             inv(i, j, k, 8) * sz);
        });
      }
    }
  } else {
    const int nFabs = dst.local_size();
    if (m_precondType == EPrecondType::Jacobi) {
      for (int li = 0; li < nFabs; ++li) {
        Real* AMREX_RESTRICT pD = dst.atLocalIdx(li).dataPtr();
        const Real* AMREX_RESTRICT pS = src.atLocalIdx(li).dataPtr();
        const Real* AMREX_RESTRICT pInv = m_invDiagMF.atLocalIdx(li).dataPtr();
        const Long n = dst.atLocalIdx(li).size();
        for (Long i = 0; i < n; ++i) {
          pD[i] = scaleFactor * pInv[i] * pS[i];
        }
      }
    } else {
      for (int li = 0; li < nFabs; ++li) {
        Real* AMREX_RESTRICT d0 = dst.atLocalIdx(li).dataPtr(0);
        Real* AMREX_RESTRICT d1 = dst.atLocalIdx(li).dataPtr(1);
        Real* AMREX_RESTRICT d2 = dst.atLocalIdx(li).dataPtr(2);
        const Real* AMREX_RESTRICT s0 = src.atLocalIdx(li).dataPtr(0);
        const Real* AMREX_RESTRICT s1 = src.atLocalIdx(li).dataPtr(1);
        const Real* AMREX_RESTRICT s2 = src.atLocalIdx(li).dataPtr(2);
        const Real* AMREX_RESTRICT inv00 =
            m_invDiagMF.atLocalIdx(li).dataPtr(0);
        const Real* AMREX_RESTRICT inv01 =
            m_invDiagMF.atLocalIdx(li).dataPtr(1);
        const Real* AMREX_RESTRICT inv02 =
            m_invDiagMF.atLocalIdx(li).dataPtr(2);
        const Real* AMREX_RESTRICT inv10 =
            m_invDiagMF.atLocalIdx(li).dataPtr(3);
        const Real* AMREX_RESTRICT inv11 =
            m_invDiagMF.atLocalIdx(li).dataPtr(4);
        const Real* AMREX_RESTRICT inv12 =
            m_invDiagMF.atLocalIdx(li).dataPtr(5);
        const Real* AMREX_RESTRICT inv20 =
            m_invDiagMF.atLocalIdx(li).dataPtr(6);
        const Real* AMREX_RESTRICT inv21 =
            m_invDiagMF.atLocalIdx(li).dataPtr(7);
        const Real* AMREX_RESTRICT inv22 =
            m_invDiagMF.atLocalIdx(li).dataPtr(8);
        const Long nPts = dst.atLocalIdx(li).box().numPts();
        for (Long i = 0; i < nPts; ++i) {
          const Real sx = s0[i];
          const Real sy = s1[i];
          const Real sz = s2[i];
          d0[i] = scaleFactor * (inv00[i] * sx + inv01[i] * sy + inv02[i] * sz);
          d1[i] = scaleFactor * (inv10[i] * sx + inv11[i] * sy + inv12[i] * sz);
          d2[i] = scaleFactor * (inv20[i] * sx + inv21[i] * sy + inv22[i] * sz);
        }
      }
    }
  }

  if (m_pic->is_body_conducting()) {
    m_pic->project_body_E(dst, m_iLev);
  }
}

void AmrexLinearSolver::precond(V& lhs, V const& rhs) {
  if (m_precondType == EPrecondType::None) {
    assign(lhs, rhs);
    return;
  }

  if (m_precondType == EPrecondType::Jacobi ||
      m_precondType == EPrecondType::BlockJacobi || m_precondIters <= 1) {
    apply_point_precond(lhs, rhs, 1.0);
    return;
  }

  // Multi-step weighted block-Jacobi smoother:
  //   z^(1) = omega * D^-1 * rhs
  //   z^(m+1) = z^(m) + omega * D^-1 * (rhs - A * z^(m))
  apply_point_precond(lhs, rhs, m_smootherWeight);

  const Real omega = m_smootherWeight;
  for (int iter = 1; iter < m_precondIters; ++iter) {
    apply_linear_matvec(m_smoothAx, lhs);
    linComb(m_smoothRes, 1.0, rhs, -1.0, m_smoothAx);

    if constexpr (fleksUseGpu) {
      for (MFIter mfi(lhs, doTiling); mfi.isValid(); ++mfi) {
        const Box& bx = mfi.tilebox();
        const Array4<Real>& d = lhs[mfi].array();
        const Array4<Real const>& r = m_smoothRes[mfi].const_array();
        const Array4<Real const>& inv = m_invDiagMF[mfi].const_array();
        ParallelFor(bx, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
          const Real rx = r(i, j, k, 0);
          const Real ry = r(i, j, k, 1);
          const Real rz = r(i, j, k, 2);
          d(i, j, k, 0) +=
              omega * (inv(i, j, k, 0) * rx + inv(i, j, k, 1) * ry +
                       inv(i, j, k, 2) * rz);
          d(i, j, k, 1) +=
              omega * (inv(i, j, k, 3) * rx + inv(i, j, k, 4) * ry +
                       inv(i, j, k, 5) * rz);
          d(i, j, k, 2) +=
              omega * (inv(i, j, k, 6) * rx + inv(i, j, k, 7) * ry +
                       inv(i, j, k, 8) * rz);
        });
      }
    } else {
      const int nFabs = lhs.local_size();
      for (int li = 0; li < nFabs; ++li) {
        Real* AMREX_RESTRICT d0 = lhs.atLocalIdx(li).dataPtr(0);
        Real* AMREX_RESTRICT d1 = lhs.atLocalIdx(li).dataPtr(1);
        Real* AMREX_RESTRICT d2 = lhs.atLocalIdx(li).dataPtr(2);
        const Real* AMREX_RESTRICT r0 = m_smoothRes.atLocalIdx(li).dataPtr(0);
        const Real* AMREX_RESTRICT r1 = m_smoothRes.atLocalIdx(li).dataPtr(1);
        const Real* AMREX_RESTRICT r2 = m_smoothRes.atLocalIdx(li).dataPtr(2);
        const Real* AMREX_RESTRICT inv00 =
            m_invDiagMF.atLocalIdx(li).dataPtr(0);
        const Real* AMREX_RESTRICT inv01 =
            m_invDiagMF.atLocalIdx(li).dataPtr(1);
        const Real* AMREX_RESTRICT inv02 =
            m_invDiagMF.atLocalIdx(li).dataPtr(2);
        const Real* AMREX_RESTRICT inv10 =
            m_invDiagMF.atLocalIdx(li).dataPtr(3);
        const Real* AMREX_RESTRICT inv11 =
            m_invDiagMF.atLocalIdx(li).dataPtr(4);
        const Real* AMREX_RESTRICT inv12 =
            m_invDiagMF.atLocalIdx(li).dataPtr(5);
        const Real* AMREX_RESTRICT inv20 =
            m_invDiagMF.atLocalIdx(li).dataPtr(6);
        const Real* AMREX_RESTRICT inv21 =
            m_invDiagMF.atLocalIdx(li).dataPtr(7);
        const Real* AMREX_RESTRICT inv22 =
            m_invDiagMF.atLocalIdx(li).dataPtr(8);
        const Long nPts = lhs.atLocalIdx(li).box().numPts();
        for (Long i = 0; i < nPts; ++i) {
          const Real rx = r0[i];
          const Real ry = r1[i];
          const Real rz = r2[i];
          d0[i] += omega * (inv00[i] * rx + inv01[i] * ry + inv02[i] * rz);
          d1[i] += omega * (inv10[i] * rx + inv11[i] * ry + inv12[i] * rz);
          d2[i] += omega * (inv20[i] * rx + inv21[i] * ry + inv22[i] * rz);
        }
      }
    }

    if (m_pic->is_body_conducting()) {
      m_pic->project_body_E(lhs, m_iLev);
    }
  }
}

//==========================================================
// Composite (all levels) solver for #FIELDSOLVER implicit1
//==========================================================
void AmrexCompositeSolver::define(Pic* pic, EPrecondType precondType,
                                  int precondIters, Real smootherWeight,
                                  FieldSolverMode mode) {
  m_pic = pic;
  m_nLev = pic->n_lev();
  m_precondIters = std::max(1, precondIters);
  m_smootherWeight = smootherWeight;
  m_mode = mode;

  if (precondType == EPrecondType::Auto) {
    // Same rule as for the level solver.
    if (m_mode == FieldSolverMode::NewtonKrylov || m_lastIters < 5) {
      m_precondType = EPrecondType::None;
    } else {
      m_precondType = EPrecondType::BlockJacobi;
    }
  } else {
    m_precondType = precondType;
  }

  if (m_precondType != EPrecondType::None) {
    // The diagonal of each level is the one of the level solver. It does not
    // contain the contribution folded from the finer level to the nodes of
    // the level interface.
    if (static_cast<int>(m_levSolver.size()) < m_nLev)
      m_levSolver.resize(m_nLev);
    for (int iLev = 0; iLev < m_nLev; iLev++) {
      if (!m_levSolver[iLev])
        m_levSolver[iLev] = std::make_unique<AmrexLinearSolver>(pic, iLev);
      m_levSolver[iLev]->define(pic, iLev, m_precondType, 1, smootherWeight,
                                FieldSolverMode::GMRES);
    }
    if (m_precondType == EPrecondType::Smoother && m_precondIters > 1) {
      // The damped iteration needs a diagonal that bounds the operator. The
      // level diagonal does not at the level interface, and GMRES stalls.
      if (m_nLev > 1)
        Abort("Error: #EFIELDSOLVER precondType smoother with nPrecondIter > 1 "
              "is not available for #FIELDSOLVER implicit1 on a refined "
              "grid. Use none, jacobi or blockjacobi.");
      m_smoothAx = makeVecRHS();
      m_smoothRes = makeVecRHS();
    }
  }

  // define() releases the Krylov vectors, so they are allocated again for
  // the current grid.
  m_gmres.define(*this);
}

void AmrexCompositeSolver::set_newton_base(V const& base, V const& baseMatvec) {
  m_nkBase = makeVecRHS();
  m_nkBaseMatvec = makeVecRHS();
  assign(m_nkBase, base);
  assign(m_nkBaseMatvec, baseMatvec);
  m_nkNormBase = norm2(m_nkBase);
}

void AmrexCompositeSolver::solve(V& sol, V const& rhs, Real tolRel, Real tolAbs,
                                 int maxIters, int restartLen, int verbose,
                                 int& outIters, Real& outResNorm) {
  m_gmres.setRestartLength(std::min(restartLen, maxIters));
  m_gmres.setMaxIters(maxIters);
  m_gmres.setVerbose(verbose);
  m_gmres.solve(sol, rhs, tolRel, tolAbs);
  outIters = m_gmres.getNumIters();
  outResNorm = m_gmres.getResidualNorm();
  m_lastIters = outIters;
}

void AmrexCompositeSolver::apply(V& Ax, V const& x) {
  if (m_mode == FieldSolverMode::NewtonKrylov) {
    const Real normDir = norm2(x);
    const Real eps =
        fleks_jfnk::finite_difference_epsilon(m_nkNormBase, normDir);
    if (eps == 0.0) {
      setToZero(Ax);
      return;
    }
    // Ax holds the perturbed state first. Subtract before scaling, see
    // AmrexLinearSolver::apply.
    linComb(Ax, 1.0, m_nkBase, eps, x);
    m_pic->composite_matvec(Ax, Ax, false);
    increment(Ax, m_nkBaseMatvec, Real(-1.0));
    scale(Ax, Real(1.0) / eps);
  } else {
    m_pic->composite_matvec(x, Ax, true);
  }
}

void AmrexCompositeSolver::apply_point_precond(V& dst, V const& src,
                                               Real scaleFactor) {
  for (int iLev = 0; iLev < m_nLev; iLev++)
    m_levSolver[iLev]->apply_point_precond(dst[iLev], src[iLev], scaleFactor);
  // The level diagonal is not zero on the nodes that are not unknowns.
  m_pic->composite_mask(dst);
}

void AmrexCompositeSolver::precond(V& lhs, V const& rhs) {
  if (m_precondType == EPrecondType::None) {
    assign(lhs, rhs);
    return;
  }

  if (m_precondType != EPrecondType::Smoother || m_precondIters <= 1) {
    apply_point_precond(lhs, rhs, 1.0);
    return;
  }

  // Weighted block-Jacobi smoother with the composite operator:
  //   z^(1) = omega * D^-1 * rhs
  //   z^(m+1) = z^(m) + omega * D^-1 * (rhs - A * z^(m))
  apply_point_precond(lhs, rhs, m_smootherWeight);
  for (int iter = 1; iter < m_precondIters; ++iter) {
    m_pic->composite_matvec(lhs, m_smoothAx, true);
    linComb(m_smoothRes, 1.0, rhs, -1.0, m_smoothAx);
    apply_point_precond(m_smoothAx, m_smoothRes, m_smootherWeight);
    increment(lhs, m_smoothAx, 1.0);
  }
}

Vector<MultiFab> AmrexCompositeSolver::makeVecRHS() {
  V v(m_nLev);
  for (int iLev = 0; iLev < m_nLev; iLev++) {
    v[iLev].define(m_pic->node_box_array(iLev), m_pic->DistributionMap(iLev), 3,
                   0);
    v[iLev].setVal(0.0);
  }
  return v;
}

Vector<MultiFab> AmrexCompositeSolver::makeVecLHS() { return makeVecRHS(); }

void AmrexCompositeSolver::assign(V& lhs, V const& rhs) {
  for (int iLev = 0; iLev < m_nLev; iLev++)
    MultiFab::Copy(lhs[iLev], rhs[iLev], 0, 0, 3, 0);
}

Real AmrexCompositeSolver::dotProduct(V const& v1, V const& v2) {
  // One reduction for all levels.
  Real sm = 0.0;
  for (int iLev = 0; iLev < m_nLev; iLev++)
    sm += MultiFab::Dot(v1[iLev], 0, v2[iLev], 0, 3, 0, true);
  ParallelAllReduce::Sum(sm, ParallelContext::CommunicatorSub());
  return sm;
}

void AmrexCompositeSolver::increment(V& lhs, V const& rhs, RT a) {
  for (int iLev = 0; iLev < m_nLev; iLev++)
    MultiFab::Saxpy(lhs[iLev], a, rhs[iLev], 0, 0, 3, 0);
}

void AmrexCompositeSolver::linComb(V& lhs, RT a, V const& rhs_a, RT b,
                                   V const& rhs_b) {
  for (int iLev = 0; iLev < m_nLev; iLev++)
    MultiFab::LinComb(lhs[iLev], a, rhs_a[iLev], 0, b, rhs_b[iLev], 0, 0, 3, 0);
}

Real AmrexCompositeSolver::norm2(V const& v) {
  return std::sqrt(dotProduct(v, v));
}

void AmrexCompositeSolver::scale(V& v, RT fac) {
  for (int iLev = 0; iLev < m_nLev; iLev++)
    v[iLev].mult(fac, 0, 3, 0);
}

void AmrexCompositeSolver::setToZero(V& v) {
  for (int iLev = 0; iLev < m_nLev; iLev++)
    v[iLev].setVal(0.0);
}

void AmrexDivESolver::ensure_mask() {
  const BoxArray& ba = m_pic->boxArray(m_iLev);
  const DistributionMapping& dm = m_pic->DistributionMap(m_iLev);
  if (m_dotMask.empty() || m_dotMask.boxArray() != ba ||
      m_dotMask.DistributionMap() != dm) {
    m_dotMask.define(ba, dm, 1, 0);
  }

  // Refresh the mask contents even when m_iLev keeps the same BoxArray/DM,
  // because dynamic regridding on m_iLev + 1 updates bit::is_refined here.
  m_dotMask.setVal(1);

  if (m_pic->finestLevel() > 0) {
    skip_cells_divE_correction(m_dotMask, m_pic->cell_status(m_iLev), m_iLev,
                               m_pic->bcField.has(FieldBC::coupled));
  }
  if (m_pic->use_body() && !m_pic->is_body_insulating()) {
    mask_body(m_dotMask, m_pic->cell_status(m_iLev));
  }
}

void AmrexDivESolver::mask_inactive_cells(MultiFab& mf) const {
  if constexpr (fleksUseGpu) {
    for (MFIter mfi(mf, doTiling); mfi.isValid(); ++mfi) {
      const Box& bx = mfi.tilebox();
      const Array4<Real>& arr = mf[mfi].array();
      const Array4<int const>& msk = m_dotMask[mfi].const_array();
      ParallelFor(bx, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
        arr(i, j, k, 0) *= static_cast<Real>(msk(i, j, k));
      });
    }
  } else {
    const int nFabs = mf.local_size();
    for (int li = 0; li < nFabs; ++li) {
      Real* AMREX_RESTRICT p = mf.atLocalIdx(li).dataPtr();
      const int* AMREX_RESTRICT pM = m_dotMask.atLocalIdx(li).dataPtr();
      const Long nPts = mf.atLocalIdx(li).box().numPts();
#pragma omp simd
      for (Long i = 0; i < nPts; ++i) {
        p[i] *= static_cast<Real>(pM[i]);
      }
    }
  }
}

void AmrexDivESolver::define(Pic* pic, int iLev, EPrecondType precondType) {
  m_pic = pic;
  m_iLev = iLev;

  if (precondType == EPrecondType::Auto) {
    m_precondType =
        (m_lastIters < 5) ? EPrecondType::None : EPrecondType::Jacobi;
  } else {
    m_precondType = precondType;
  }

  ensure_mask();

  if (m_precondType == EPrecondType::Jacobi) {
    m_pic->build_divE_preconditioner(m_invDiagMF, m_dotMask, m_iLev);
  }

  if (!m_gmresDefined) {
    m_gmres.define(*this);
    m_gmresDefined = true;
  }
}

void AmrexDivESolver::solve(MultiFab& sol, const MultiFab& rhs, Real tolRel,
                            Real tolAbs, int maxIters, int restartLen,
                            int verbose, int& outIters, Real& outResNorm) {
  const BoxArray& ba = m_pic->boxArray(m_iLev);
  const DistributionMapping& dm = m_pic->DistributionMap(m_iLev);
  if (m_sol0.empty() || m_sol0.boxArray() != ba ||
      m_sol0.DistributionMap() != dm) {
    m_sol0.define(ba, dm, 1, 0);
    m_rhs0.define(ba, dm, 1, 0);
  }
  setToZero(m_sol0);
  MultiFab::Copy(m_rhs0, rhs, 0, 0, 1, 0);
  mask_inactive_cells(m_rhs0);

  m_gmres.setRestartLength(std::min(restartLen, maxIters));
  m_gmres.setMaxIters(maxIters);
  m_gmres.setVerbose(verbose);
  m_gmres.solve(m_sol0, m_rhs0, tolRel, tolAbs);
  outIters = m_gmres.getNumIters();
  outResNorm = m_gmres.getResidualNorm();
  m_lastIters = outIters;

  sol.setVal(0.0);
  MultiFab::Copy(sol, m_sol0, 0, 0, 1, 0);
}

void AmrexDivESolver::apply(V& Ax, V const& x) {
  m_pic->divE_accurate_matvec(x, Ax, m_iLev);
  mask_inactive_cells(Ax);
}

MultiFab AmrexDivESolver::makeVecRHS() {
  MultiFab mf(m_pic->boxArray(m_iLev), m_pic->DistributionMap(m_iLev), 1, 0);
  setToZero(mf);
  return mf;
}

MultiFab AmrexDivESolver::makeVecLHS() {
  MultiFab mf(m_pic->boxArray(m_iLev), m_pic->DistributionMap(m_iLev), 1, 0);
  setToZero(mf);
  return mf;
}

void AmrexDivESolver::precond(V& lhs, V const& rhs) {
  if (m_precondType == EPrecondType::None) {
    assign(lhs, rhs);
    return;
  }

  if constexpr (fleksUseGpu) {
    for (MFIter mfi(lhs, doTiling); mfi.isValid(); ++mfi) {
      const Box& bx = mfi.tilebox();
      const Array4<Real>& d = lhs[mfi].array();
      const Array4<Real const>& s = rhs[mfi].const_array();
      const Array4<Real const>& inv = m_invDiagMF[mfi].const_array();
      ParallelFor(bx, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
        d(i, j, k, 0) = inv(i, j, k, 0) * s(i, j, k, 0);
      });
    }
  } else {
    const int nFabs = lhs.local_size();
    for (int li = 0; li < nFabs; ++li) {
      Real* AMREX_RESTRICT pD = lhs.atLocalIdx(li).dataPtr();
      const Real* AMREX_RESTRICT pS = rhs.atLocalIdx(li).dataPtr();
      const Real* AMREX_RESTRICT pInv = m_invDiagMF.atLocalIdx(li).dataPtr();
      const Long n = lhs.atLocalIdx(li).size();
#pragma omp simd
      for (Long i = 0; i < n; ++i) {
        pD[i] = pInv[i] * pS[i];
      }
    }
  }
}

//==========================================================
// Composite (all levels) solver for single-solve div(E) cleaning
// (#DIVE with useSingleSolve=T)
//==========================================================
void AmrexCompositeDivESolver::define(Pic* pic, EPrecondType precondType) {
  m_pic = pic;
  const int nLev = pic->n_lev();
  const bool nLevChanged = (m_nLev != nLev);
  m_nLev = nLev;

  if (precondType == EPrecondType::Auto) {
    // Enable Jacobi immediately on multi-level AMR where dx^-2 scaling spans
    // orders of magnitude across levels.
    m_precondType = (nLev > 1 || m_lastIters >= 5) ? EPrecondType::Jacobi
                                                   : EPrecondType::None;
  } else {
    m_precondType = precondType;
  }

  if (m_precondType != EPrecondType::None) {
    m_invDiag.resize(nLev);
    for (int iLev = 0; iLev < nLev; ++iLev) {
      const BoxArray& ba = m_pic->boxArray(iLev);
      const DistributionMapping& dm = m_pic->DistributionMap(iLev);
      if (m_invDiag[iLev].empty() || m_invDiag[iLev].boxArray() != ba ||
          m_invDiag[iLev].DistributionMap() != dm) {
        m_invDiag[iLev].define(ba, dm, 1, 0);
      }

      const iMultiFab& mask = m_pic->diveMask[iLev];
      const MultiFab& diag = m_pic->diveDiag[iLev];
      if constexpr (fleksUseGpu) {
        for (MFIter mfi(m_invDiag[iLev], doTiling); mfi.isValid(); ++mfi) {
          const Box& bx = mfi.tilebox();
          const Array4<Real>& inv = m_invDiag[iLev][mfi].array();
          const Array4<Real const>& d = diag[mfi].const_array();
          const Array4<int const>& m = mask[mfi].const_array();
          ParallelFor(bx, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
            const Real dv = d(i, j, k, 0);
            inv(i, j, k, 0) =
                (m(i, j, k) && dv > Real(0.0)) ? Real(1.0) / dv : Real(0.0);
          });
        }
      } else {
        const int nFabs = m_invDiag[iLev].local_size();
        for (int li = 0; li < nFabs; ++li) {
          Real* AMREX_RESTRICT pInv = m_invDiag[iLev].atLocalIdx(li).dataPtr();
          const Real* AMREX_RESTRICT pD = diag.atLocalIdx(li).dataPtr();
          const int* AMREX_RESTRICT pM = mask.atLocalIdx(li).dataPtr();
          const Long n = m_invDiag[iLev].atLocalIdx(li).box().numPts();
#pragma omp simd
          for (Long i = 0; i < n; ++i) {
            pInv[i] =
                (pM[i] && pD[i] > Real(0.0)) ? Real(1.0) / pD[i] : Real(0.0);
          }
        }
      }
    }
  }

  if (!m_gmresDefined || nLevChanged) {
    m_gmres.define(*this);
    m_gmresDefined = true;
  }
}

void AmrexCompositeDivESolver::mask_inactive_cells(V& mf) const {
  for (int iLev = 0; iLev < m_nLev; ++iLev) {
    const iMultiFab& mask = m_pic->diveMask[iLev];
    if constexpr (fleksUseGpu) {
      for (MFIter mfi(mf[iLev], doTiling); mfi.isValid(); ++mfi) {
        const Box& bx = mfi.tilebox();
        const Array4<Real>& arr = mf[iLev][mfi].array();
        const Array4<int const>& msk = mask[mfi].const_array();
        ParallelFor(bx, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
          arr(i, j, k, 0) *= static_cast<Real>(msk(i, j, k));
        });
      }
    } else {
      const int nFabs = mf[iLev].local_size();
      for (int li = 0; li < nFabs; ++li) {
        Real* AMREX_RESTRICT p = mf[iLev].atLocalIdx(li).dataPtr();
        const int* AMREX_RESTRICT pM = mask.atLocalIdx(li).dataPtr();
        const Long n = mf[iLev].atLocalIdx(li).box().numPts();
#pragma omp simd
        for (Long i = 0; i < n; ++i) {
          p[i] *= static_cast<Real>(pM[i]);
        }
      }
    }
  }
}

void AmrexCompositeDivESolver::solve(V& sol, V const& rhs, Real tolRel,
                                     Real tolAbs, int maxIters, int restartLen,
                                     int verbose, int& outIters,
                                     Real& outResNorm) {
  setToZero(sol);
  m_gmres.setRestartLength(std::min(restartLen, maxIters));
  m_gmres.setMaxIters(maxIters);
  m_gmres.setVerbose(verbose);
  m_gmres.solve(sol, rhs, tolRel, tolAbs);
  outIters = m_gmres.getNumIters();
  outResNorm = m_gmres.getResidualNorm();
  m_lastIters = outIters;
}

void AmrexCompositeDivESolver::apply(V& Ax, V const& x) {
  m_pic->single_solve_divE_matvec(x, Ax);
  mask_inactive_cells(Ax);
}

void AmrexCompositeDivESolver::precond(V& lhs, V const& rhs) {
  if (m_precondType == EPrecondType::None) {
    assign(lhs, rhs);
    return;
  }

  for (int iLev = 0; iLev < m_nLev; ++iLev) {
    if constexpr (fleksUseGpu) {
      for (MFIter mfi(lhs[iLev], doTiling); mfi.isValid(); ++mfi) {
        const Box& bx = mfi.tilebox();
        const Array4<Real>& d = lhs[iLev][mfi].array();
        const Array4<Real const>& s = rhs[iLev][mfi].const_array();
        const Array4<Real const>& inv = m_invDiag[iLev][mfi].const_array();
        ParallelFor(bx, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
          d(i, j, k, 0) = inv(i, j, k, 0) * s(i, j, k, 0);
        });
      }
    } else {
      const int nFabs = lhs[iLev].local_size();
      for (int li = 0; li < nFabs; ++li) {
        Real* AMREX_RESTRICT pD = lhs[iLev].atLocalIdx(li).dataPtr();
        const Real* AMREX_RESTRICT pS = rhs[iLev].atLocalIdx(li).dataPtr();
        const Real* AMREX_RESTRICT pInv =
            m_invDiag[iLev].atLocalIdx(li).dataPtr();
        const Long n = lhs[iLev].atLocalIdx(li).size();
#pragma omp simd
        for (Long i = 0; i < n; ++i) {
          pD[i] = pInv[i] * pS[i];
        }
      }
    }
  }
}

Vector<MultiFab> AmrexCompositeDivESolver::makeVecRHS() {
  V v(m_nLev);
  for (int iLev = 0; iLev < m_nLev; ++iLev) {
    v[iLev].define(m_pic->boxArray(iLev), m_pic->DistributionMap(iLev), 1, 0);
    v[iLev].setVal(0.0);
  }
  return v;
}

Vector<MultiFab> AmrexCompositeDivESolver::makeVecLHS() { return makeVecRHS(); }

void AmrexCompositeDivESolver::assign(V& lhs, V const& rhs) {
  for (int iLev = 0; iLev < m_nLev; ++iLev)
    MultiFab::Copy(lhs[iLev], rhs[iLev], 0, 0, 1, 0);
}

Real AmrexCompositeDivESolver::dotProduct(V const& v1, V const& v2) {
  Real sm = 0.0;
  for (int iLev = 0; iLev < m_nLev; ++iLev)
    sm += MultiFab::Dot(v1[iLev], 0, v2[iLev], 0, 1, 0, true);
  ParallelAllReduce::Sum(sm, ParallelContext::CommunicatorSub());
  return sm;
}

void AmrexCompositeDivESolver::increment(V& lhs, V const& rhs, RT a) {
  for (int iLev = 0; iLev < m_nLev; ++iLev)
    MultiFab::Saxpy(lhs[iLev], a, rhs[iLev], 0, 0, 1, 0);
}

void AmrexCompositeDivESolver::linComb(V& lhs, RT a, V const& rhs_a, RT b,
                                       V const& rhs_b) {
  for (int iLev = 0; iLev < m_nLev; ++iLev)
    MultiFab::LinComb(lhs[iLev], a, rhs_a[iLev], 0, b, rhs_b[iLev], 0, 0, 1, 0);
}

Real AmrexCompositeDivESolver::norm2(V const& v) {
  return std::sqrt(dotProduct(v, v));
}

void AmrexCompositeDivESolver::scale(V& v, RT fac) {
  for (int iLev = 0; iLev < m_nLev; ++iLev)
    v[iLev].mult(fac, 0, 1, 0);
}

void AmrexCompositeDivESolver::setToZero(V& v) {
  for (int iLev = 0; iLev < m_nLev; ++iLev)
    v[iLev].setVal(0.0);
}

} // namespace amrex
