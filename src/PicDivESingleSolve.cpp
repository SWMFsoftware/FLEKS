// Single-solve div(E) correction for AMR (#DIVE with useSingleSolve): one
// solve for the potential phi on all levels instead of one solve per level.
//
// The unknowns are the cell centres of the leaf cells (cells not covered by a
// finer level). Every particle deposits its charge and the div(E) mass matrix
// on the cell centres of its own level only, and is displaced with the
// gradient of phi interpolated from the cell centres of its own level. The
// values of phi on the other cells that a particle can reach are defined from
// the unknowns by the extension T = P R:
//  R: a covered coarse cell is the average of its children;
//  P: a fine ghost cell outside the level is the linear interpolation of the
//     coarse cell centres around it.
// The charge and the matrix are folded onto the leaf cells with T^T: the fine
// ghost cells are added to the coarse cells with the interpolation weights,
// and the covered coarse cells are distributed onto their children in equal
// parts. Then
//  - the matrix T^T A T is symmetric (A is the mass matrix of the levels);
//  - the total charge on the leaf cells is the total charge of the particles,
//    because T keeps a constant;
//  - the change of the folded charge by the displacement of the particles is
//    the matrix times phi, also at a resolution change, so no particle has to
//    be left out next to a refined cell.
//
// The loops of this file run on the host (amrex::Loop).

#include <cmath>
#include <iomanip>
#include <vector>

#include <AMReX_MultiFabUtil.H>

#include "GridUtility.h"
#include "LinearSolver.h"
#include "Pic.h"
#include "Timer.h"

using namespace amrex;

namespace {
// Coarse cells around the centre of the fine cell i for the refinement ratio
// r: the lower coarse cell ic and the weight w1 of the cell ic + 1.
AMREX_FORCE_INLINE void coarse_cell_parent(int i, int r, int& ic, Real& w1) {
  const Real x = (i + 0.5) / r - 0.5;
  ic = static_cast<int>(std::floor(x));
  w1 = x - ic;
}

// A ghost cell outside the level but inside the domain.
AMREX_FORCE_INLINE bool is_outer_ghost(int status) {
  return bit::is_lev_boundary(status) && !bit::is_domain_boundary(status);
}

#if AMREX_SPACEDIM > 2
constexpr int nK = 1;
#else
constexpr int nK = 0;
#endif

// Weights of the (up to) 8 coarse cells for the fine cell (i, j, k).
struct CoarseStencil {
  int ic, jc, kc;
  Real w[2][2][2];
};

AMREX_FORCE_INLINE CoarseStencil coarse_stencil(int i, int j, int k,
                                                const IntVect& ratio) {
  CoarseStencil s;
  Real wx, wy, wz = 0;
  coarse_cell_parent(i, ratio[0], s.ic, wx);
  coarse_cell_parent(j, ratio[1], s.jc, wy);
  s.kc = k;
#if AMREX_SPACEDIM > 2
  coarse_cell_parent(k, ratio[2], s.kc, wz);
#endif
  for (int dk = 0; dk <= 1; dk++)
    for (int dj = 0; dj <= 1; dj++)
      for (int di = 0; di <= 1; di++)
        s.w[di][dj][dk] = (di == 0 ? 1 - wx : wx) * (dj == 0 ? 1 - wy : wy) *
                          (dk == 0 ? 1 - wz : wz);
  return s;
}
} // namespace

//==========================================================
// The extension T: fills the covered coarse cells (average of the children,
// finest level first) and then the ghost cells (coarsest level first).
void Pic::dive_extend(Vector<MultiFab>& mf) {
  for (int iLev = finestLevel(); iLev > 0; iLev--)
    average_down(mf[iLev], mf[iLev - 1], 0, 1, refRatio(iLev - 1));

  for (int iLev = 0; iLev < n_lev(); iLev++) {
    mf[iLev].FillBoundary(Geom(iLev).periodicity());
    if (iLev == 0)
      continue;

    const IntVect ratio = refRatio(iLev - 1);
    BoxArray bac = mf[iLev].boxArray();
    bac.coarsen(ratio);
    MultiFab ctmp(bac, mf[iLev].DistributionMap(), 1, 2);
    ctmp.setVal(0.0);
    ctmp.ParallelCopy(mf[iLev - 1], 0, 0, 1, IntVect(0), IntVect(2),
                      Geom(iLev - 1).periodicity());

    for (MFIter mfi(mf[iLev]); mfi.isValid(); ++mfi) {
      const Box box = amrex::grow(mfi.validbox(), 1);
      const Array4<Real>& fine = mf[iLev][mfi].array();
      const Array4<Real const>& crse = ctmp[mfi].array();
      const auto& status = cell_status(iLev)[mfi].array();
      amrex::Loop(box, [&](int i, int j, int k) {
        if (!is_outer_ghost(status(i, j, k)))
          return;
        const CoarseStencil s = coarse_stencil(i, j, k, ratio);
        Real val = 0;
        for (int dk = 0; dk <= nK; dk++)
          for (int dj = 0; dj <= 1; dj++)
            for (int di = 0; di <= 1; di++)
              val += s.w[di][dj][dk] * crse(s.ic + di, s.jc + dj, s.kc + dk);
        fine(i, j, k) = val;
      });
    }
  }
}

//==========================================================
// The transpose T^T for extensive quantities (charge): the fine ghost cells
// outside the level are added to the coarse cells (finest level first), then
// the covered coarse cells are distributed onto their children (coarsest
// level first). The folded cells are set to zero.
void Pic::dive_fold(Vector<MultiFab>& mf) {
  for (int iLev = finestLevel(); iLev > 0; iLev--) {
    const IntVect ratio = refRatio(iLev - 1);
    BoxArray bac = mf[iLev].boxArray();
    bac.coarsen(ratio);
    MultiFab ctmp(bac, mf[iLev].DistributionMap(), 1, 2);
    ctmp.setVal(0.0);

    for (MFIter mfi(mf[iLev]); mfi.isValid(); ++mfi) {
      const Box box = amrex::grow(mfi.validbox(), 1);
      const Array4<Real>& fine = mf[iLev][mfi].array();
      const Array4<Real>& crse = ctmp[mfi].array();
      const auto& status = cell_status(iLev)[mfi].array();
      amrex::Loop(box, [&](int i, int j, int k) {
        if (!is_outer_ghost(status(i, j, k)))
          return;
        const CoarseStencil s = coarse_stencil(i, j, k, ratio);
        const Real val = fine(i, j, k);
        fine(i, j, k) = 0;
        for (int dk = 0; dk <= nK; dk++)
          for (int dj = 0; dj <= 1; dj++)
            for (int di = 0; di <= 1; di++)
              crse(s.ic + di, s.jc + dj, s.kc + dk) += s.w[di][dj][dk] * val;
      });
    }
    // Every box holds its own share of a ghost cell, so all are added.
    mf[iLev - 1].ParallelAdd(ctmp, 0, 0, 1, IntVect(2), IntVect(0),
                             Geom(iLev - 1).periodicity());
  }

  for (int iLev = 0; iLev < finestLevel(); iLev++) {
    const IntVect ratio = refRatio(iLev);
    Real share = 1;
    for (int iDim = 0; iDim < AMREX_SPACEDIM; iDim++)
      share /= ratio[iDim];

    BoxArray bac = mf[iLev + 1].boxArray();
    bac.coarsen(ratio);
    MultiFab ctmp(bac, mf[iLev + 1].DistributionMap(), 1, 0);
    ctmp.setVal(0.0);
    ctmp.ParallelCopy(mf[iLev], 0, 0, 1);

    for (MFIter mfi(mf[iLev + 1]); mfi.isValid(); ++mfi) {
      const Box& box = mfi.validbox();
      const Array4<Real>& fine = mf[iLev + 1][mfi].array();
      const Array4<Real const>& crse = ctmp[mfi].array();
      amrex::Loop(box, [&](int i, int j, int k) {
        const int kc =
            nK == 1 ? amrex::coarsen(k, ratio[AMREX_SPACEDIM - 1]) : k;
        fine(i, j, k) += share * crse(amrex::coarsen(i, ratio[0]),
                                      amrex::coarsen(j, ratio[1]), kc);
      });
    }

    for (MFIter mfi(mf[iLev]); mfi.isValid(); ++mfi) {
      const Box& box = mfi.validbox();
      const Array4<Real>& arr = mf[iLev][mfi].array();
      const auto& status = cell_status(iLev)[mfi].array();
      amrex::Loop(box, [&](int i, int j, int k) {
        if (bit::is_refined(status(i, j, k)))
          arr(i, j, k) = 0;
      });
    }
  }
}

//==========================================================
// The 1D vector of the unknowns -> the leaf cells of the level arrays. The
// other cells and the ghost cells are set to zero.
void Pic::dive_scatter(const double* const p, Vector<MultiFab>& mf) {
  int iCount = 0;
  for (int iLev = 0; iLev < n_lev(); iLev++) {
    mf[iLev].setVal(0.0);
    for (MFIter mfi(mf[iLev]); mfi.isValid(); ++mfi) {
      const Box& box = mfi.validbox();
      const Array4<Real>& arr = mf[iLev][mfi].array();
      const auto& status = cell_status(iLev)[mfi].array();
      const auto lo = lbound(box);
      const auto hi = ubound(box);
      for (int k = lo.z; k <= hi.z; ++k)
        for (int j = lo.y; j <= hi.y; ++j)
          for (int i = lo.x; i <= hi.x; ++i)
            if (!bit::is_refined(status(i, j, k)))
              arr(i, j, k) = p[iCount++];
    }
  }
}

//==========================================================
// Returns the number of the leaf cells on this processor; p may be nullptr.
int Pic::dive_gather(const Vector<MultiFab>& mf, double* const p) {
  int iCount = 0;
  for (int iLev = 0; iLev < n_lev(); iLev++) {
    for (MFIter mfi(mf[iLev]); mfi.isValid(); ++mfi) {
      const Box& box = mfi.validbox();
      const Array4<Real const>& arr = mf[iLev][mfi].array();
      const auto& status = cell_status(iLev)[mfi].array();
      const auto lo = lbound(box);
      const auto hi = ubound(box);
      for (int k = lo.z; k <= hi.z; ++k)
        for (int j = lo.y; j <= hi.y; ++j)
          for (int i = lo.x; i <= hi.x; ++i)
            if (!bit::is_refined(status(i, j, k))) {
              if (p != nullptr)
                p[iCount] = arr(i, j, k);
              iCount++;
            }
    }
  }
  return iCount;
}

//==========================================================
// vecOut = V^-1 T^T (4 pi)^2 V A T vecIn, where A is centerMM of the levels
// and V is the cell volume.
void Pic::single_solve_divE_matvec(const double* vecIn, double* vecOut) {
  std::string nameFunc = "Pic::single_solve_divE_matvec";
  timing_func(nameFunc);

  dive_scatter(vecIn, centerPhi);
  dive_extend(centerPhi);

  const Real factor = fourPI * fourPI;
  for (int iLev = 0; iLev < n_lev(); iLev++) {
    const Real coef = factor * get_cell_volume(iLev);
    diveWork[iLev].setVal(0.0);
    for (MFIter mfi(diveWork[iLev]); mfi.isValid(); ++mfi) {
      const Box& vbox = mfi.validbox();
      const Box gbox = amrex::grow(vbox, 1);
      const Box& fbox = centerPhi[iLev][mfi].box();
      const Array4<Real>& out = diveWork[iLev][mfi].array();
      const Array4<Real const>& phi = centerPhi[iLev][mfi].array();
      const Array4<RealCMM const>& mmArr = centerMM[iLev][mfi].array();
      const auto& status = cell_status(iLev)[mfi].array();
      amrex::Loop(gbox, [&](int i, int j, int k) {
        // The rows of the ghost cells inside the level have been added to
        // the rows of the physical cells by SumBoundary.
        if (!vbox.contains(IntVect(AMREX_D_DECL(i, j, k))) &&
            !is_outer_ghost(status(i, j, k)))
          return;
        Real sum = 0.0;
        for (int di = -1; di <= 1; ++di)
          for (int dj = -1; dj <= 1; ++dj)
            for (int dk = -nK; dk <= nK; ++dk) {
              if (!fbox.contains(IntVect(AMREX_D_DECL(i + di, j + dj, k + dk))))
                continue;
#if (AMREX_SPACEDIM == 2)
              const int gp = (di + 1) * 3 + (dj + 1);
#else
              const int gp = (di + 1) * 9 + (dj + 1) * 3 + (dk + 1);
#endif
              sum += phi(i + di, j + dj, k + dk) * mmArr(i, j, k)[gp];
            }
        out(i, j, k) = sum * coef;
      });
    }
  }

  dive_fold(diveWork);

  for (int iLev = 0; iLev < n_lev(); iLev++)
    diveWork[iLev].mult(1.0 / get_cell_volume(iLev), 0, 1, 0);
  dive_gather(diveWork, vecOut);
}

//==========================================================
// Net charge density on the leaf cells (folded with T^T), and the mass
// matrix of the levels if isBeforeCorrection is true.
void Pic::sum_to_center_single_solve(bool isBeforeCorrection) {
  std::string nameFunc = "Pic::sum_to_center";
  timing_func(nameFunc);

  const bool doNetChargeOnly = !isBeforeCorrection;

  for (int iLev = 0; iLev < n_lev(); iLev++) {
    centerNetChargeNew[iLev].setVal(0.0);
    if (!doNetChargeOnly) {
      const RealCMM mm0(0.0);
      centerMM[iLev].setVal(mm0);
    }
    for (int i = 0; i < nSpecies; ++i) {
      parts[i]->sum_to_center(centerNetChargeNew[iLev], centerMM[iLev],
                              doNetChargeOnly, iLev);
    }
    if (!doNetChargeOnly) {
      centerMM[iLev].SumBoundary(Geom(iLev).periodicity());
    }
    centerNetChargeNew[iLev].SumBoundary(Geom(iLev).periodicity());
    // Density -> charge, including the ghost cells outside the level.
    centerNetChargeNew[iLev].mult(get_cell_volume(iLev), 0, 1, 1);
  }

  dive_fold(centerNetChargeNew);

  for (int iLev = 0; iLev < n_lev(); iLev++) {
    centerNetChargeNew[iLev].mult(1.0 / get_cell_volume(iLev), 0, 1, 1);

    if (iLev == 0) {
      apply_BC(cell_status(iLev), centerNetChargeNew[iLev], 0,
               centerNetChargeNew[iLev].nComp(), &Pic::get_zero, iLev);
    }

    MultiFab::LinComb(centerNetChargeN[iLev], 1 - rhoTheta,
                      centerNetChargeOld[iLev], 0, rhoTheta,
                      centerNetChargeNew[iLev], 0, 0,
                      centerNetChargeN[iLev].nComp(), 0);

    if (!isBeforeCorrection) {
      MultiFab::Copy(centerNetChargeOld[iLev], centerNetChargeNew[iLev], 0, 0,
                     centerNetChargeOld[iLev].nComp(), 0);
    }
  }
}

//==========================================================
void Pic::single_solve_divE_correction() {
  std::string nameFunc = "Pic::divE_correction";
  timing_func(nameFunc);

  if (use_body())
    Abort("Error: #DIVE with useSingleSolve=T does not support #BODY.");

#ifdef GMRES_VERBOSE
  const bool useCompactDivELog = false;
#else
  const bool useCompactDivELog = doCompact;
#endif

  diveWork.resize(n_lev_max());
  for (int iLev = 0; iLev < n_lev(); iLev++) {
    if (diveWork[iLev].empty() || diveWork[iLev].boxArray() != boxArray(iLev) ||
        diveWork[iLev].DistributionMap() != DistributionMap(iLev)) {
      diveWork[iLev].define(boxArray(iLev), DistributionMap(iLev), 1, 1);
    }
  }

  // Every particle on a leaf cell is corrected.
  for (int i = 0; i < nSpecies; ++i)
    parts[i]->set_dive_skip_near_refinement(false);

  const int nLeaf = dive_gather(centerPhi, nullptr);
  const Real coef = 1.0 / rhoTheta;

  double resInitial = 0, resFinal = 0;
  int totalMatVec = 0;
  Long clampCounts[2] = { 0, 0 };

  for (int iIter = 0; iIter < nDivECorrection; iIter++) {
    sum_to_center_single_solve(true);

    divESolver.reset(nLeaf);
    for (int iLev = 0; iLev < n_lev(); iLev++) {
      MultiFab::LinComb(diveWork[iLev], coef, centerDivE[iLev], 0,
                        -fourPI * coef, centerNetChargeN[iLev], 0, 0, 1, 0);
    }
    dive_gather(diveWork, divESolver.rhs);

    if (doReport && !useCompactDivELog)
      Print() << "\n-----" << printPrefix
              << " single-solve div(E) correction at iter " << iIter
              << "----------" << std::endl;

    BL_PROFILE_VAR("Pic::phi_iterate", solve);
    divESolver.solve(iLevComposite_, doReport && !useCompactDivELog);
    BL_PROFILE_VAR_STOP(solve);

    if (iIter == 0)
      resInitial = divESolver.get_initial_residual();
    resFinal =
        divESolver.get_initial_residual() * divESolver.get_achieved_error();
    totalMatVec += divESolver.get_actual_nIter();

    dive_scatter(divESolver.xLeft, centerPhi);
    dive_extend(centerPhi);

    for (int iLev = 0; iLev < n_lev(); iLev++) {
      for (int i = 0; i < nSpecies; ++i) {
        if (iIter == 0) {
          parts[i]->divE_correct_position(centerPhi, iLev, &clampCounts[0],
                                          &clampCounts[1]);
        } else {
          parts[i]->divE_correct_position(centerPhi, iLev);
        }
      }
    }
    for (int i = 0; i < nSpecies; ++i) {
      parts[i]->redistribute_particles();
    }
  }

  ParallelDescriptor::ReduceLongSum(clampCounts, 2);
  lastDivEClampFrac = (clampCounts[1] > 0)
                          ? static_cast<Real>(clampCounts[0]) /
                                static_cast<Real>(clampCounts[1])
                          : 0.0;

  if (doReport && useCompactDivELog) {
    Print() << printPrefix << "div(E) single solve [" << nDivECorrection
            << " iters]: res " << std::setprecision(5) << resInitial << " -> "
            << resFinal << " (total " << totalMatVec << " mv)"
            << std::defaultfloat << std::setprecision(6) << std::endl;
  }

  inject_particles_for_boundary_cells();
  sum_to_center_single_solve(false);
}
