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
// The loops of this file run on the host (parallel_for_omp / OpenMP).

#include <algorithm>
#include <cmath>
#include <cstdlib>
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
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void coarse_cell_parent(int i, int r,
                                                                 int& ic,
                                                                 Real& w1) {
  const Real x = (i + 0.5) / r - 0.5;
  ic = static_cast<int>(std::floor(x));
  w1 = x - ic;
}

// A ghost cell outside the level but inside the domain.
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE bool is_outer_ghost(int status) {
  return bit::is_lev_boundary(status) && !bit::is_domain_boundary(status);
}

// Active leaf unknown before folded-diagonal vacuum masking.
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE bool is_dive_unknown(int status,
                                                              bool maskBody) {
  return !bit::is_refined(status) && !(maskBody && bit::is_body(status));
}

MultiFab& ensure_coarse_scratch(Vector<MultiFab>& cache, int nLevMax, int iLev,
                                const MultiFab& fineMF, const IntVect& ratio,
                                int nGst) {
  if (static_cast<int>(cache.size()) < nLevMax)
    cache.resize(nLevMax);
  if (cache[iLev].empty() ||
      cache[iLev].DistributionMap() != fineMF.DistributionMap() ||
      cache[iLev].nGrow() != nGst ||
      cache[iLev].boxArray().size() != fineMF.boxArray().size()) {
    BoxArray bac = fineMF.boxArray();
    bac.coarsen(ratio);
    bac.uniqify();
    cache[iLev].define(bac, fineMF.DistributionMap(), 1, nGst);
  }
  return cache[iLev];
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

AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE CoarseStencil
coarse_stencil(int i, int j, int k, const IntVect& ratio) {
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
void Pic::clear_single_solve_divE_cache() {
  diveWork.clear();
  diveDiag.clear();
  diveMask.clear();
  diveExtendCrse.clear();
  diveFoldGhostCrse.clear();
  diveFoldAvgCrse.clear();
  amrexCompDivESolver.reset();
}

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
    MultiFab& ctmp = ensure_coarse_scratch(diveExtendCrse, n_lev_max(), iLev,
                                           mf[iLev], ratio, 2);
    ctmp.setVal(0.0);
    ctmp.ParallelCopy(mf[iLev - 1], 0, 0, 1, IntVect(0), IntVect(2),
                      Geom(iLev - 1).periodicity());

    for (MFIter mfi(mf[iLev]); mfi.isValid(); ++mfi) {
      const Box box = amrex::grow(mfi.validbox(), 1);
      const Array4<Real> fine = mf[iLev][mfi].array();
      const Array4<Real const> crse = ctmp[mfi].const_array();
      const Array4<int const> status = cell_status(iLev)[mfi].const_array();
      parallel_for_omp(box, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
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
    MultiFab& ctmp = ensure_coarse_scratch(diveFoldGhostCrse, n_lev_max(), iLev,
                                           mf[iLev], ratio, 2);
    ctmp.setVal(0.0);

    // Parallelize across distinct local FABs so writes to neighbor cells inside
    // each FAB's ctmp scratch remain race-free.
    const int nFabs = mf[iLev].local_size();
    const auto& idxArr = mf[iLev].IndexArray();
    parallel_for_host_items(
        nFabs,
        [&](int li) {
          const Box box = amrex::grow(mf[iLev].boxArray()[idxArr[li]], 1);
          const Array4<Real> fine = mf[iLev].atLocalIdx(li).array();
          const Array4<Real> crse = ctmp.atLocalIdx(li).array();
          const Array4<int const> status =
              cell_status(iLev).atLocalIdx(li).const_array();
          amrex::Loop(box, [&](int i, int j, int k) {
            if (!is_outer_ghost(status(i, j, k)))
              return;
            const CoarseStencil s = coarse_stencil(i, j, k, ratio);
            const Real val = fine(i, j, k);
            fine(i, j, k) = 0;
            for (int dk = 0; dk <= nK; dk++)
              for (int dj = 0; dj <= 1; dj++)
                for (int di = 0; di <= 1; di++)
                  crse(s.ic + di, s.jc + dj, s.kc + dk) +=
                      s.w[di][dj][dk] * val;
          });
        },
        true);
    // Every box holds its own share of a ghost cell, so all are added.
    mf[iLev - 1].ParallelAdd(ctmp, 0, 0, 1, IntVect(2), IntVect(0),
                             Geom(iLev - 1).periodicity());
  }

  for (int iLev = 0; iLev < finestLevel(); iLev++) {
    const IntVect ratio = refRatio(iLev);
    Real share = 1;
    for (int iDim = 0; iDim < AMREX_SPACEDIM; iDim++)
      share /= ratio[iDim];

    MultiFab& ctmp = ensure_coarse_scratch(diveFoldAvgCrse, n_lev_max(),
                                           iLev + 1, mf[iLev + 1], ratio, 0);
    ctmp.setVal(0.0);
    ctmp.ParallelCopy(mf[iLev], 0, 0, 1);

    for (MFIter mfi(mf[iLev + 1]); mfi.isValid(); ++mfi) {
      const Box& box = mfi.validbox();
      const Array4<Real> fine = mf[iLev + 1][mfi].array();
      const Array4<Real const> crse = ctmp[mfi].const_array();
      parallel_for_omp(box, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
        const int kc =
            nK == 1 ? amrex::coarsen(k, ratio[AMREX_SPACEDIM - 1]) : k;
        fine(i, j, k) += share * crse(amrex::coarsen(i, ratio[0]),
                                      amrex::coarsen(j, ratio[1]), kc);
      });
    }

    for (MFIter mfi(mf[iLev]); mfi.isValid(); ++mfi) {
      const Box& box = mfi.validbox();
      const Array4<Real> arr = mf[iLev][mfi].array();
      const Array4<int const> status = cell_status(iLev)[mfi].const_array();
      parallel_for_omp(box, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
        if (bit::is_refined(status(i, j, k)))
          arr(i, j, k) = 0;
      });
    }
  }
}

//==========================================================
// Compute a folded-diagonal estimate and active-unknown mask:
//   diveDiag = V^-1 T_0^T ((4 pi)^2 V diag(M))
// This is an estimate of the composite operator diagonal (the true
// diag(T_0^T V M T_0) also involves squared transfer weights and off-diagonal
// entries of M). Because T_0 >= 0 and M is symmetric positive semidefinite,
// diveDiag == 0 is a sufficient condition for the corresponding row and
// column of T_0^T V M T_0 to be identically zero.
void Pic::build_single_solve_divE_mask_and_diag() {
  const bool maskBody = use_body() && !is_body_insulating();
  const int nLev = n_lev();
  diveWork.resize(n_lev_max());
  diveDiag.resize(n_lev_max());
  diveMask.resize(n_lev_max());
  for (int iLev = 0; iLev < nLev; ++iLev) {
    const BoxArray& ba = boxArray(iLev);
    const DistributionMapping& dm = DistributionMap(iLev);
    if (diveWork[iLev].empty() || diveWork[iLev].boxArray() != ba ||
        diveWork[iLev].DistributionMap() != dm) {
      diveWork[iLev].define(ba, dm, 1, 1);
    }
    if (diveDiag[iLev].empty() || diveDiag[iLev].boxArray() != ba ||
        diveDiag[iLev].DistributionMap() != dm) {
      diveDiag[iLev].define(ba, dm, 1, 0);
    }
    if (diveMask[iLev].empty() || diveMask[iLev].boxArray() != ba ||
        diveMask[iLev].DistributionMap() != dm) {
      diveMask[iLev].define(ba, dm, 1, 0);
    }
  }

#if (AMREX_SPACEDIM == 2)
  constexpr int centerGp = 4;
#else
  constexpr int centerGp = 13;
#endif
  const Real factor = fourPI * fourPI;

  for (int iLev = 0; iLev < nLev; ++iLev) {
    const Real coef = factor * get_cell_volume(iLev);
    diveWork[iLev].setVal(0.0);
    for (MFIter mfi(diveWork[iLev]); mfi.isValid(); ++mfi) {
      const Box& vbox = mfi.validbox();
      const Box gbox = amrex::grow(vbox, 1);
      const Array4<Real> out = diveWork[iLev][mfi].array();
      const Array4<RealCMM const> mmArr = centerMM[iLev][mfi].const_array();
      const Array4<int const> status = cell_status(iLev)[mfi].const_array();
      parallel_for_omp(
          gbox, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
            const int st = status(i, j, k);
            const bool inVbox = vbox.contains(IntVect(AMREX_D_DECL(i, j, k)));
            if (!inVbox && !is_outer_ghost(st))
              return;
            // Valid leaf masked-body cells are never read by
            // dive_gather or dive_fold; refined and outer-ghost
            // cells must stay active to preserve F = T^T.
            if (inVbox && !bit::is_refined(st) && maskBody && bit::is_body(st))
              return;
            const Real diag = mmArr(i, j, k)[centerGp];
            out(i, j, k) = (diag > Real(0.0)) ? diag * coef : Real(0.0);
          });
    }
  }

  dive_fold(diveWork);

  for (int iLev = 0; iLev < nLev; ++iLev) {
    const Real invVol = Real(1.0) / get_cell_volume(iLev);
    MultiFab::Copy(diveDiag[iLev], diveWork[iLev], 0, 0, 1, 0);
    diveDiag[iLev].mult(invVol, 0, 1, 0);
    for (MFIter mfi(diveMask[iLev]); mfi.isValid(); ++mfi) {
      const Box& box = mfi.validbox();
      const Array4<int> msk = diveMask[iLev][mfi].array();
      const Array4<Real const> diag = diveDiag[iLev][mfi].const_array();
      const Array4<int const> status = cell_status(iLev)[mfi].const_array();
      parallel_for_omp(box, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
        const bool active = is_dive_unknown(status(i, j, k), maskBody) &&
                            (diag(i, j, k) > Real(0.0));
        msk(i, j, k) = active ? 1 : 0;
      });
    }
  }
}

//==========================================================
// The 1D vector of the unknowns -> the active leaf cells of the level arrays.
// The other cells and the ghost cells are set to zero.
void Pic::dive_scatter(const double* const p, Vector<MultiFab>& mf) {
  const bool maskBody = use_body() && !is_body_insulating();
  const bool hasMask = !diveMask.empty() && !diveMask[0].empty();
  int iCount = 0;
  for (int iLev = 0; iLev < n_lev(); iLev++) {
    mf[iLev].setVal(0.0);
    for (MFIter mfi(mf[iLev]); mfi.isValid(); ++mfi) {
      const Box& box = mfi.validbox();
      const Array4<Real> arr = mf[iLev][mfi].array();
      const Array4<int const> status = cell_status(iLev)[mfi].const_array();
      const Array4<int const> msk =
          hasMask ? diveMask[iLev][mfi].const_array() : Array4<int const>();
      const auto lo = lbound(box);
      const auto hi = ubound(box);
      for (int k = lo.z; k <= hi.z; ++k)
        for (int j = lo.y; j <= hi.y; ++j)
          for (int i = lo.x; i <= hi.x; ++i) {
            const bool active =
                hasMask ? (msk(i, j, k) != 0)
                        : is_dive_unknown(status(i, j, k), maskBody);
            if (active)
              arr(i, j, k) = p[iCount++];
          }
    }
  }
}

//==========================================================
// Returns the number of active leaf cells on this processor; p may be nullptr.
int Pic::dive_gather(const Vector<MultiFab>& mf, double* const p) {
  const bool maskBody = use_body() && !is_body_insulating();
  const bool hasMask = !diveMask.empty() && !diveMask[0].empty();
  int iCount = 0;
  for (int iLev = 0; iLev < n_lev(); iLev++) {
    for (MFIter mfi(mf[iLev]); mfi.isValid(); ++mfi) {
      const Box& box = mfi.validbox();
      const Array4<Real const> arr = mf[iLev][mfi].const_array();
      const Array4<int const> status = cell_status(iLev)[mfi].const_array();
      const Array4<int const> msk =
          hasMask ? diveMask[iLev][mfi].const_array() : Array4<int const>();
      const auto lo = lbound(box);
      const auto hi = ubound(box);
      for (int k = lo.z; k <= hi.z; ++k)
        for (int j = lo.y; j <= hi.y; ++j)
          for (int i = lo.x; i <= hi.x; ++i) {
            const bool active =
                hasMask ? (msk(i, j, k) != 0)
                        : is_dive_unknown(status(i, j, k), maskBody);
            if (active) {
              if (p != nullptr)
                p[iCount] = arr(i, j, k);
              iCount++;
            }
          }
    }
  }
  return iCount;
}

//==========================================================
// Shared core of vecOut = V^-1 T^T (4 pi)^2 V A T vecIn.
// Assumes active values are already placed in centerPhi (inactive cells zero);
// on return diveWork holds the folded result divided by cell volume.
void Pic::single_solve_divE_matvec_core() {
  const bool maskBody = use_body() && !is_body_insulating();

  dive_extend(centerPhi);

  const Real factor = fourPI * fourPI;
  for (int iLev = 0; iLev < n_lev(); iLev++) {
    const Real coef = factor * get_cell_volume(iLev);
    diveWork[iLev].setVal(0.0);
    for (MFIter mfi(diveWork[iLev]); mfi.isValid(); ++mfi) {
      const Box& vbox = mfi.validbox();
      const Box gbox = amrex::grow(vbox, 1);
      const Box& fbox = centerPhi[iLev][mfi].box();
      const Array4<Real> out = diveWork[iLev][mfi].array();
      const Array4<Real const> phi = centerPhi[iLev][mfi].const_array();
      const Array4<RealCMM const> mmArr = centerMM[iLev][mfi].const_array();
      const Array4<int const> status = cell_status(iLev)[mfi].const_array();
      parallel_for_omp(gbox, [=] AMREX_GPU_DEVICE(int i, int j,
                                                  int k) noexcept {
        const int st = status(i, j, k);
        const bool inVbox = vbox.contains(IntVect(AMREX_D_DECL(i, j, k)));
        // The rows of the ghost cells inside the level have been added to
        // the rows of the physical cells by SumBoundary.
        if (!inVbox && !is_outer_ghost(st))
          return;
        // Valid leaf masked-body cells are never read by dive_gather or
        // dive_fold; refined and outer-ghost cells must stay active to
        // preserve F = T^T.
        if (inVbox && !bit::is_refined(st) && maskBody && bit::is_body(st))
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
    diveWork[iLev].mult(Real(1.0) / get_cell_volume(iLev), 0, 1, 0);
}

//==========================================================
void Pic::single_solve_divE_matvec(const Vector<MultiFab>& vecIn,
                                   Vector<MultiFab>& vecOut) {
  std::string nameFunc = "Pic::single_solve_divE_matvec";
  timing_func(nameFunc);

  const bool maskBody = use_body() && !is_body_insulating();
  const bool hasMask = !diveMask.empty() && !diveMask[0].empty();

  for (int iLev = 0; iLev < n_lev(); ++iLev) {
    centerPhi[iLev].setVal(0.0);
    for (MFIter mfi(centerPhi[iLev]); mfi.isValid(); ++mfi) {
      const Box& box = mfi.validbox();
      const Array4<Real> dst = centerPhi[iLev][mfi].array();
      const Array4<Real const> src = vecIn[iLev][mfi].const_array();
      const Array4<int const> status = cell_status(iLev)[mfi].const_array();
      const Array4<int const> msk =
          hasMask ? diveMask[iLev][mfi].const_array() : Array4<int const>();
      parallel_for_omp(box, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
        const bool active = hasMask
                                ? (msk(i, j, k) != 0)
                                : is_dive_unknown(status(i, j, k), maskBody);
        if (active)
          dst(i, j, k) = src(i, j, k);
      });
    }
  }

  single_solve_divE_matvec_core();

  for (int iLev = 0; iLev < n_lev(); iLev++) {
    vecOut[iLev].setVal(0.0);
    for (MFIter mfi(vecOut[iLev]); mfi.isValid(); ++mfi) {
      const Box& box = mfi.validbox();
      const Array4<Real> dst = vecOut[iLev][mfi].array();
      const Array4<Real const> src = diveWork[iLev][mfi].const_array();
      const Array4<int const> status = cell_status(iLev)[mfi].const_array();
      const Array4<int const> msk =
          hasMask ? diveMask[iLev][mfi].const_array() : Array4<int const>();
      parallel_for_omp(box, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
        const bool active = hasMask
                                ? (msk(i, j, k) != 0)
                                : is_dive_unknown(status(i, j, k), maskBody);
        if (active)
          dst(i, j, k) = src(i, j, k);
      });
    }
  }
}

//==========================================================
// vecOut = V^-1 T^T (4 pi)^2 V A T vecIn, where A is centerMM of the levels
// and V is the cell volume.
void Pic::single_solve_divE_matvec(const double* vecIn, double* vecOut) {
  std::string nameFunc = "Pic::single_solve_divE_matvec";
  timing_func(nameFunc);

  dive_scatter(vecIn, centerPhi);
  single_solve_divE_matvec_core();
  dive_gather(diveWork, vecOut);
}

//==========================================================
// Opt-in algebraic verification (FLEKS_TEST_DIVE_SINGLE_SOLVE=1):
//   1. Adjointness: <y, T x> == <T^T y, x> on active unknowns U.
//   2. Weighted symmetry & PSD: <u, V_U Op v> == <v, V_U Op u>, <u, V_U Op u>
//   >= 0.
void Pic::single_solve_divE_self_test() {
  const int nLev = n_lev();
  auto hash_val = [](int iLev, int i, int j, int k, int seed) {
    const double h =
        std::sin(12.9898 * (i + 1) + 78.233 * (j + 1) + 37.719 * (k + 1) +
                 93.173 * (iLev + 1) + 51.317 * seed);
    return Real(h);
  };

  auto fill_vec = [&](Vector<MultiFab>& mf, int seed, bool grow1,
                      bool activeOnly) {
    for (int iLev = 0; iLev < nLev; ++iLev) {
      mf[iLev].setVal(0.0);
      for (MFIter mfi(mf[iLev]); mfi.isValid(); ++mfi) {
        const Box vbox = mfi.validbox();
        const Box box = grow1 ? amrex::grow(vbox, 1) : vbox;
        const Array4<Real> arr = mf[iLev][mfi].array();
        const Array4<int const> msk = diveMask[iLev][mfi].const_array();
        const Array4<int const> st = cell_status(iLev)[mfi].const_array();
        amrex::Loop(box, [&](int i, int j, int k) {
          if (activeOnly) {
            if (msk(i, j, k))
              arr(i, j, k) = hash_val(iLev, i, j, k, seed);
          } else {
            const bool inVbox = vbox.contains(IntVect(AMREX_D_DECL(i, j, k)));
            if (inVbox || is_outer_ghost(st(i, j, k)))
              arr(i, j, k) = hash_val(iLev, i, j, k, seed);
          }
        });
      }
    }
  };

  auto weighted_dot = [&](const Vector<MultiFab>& a, const Vector<MultiFab>& b,
                          bool useVol, bool allExtended) {
    Real sum = 0.0;
    for (int iLev = 0; iLev < nLev; ++iLev) {
      const Real w = useVol ? get_cell_volume(iLev) : Real(1.0);
      for (MFIter mfi(a[iLev]); mfi.isValid(); ++mfi) {
        const Box vbox = mfi.validbox();
        const Box box = allExtended ? amrex::grow(vbox, 1) : vbox;
        const Array4<Real const> aa = a[iLev][mfi].const_array();
        const Array4<Real const> bb = b[iLev][mfi].const_array();
        const Array4<int const> msk = diveMask[iLev][mfi].const_array();
        const Array4<int const> st = cell_status(iLev)[mfi].const_array();
        amrex::Loop(box, [&](int i, int j, int k) {
          if (allExtended) {
            const bool inVbox = vbox.contains(IntVect(AMREX_D_DECL(i, j, k)));
            if (!inVbox && !is_outer_ghost(st(i, j, k)))
              return;
            sum += w * aa(i, j, k) * bb(i, j, k);
          } else if (msk(i, j, k)) {
            sum += w * aa(i, j, k) * bb(i, j, k);
          }
        });
      }
    }
    ParallelDescriptor::ReduceRealSum(sum);
    return sum;
  };

  Vector<MultiFab> x(nLev), y(nLev), tx(nLev), tty(nLev);
  Vector<MultiFab> u(nLev), v(nLev), au(nLev), av(nLev);
  for (int iLev = 0; iLev < nLev; ++iLev) {
    x[iLev].define(boxArray(iLev), DistributionMap(iLev), 1, 1);
    y[iLev].define(boxArray(iLev), DistributionMap(iLev), 1, 1);
    tx[iLev].define(boxArray(iLev), DistributionMap(iLev), 1, 1);
    tty[iLev].define(boxArray(iLev), DistributionMap(iLev), 1, 1);
    u[iLev].define(boxArray(iLev), DistributionMap(iLev), 1, 0);
    v[iLev].define(boxArray(iLev), DistributionMap(iLev), 1, 0);
    au[iLev].define(boxArray(iLev), DistributionMap(iLev), 1, 0);
    av[iLev].define(boxArray(iLev), DistributionMap(iLev), 1, 0);
  }

  fill_vec(x, 1, false, true);
  for (int iLev = 0; iLev < nLev; ++iLev)
    MultiFab::Copy(tx[iLev], x[iLev], 0, 0, 1, 1);
  dive_extend(tx);

  fill_vec(y, 2, true, false);
  for (int iLev = 0; iLev < nLev; ++iLev)
    MultiFab::Copy(tty[iLev], y[iLev], 0, 0, 1, 1);
  dive_fold(tty);

  const Real lhsAdj = weighted_dot(y, tx, false, true);
  const Real rhsAdj = weighted_dot(tty, x, false, false);
  const Real errAdj =
      std::abs(lhsAdj - rhsAdj) /
      std::max({ Real(1.0), std::abs(lhsAdj), std::abs(rhsAdj) });

  fill_vec(u, 3, false, true);
  fill_vec(v, 4, false, true);
  single_solve_divE_matvec(u, au);
  single_solve_divE_matvec(v, av);

  const Real uAv = weighted_dot(u, av, true, false);
  const Real vAu = weighted_dot(v, au, true, false);
  const Real uAu = weighted_dot(u, au, true, false);
  const Real vAv = weighted_dot(v, av, true, false);
  const Real errSym = std::abs(uAv - vAu) /
                      std::max({ Real(1.0), std::abs(uAv), std::abs(vAu) });

  Print() << printPrefix << "div(E) single-solve self-test: "
          << "adjoint_rel=" << std::scientific << std::setprecision(3) << errAdj
          << " (lhs=" << lhsAdj << ", rhs=" << rhsAdj << "), "
          << "sym_rel=" << errSym << " (uAv=" << uAv << ", vAu=" << vAu
          << "), uAu=" << uAu << ", vAv=" << vAv << std::defaultfloat
          << std::endl;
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

  if (Gpu::inLaunchRegion())
    Abort("Error: #DIVE with useSingleSolve=T is not available on GPUs yet.");

#ifdef GMRES_VERBOSE
  const bool useCompactDivELog = false;
#else
  const bool useCompactDivELog = doCompact;
#endif

  // Every particle on a leaf cell is corrected.
  for (int i = 0; i < nSpecies; ++i)
    parts[i]->set_dive_skip_near_refinement(false);

  const int nLev = n_lev();
  const bool useAmrex =
      (fsolver.divESolverBackend == ESolverBackend::AmrexGMRES);
  const Real coef = 1.0 / rhoTheta;

  double resInitial = 0, resFinal = 0;
  int totalMatVec = 0;
  Long clampCounts[2] = { 0, 0 };

  Vector<MultiFab> amrexSol, amrexRhs;
  if (useAmrex) {
    amrexSol.resize(nLev);
    amrexRhs.resize(nLev);
    for (int iLev = 0; iLev < nLev; ++iLev) {
      amrexSol[iLev].define(boxArray(iLev), DistributionMap(iLev), 1, 0);
      amrexRhs[iLev].define(boxArray(iLev), DistributionMap(iLev), 1, 0);
    }
  }

  for (int iIter = 0; iIter < nDivECorrection; iIter++) {
    sum_to_center_single_solve(true);
    build_single_solve_divE_mask_and_diag();

    static bool didSelfTest = false;
    if (!didSelfTest) {
      didSelfTest = true;
      if (const char* env = std::getenv("FLEKS_TEST_DIVE_SINGLE_SOLVE");
          env && env[0] == '1') {
        single_solve_divE_self_test();
      }
    }

    if (doReport && !useCompactDivELog)
      Print() << "\n-----" << printPrefix
              << " single-solve div(E) correction at iter " << iIter
              << "----------" << std::endl;

    if (useAmrex) {
      if (!amrexCompDivESolver) {
        amrexCompDivESolver = std::make_unique<AmrexCompositeDivESolver>();
      }
      amrexCompDivESolver->define(this, fsolver.divEPrecondType);

      for (int iLev = 0; iLev < nLev; ++iLev) {
        MultiFab::LinComb(amrexRhs[iLev], coef, centerDivE[iLev], 0,
                          -fourPI * coef, centerNetChargeN[iLev], 0, 0, 1, 0);
      }
      amrexCompDivESolver->mask_inactive_cells(amrexRhs);

      const Real res0 = amrexCompDivESolver->norm2(amrexRhs);
      if (doReport && !useCompactDivELog) {
        Print() << "Before 0 nMatVec, relative tol: " << divESolver.get_nIter()
                << " " << divESolver.get_tol() << std::endl;
        Print() << "initial residual norm: " << res0 << std::endl;
      }

#ifdef GMRES_VERBOSE
      const int verbose = (doReport && !useCompactDivELog) ? 2 : 0;
#else
      const int verbose = 0;
#endif

      int nMatvec = 0;
      Real resFinalIter = 0.0;
      BL_PROFILE_VAR("Pic::phi_iterate", solve);
      amrexCompDivESolver->solve(
          amrexSol, amrexRhs, divESolver.get_tol(), 0.0, divESolver.get_nIter(),
          fsolver.gmresRestartLength, verbose, nMatvec, resFinalIter);
      BL_PROFILE_VAR_STOP(solve);

      const Real relErr = (res0 > 0.0) ? (resFinalIter / res0) : 0.0;
      divESolver.set_stats(res0, nMatvec, relErr);

      if (doReport && !useCompactDivELog) {
        Print() << "After nMatVec, relative error = " << nMatvec << " "
                << relErr << std::endl;
      }

      if (iIter == 0)
        resInitial = res0;
      resFinal = resFinalIter;
      totalMatVec += nMatvec;

      for (int iLev = 0; iLev < nLev; ++iLev) {
        centerPhi[iLev].setVal(0.0);
        MultiFab::Copy(centerPhi[iLev], amrexSol[iLev], 0, 0, 1, 0);
      }
      dive_extend(centerPhi);
    } else {
      const int nLeaf = dive_gather(centerPhi, nullptr);
      divESolver.reset(nLeaf);
      for (int iLev = 0; iLev < nLev; ++iLev) {
        MultiFab::LinComb(diveWork[iLev], coef, centerDivE[iLev], 0,
                          -fourPI * coef, centerNetChargeN[iLev], 0, 0, 1, 0);
      }
      dive_gather(diveWork, divESolver.rhs);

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
    }

    for (int iLev = 0; iLev < nLev; ++iLev) {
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
