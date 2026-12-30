// The upwind diffusion of #UPWINDE and #UPWINDB in runs with moment fluids.
//
// Both terms are those of the PIC method, in a form that a fluid allows. The
// charge of a fluid moves only with its own current, so the diffusion must not
// change div(E) in the fluid cells. #UPWINDE without this property makes a
// drifting fluid unstable.

#include <algorithm>
#include <cmath>

#include "GridUtility.h"
#include "MomentFluidKernels.h"
#include "Pic.h"
#include "Timer.h"

using namespace amrex;
using moment_fluid::corner_diff;
using moment_fluid::corner_mean;

//==========================================================
// #UPWINDE diffuses a component c of E along a direction d with the coefficient
// D_dc = (1 - phi_dc) |u_d| dx_d / 2, where phi is the limiter. This is the
// divergence of the flux D_dc dE_c/dx_d. Around the fluid cells only its
// antisymmetric part is used, which is the curl of D curl(E) and has no
// divergence. For a wave along an axis both are the same. A component of the
// curl has two gradients, dE_c/dx_d and dE_d/dx_c. Its coefficient is their
// mean with the weights |dE_c/dx_d| and |dE_d/dx_c|, so a flow along x does not
// diffuse a profile that changes along y.
//
// The nodes that touch only PIC cells keep the diffusion of the PIC method
// among themselves. The curl acts in all cells with a node at a fluid cell.
// Each part only removes energy from E.
//
// The coefficients use E at the start of the step, as with #LAGGEDLIMITER,
// which keeps the equation of E linear.
void Pic::calc_fluid_upwind_E(int iLev) {
  if (!useUpwindE)
    return;
  timing_func("Pic::calc_fluid_upwind_E");
  const MultiFab& mask = momentFluid->fluid_mask();
  const bool hasRegion = has_pic_region();
  const Geometry& geom = Geom(iLev);
  const auto inv = geom.InvCellSizeArray();
  moment_fluid::InvDx invDx = { 0.0, 0.0, 0.0 };
  GpuArray<Real, nDim3> halfDx = { 0.0, 0.0, 0.0 };
  for (int d = 0; d < nDim; ++d) {
    invDx[d] = inv[d];
    halfDx[d] = 0.5 * geom.CellSize(d);
  }
  const Real theta = limiterThetaE;
  const Real fixedSpeed = cMaxE;

  distribute_FabArray(fluidUpwindE, boxArray(iLev), DistributionMap(iLev),
                      nDim3, 1, false);
  if (hasRegion)
    distribute_FabArray(picUpwindNode, node_box_array(iLev),
                        DistributionMap(iLev), 1, 1, false);

  for (MFIter mfi(fluidUpwindE); mfi.isValid(); ++mfi) {
    const Box gbox = amrex::grow(mfi.validbox(), 1);
    const Array4<Real const> e = nodeE[iLev][mfi].const_array();
    const Array4<Real const> flow = uBg[iLev][mfi].const_array();
    const Array4<Real const> on = mask[mfi].const_array();
    const Array4<Real> diff = fluidUpwindE[mfi].array();
    parallel_for_omp(gbox, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
      if (hasRegion) {
        // Is a fluid cell among the cell and its neighbors?
        Real sum = 0.0;
        const int kr = nDim > 2 ? 1 : 0;
        for (int kk = -kr; kk <= kr; ++kk)
          for (int jj = -1; jj <= 1; ++jj)
            for (int ii = -1; ii <= 1; ++ii)
              sum += on(i + ii, j + jj, k + kk);
        if (sum == 0.0) {
          for (int n = 0; n < nDim3; ++n)
            diff(i, j, k, n) = 0.0;
          return;
        }
      }
      // Gradient of component c along d, and its diffusion coefficient.
      auto gradient = [&](int c, int d, Real& coef) {
        const Real now = corner_diff<0>(e, i, j, k, c, d, invDx);
        const Real last = corner_diff<0>(e, i - (d == 0), j - (d == 1),
                                         k - (d == 2 && nDim > 2), c, d, invDx);
        const Real speed = fixedSpeed > 0.0
                               ? fixedSpeed
                               : std::abs(corner_mean<0>(flow, i, j, k, d));
        coef = limiter_theta(theta, 0.0, last, last + now) * speed * halfDx[d];
        return now;
      };
      for (int n = 0; n < nDim3; ++n) {
        const int d = (n + 1) % nDim3, c = (n + 2) % nDim3;
        Real coef1, coef2;
        const Real tiny = 1e-99;
        const Real w1 = std::abs(gradient(c, d, coef1)) + tiny;
        const Real w2 = std::abs(gradient(d, c, coef2)) + tiny;
        diff(i, j, k, n) = (w1 * coef1 + w2 * coef2) / (w1 + w2);
      }
    });
    if (hasRegion) {
      const Box nodeBox =
          amrex::grow(amrex::surroundingNodes(mfi.validbox()), 1);
      const Array4<Real> isPic = picUpwindNode[mfi].array();
      parallel_for_omp(
          nodeBox, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
            isPic(i, j, k) = corner_mean<-1>(on, i, j, k, 0) == 0.0 ? 1.0 : 0.0;
          });
    }
  }
}

//==========================================================
// matvecMF += the diffusion of #UPWINDE acting on vecMF, on the left-hand side
// of the equation of E.
void Pic::add_fluid_upwind_E(const MultiFab& vecMF, MultiFab& matvecMF,
                             int iLev) const {
  const Real dtTheta = fsolver.theta * tc->get_dt();
  const auto inv = Geom(iLev).InvCellSizeArray();
  moment_fluid::InvDx invDx = { 0.0, 0.0, 0.0 };
  for (int d = 0; d < nDim; ++d)
    invDx[d] = inv[d];

  for (MFIter mfi(fluidUpwindE); mfi.isValid(); ++mfi) {
    const Box gbox = amrex::grow(mfi.validbox(), 1);
    const Box nodeBox = amrex::surroundingNodes(mfi.validbox());
    const Array4<Real const> e = vecMF[mfi].const_array();
    const Array4<Real const> diff = fluidUpwindE[mfi].const_array();
    const Array4<Real> out = matvecMF[mfi].array();
    FArrayBox curlFab(gbox, nDim3, The_Async_Arena());
    const Array4<Real> flux = curlFab.array();
    parallel_for_omp(
        gbox, nDim3, [=] AMREX_GPU_DEVICE(int i, int j, int k, int n) noexcept {
          const int d = (n + 1) % nDim3, c = (n + 2) % nDim3;
          flux(i, j, k, n) = dtTheta * diff(i, j, k, n) *
                             (corner_diff<0>(e, i, j, k, c, d, invDx) -
                              corner_diff<0>(e, i, j, k, d, c, invDx));
        });
    const Array4<Real const> f = curlFab.const_array();
    parallel_for_omp(nodeBox, nDim3,
                     [=] AMREX_GPU_DEVICE(int i, int j, int k, int n) noexcept {
                       const int d = (n + 1) % nDim3, c = (n + 2) % nDim3;
                       out(i, j, k, n) +=
                           corner_diff<-1>(f, i, j, k, c, d, invDx) -
                           corner_diff<-1>(f, i, j, k, d, c, invDx);
                     });
  }
  if (!has_pic_region())
    return;

  // The same as add_upwind_E_matvec(), for pairs of nodes inside the region.
  const Real coef = -0.5 * dtTheta / Geom(iLev).CellSize()[0];
  const Real theta = limiterThetaE;
  const Real fixedSpeed = cMaxE;
  for (MFIter mfi(picUpwindNode); mfi.isValid(); ++mfi) {
    const Array4<Real const> e = vecMF[mfi].const_array();
    const Array4<Real const> old = nodeE[iLev][mfi].const_array();
    const Array4<Real const> flow = uBg[iLev][mfi].const_array();
    const Array4<Real const> isPic = picUpwindNode[mfi].const_array();
    const Array4<Real> out = matvecMF[mfi].array();
    parallel_for_omp(mfi.validbox(), nDim3,
                     [=] AMREX_GPU_DEVICE(int i, int j, int k, int n) noexcept {
                       if (isPic(i, j, k) == 0.0)
                         return;
                       const IntVect node{ AMREX_D_DECL(i, j, k) };
                       Real sum = 0.0;
                       for (int d = 0; d < nDim; ++d) {
                         const IntVect step = IntVect::TheDimensionVector(d);
                         // Flux between a node and the next one along d.
                         auto flux = [&](IntVect const& a) {
                           const IntVect b = a + step;
                           if (isPic(a) == 0.0 || isPic(b) == 0.0)
                             return Real(0.0);
                           const Real speed =
                               fixedSpeed > 0.0
                                   ? fixedSpeed
                                   : std::abs(0.5 * (flow(a, d) + flow(b, d)));
                           return limiter_theta(theta, old(a - step, n),
                                                old(a, n), old(b, n)) *
                                  speed * (e(b, n) - e(a, n));
                         };
                         sum += flux(node) - flux(node - step);
                       }
                       out(i, j, k, n) += coef * sum;
                     });
  }
}

//==========================================================
// The curl type of #UPWINDB, B -= dt curl(E_upwind), applied to the new B. The
// PIC method calculates E_upwind from the old B. The unresolved light waves of
// c dt > dx change the sign of B in every step, and the diffusion of the old B
// then feeds them.
void Pic::add_fluid_upwind_B(int iLev) {
  timing_func("Pic::add_fluid_upwind_B");
  const Periodicity period = Geom(iLev).periodicity();
  MultiFab& emf = nodeEmf[iLev];
  if (emf.empty())
    distribute_FabArray(emf, node_box_array(iLev), DistributionMap(iLev), nDim3,
                        get_n_ghost(), false, 0.0);
  emf.setVal(0.0);
  add_curl_upwind_E(emf, iLev);
  emf.OverrideSync(period);
  emf.FillBoundary(period);

  MultiFab& dB = centerDB[iLev];
  curl_node_to_center(emf, dB, Geom(iLev).InvCellSize());
  MultiFab::Saxpy(centerB[iLev], -tc->get_dt(), dB, 0, 0, nDim3, 0);
  centerB[iLev].FillBoundary(period);
}
