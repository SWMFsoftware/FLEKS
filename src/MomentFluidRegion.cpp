// The PIC region of the moment fluids (#PICREGION): its cells, the dissipation
// next to it, and the exchange with the particles.

#include <algorithm>
#include <cmath>
#include <string>
#include <vector>

#include "GridUtility.h"
#include "MomentFluid.h"
#include "MomentFluidKernels.h"

using namespace amrex;
using namespace moment_fluid;

namespace {

// Cells without a density have no particle, or a single one and therefore no
// pressure. Give them the mean state of the closest other cells of the box. It
// only enters the stencils of the fluid cells next to the region and the
// triggers of a dynamic region. With a density near zero, the pressure of the
// neighbors would accelerate such a cell without a limit.
void fill_sparse_cells(const Box& box, const Array4<Real>& a, int nVar) {
  std::vector<IntVect> cells;
  LoopOnCpu(box, [&](int i, int j, int k) {
    if (!(a(i, j, k, iR_) > 0.0))
      cells.push_back(IntVect{ AMREX_D_DECL(i, j, k) });
  });
  std::vector<Real> mean(cells.size() * nVar, 0.0);
  const int nMax = box.longside();
  for (std::size_t n = 0; n < cells.size(); ++n) {
    Real* sum = &mean[n * nVar];
    int nCell = 0;
    for (int width = 1; nCell == 0 && width < nMax; ++width)
      LoopOnCpu(amrex::grow(Box(cells[n], cells[n]), width) & box,
                [&](int i, int j, int k) {
                  if (!(a(i, j, k, iR_) > 0.0))
                    return;
                  ++nCell;
                  for (int c = 0; c < nVar; ++c)
                    sum[c] += a(i, j, k, c);
                });
    if (nCell == 0)
      Abort("#PICREGION: no particles in a whole grid box. Use more particles "
            "per cell.");
    for (int c = 0; c < nVar; ++c)
      sum[c] /= nCell;
  }
  for (std::size_t n = 0; n < cells.size(); ++n)
    for (int c = 0; c < nVar; ++c)
      a(cells[n], c) = mean[n * nVar + c];
}

} // namespace

//==========================================================
// The fluid cells and their distance from the PIC cells, see fluid_mask().
void MomentFluid::define_mask(const BoxArray& ba,
                              const DistributionMapping& dm) {
  // A crossing particle is traced back over up to three cells.
  const int nGrow = hasRegion ? 4 : 2;
  distribute_FabArray(mask, ba, dm, 2, nGrow, false);
  // Replaced, not defined again; see define().
  isBoxNearRegion = LayoutData<int>(ba, dm);
  if (!hasRegion) {
    mask.setVal(1.0, 0, 1, nGrow);
    mask.setVal(nLayer + 1, 1, 1, nGrow);
    for (MFIter mfi(mask); mfi.isValid(); ++mfi)
      isBoxNearRegion[mfi] = 0;
    return;
  }

  Long nPIC = 0;
  for (MFIter mfi(mask); mfi.isValid(); ++mfi) {
    // The region has no edges at the periodic boundaries, and every box can
    // calculate its ghost cells. This runs on the host.
    const Box gbox = mask[mfi].box();
    const Box wide = amrex::grow(gbox, nLayer);
    BaseFab<int> insideFab(wide, 1, The_Pinned_Arena());
    const Array4<int> inside = insideFab.array();
    LoopOnCpu(wide, [&](int i, int j, int k) {
      const IntVect cell{ AMREX_D_DECL(i, j, k) };
      inside(i, j, k) = picRegion->is_inside(cell) ? 1 : 0;
      if (inside(i, j, k) && mfi.validbox().contains(cell))
        ++nPIC;
    });
    FArrayBox layerFab(gbox, 2, The_Pinned_Arena());
    const Array4<Real> layer = layerFab.array();
    LoopOnCpu(gbox, [&](int i, int j, int k) {
      int top = nLayer + 1;
      const int kr = nDim > 2 ? nLayer : 0;
      for (int kk = -kr; kk <= kr; ++kk)
        for (int jj = -nLayer; jj <= nLayer; ++jj)
          for (int ii = -nLayer; ii <= nLayer; ++ii)
            if (inside(i + ii, j + jj, k + kk))
              top = std::min(
                  top, std::max({ std::abs(ii), std::abs(jj), std::abs(kk) }));
      layer(i, j, k, 0) = top > 0 ? 1.0 : 0.0;
      layer(i, j, k, 1) = top;
    });
    mask[mfi].copy<RunOn::Device>(layerFab, gbox);
    Gpu::streamSynchronize();
    const Box nearBox = amrex::grow(mfi.validbox(), 1);
    isBoxNearRegion[mfi] = layerFab.min<RunOn::Host>(nearBox, 1) <= nLayer &&
                           layerFab.max<RunOn::Host>(nearBox, 1) > 0.0;
  }
  ParallelDescriptor::ReduceLongSum(nPIC);
  if (!picRegion->is_dynamic() && (nPIC == 0 || nPIC == ba.numPts()))
    Abort("#PICREGION must contain some but not all cells. It contains " +
          std::to_string(nPIC) + " of " + std::to_string(ba.numPts()) + ".");

  const BoxArray nodeBA = amrex::convert(ba, IntVect::TheNodeVector());
  for (int s = 0; s < n_species(); ++s) {
    distribute_FabArray(totalFlux[s], nodeBA, dm, 3, 0, false);
    distribute_FabArray(extraFlux[s], nodeBA, dm, 3, 0, false);
    distribute_FabArray(gain[s], ba, dm, 4, nGrow, false);
    distribute_FabArray(memory[s][0], ba, dm, 4 * nDim, 0);
  }
}

//==========================================================
void MomentFluid::change_region() {
  // Copies, because define_mask() replaces the mask.
  const BoxArray ba = mask.boxArray();
  const DistributionMapping dm = mask.DistributionMap();
  define_mask(ba, dm);
  // Only the faces between the particles and the fluid owe mass. The weights of
  // the particles contain it, so nothing is lost at the other faces.
  for (int s = 0; s < n_species(); ++s)
    for (MFIter mfi(mask); mfi.isValid(); ++mfi) {
      const Array4<Real const> on = mask[mfi].const_array();
      const Array4<Real> owed = memory[s][0][mfi].array();
      LoopOnCpu(mfi.validbox(), 2 * nDim, [&](int i, int j, int k, int face) {
        const IntVect cell{ AMREX_D_DECL(i, j, k) };
        IntVect outside = cell;
        outside[face / 2] += face % 2 ? 1 : -1;
        if (on(cell) != 0.0 || on(outside) == 0.0)
          owed(cell, face) = 0.0;
      });
    }
}

//==========================================================
void MomentFluid::fill_new_fluid_cells(int s, const MultiFab& nodeB,
                                       const MultiFab& momentMF,
                                       const iMultiFab& change) {
  const int nP = species[s].nP;
  average_B(nodeB);
  Long nBad = 0;
  for (MFIter mfi(momentMF); mfi.isValid(); ++mfi) {
    const Array4<Real const> m = momentMF[mfi].const_array();
    const Array4<Real const> cb = cellB[mfi].const_array();
    const Array4<int const> sign = change[mfi].const_array();
    const Array4<Real> a = state[s][0][mfi].array();
    LoopOnCpu(mfi.validbox(), [&](int i, int j, int k) {
      if (sign(i, j, k) >= 0)
        return;
      state_from_moments(m, cb, a, i, j, k, nP);
      Real p[6];
      nBad += !particle_tensor(m, i, j, k, p);
    });
  }
  ParallelDescriptor::ReduceLongSum(nBad);
  if (nBad > 0)
    Abort("#DYNAMICREGION: a cell that leaves the PIC region has too few "
          "particles. Use more particles per cell.");
}

//==========================================================
// The velocity stays. It has no effect without a density, but the gyration of
// six moments next to the region needs the gradient of the velocity.
void MomentFluid::clear_particle_cells() {
  if (!hasRegion)
    return;
  for (int s = 0; s < n_species(); ++s)
    for (MFIter mfi(state[s][0]); mfi.isValid(); ++mfi) {
      const Array4<Real> a = state[s][0][mfi].array();
      const Array4<Real const> on = mask[mfi].const_array();
      parallel_for_omp(mfi.fabbox(), state[s][0].nComp(),
                       [=] AMREX_GPU_DEVICE(int i, int j, int k, int c)
                           noexcept {
                             if (on(i, j, k) == 0.0 && (c < iU_ || c >= iP_))
                               a(i, j, k, c) = 0.0;
                           });
    }
}

//==========================================================
void MomentFluid::check_region() const {
  Long nBad = 0;
  for (int s = 0; s < n_species(); ++s) {
    auto const& ma = state[s][0].const_arrays();
    auto const& mOn = mask.const_arrays();
    nBad += count_cells(state[s][0], [=] AMREX_GPU_DEVICE(int nb, int i, int j,
                                                          int k) noexcept {
      return (mOn[nb](i, j, k) > 0.0) != (ma[nb](i, j, k, iR_) > 0.0);
    });
  }
  if (nBad > 0)
    Abort("#PICREGION does not match the state of the fluids in the restart "
          "files. A restart needs the same region.");
}

//==========================================================
void MomentFluid::fill_particle_cells(int s, const MultiFab& nodeB,
                                      const MultiFab& momentMF) {
  const int nP = species[s].nP;
  average_B(nodeB);
  for (MFIter mfi(momentMF); mfi.isValid(); ++mfi) {
    const Box& box = mfi.validbox();
    const Array4<Real const> m = momentMF[mfi].const_array();
    const Array4<Real const> cb = cellB[mfi].const_array();
    const Array4<Real const> on = mask[mfi].const_array();
    const Array4<Real> a = state[s][0][mfi].array();
    parallel_for_omp(box, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
      if (on(i, j, k) != 0.0)
        return;
      state_from_moments(m, cb, a, i, j, k, nP);
      Real p[6];
      if (!particle_tensor(m, i, j, k, p))
        a(i, j, k, iR_) = 0.0;
    });
    fill_sparse_cells(box, a, 4 + nP);
  }
}

//==========================================================
// Centered differences do not see a zigzag from cell to cell, which the flow
// through the interface feeds. The dissipation of momentum and pressure follows
// the mean flow near a node, so there is nearly none at rest, where it would
// only turn the noise of the particles into heat.
//
// The diffusion of mass also follows the thermal speed. The noise of the
// particles that cross slowly pushes the electrons away from the interface.
// Magnetized electrons cannot flow back across the field, so without diffusion
// the cells there run out of electrons.
//
// The nodes of the PIC cells have no dissipation: the particles alone carry the
// fluxes there.
void MomentFluid::add_interface_diffusion(const MFIter& mfi) {
  constexpr Real upwind = 0.3; // 0 is centered, 1 is upwind
  const GpuArray<bool, nDim3> active = isActive;
  const InvDx inv = invDx;
  const Array4<Real const> on = mask[mfi].const_array();
  const Box nodeBox = nodeMassDiff[mfi].box();
  // Mean flow (3) and thermal speed, the largest of all species.
  FArrayBox speedFab(nodeBox, 4, The_Async_Arena());
  speedFab.setVal<RunOn::Device>(0.0);
  const Array4<Real> speed = speedFab.array();
  for (int s = 0; s < n_species(); ++s) {
    const int nP = species[s].nP;
    const Array4<Real const> a = state[s][0][mfi].const_array();
    parallel_for_omp(nodeBox, [=] AMREX_GPU_DEVICE(int i, int j,
                                                   int k) noexcept {
      const IntVect node{ AMREX_D_DECL(i, j, k) };
      Real rho = 0.0, p = 0.0, m[3] = { 0.0, 0.0, 0.0 };
      Loop(Box(node - 2, node + 1), [&](int i2, int j2, int k2) {
        const Real w = on(i2, j2, k2) * a(i2, j2, k2, iR_);
        rho += w;
        p += on(i2, j2, k2) * mean_pressure(a, i2, j2, k2, nP);
        for (int d = 0; d < 3; ++d)
          m[d] += w * a(i2, j2, k2, iU_ + d);
      });
      if (rho <= 0.0)
        return;
      for (int d = 0; d < 3; ++d)
        speed(i, j, k, d) = amrex::max(speed(i, j, k, d), std::abs(m[d] / rho));
      speed(i, j, k, 3) = amrex::max(speed(i, j, k, 3),
                                     std::sqrt(amrex::max(p, Real(0.0)) / rho));
    });
  }
  auto update = [&](Array4<Real> const& diff, Real thermal) {
    parallel_for_omp(
        nodeBox, 3, [=] AMREX_GPU_DEVICE(int i, int j, int k, int d) noexcept {
          const IntVect node{ AMREX_D_DECL(i, j, k) };
          Real layer = nLayer + 1;
          for (int corner = 0; corner < nCorner; ++corner)
            layer = amrex::min(layer, on(corner_node(node - 1, corner), 1));
          if (layer == 0.0)
            diff(i, j, k, d) = 0.0;
          else if (layer <= nLayer && active[d])
            diff(i, j, k, d) =
                amrex::max(diff(i, j, k, d), upwind * 0.5 / inv[d] *
                                                 (speed(i, j, k, d) +
                                                  thermal * speed(i, j, k, 3)));
        });
  };
  update(nodeMassDiff[mfi].array(), 1.0);
  for (int s = 0; s < n_species(); ++s)
    update(ownDiff[s][mfi].array(), 0.0);
}

//==========================================================
void MomentFluid::set_particle_flux(int s, const MultiFab& nodeFlux) {
  for (MFIter mfi(midState[s]); mfi.isValid(); ++mfi) {
    const Box gbox = amrex::grow(mfi.validbox(), 1);
    const Box nodeBox = amrex::surroundingNodes(mfi.validbox());
    const Array4<Real const> a = state[s][0][mfi].const_array();
    const Array4<Real const> y = midState[s][mfi].const_array();
    const Array4<Real const> rs = rhoStar[s][mfi].const_array();
    const Array4<Real const> on = mask[mfi].const_array();
    const Array4<Real const> part = nodeFlux[mfi].const_array();
    const Array4<Real> total = totalFlux[s][mfi].array();
    const Array4<Real> extra = extraFlux[s][mfi].array();
    // Mass flux of the fluid cells, and of the PIC cells as a fluid.
    FArrayBox cellFab(gbox, 6, The_Async_Arena());
    const Array4<Real> m = cellFab.array();
    parallel_for_omp(gbox, 3,
                     [=] AMREX_GPU_DEVICE(int i, int j, int k, int c) noexcept {
                       const Real flux = mass_flux(a, y, rs, i, j, k, c);
                       m(i, j, k, c) = on(i, j, k) * flux;
                       m(i, j, k, 3 + c) = (1.0 - on(i, j, k)) * flux;
                     });
    const Array4<Real const> mc = cellFab.const_array();
    parallel_for_omp(nodeBox, 3,
                     [=] AMREX_GPU_DEVICE(int i, int j, int k, int c) noexcept {
                       total(i, j, k, c) =
                           corner_mean<-1>(mc, i, j, k, c) + part(i, j, k, c);
                       extra(i, j, k, c) = part(i, j, k, c) -
                                           corner_mean<-1>(mc, i, j, k, 3 + c);
                     });
  }
}

//==========================================================
void MomentFluid::get_interface_state(int s, MultiFab& stateMF) {
  const int nP = species[s].nP;
  for (MFIter mfi(stateMF); mfi.isValid(); ++mfi) {
    const Box& gbox = stateMF[mfi].box();
    const Array4<Real const> a = state[s][0][mfi].const_array();
    const Array4<Real const> y = midState[s][mfi].const_array();
    const Array4<Real> out = stateMF[mfi].array();
    // The end of the step, extrapolated from the midpoint.
    FArrayBox endFab(gbox, iP_ + nP, The_Async_Arena());
    const Array4<Real> end = endFab.array();
    parallel_for_omp(gbox, iP_ + nP,
                     [=] AMREX_GPU_DEVICE(int i, int j, int k, int c) noexcept {
                       end(i, j, k, c) = 2.0 * y(i, j, k, c) - a(i, j, k, c);
                     });
    parallel_for_omp(gbox, 4,
                     [=] AMREX_GPU_DEVICE(int i, int j, int k, int c) noexcept {
                       out(i, j, k, c) = (c == 0) ? a(i, j, k, iR_)
                                                  : end(i, j, k, iU_ + c - 1);
                     });
    FArrayBox tensorFab(stateMF[mfi], amrex::make_alias, 4, 6);
    pressure_tensor(s, mfi, endFab.const_array(), true, tensorFab);
  }
}

//==========================================================
// The candidate has no meaning in the PIC cells, but the kinetic energy flux
// among the fluid cells next to them also contains the velocity there.
void MomentFluid::reset_particle_velocity(int s) {
  for (MFIter mfi(newState[s]); mfi.isValid(); ++mfi) {
    const Array4<Real const> a = state[s][0][mfi].const_array();
    const Array4<Real const> on = mask[mfi].const_array();
    const Array4<Real> out = newState[s][mfi].array();
    parallel_for_omp(mfi.validbox(), 3,
                     [=] AMREX_GPU_DEVICE(int i, int j, int k, int c) noexcept {
                       if (on(i, j, k) == 0.0)
                         out(i, j, k, iU_ + c) = a(i, j, k, iU_ + c);
                     });
  }
}

//==========================================================
// Divergence that a candidate has to add in the fluid cells next to the PIC
// cells: mass, momentum (3) and energy.
//
// A flux in direction d at a node is a sum over the pairs of cells (L, R) on
// its two sides. A cell L feels the mean of its own pairs. This is the mean F
// of all pairs, which goes through the faces between L and its neighbor along
// d, plus an exchange with the other cells on the side of L. Three changes:
//   * The mass flux contains the flux of the particles instead of the one of
//     the PIC cells as a fluid, like Ampere's law.
//   * Nothing goes through the faces between fluid and PIC cells, and a cell
//     exchanges nothing with a PIC cell on the same side.
//   * The particles that cross bring their momentum and energy instead.
// With useNewVelocity only the kinetic energy flux of the new velocity.
void MomentFluid::add_interface_divergence(int s, const MFIter& mfi,
                                           bool useNewVelocity,
                                           FArrayBox& divFab) const {
  const Box& box = mfi.validbox();
  const Box gbox = amrex::grow(box, 1);
  const InvDx inv = invDx;
  const Real invDt = 1.0 / dt;
  const Array4<Real const> a = state[s][0][mfi].const_array();
  const Array4<Real const> y = midState[s][mfi].const_array();
  const Array4<Real const> rs = rhoStar[s][mfi].const_array();
  const Array4<Real const> vel(useNewVelocity ? newState[s][mfi].const_array()
                                              : a);
  const Array4<Real const> extra = extraFlux[s][mfi].const_array();
  const Array4<Real const> on = mask[mfi].const_array();
  const Array4<Real const> in = gain[s][mfi].const_array();
  const Array4<Real> out = divFab.array();

  FArrayBox tensorFab(gbox, 6, The_Async_Arena());
  pressure_tensor(s, mfi, y, true, tensorFab);
  const Array4<Real const> press = tensorFab.const_array();

  parallel_for_omp(box, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
    if (on(i, j, k, 1) != 1.0)
      return;
    if (!useNewVelocity)
      for (int c = 0; c < 4; ++c)
        out(i, j, k, 1 + c) -= invDt * in(i, j, k, c);

    const IntVect c1{ AMREX_D_DECL(i, j, k) };
    // Mean flux f along d between the cell and those on the opposite side:
    // momentum and energy. massExtra is the change of the mass flux.
    auto pair_flux = [&](IntVect const& c, int corner, int d, Real massExtra,
                         Real f[4]) {
      for (int n = 0; n < 4; ++n)
        f[n] = 0.0;
      for (int m = 0; m < nTrans; ++m) {
        const IntVect r = c + side_cell(corner, d, m, true);
        const Real mass =
            0.5 * (mass_flux(a, y, rs, c, d) + mass_flux(a, y, rs, r, d)) +
            massExtra;
        for (int n = 0; n < 3; ++n) {
          f[3] += 0.25 * mass * vel(c, iU_ + n) * vel(r, iU_ + n);
          if (!useNewVelocity) {
            f[n] += 0.5 * mass * (y(c, iU_ + n) + y(r, iU_ + n));
            f[3] += 0.5 * (press(c, sym(n, d)) * y(r, iU_ + n) +
                           press(r, sym(n, d)) * y(c, iU_ + n));
          }
        }
      }
      for (int n = 0; n < 4; ++n)
        f[n] /= nTrans;
    };

    for (int corner = 0; corner < nCorner; ++corner) {
      const IntVect node = corner_node(c1, corner);
      for (int d = 0; d < nDim; ++d) {
        const int up = (corner >> d) & 1;
        const Real w = (up ? inv[d] : -inv[d]) / nTrans;
        const IntVect across = c1 + side_cell(corner, d, 0, true);
        const bool isOpen = on(across) > 0.0;
        const Real massExtra = extra(node, d);
        if (!useNewVelocity)
          out(i, j, k, 0) += w * massExtra;

        // Own pairs of the cells on this side, before and after the change.
        Real own1[4], change[4];
        for (int m = 0; m < nTrans; ++m) {
          const IntVect mate = c1 + side_cell(corner, d, m, false);
          // The corner as seen from the mate.
          int from = corner;
          for (int t = 0; t < nDim; ++t)
            if (mate[t] != c1[t])
              from ^= 1 << t;
          Real f0[4], f1[4];
          pair_flux(mate, from, d, 0.0, f0);
          pair_flux(mate, from, d, massExtra, f1);
          if (m == 0)
            for (int n = 0; n < 4; ++n) {
              own1[n] = f1[n];
              change[n] = -f0[n];
            }
          const bool isFluid = on(mate) > 0.0;
          for (int n = 0; n < 4; ++n) {
            if (isOpen)
              change[n] += f1[n] / nTrans;
            if (isFluid)
              change[n] += (own1[n] - f1[n]) / nTrans;
          }
        }
        for (int n = 0; n < 4; ++n)
          out(i, j, k, 1 + n) += w * change[n];

        // Pressure and internal energy flux go through the faces only.
        if (!isOpen && !useNewVelocity) {
          for (int cor = 0; cor < nCorner; ++cor) {
            const IntVect c = corner_node(node - 1, cor);
            const Real part = w / nCorner;
            for (int n = 0; n < 3; ++n)
              out(i, j, k, 1 + n) -= part * press(c, sym(n, d));
            out(i, j, k, 4) -= part * 0.5 *
                               (press(c, 0) + press(c, 1) + press(c, 2)) *
                               y(c, iU_ + d);
          }
        }
      }
    }
  });
}
