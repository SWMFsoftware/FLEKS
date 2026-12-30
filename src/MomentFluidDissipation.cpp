// Dissipation of the moment fluids: the switch that finds steep gradients, the
// diffusivities on the nodes, and the repair of a step with bad cells.

#include <algorithm>
#include <cmath>
#include <limits>

#include "GridUtility.h"
#include "MomentFluid.h"
#include "MomentFluidKernels.h"

using namespace amrex;
using namespace moment_fluid;

namespace {

// Diffusivity in every direction from the largest switch of the faces and the
// largest speed of the cells that touch a node.
void calc_node_diffusivity(Box const& nodeBox, Array4<Real const> const& phi,
                           Array4<Real const> const& speed,
                           Array4<Real> const& diff, InvDx const& invDx) {
  parallel_for_omp(
      nodeBox, 3, [=] AMREX_GPU_DEVICE(int i, int j, int k, int d) noexcept {
        const IntVect node{ AMREX_D_DECL(i, j, k) };
        Real phiMax = 0.0, speedMax = 0.0;
        for (int corner = 0; corner < nCorner; ++corner) {
          const IntVect c = corner_node(node - 1, corner);
          // The low face of a cell on the high side touches the node.
          if (d < nDim && c[d] == node[d])
            phiMax = amrex::max(phiMax, phi(c, d));
          speedMax = amrex::max(speedMax, speed(c, d));
        }
        diff(i, j, k, d) =
            (phiMax > 0.0) ? phiMax * 0.5 * speedMax / invDx[d] : 0.0;
      });
}

} // namespace

//==========================================================
// Dissipation switch on the faces, and the nodal diffusivities: a common one
// for mass and one per species for momentum and pressure.
void MomentFluid::calc_sensor() {
  isDiffusive = false;
  if (!param.useDissipation)
    return;

  forced.FillBoundary(geom.periodicity());
  faceSwitch.setVal(0.0);
  for (int s = 0; s < n_species(); ++s)
    raise_switch(s);

  const Real phiMax = faceSwitch.norm0(0, nDim, IntVect(0));
  maxSwitch = std::max(maxSwitch, phiMax);
  isDiffusive = phiMax > 0.0 || hasRegion;
  if (!isDiffusive)
    return;
  faceSwitch.FillBoundary(geom.periodicity());
  for (MFIter mfi(faceSwitch); mfi.isValid(); ++mfi) {
    // The nodes of a box touch the faces of its cells and of one ghost layer.
    const Real top =
        faceSwitch[mfi].norm<RunOn::Device>(mfi.fabbox(), 0, 0, nDim);
    isBoxDiffusive[mfi] = top > 0.0 || isBoxNearRegion[mfi];
    if (!isBoxDiffusive[mfi])
      continue;
    calc_diffusivity(mfi);
    if (isBoxNearRegion[mfi])
      add_interface_diffusion(mfi);
    limit_diffusion(mfi);
  }
}

//==========================================================
// Raise the switch where species s is steep.
void MomentFluid::raise_switch(int s) {
  const GpuArray<bool, nDim3> active = isActive;
  const int nP = species[s].nP;
  for (MFIter mfi(faceSwitch); mfi.isValid(); ++mfi) {
    const Array4<Real const> a = state[s][0][mfi].const_array();
    const Array4<Real const> flag = forced[mfi].const_array();
    const Array4<Real const> on = mask[mfi].const_array();
    const Array4<Real> phi = faceSwitch[mfi].array();
    parallel_for_omp(
        mfi.validbox(), nDim,
        [=] AMREX_GPU_DEVICE(int i, int j, int k, int d) noexcept {
          if (!active[d])
            return;
          const IntVect e = IntVect::TheDimensionVector(d);
          const IntVect c1{ AMREX_D_DECL(i, j, k) };
          const IntVect c0 = c1 - e;
          if (on(c0) * on(c1) == 0.0)
            return;
          Real sw = amrex::max(flag(c0), flag(c1));
          // The noise of the particles is no steep gradient.
          if (on(c0 - e) * on(c1 + e) == 0.0) {
            phi(i, j, k, d) = amrex::max(phi(i, j, k, d), sw);
            return;
          }
          auto bend = [&](IntVect const& c) {
            const Real r0 = a(c - e, iR_), r1 = a(c, iR_), r2 = a(c + e, iR_);
            const Real p0 = mean_pressure(a, c - e, nP);
            const Real p1 = mean_pressure(a, c, nP);
            const Real p2 = mean_pressure(a, c + e, nP);
            return amrex::max(
                std::abs(r2 - 2.0 * r1 + r0) / (r2 + 2.0 * r1 + r0),
                std::abs(p2 - 2.0 * p1 + p0) / (p2 + 2.0 * p1 + p0));
          };
          auto sound2 = [&](IntVect const& c) {
            return stiffness(a, c, nP, d) / a(c, iR_);
          };
          const Real level = (amrex::max(bend(c0), bend(c1)) - 0.02) / 0.08;
          const Real speed = std::sqrt(amrex::min(sound2(c0), sound2(c1)));
          const Real jump = a(c0, iU_ + d) - a(c1, iU_ + d);
          // Any compression is supersonic without a pressure along d.
          const Real squeeze =
              speed > 0.0 ? jump / speed : (jump > 0.0 ? 2.0 : 0.0);
          sw = amrex::max(sw, level, squeeze - 1.0);
          phi(i, j, k, d) =
              amrex::max(phi(i, j, k, d), amrex::min(sw, Real(1.0)));
        });
  }
}

//==========================================================
// Diffusivities of a box from the switch and the flow plus sound speed. Mass
// diffuses with the same coefficient in all species. Otherwise a neutral
// density gradient would carry a current.
void MomentFluid::calc_diffusivity(const MFIter& mfi) {
  const Box nodeBox = nodeMassDiff[mfi].box();
  const Box gbox = amrex::grow(mfi.validbox(), 1);
  const GpuArray<bool, nDim3> active = isActive;
  const Array4<Real const> phi = faceSwitch[mfi].const_array();
  // Of one species.
  FArrayBox speedFab(gbox, 3, The_Async_Arena());
  const Array4<Real> speed = speedFab.array();
  // Of all: 0-2 largest velocity, 3 mass density, 4-6 stiffness.
  FArrayBox allFab(gbox, 7, The_Async_Arena());
  allFab.setVal<RunOn::Device>(0.0);
  const Array4<Real> all = allFab.array();
  for (int s = 0; s < n_species(); ++s) {
    const int nP = species[s].nP;
    const Array4<Real const> a = state[s][0][mfi].const_array();
    parallel_for_omp(gbox, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
      const Real rho = a(i, j, k, iR_);
      all(i, j, k, 3) += rho;
      for (int d = 0; d < 3; ++d) {
        speed(i, j, k, d) = 0.0;
        if (!active[d])
          continue;
        const Real flow = std::abs(a(i, j, k, iU_ + d));
        const Real stiff =
            stiffness(a, IntVect{ AMREX_D_DECL(i, j, k) }, nP, d);
        speed(i, j, k, d) = flow + std::sqrt(stiff / rho);
        all(i, j, k, d) = amrex::max(all(i, j, k, d), flow);
        all(i, j, k, 4 + d) += stiff;
      }
    });
    calc_node_diffusivity(nodeBox, phi, speed, ownDiff[s][mfi].array(), invDx);
  }
  parallel_for_omp(
      gbox, 3, [=] AMREX_GPU_DEVICE(int i, int j, int k, int d) noexcept {
        speed(i, j, k, d) =
            all(i, j, k, d) + std::sqrt(all(i, j, k, 4 + d) / all(i, j, k, 3));
      });
  calc_node_diffusivity(nodeBox, phi, speed, nodeMassDiff[mfi].array(), invDx);
}

//==========================================================
// Keep the diffusion within the stability limit of the passes.
//
// A pass multiplies a wave by M = -i a - b. The transport gives |a| <= C / 2
// with the transport number C. The diffusion gives b >= 0, which is largest for
// a wave with the shortest wavelength along one axis and no variation along the
// others. The directions add up in this wave:
//   b <= dt * (sum of kappa_d / dx_d^2 + the largest of them).
// The step is stable up to C = 1 if b <= 1, and with 2 or 6 passes up to C = 2
// if b <= 1 / C^2. The bound holds for any diffusivities if it holds at every
// node, because every node exchanges among its own cells only. The viscosity
// also contains the ratio of the density at the node to the one of the cell.
// The last component of ownDiff is the room that b leaves for this ratio, until
// set_viscosity_density() replaces it. See Section 2.9 of the plan.
void MomentFluid::limit_diffusion(const MFIter& mfi) {
  const Real h = dt;
  const InvDx inv = invDx;
  const GpuArray<bool, nDim3> active = isActive;

  // Largest transport number of all species, but at least 1.
  const Box gbox = amrex::grow(mfi.validbox(), 1);
  FArrayBox numberFab(gbox, 1, The_Async_Arena());
  numberFab.setVal<RunOn::Device>(1.0);
  const Array4<Real> number = numberFab.array();
  for (int s = 0; s < n_species(); ++s) {
    const Array4<Real const> a = state[s][0][mfi].const_array();
    const Array4<Real const> p = stiff[s][mfi].const_array();
    parallel_for_omp(gbox, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
      const Real rate = transport_rate(a, IntVect{ AMREX_D_DECL(i, j, k) },
                                       p(i, j, k), inv, active);
      number(i, j, k) = amrex::max(number(i, j, k), h * rate);
    });
  }

  const Box nodeBox = nodeMassDiff[mfi].box();
  auto limit = [&](Array4<Real> const& diff, bool hasRoom) {
    parallel_for_omp(
        nodeBox, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
          Real b = diffusion_number(diff, i, j, k, inv, h);
          if (b > 0.0) {
            const IntVect node{ AMREX_D_DECL(i, j, k) };
            Real c = 1.0;
            for (int corner = 0; corner < nCorner; ++corner)
              c = amrex::max(c, number(corner_node(node - 1, corner)));
            b = b * c * c;
          }
          if (b > 1.0)
            for (int d = 0; d < 3; ++d)
              diff(i, j, k, d) /= b;
          if (hasRoom)
            diff(i, j, k, iViscRho_) =
                (b > 0.0) ? amrex::max(Real(1.0), 1.0 / b) : 1.0;
        });
  };
  limit(nodeMassDiff[mfi].array(), false);
  for (int s = 0; s < n_species(); ++s)
    limit(ownDiff[s][mfi].array(), true);
}

//==========================================================
// Density of the viscosity at the nodes: the mean of the cells around a node,
// but at most room times the smallest one. A pass divides the viscous force by
// the density of the cell, so with the mean alone the velocity of a light cell
// next to a dense one would grow. See limit_diffusion().
void MomentFluid::set_viscosity_density() {
  for (int s = 0; s < n_species(); ++s)
    for (MFIter mfi(ownDiff[s]); mfi.isValid(); ++mfi) {
      if (!isBoxDiffusive[mfi])
        continue;
      const Array4<Real const> rho = rhoStar[s][mfi].const_array();
      const Array4<Real> diff = ownDiff[s][mfi].array();
      parallel_for_omp(
          mfi.validbox(), [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
            const IntVect node{ AMREX_D_DECL(i, j, k) };
            Real sum = 0.0, low = rho(node);
            for (int corner = nCorner - 1; corner >= 0; --corner) {
              const Real r = rho(corner_node(node - 1, corner));
              sum += r;
              low = amrex::min(low, r);
            }
            const Real room = diff(i, j, k, iViscRho_);
            diff(i, j, k, iViscRho_) = amrex::min(sum / nCorner, room * low);
          });
    }
}

//==========================================================
// Dissipative terms of a pass on the valid cells of a box. Components: 0-2
// force on the momentum equation, 3 divergence of the diffusive mass flux,
// 4... rate of change of the pressure.
void MomentFluid::add_transport_diffusion(int s, const MFIter& mfi,
                                          FArrayBox& diffFab) const {
  const Box& box = mfi.validbox();
  const Box nodeBox = amrex::surroundingNodes(box);
  const InvDx inv = invDx;
  const int nP = species[s].nP;
  const Array4<Real const> a = state[s][0][mfi].const_array();
  const Array4<Real const> y = midState[s][mfi].const_array();
  const Array4<Real const> rs = rhoStar[s][mfi].const_array();
  const Array4<Real const> kap = ownDiff[s][mfi].const_array();
  const Array4<Real const> cb = cellB[mfi].const_array();
  const Array4<Real const> gyro =
      (nP == 2) ? gyration[s][mfi].const_array() : Array4<Real const>();

  FArrayBox fluxFab(nodeBox, 3, The_Async_Arena());
  FArrayBox advFab(box, 4, The_Async_Arena());
  const Array4<Real> out = diffFab.array();
  const Array4<Real> adv(advFab.array(), 0, 3), div(advFab.array(), 3, 1);
  const Array4<Real const> massDiff = nodeMassDiff[mfi].const_array();

  // Momentum carried by the diffusive mass flux of rhoStar.
  diffusive_flux(nodeBox, massDiff, rs, 0, fluxFab.array(), inv);
  node_advect(box, fluxFab.const_array(), y, iU_, adv, div, inv);
  // The mass flux itself uses the density of the last pass.
  diffusive_flux(nodeBox, massDiff, y, iR_, fluxFab.array(), inv);
  const Array4<Real const> flux = fluxFab.const_array();
  FArrayBox neutralFab(amrex::grow(box, 1), 1, The_Async_Arena());
  fill_neutral_density(s, mfi, neutralFab);
  const Array4<Real const> neutral = neutralFab.const_array();

  parallel_for_omp(box, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
    const IntVect c1{ AMREX_D_DECL(i, j, k) };
    Real divM = 0.0;
    for (int d = 0; d < nDim; ++d)
      divM += corner_diff<0>(flux, i, j, k, d, d, inv);
    for (int c = 0; c < 3; ++c)
      out(i, j, k, c) = adv(i, j, k, c);
    for (int c = 0; c < nP; ++c)
      out(i, j, k, 4 + c) = 0.0;

    // Heat of the viscosity for the velocity difference jump of two cells, half
    // in each of them.
    auto add_heat = [&](Real visc, const Real jump[3]) {
      if (nP == 6) {
        for (int p = 0; p < 3; ++p)
          for (int q = p; q < 3; ++q)
            out(i, j, k, 4 + sym(p, q)) += visc * jump[p] * jump[q];
        return;
      }
      const Real jump2 =
          jump[0] * jump[0] + jump[1] * jump[1] + jump[2] * jump[2];
      out(i, j, k, 4) += 0.5 * visc * (gammaFluid - 1.0) * jump2;
      if (nP == 2) {
        // The part along the field makes the pressure anisotropic.
        const Real b[3] = { cb(i, j, k, 0), cb(i, j, k, 1), cb(i, j, k, 2) };
        Real dir[3];
        const Real chi = unit_vector(b, dir) * gyro(i, j, k);
        const Real along =
            dir[0] * jump[0] + dir[1] * jump[1] + dir[2] * jump[2];
        out(i, j, k, 5) += chi * visc * (1.5 * along * along - 0.5 * jump2);
      }
    };

    for_each_exchange(
        c1, inv, [&](int corner, IntVect const& node, int d, Real coef) {
          const Real rate = coef * massDiff(node, d);
          if (rate > 0.0)
            for (int m = 1; m < nTrans; ++m) {
              const IntVect c2 = c1 + side_cell(corner, d, m, false);
              divM -= rate * (neutral(c2) - neutral(c1));
            }
          const Real kf = coef * kap(node, d);
          if (kf <= 0.0)
            return;
          const Real visc = kf * kap(node, iViscRho_);
          for (int m = 0; m < nTrans; ++m) {
            const IntVect c2 = c1 + side_cell(corner, d, m, true);
            Real jump[3];
            for (int c = 0; c < 3; ++c) {
              out(i, j, k, c) -= visc * (y(c2, iU_ + c) - y(c1, iU_ + c));
              jump[c] = a(c2, iU_ + c) - a(c1, iU_ + c);
            }
            for (int c = 0; c < nP; ++c)
              out(i, j, k, 4 + c) += kf * (y(c2, iP_ + c) - y(c1, iP_ + c));
            add_heat(visc, jump);
          }
        });
    out(i, j, k, 3) = divM;
  });
}

//==========================================================
// Divergence of the dissipative fluxes of a candidate: mass, momentum (3) and
// energy. With useNewVelocity only the kinetic energy flux of the new velocity.
void MomentFluid::add_diffusion_divergence(int s, const MFIter& mfi,
                                           bool useNewVelocity,
                                           FArrayBox& divFab) const {
  const Box& box = mfi.validbox();
  const Box nodeBox = amrex::surroundingNodes(box);
  const InvDx inv = invDx;
  const int nP = species[s].nP;
  const Array4<Real const> a = state[s][0][mfi].const_array();
  const Array4<Real const> y = midState[s][mfi].const_array();
  const Array4<Real const> vel(useNewVelocity ? newState[s][mfi].const_array()
                                              : a);
  const Array4<Real const> massDiff = nodeMassDiff[mfi].const_array();
  const Array4<Real const> kap = ownDiff[s][mfi].const_array();
  const Array4<Real const> share = cellWork[mfi].const_array();
  const Array4<Real> out = divFab.array();

  FArrayBox neutralFab(amrex::grow(box, 1), 1, The_Async_Arena());
  fill_neutral_density(s, mfi, neutralFab);
  const Array4<Real const> neutral = neutralFab.const_array();

  // Diffusive mass flux D. adv: 0-2 D.grad(vel) and 3 div(D), 4-7 the same for
  // the velocity of the midpoint.
  FArrayBox fluxFab(nodeBox, 3, The_Async_Arena());
  diffusive_flux(nodeBox, massDiff, y, iR_, fluxFab.array(), inv);
  FArrayBox advFab(box, 8, The_Async_Arena());
  const Array4<Real> adv = advFab.array();
  node_advect(box, fluxFab.const_array(), vel, iU_, Array4<Real>(adv, 0, 3),
              Array4<Real>(adv, 3, 1), inv);
  if (!useNewVelocity)
    node_advect(box, fluxFab.const_array(), y, iU_, Array4<Real>(adv, 4, 3),
                Array4<Real>(adv, 7, 1), inv);
  const Array4<Real const> ad = advFab.const_array();

  parallel_for_omp(box, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
    const IntVect c1{ AMREX_D_DECL(i, j, k) };
    const Real divD = ad(i, j, k, 3);
    Real mass = 0.0, push[3] = { 0.0, 0.0, 0.0 }, energy = 0.0;
    for (int c = 0; c < 3; ++c) {
      const Real v = vel(c1, iU_ + c);
      energy += 0.5 * v * (ad(i, j, k, c) + 0.5 * v * divD);
    }
    if (!useNewVelocity) {
      mass = divD;
      for (int c = 0; c < 3; ++c)
        push[c] = ad(i, j, k, 4 + c) + y(c1, iU_ + c) * divD;
      // Work of E on the diffusive charge flux.
      energy -= share(i, j, k) * mean_pressure(a, c1, nP);
    }

    for_each_exchange(
        c1, inv, [&](int corner, IntVect const& node, int d, Real coef) {
          const Real rate = coef * massDiff(node, d);
          if (rate > 0.0)
            for (int m = 1; m < nTrans; ++m) {
              // The neutral mass carries the mean momentum of its two cells.
              const IntVect c2 = c1 + side_cell(corner, d, m, false);
              const Real part = -rate * (neutral(c2) - neutral(c1));
              for (int c = 0; c < 3; ++c)
                energy += 0.25 * part * vel(c2, iU_ + c) * vel(c1, iU_ + c);
              if (useNewVelocity)
                continue;
              mass += part;
              for (int c = 0; c < 3; ++c)
                push[c] += 0.5 * part * (y(c2, iU_ + c) + y(c1, iU_ + c));
            }
          const Real kf = coef * kap(node, d);
          if (useNewVelocity || kf <= 0.0)
            return;
          const Real visc = kf * kap(node, iViscRho_);
          for (int m = 0; m < nTrans; ++m) {
            const IntVect c2 = c1 + side_cell(corner, d, m, true);
            for (int c = 0; c < 3; ++c) {
              const Real v1 = y(c1, iU_ + c), v2 = y(c2, iU_ + c);
              push[c] -= visc * (v2 - v1);
              energy -= 0.5 * visc * (v2 * v2 - v1 * v1);
            }
            energy -= 1.5 * kf *
                      (mean_pressure(y, c2, nP) - mean_pressure(y, c1, nP));
          }
        });
    out(i, j, k, 0) += mass;
    for (int c = 0; c < 3; ++c)
      out(i, j, k, 1 + c) += push[c];
    out(i, j, k, 4) += energy;
  });
}

//==========================================================
// Density whose exchange among the cells of one side of a node completes the
// diffusive nodal mass flux. The nodal flux carries the current in Ampere's
// law, so this exchange must not move charge: the lightest charged species
// balances the charge of all others.
void MomentFluid::fill_neutral_density(int iSpecies, const MFIter& mfi,
                                       FArrayBox& rhoFab) const {
  const Box gbox = rhoFab.box();
  const Array4<Real> out = rhoFab.array();
  rhoFab.setVal<RunOn::Device>(0.0);
  for (int s = 0; s < n_species(); ++s) {
    Real weight = (s == iSpecies) ? 1.0 : 0.0;
    if (iSpecies == iNeutralizer)
      weight = (s == iSpecies) ? 0.0 : -species[s].qom / species[iSpecies].qom;
    if (weight == 0.0)
      continue;
    const Array4<Real const> y = midState[s][mfi].const_array();
    parallel_for_omp(gbox, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
      out(i, j, k) += weight * y(i, j, k, iR_);
    });
  }
}

//==========================================================
void MomentFluid::force_dissipation(int nWide) {
  ++nRetry;
  MultiFab flag(forced.boxArray(), forced.DistributionMap(), 1, 1);
  MultiFab last(forced.boxArray(), forced.DistributionMap(), 1, 1);
  flag.setVal(0.0);
  for (int s = 0; s < n_species(); ++s) {
    const int nP = species[s].nP;
    for (MFIter mfi(flag); mfi.isValid(); ++mfi) {
      const Array4<Real const> a = state[s][0][mfi].const_array();
      const Array4<Real const> n = newState[s][mfi].const_array();
      const Array4<Real const> on = mask[mfi].const_array();
      const Array4<Real> f = flag[mfi].array();
      parallel_for_omp(
          mfi.validbox(), [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
            if (on(i, j, k) != 0.0 && !is_good_candidate(n, a, i, j, k, nP))
              f(i, j, k) = 1.0;
          });
    }
  }
  for (int layer = 0; layer < nWide; ++layer) {
    std::swap(flag, last);
    last.FillBoundary(geom.periodicity());
    for (MFIter mfi(flag); mfi.isValid(); ++mfi) {
      const Array4<Real const> f0 = last[mfi].const_array();
      const Array4<Real> f = flag[mfi].array();
      parallel_for_omp(
          mfi.validbox(), [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
            const IntVect cell{ AMREX_D_DECL(i, j, k) };
            Real top = 0.0;
            Loop(Box(cell - 1, cell + 1), [&](int i2, int j2, int k2) {
              top = amrex::max(top, f0(i2, j2, k2));
            });
            f(i, j, k) = top;
          });
    }
  }
  for (MFIter mfi(flag); mfi.isValid(); ++mfi) {
    const Array4<Real const> f = flag[mfi].const_array();
    const Array4<Real> total = forced[mfi].array();
    parallel_for_omp(mfi.validbox(),
                     [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
                       total(i, j, k) = amrex::max(total(i, j, k), f(i, j, k));
                     });
  }
}

//==========================================================
bool MomentFluid::borrow_energy(std::string& reason) {
  ++nBorrow;
  // Only a finite state with positive density can be repaired. The minimum of a
  // MultiFab may ignore NaN, so count the cells.
  Long nBad = 0;
  for (int s = 0; s < n_species(); ++s) {
    auto const& ma = newState[s].const_arrays();
    auto const& mOn = mask.const_arrays();
    nBad += count_cells(newState[s], [=] AMREX_GPU_DEVICE(int nb, int i, int j,
                                                          int k) noexcept {
      constexpr Real big = std::numeric_limits<Real>::max();
      const Real rho = ma[nb](i, j, k, iR_), e = ma[nb](i, j, k, iP_);
      return mOn[nb](i, j, k) != 0.0 &&
             !(rho > 0.0 && rho <= big && std::abs(e) <= big);
    });
  }
  if (nBad > 0) {
    reason = "the density is not positive or the state is not finite";
    return false;
  }
  for (int s = 0; s < n_species(); ++s)
    if (!borrow_species_energy(s)) {
      reason = "the internal energy near a cell is too small";
      return false;
    }
  return true;
}

//==========================================================
bool MomentFluid::borrow_species_energy(int s) {
  const GpuArray<bool, nDim3> active = isActive;
  const int nP = species[s].nP;
  int nSide = 0;
  for (int d = 0; d < nDim; ++d)
    nSide += active[d] ? 2 : 0;
  // At most half of the difference to the neighbors leaves a cell.
  const Real rate = 0.5 / std::max(nSide, 1);

  // Components: 0 energy above the floor, 1 is 1 in the cells that exchange
  // energy with all their neighbors, 2 the same for the next iteration.
  MultiFab excess(newState[s].boxArray(), newState[s].DistributionMap(), 3, 1);
  excess.setVal(0.0);
  // The limit is on purpose: this moves energy by about 10 cells. If that is
  // not enough, the solution is wrong in a wide region.
  constexpr int nIterMax = 400;
  for (int iter = 0; iter < nIterMax; ++iter) {
    auto const& mo = state[s][0].const_arrays();
    auto const& mn = newState[s].const_arrays();
    auto const& mOn = mask.const_arrays();
    auto const& mx = excess.arrays();
    // Update the excess and count the cells that are short of energy.
    const Long nShort = count_cells(
        excess, [=] AMREX_GPU_DEVICE(int nb, int i, int j, int k) noexcept {
          Array4<Real> const& x = mx[nb];
          if (mOn[nb](i, j, k) == 0.0)
            return false;
          const Real low = energy_floor(mo[nb], i, j, k, nP);
          x(i, j, k, 0) = mn[nb](i, j, k, iP_) - low;
          // A shortfall of the size of roundoff needs no repair.
          const bool isShort = x(i, j, k, 0) < -1e-9 * low;
          x(i, j, k, 1) = isShort ? Real(1.0) : x(i, j, k, 2);
          return isShort;
        });
    if (nShort == 0)
      return true;
    excess.FillBoundary(0, 2, IntVect(1), geom.periodicity());
    for (MFIter mfi(excess); mfi.isValid(); ++mfi) {
      const Array4<Real> n = newState[s][mfi].array();
      const Array4<Real> x = excess[mfi].array();
      const Array4<Real const> on = mask[mfi].const_array();
      parallel_for_omp(
          mfi.validbox(), [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
            amrex::ignore_unused(k);
            const IntVect c{ AMREX_D_DECL(i, j, k) };
            Real gain = 0.0, region = x(c, 1);
            for (int d = 0; d < nDim; ++d) {
              if (!active[d])
                continue;
              for (int side = -1; side <= 1; side += 2) {
                const IntVect c2 = c + side * IntVect::TheDimensionVector(d);
                // The fluid does not take energy from the particles.
                if (on(c) * on(c2) == 0.0)
                  continue;
                if (x(c, 1) + x(c2, 1) > 0.0)
                  gain += x(c2, 0) - x(c, 0);
                region = amrex::max(region, x(c2, 1));
              }
            }
            n(c, iP_) += rate * gain;
            x(c, 2) = region;
          });
    }
  }
  return false;
}
