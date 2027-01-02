// Change of particles to a moment fluid and back (#MOMENTFLUID): the moments of
// the particles in the cells, and particles sampled from the state of a fluid.
// These functions run on the host.

#include <algorithm>
#include <array>
#include <cmath>

#include "GpuBackend.h"
#include "GridUtility.h"
#include "MomentFluidKernels.h"
#include "Particles.h"
#include "Timer.h"

using namespace amrex;
using moment_fluid::sym;

namespace {

using Velocity = std::array<Real, 3>;
using FluidState = std::array<Real, PicParticles::nFluidState>;

// Mass, momentum and momentum flux of a particle with the mass m.
FluidState particle_moments(Real m, const Real vel[3]) {
  FluidState moments;
  moments[0] = m;
  for (int c = 0; c < 3; ++c) {
    moments[1 + c] = m * vel[c];
    for (int d = c; d < 3; ++d)
      moments[4 + sym(c, d)] = m * vel[c] * vel[d];
  }
  return moments;
}

// Lower triangular L with L L^T = a for a symmetric matrix (xx, yy, zz, xy, xz,
// yz). A direction without spread gives a zero column.
void cholesky(const Real a[6], Real l[3][3]) {
  const Real tiny = 1e-14 * std::max({ a[0], a[1], a[2], Real(0.0) });
  auto root = [tiny](Real x) { return x > tiny ? std::sqrt(x) : 0.0; };
  auto divide = [](Real x, Real y) { return y > 0.0 ? x / y : 0.0; };
  l[0][1] = l[0][2] = l[1][2] = 0.0;
  l[0][0] = root(a[0]);
  l[1][0] = divide(a[3], l[0][0]);
  l[2][0] = divide(a[4], l[0][0]);
  l[1][1] = root(a[1] - l[1][0] * l[1][0]);
  l[2][1] = divide(a[5] - l[2][0] * l[1][0], l[1][1]);
  l[2][2] = root(a[2] - l[2][0] * l[2][0] - l[2][1] * l[2][1]);
}

// Fill the first nPair elements with independent normal deviates and calculate
// the Cholesky factor of their covariance matrix.
void draw_normal_deviates(RandNum& rng, int nPair, Vector<Velocity>& xi,
                          Real factor[3][3]) {
  Real cov[6] = { 0.0, 0.0, 0.0, 0.0, 0.0, 0.0 };
  for (int n = 0; n < nPair; ++n) {
    Real g[4];
    for (int c = 0; c < 4; c += 2) {
      const Real r = std::sqrt(-2.0 * std::log(1.0 - .999999999 * rng()));
      const Real angle = 2.0 * M_PI * rng();
      g[c] = r * std::cos(angle);
      g[c + 1] = r * std::sin(angle);
    }
    xi[n] = { g[0], g[1], g[2] };
    for (int c = 0; c < 3; ++c)
      for (int d = c; d < 3; ++d)
        cov[sym(c, d)] += g[c] * g[d] / nPair;
  }
  cholesky(cov, factor);
}

// Fill vel with random velocities that have no mean, no heat flux and exactly
// the given covariance matrix. The second half mirrors the first one.
void draw_velocities(RandNum& rng, const Real covariance[6],
                     Vector<Velocity>& vel) {
  const int nPair = vel.size() / 2;
  // Few pairs can lie in a plane by chance: draw them again.
  Real s[3][3], t[3][3];
  do {
    draw_normal_deviates(rng, nPair, vel, s);
  } while (s[0][0] == 0.0 || s[1][1] == 0.0 || s[2][2] == 0.0);
  cholesky(covariance, t);
  for (int n = 0; n < nPair; ++n) {
    Velocity& g = vel[n];
    // Solve with s: a covariance of one. Then multiply by t.
    g[0] /= s[0][0];
    g[1] = (g[1] - s[1][0] * g[0]) / s[1][1];
    g[2] = (g[2] - s[2][0] * g[0] - s[2][1] * g[1]) / s[2][2];
    g = { t[0][0] * g[0], t[1][0] * g[0] + t[1][1] * g[1],
          t[2][0] * g[0] + t[2][1] * g[1] + t[2][2] * g[2] };
    vel[nPair + n] = { -g[0], -g[1], -g[2] };
  }
}

} // namespace

//==========================================================
template <int NStructReal, int NStructInt>
void Particles<NStructReal, NStructInt>::add_cell_moments(MultiFab& momentMF,
                                                          int iLev) {
  timing_func("Pts::add_cell_moments");
  const Real coef = qomSign * mass * invVol[iLev];
  parallel_for_cell_tiles(*this, iLev, [&](const auto& item, int /*ord*/) {
    FluidState sum = {};
    for (const auto& p : item.ptile->GetArrayOfStructs()) {
      if (p.id() < 0)
        continue;
      const Real vel[3] = { p.rdata(iup_), p.rdata(ivp_), p.rdata(iwp_) };
      const FluidState moments = particle_moments(coef * p.rdata(iqp_), vel);
      for (int c = 0; c < nFluidState; ++c)
        sum[c] += moments[c];
    }
    const Array4<Real> arr = momentMF[item.grid].array();
    for (int c = 0; c < nFluidState; ++c)
      arr(item.cell, c) += sum[c];
  });
}

//==========================================================
template <int NStructReal, int NStructInt>
void Particles<NStructReal, NStructInt>::add_center_moments(MultiFab& stateMF,
                                                            Real shift,
                                                            int iLev) {
  timing_func("Pts::add_center_moments");
  AMREX_ALWAYS_ASSERT(stateMF.nGrow() >= 2);
  const Real coefMass = qomSign * mass * invVol[iLev];
  Real maxShift = 0.0;
  for (PIter pti(*this, iLev); pti.isValid(); ++pti) {
    const Array4<Real> arr = stateMF[pti].array();
    for (const auto& p : pti.GetArrayOfStructs()) {
      if (p.id() < 0)
        continue;
      const Real vel[3] = { p.rdata(iup_), p.rdata(ivp_), p.rdata(iwp_) };
      RealVect xyz = p.pos();
      for (int d = 0; d < nDim; ++d) {
        xyz[d] += shift * vel[d];
        maxShift =
            std::max(maxShift, std::abs(shift * vel[d]) * invDx[iLev][d]);
      }
      if (maxShift > 1.0)
        break;

      IntVect lo;
      RealVect w;
      find_cell_index(xyz, plo[iLev].begin(), invDx[iLev].begin(), lo, w);
      const FluidState moments =
          particle_moments(coefMass * p.rdata(iqp_), vel);
      for (int n = 0; n < (1 << nDim); ++n) {
        IntVect cell = lo;
        Real weight = 1.0;
        for (int d = 0; d < nDim; ++d) {
          const int up = (n >> d) & 1;
          cell[d] += up;
          weight *= up ? w[d] : 1.0 - w[d];
        }
        for (int c = 0; c < nFluidState; ++c)
          arr(cell, c) += weight * moments[c];
      }
    }
  }
  ParallelDescriptor::ReduceRealMax(maxShift);
  if (maxShift > 1.0)
    Abort("A particle moves by more than two cells per step. Reduce the time "
          "step before the change to a moment fluid.");
}

//==========================================================
template <int NStructReal, int NStructInt>
void Particles<NStructReal, NStructInt>::scale_weights(const MultiFab& factorMF,
                                                       int iLev) {
  for_each_cell_tile_serial(*this, iLev, [&](const auto& item, int /*ord*/) {
    const Real factor = factorMF[item.grid].const_array()(item.cell);
    if (factor == 0.0)
      item.ptile->resize(0);
    else if (factor != 1.0)
      for (auto& p : item.ptile->GetArrayOfStructs())
        p.rdata(iqp_) *= factor;
  });
}

//==========================================================
template <int NStructReal, int NStructInt>
void Particles<NStructReal, NStructInt>::sample_fluid_state(
    const MultiFab& stateMF, int iLev) {
  this->clearParticles();
  iMultiFab all(stateMF.boxArray(), stateMF.DistributionMap(), 1, 0);
  all.setVal(1);
  sample_fluid_cells(stateMF, all, iLev);
  redistribute_particles();
}

//==========================================================
template <int NStructReal, int NStructInt>
void Particles<NStructReal, NStructInt>::sample_fluid_cells(
    const MultiFab& stateMF, const iMultiFab& select, int iLev) {
  timing_func("Pts::sample_fluid_cells");
  const int np = product(nPartPerCell);
  // The particles come in pairs. Three pairs are the least that can have any
  // covariance matrix.
  if (np % 2 != 0 || np < 6)
    Abort("The change from a moment fluid to particles needs an even number of "
          "at least 6 particles per cell in #PARTICLES.");

  const Real volume = dx[iLev].product();
  const int nz = nDim > 2 ? nPartPerCell[nDim - 1] : 1;
  HostFabCache hostState;
  // Velocities relative to the flow.
  Vector<Velocity> thermal(np);

  for (MFIter mfi = MakeMFIter(iLev, false); mfi.isValid(); ++mfi) {
    const Array4<Real const> state = hostState.array(stateMF, mfi);
    const Array4<int const> isSelected = select[mfi].const_array();
    const Box& box = mfi.validbox();
    for (BoxIterator bit(box); bit.ok(); ++bit) {
      const IntVect ijk = bit();
      if (isSelected(ijk) <= 0)
        continue;

      // The positions do not depend on the species, so that a neutral plasma
      // stays neutral on both legacy and large mixed-seed grids.
      RandNum rngPos, rngVel;
      const long posSeed = calc_position_random_seed(iLev, ijk, nPartPerCell);
      const long seed = calc_random_seed(iLev, ijk, nPartPerCell);
      rngPos.set_seed(posSeed + 1);
      rngVel.set_seed(seed + 1 + 104729L * (speciesID + 1));

      const Real rho = state(ijk, 0);
      Real covariance[6];
      for (int c = 0; c < 6; ++c)
        covariance[c] = state(ijk, 4 + c) / rho;
      draw_velocities(rngVel, covariance, thermal);

      auto& tile = get_particle_tile(iLev, mfi, ijk);
      int n = 0;
      for (int ii = 0; ii < nPartPerCell[ix_]; ++ii)
        for (int jj = 0; jj < nPartPerCell[iy_]; ++jj)
          for (int kk = 0; kk < nz; ++kk, ++n) {
            const IntVect sub{ AMREX_D_DECL(ii, jj, kk) };
            auto p = make_particle();
            for (int d = 0; d < nDim; ++d)
              p.pos(d) = plo[iLev][d] +
                         dx[iLev][d] *
                             (ijk[d] + (sub[d] + rngPos()) / nPartPerCell[d]);
            for (int c = 0; c < 3; ++c)
              p.rdata(iup_ + c) = state(ijk, 1 + c) + thermal[n][c];
            p.rdata(iqp_) = qomSign * rho / mass * volume / np;
            set_ids(p);
            tile.push_back(p);
          }
    }
  }
}

//==========================================================
template <int NStructReal, int NStructInt>
void Particles<NStructReal, NStructInt>::drift(Real dt) {
  for (int iLev = 0; iLev < n_lev(); ++iLev)
    for (PIter pti(*this, iLev); pti.isValid(); ++pti)
      for (auto& p : pti.GetArrayOfStructs()) {
        const Real vel[3] = { p.rdata(iup_), p.rdata(ivp_), p.rdata(iwp_) };
        for (int d = 0; d < nDim; ++d)
          p.pos(d) += dt * vel[d];
      }
  redistribute_particles();
}

#define INSTANTIATE_PARTICLES_FLUID(T)                                         \
  template void T::add_cell_moments(MultiFab&, int);                           \
  template void T::add_center_moments(MultiFab&, Real, int);                   \
  template void T::scale_weights(const MultiFab&, int);                        \
  template void T::sample_fluid_state(const MultiFab&, int);                   \
  template void T::sample_fluid_cells(const MultiFab&, const iMultiFab&, int); \
  template void T::drift(Real);

INSTANTIATE_PARTICLES_FLUID(PicParticles)
#undef INSTANTIATE_PARTICLES_FLUID
