// Exchange of particles with the moment fluids across the faces of a PIC region
// (#PICREGION). See Section "Phase 3" of
// docs/plans/2026-12-22-pic-multifluid.md.
//
// isFluid is MomentFluid::fluid_mask(): component 0 is 1 in the fluid cells and
// 0 in the PIC cells. These functions run on the host.

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <limits>
#include <optional>
#include <string>
#include <vector>

#include "GpuBackend.h"
#include "GridUtility.h"
#include "MomentFluidKernels.h"
#include "Particles.h"
#include "Timer.h"

using namespace amrex;
using moment_fluid::sym;

namespace {

// Mass, momentum and energy of some particles.
struct ParticleSums {
  Real mass = 0.0, momentum[3] = { 0.0, 0.0, 0.0 }, energy = 0.0;

  void add(Real m, const Real vel[3]) {
    mass += m;
    for (int c = 0; c < 3; ++c) {
      momentum[c] += m * vel[c];
      energy += 0.5 * m * vel[c] * vel[c];
    }
  }
  // Add a fraction of other particles.
  void add(Real fraction, const ParticleSums& other) {
    mass += fraction * other.mass;
    for (int c = 0; c < 3; ++c)
      momentum[c] += fraction * other.momentum[c];
    energy += fraction * other.energy;
  }
  // Add coef times the momentum and the energy to a cell of an array.
  void deposit(Array4<Real> const& gain, IntVect const& cell, Real coef) const {
    for (int c = 0; c < 3; ++c)
      gain(cell, c) += coef * momentum[c];
    gain(cell, 3) += coef * energy;
  }
};

// A fixed number in [0, 1) for every key.
Real hashed_shift(std::uint64_t key) {
  key += 0x9e3779b97f4a7c15ULL;
  key = (key ^ (key >> 30)) * 0xbf58476d1ce4e5b9ULL;
  key = (key ^ (key >> 27)) * 0x94d049bb133111ebULL;
  key ^= key >> 31;
  return static_cast<Real>(key >> 12) / static_cast<Real>(1ULL << 52);
}

// Radical inverse: the Halton sequence in one dimension.
Real halton(std::int64_t index, int base) {
  Real sum = 0.0, scale = 1.0;
  while (index > 0) {
    scale /= base;
    sum += scale * static_cast<Real>(index % base);
    index /= base;
  }
  return sum;
}

// Numbers in [0, 1) for the particles that enter through one face: the Halton
// sequence in six dimensions with a fixed shift for every face.
class FaceNumbers {
public:
  explicit FaceNumbers(std::uint64_t key) {
    for (int c = 0; c < n; ++c)
      shift[c] = hashed_shift(key * 8 + c);
  }
  std::array<Real, 6> operator()(std::int64_t index) const {
    constexpr int bases[n] = { 2, 3, 5, 7, 11, 13 };
    std::array<Real, n> z;
    for (int c = 0; c < n; ++c) {
      z[c] = halton(index, bases[c]) + shift[c];
      z[c] -= std::floor(z[c]);
    }
    return z;
  }

private:
  static constexpr int n = 6;
  std::array<Real, n> shift;
};

// Speeds v > 0 distributed as v exp(-(v - s)^2 / 2): the particles of a normal
// distribution with the mean s that cross a face.
class FluxSpeed {
public:
  explicit FluxSpeed(Real s) {
    // Against a fast flow only the end of the tail arrives.
    lo = std::max(s - 6.0, 0.0);
    const Real hi = s < -6.0 ? -36.0 / s : std::max(s, Real(0.0)) + 6.0;
    step = (hi - lo) / n;
    Real last = 0.0;
    for (int i = 0; i <= n; ++i) {
      const Real v = lo + i * step;
      // The common factor for s < 0 is left out, so nothing underflows.
      const Real arg = s > 0.0 ? 0.5 * (v - s) * (v - s) : v * (0.5 * v - s);
      const Real f = v * std::exp(-arg);
      sum[i] = i == 0 ? 0.0 : sum[i - 1] + last + f;
      last = f;
    }
  }
  Real operator()(Real q) const {
    const Real x = q * sum[n];
    const int i = std::clamp<int>(
        static_cast<int>(std::upper_bound(sum.begin(), sum.end(), x) -
                         sum.begin()),
        1, n);
    const Real width = sum[i] - sum[i - 1];
    return lo + step * (i - 1 + (width > 0.0 ? (x - sum[i - 1]) / width : 0.0));
  }

private:
  static constexpr int n = 600;
  Real lo = 0.0, step = 0.0;
  std::array<Real, n + 1> sum;
};

// Flux of a normal distribution with the mean s and the width 1 through a face.
Real normal_flux(Real s) {
  return std::max(std::exp(-0.5 * s * s) / std::sqrt(2.0 * M_PI) +
                      0.5 * s * std::erfc(-s / std::sqrt(2.0)),
                  0.0);
}

// The particles of a fluid that enter through a face with the normal d. Their
// velocities have a normal distribution with the mean and the pressure tensor
// of the fluid, weighted with the speed toward the face.
class Inflow {
public:
  // state: density, velocity (3) and pressure tensor (6) in the cell outside.
  // sign: direction into the region.
  Inflow(Array4<Real const> const& state, IntVect const& outside, int d,
         int sign)
      : d(d),
        t1((d + 1) % 3),
        t2((d + 2) % 3),
        sign(sign),
        rho(state(outside, 0)) {
    for (int c = 0; c < 3; ++c)
      u[c] = state(outside, 1 + c);
    for (int c = 0; c < 6; ++c)
      t[c] = state(outside, 4 + c) / rho;
    // The pressure at the end of the step is extrapolated and can be negative.
    // The particles still have to follow the flow.
    const Real trace = std::max(t[0] + t[1] + t[2], Real(0.0));
    th = std::sqrt(std::max({ t[d], 1e-12 * trace, 1e-8 * u[d] * u[d] }));
    s = th > 0.0 ? sign * u[d] / th : 0.0;
  }

  Real density() const { return rho; }
  // Flow speed into the region in units of the thermal speed.
  Real speed_ratio() const { return s; }
  // Mass that the fluid supplies per area and time.
  Real supply() const { return rho * th * normal_flux(s); }

  // Prepare velocity().
  void set_sampler() {
    speed.emplace(s);
    // The tangential velocities depend on the normal one through P_nt.
    const Real t11 = t[t1], t22 = t[t2], t12 = t[sym(t1, t2)];
    const Real var = th * th;
    s1 = var > 0.0 ? t[sym(d, t1)] / var : 0.0;
    s2 = var > 0.0 ? t[sym(d, t2)] / var : 0.0;
    l11 = std::sqrt(std::max(t11 - var * s1 * s1, Real(0.0)));
    l21 = l11 > 0.0 ? (t12 - var * s1 * s2) / l11 : 0.0;
    l22 = std::sqrt(std::max(t22 - var * s2 * s2 - l21 * l21, Real(0.0)));
  }
  // Velocity for three numbers in [0, 1).
  void velocity(Real q1, Real q2, Real q3, Real v[3]) const {
    v[d] = sign * th * (*speed)(q1);
    const Real r = std::sqrt(-2.0 * std::log(1.0 - .999999999 * q2));
    const Real g1 = r * std::cos(2.0 * M_PI * q3);
    const Real g2 = r * std::sin(2.0 * M_PI * q3);
    v[t1] = u[t1] + s1 * (v[d] - u[d]) + l11 * g1;
    v[t2] = u[t2] + s2 * (v[d] - u[d]) + l21 * g1 + l22 * g2;
  }

private:
  int d, t1, t2, sign;
  // t is the pressure tensor per density.
  Real rho, u[3], t[6], th, s;
  Real s1 = 0.0, s2 = 0.0, l11 = 0.0, l21 = 0.0, l22 = 0.0;
  std::optional<FluxSpeed> speed;
};

// Mean of the normal component of a nodal vector on a face of a cell. up is 1
// for the face on the high side.
Real face_mean(Array4<Real const> const& node, IntVect const& cell, int d,
               int up) {
  constexpr int nFaceNode = 1 << (nDim - 1);
  Real sum = 0.0;
  for (int n = 0; n < nFaceNode; ++n) {
    IntVect corner = cell;
    corner[d] += up;
    for (int e = 0, m = n; e < nDim; ++e)
      if (e != d) {
        corner[e] += m & 1;
        m >>= 1;
      }
    sum += node(corner, d) / nFaceNode;
  }
  return sum;
}

// Position in units of the cell for a particle that has entered through the
// face with the normal d at a random time of the step. path: how far it moves
// in a step.
RealVect entry_position(int d, int up, Real path,
                        const std::array<Real, 6>& z) {
  // A particle at a face belongs to the cell inside.
  constexpr Real eps = 1e-8;
  RealVect x;
  for (int e = 0, m = 4; e < nDim; ++e) {
    if (e == d)
      x[e] = up ? 1.0 - path * z[1] : path * z[1];
    else
      x[e] = z[m++];
    x[e] = std::clamp(x[e], eps, Real(1.0) - eps);
  }
  return x;
}

// Follow the straight path of a particle back to the last face between a PIC
// and a fluid cell. It is in the fluid cell now, at x from its low corner, and
// has moved by move, both in units of the cell size. In the end cell is the PIC
// cell, and the particle has left it in direction dir. Returns false if this is
// more than nMax cells away.
bool trace_back(Array4<Real const> const& fluid, const Real x[nDim],
                const Real move[nDim], int nMax, IntVect& cell, int& dir) {
  const IntVect start = cell;
  // Time back to the next face in every direction, and between two faces.
  Real time[nDim], period[nDim];
  for (int d = 0; d < nDim; ++d) {
    const Real path =
        std::clamp(move[d] > 0.0 ? x[d] : 1.0 - x[d], Real(0.0), Real(1.0));
    const Real far = std::numeric_limits<Real>::max();
    period[d] = move[d] != 0.0 ? 1.0 / std::abs(move[d]) : far;
    time[d] = move[d] != 0.0 ? path * period[d] : far;
  }
  while (fluid(cell) != 0.0) {
    dir = 0;
    for (int d = 1; d < nDim; ++d)
      if (time[d] < time[dir])
        dir = d;
    time[dir] += period[dir];
    cell[dir] -= move[dir] > 0.0 ? 1 : -1;
    if (std::abs(cell[dir] - start[dir]) > nMax)
      return false;
  }
  return true;
}

} // namespace

//==========================================================
template <int NStructReal, int NStructInt>
void Particles<NStructReal, NStructInt>::add_interface_flux(
    MultiFab& nodeFlux, const MultiFab& isFluid, const MultiFab& nodeEMF,
    const MultiFab& nodeBMF, Real dt, int iLev, const MultiFab* flowMF) {
  timing_func("Pts::add_interface_flux");
  const Real coef = qomSign * mass * invVol[iLev];
  const Real qdto2mc = charge / mass * 0.5 * dt;
  const Dim3 lo = init_dim3(0);
  const Dim3 hi = init_dim3(1);
  for_each_cell_tile_serial(*this, iLev, [&](const auto& item, int /*ord*/) {
    // Only the particles next to a fluid cell reach the nodes at the interface.
    const FArrayBox& mask = isFluid[item.grid];
    if (mask.template max<RunOn::Host>(
            amrex::grow(Box(item.cell, item.cell), 1), 0) == 0.0)
      return;
    const Array4<Real const> eArr = nodeEMF[item.grid].const_array();
    const Array4<Real const> bArr = nodeBMF[item.grid].const_array();
    const Array4<Real const> flow =
        flowMF ? (*flowMF)[item.grid].const_array() : Array4<Real const>();
    const Array4<Real> out = nodeFlux[item.grid].array();
    for (const auto& p : item.ptile->GetArrayOfStructs()) {
      if (p.id() < 0)
        continue;
      IntVect loIdx;
      RealVect dShift;
      Real w[2][2][2];
      find_node_interpolation(p.pos(), plo[iLev].begin(), invDx[iLev].begin(),
                              loIdx, dShift, w);
      Real v[3] = { p.rdata(iup_), p.rdata(ivp_), p.rdata(iwp_) };
      if (flow)
        interpolate_vector_field(flow, loIdx, w, lo, hi, v);
      Real e[3], om[3];
      interpolate_vector_field(eArr, loIdx, w, lo, hi, e);
      interpolate_vector_field(bArr, loIdx, w, lo, hi, om);

      // The mean velocity in the current: the same as in calc_mass_matrix().
      Real u[3], dot = 0.0, square = 1.0;
      for (int c = 0; c < 3; ++c) {
        om[c] *= qdto2mc;
        u[c] = v[c] + qdto2mc * e[c];
        dot += u[c] * om[c];
        square += om[c] * om[c];
      }
      const Real c0 = coef * p.rdata(iqp_) / square;
      const Real flux[3] = {
        c0 * (u[0] + u[1] * om[2] - u[2] * om[1] + dot * om[0]),
        c0 * (u[1] + u[2] * om[0] - u[0] * om[2] + dot * om[1]),
        c0 * (u[2] + u[0] * om[1] - u[1] * om[0] + dot * om[2])
      };
      deposit_vector_field(out, loIdx, w, lo, hi, flux, 3);
    }
  });
}

//==========================================================
template <int NStructReal, int NStructInt>
void Particles<NStructReal, NStructInt>::absorb_at_interface(
    const MultiFab& isFluid, Real dtMove, MultiFab& lostMF, MultiFab& gainMF,
    int iLev) {
  timing_func("Pts::absorb_at_interface");
  const Real coef = qomSign * mass;
  const int nMax = std::min(isFluid.nGrow(), lostMF.nGrow());
  for_each_cell_tile_serial(*this, iLev, [&](const auto& item, int /*ord*/) {
    const Array4<Real const> fluid = isFluid[item.grid].const_array();
    if (fluid(item.cell) == 0.0)
      return;
    const Array4<Real> lost = lostMF[item.grid].array();
    const Array4<Real> gain = gainMF[item.grid].array();
    for (const auto& p : item.ptile->GetArrayOfStructs()) {
      if (p.id() < 0)
        continue;
      const Real vel[3] = { p.rdata(iup_), p.rdata(ivp_), p.rdata(iwp_) };

      Real x[nDim], move[nDim];
      for (int d = 0; d < nDim; ++d) {
        x[d] = (p.pos(d) - plo[iLev][d]) * invDx[iLev][d] - item.cell[d];
        // A direction with one cell has no interface.
        move[d] = Geom(iLev).Domain().length(d) > 1
                      ? dtMove * vel[d] * invDx[iLev][d]
                      : 0.0;
      }
      IntVect cell = item.cell;
      int dir = 0;
      if (!trace_back(fluid, x, move, nMax, cell, dir))
        Abort("#PICREGION: a particle of species " + std::to_string(speciesID) +
              " crosses more than " + std::to_string(nMax) +
              " cells in a step. Reduce the time step.");
      const int up = move[dir] > 0.0 ? 1 : 0;
      IntVect outside = cell;
      outside[dir] += up ? 1 : -1;

      const Real m = coef * p.rdata(iqp_);
      lost(cell, 2 * dir + up) += m;
      ParticleSums left;
      left.add(m, vel);
      left.deposit(gain, outside, invVol[iLev]);
    }
    // All particles of a fluid cell have left the region.
    item.ptile->resize(0);
  });
}

//==========================================================
template <int NStructReal, int NStructInt>
void Particles<NStructReal, NStructInt>::inject_at_interface(
    const MultiFab& isFluid, const MultiFab& nodeFlux, const MultiFab& stateMF,
    const MultiFab& lostMF, Real dt, Real dtMove, MultiFab& memoryMF,
    MultiFab& gainMF, MultiFab& chargeMF, int iLev) {
  timing_func("Pts::inject_at_interface");
  // Largest inflow against a fast flow, relative to what the fluid supplies.
  constexpr Real limit = 3.0;
  constexpr int nFace = 2 * nDim;

  const int np = product(nPartPerCell);
  const Real volume = dx[iLev].product();
  const Real coef = qomSign * mass;
  const Box domain = Geom(iLev).Domain();

  for (MFIter mfi = MakeMFIter(iLev, false); mfi.isValid(); ++mfi) {
    const Box& box = mfi.validbox();
    const Array4<Real const> fluid = isFluid[mfi].const_array();
    const Array4<Real const> node = nodeFlux[mfi].const_array();
    const Array4<Real const> state = stateMF[mfi].const_array();
    const Array4<Real const> lost = lostMF[mfi].const_array();
    const Array4<Real> memory = memoryMF[mfi].array();
    const Array4<Real> gain = gainMF[mfi].array();
    const Array4<Real> netCharge = chargeMF[mfi].array();

    auto sum_cell = [&](const IntVect& cell) {
      ParticleSums sums;
      for (const auto& p :
           get_particle_tile(iLev, mfi, cell).GetArrayOfStructs()) {
        if (p.id() < 0)
          continue;
        const Real vel[3] = { p.rdata(iup_), p.rdata(ivp_), p.rdata(iwp_) };
        sums.add(coef * p.rdata(iqp_), vel);
      }
      return sums;
    };

    for (BoxIterator bit(box); bit.ok(); ++bit) {
      const IntVect cell = bit();
      if (fluid(cell) != 0.0)
        continue;
      std::vector<ParticleType> added;
      // The particles in the cell, and the mass that they take from all faces.
      // A common factor for the weights changes their mass, momentum and energy
      // by the same factor, so the order of the faces has no effect.
      std::optional<ParticleSums> own;
      Real taken = 0.0;
      for (int face = 0; face < nFace; ++face) {
        const int d = face / 2, up = face % 2;
        const int sign = up ? -1 : 1; // direction into the region
        IntVect outside = cell;
        outside[d] -= sign;
        if (fluid(outside) == 0.0)
          continue;

        // Mass that crosses the face in Ampere's law, plus the mass of the
        // particles that have left, has to enter.
        const Real cross =
            sign * face_mean(node, cell, d, up) * dt * volume * invDx[iLev][d];
        // The correction of Gauss's law averages the charge of the particles
        // over two half steps. The charge that crosses has to count fully, as
        // it does in the fluid.
        netCharge(cell) += charge / mass * cross * invVol[iLev];
        const Real inflow = cross + lost(cell, face);

        Inflow source(state, outside, d, sign);
        // Against a flow far above the thermal speed nearly nothing enters, and
        // the noise of the particles that leave must not return as a hot tail.
        // Then the particles in the cell take it for good.
        const Real supply = source.supply() * dt * volume * invDx[iLev][d];
        const Real most = source.speed_ratio() < -3.0
                              ? std::min(inflow, limit * supply)
                              : inflow;

        // Whole particles only. The weights of the particles in the cell hold
        // the rest until later particles pay it back.
        const Real w = source.density() * volume / np;
        Real& owed = memory(cell, face);
        owed += most;
        const int count = std::max(static_cast<int>(std::lround(owed / w)), 0);
        owed -= count * w;
        const Real rest = inflow - count * w;

        // What the region gains through this face and the fluid loses.
        ParticleSums entered;
        if (rest != 0.0) {
          if (!own)
            own = sum_cell(cell);
          taken += rest;
          if (own->mass > 0.0)
            entered.add(rest / own->mass, *own);
        }

        if (count > 0) {
          source.set_sampler();
          const FaceNumbers numbers(
              (static_cast<std::uint64_t>(domain.index(cell)) * nFace + face) *
                  64 +
              speciesID);
          Real& used = memory(cell, nFace + face);
          for (int n = 0; n < count; ++n) {
            const auto z = numbers(static_cast<std::int64_t>(used) + n + 1);
            Real v[3];
            source.velocity(z[0], z[2], z[3], v);
            entered.add(w, v);

            auto p = make_particle();
            const RealVect x = entry_position(
                d, up, dtMove * std::abs(v[d]) * invDx[iLev][d], z);
            for (int e = 0; e < nDim; ++e)
              p.pos(e) = plo[iLev][e] + dx[iLev][e] * (cell[e] + x[e]);
            for (int c = 0; c < 3; ++c)
              p.rdata(iup_ + c) = v[c];
            p.rdata(iqp_) = w / coef;
            added.push_back(p);
          }
          used += count;
        }
        entered.deposit(gain, outside, -invVol[iLev]);
      }

      if (taken == 0.0 && added.empty())
        continue;
      auto& tile = get_particle_tile(iLev, mfi, cell);
      if (taken != 0.0) {
        const Real change = own->mass > 0.0 ? taken / own->mass : -1.0;
        if (!(change > -0.9 && change < 10.0))
          Abort("#PICREGION: too few particles of species " +
                std::to_string(speciesID) +
                " in a cell at the edge of the region. Use more particles "
                "per cell or a smaller time step.");
        for (auto& p : tile.GetArrayOfStructs())
          p.rdata(iqp_) *= 1.0 + change;
      }
      for (auto& p : added) {
        set_ids(p);
        tile.push_back(p);
      }
    }
  }
}

#define INSTANTIATE_PARTICLES_INTERFACE(T)                                     \
  template void T::add_interface_flux(MultiFab&, const MultiFab&,              \
                                      const MultiFab&, const MultiFab&, Real,  \
                                      int, const MultiFab*);                   \
  template void T::absorb_at_interface(const MultiFab&, Real, MultiFab&,       \
                                       MultiFab&, int);                        \
  template void T::inject_at_interface(                                        \
      const MultiFab&, const MultiFab&, const MultiFab&, const MultiFab&,      \
      Real, Real, MultiFab&, MultiFab&, MultiFab&, int);

INSTANTIATE_PARTICLES_INTERFACE(PicParticles)
#undef INSTANTIATE_PARTICLES_INTERFACE
