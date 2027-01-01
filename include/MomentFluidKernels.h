#ifndef _MOMENTFLUIDKERNELS_H_
#define _MOMENTFLUIDKERNELS_H_

// Functions for single cells, nodes and boxes that the source files of
// MomentFluid share.

#include <cmath>
#include <limits>

#include <AMReX_Array.H>
#include <AMReX_Array4.H>
#include <AMReX_FArrayBox.H>
#include <AMReX_MultiFab.H>
#include <AMReX_ParReduce.H>
#include <AMReX_ParallelDescriptor.H>

#include "Constants.h"
#include "GpuBackend.h"

namespace moment_fluid {

using amrex::Array4;
using amrex::Box;
using amrex::Dim3;
using amrex::FArrayBox;
using amrex::GpuArray;
using amrex::IntVect;
using amrex::Real;

constexpr Real gammaFluid = 5.0 / 3.0;
// Smallest internal energy relative to t_n, and smallest eigenvalue of the
// pressure tensor relative to its mean.
constexpr Real floorRatio = 1e-3;

// Components of a fluid state: mass density, velocity and nP pressure
// components. nP = 1 is the scalar pressure of five moments, 2 are the mean
// pressure p and the anisotropy p_par - p_perp of six moments, and 6 is the
// tensor of ten moments.
constexpr int iR_ = 0, iU_ = 1, iP_ = 4;

// Component of MomentFluid::ownDiff with the density of the viscosity. The
// first three are the diffusivities in every direction.
constexpr int iViscRho_ = 3;

// Number of cells around a node.
constexpr int nCorner = 1 << nDim;

using InvDx = GpuArray<Real, nDim3>;

// Index of the tensor component (i, j) in xx, yy, zz, xy, xz, yz.
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE constexpr int sym(int i, int j) {
  return (i == j) ? i : i + j + 2;
}

// Mean of the 2^nDim corner values around a point. shift = -1 goes from cells
// to a node, shift = 0 from nodes to a cell.
template <int shift>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE Real
corner_mean(Array4<Real const> const& a, int i, int j, int k, int n) {
  i += shift;
  j += shift;
#if (AMREX_SPACEDIM == 2)
  return 0.25 * (a(i, j, k, n) + a(i + 1, j, k, n) + a(i, j + 1, k, n) +
                 a(i + 1, j + 1, k, n));
#else
  k += shift;
  return 0.125 *
         (a(i, j, k, n) + a(i + 1, j, k, n) + a(i, j + 1, k, n) +
          a(i + 1, j + 1, k, n) + a(i, j, k + 1, n) + a(i + 1, j, k + 1, n) +
          a(i, j + 1, k + 1, n) + a(i + 1, j + 1, k + 1, n));
#endif
}

// Derivative in direction d from the same corner values.
template <int shift>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE Real
corner_diff(Array4<Real const> const& a, int i, int j, int k, int n, int d,
            InvDx const& invDx) {
  i += shift;
  j += shift;
#if (AMREX_SPACEDIM == 2)
  const Real a00 = a(i, j, k, n), a10 = a(i + 1, j, k, n);
  const Real a01 = a(i, j + 1, k, n), a11 = a(i + 1, j + 1, k, n);
  if (d == 0)
    return 0.5 * invDx[0] * (a10 + a11 - a00 - a01);
  if (d == 1)
    return 0.5 * invDx[1] * (a01 + a11 - a00 - a10);
  return 0.0;
#else
  k += shift;
  const Real a000 = a(i, j, k, n), a100 = a(i + 1, j, k, n);
  const Real a010 = a(i, j + 1, k, n), a110 = a(i + 1, j + 1, k, n);
  const Real a001 = a(i, j, k + 1, n), a101 = a(i + 1, j, k + 1, n);
  const Real a011 = a(i, j + 1, k + 1, n), a111 = a(i + 1, j + 1, k + 1, n);
  if (d == 0)
    return 0.25 * invDx[0] *
           ((a100 + a110 + a101 + a111) - (a000 + a010 + a001 + a011));
  if (d == 1)
    return 0.25 * invDx[1] *
           ((a010 + a110 + a011 + a111) - (a000 + a100 + a001 + a101));
  return 0.25 * invDx[2] *
         ((a001 + a101 + a011 + a111) - (a000 + a100 + a010 + a110));
#endif
}

// Average cell values to the nodes of a box.
inline void cells_to_nodes(Box const& nodeBox, Array4<Real const> const& cell,
                           int iCell, Array4<Real> const& node, int iNode,
                           int nComp) {
  parallel_for_omp(nodeBox, nComp,
                   [=] AMREX_GPU_DEVICE(int i, int j, int k, int n) noexcept {
                     node(i, j, k, iNode + n) =
                         corner_mean<-1>(cell, i, j, k, iCell + n);
                   });
}

// Velocity change alpha.z of the implicit rotation z = v - v x b.
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void rotate_velocity(const Real z[3],
                                                              const Real b[3],
                                                              Real v[3]) {
  const Real zb = z[0] * b[0] + z[1] * b[1] + z[2] * b[2];
  const Real c0 = 1.0 / (1.0 + b[0] * b[0] + b[1] * b[1] + b[2] * b[2]);
  v[0] = c0 * (z[0] + z[1] * b[2] - z[2] * b[1] + zb * b[0]);
  v[1] = c0 * (z[1] + z[2] * b[0] - z[0] * b[2] + zb * b[1]);
  v[2] = c0 * (z[2] + z[0] * b[1] - z[1] * b[0] + zb * b[2]);
}

// Rate of change of <c c> from dc/dt = c x b.
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void turn_tensor(const Real p[6],
                                                          const Real b[3],
                                                          Real r[6]) {
  r[0] = 2.0 * (p[3] * b[2] - p[4] * b[1]);
  r[1] = 2.0 * (p[5] * b[0] - p[3] * b[2]);
  r[2] = 2.0 * (p[4] * b[1] - p[5] * b[0]);
  r[3] = (p[1] - p[0]) * b[2] + p[4] * b[0] - p[5] * b[1];
  r[4] = (p[0] - p[2]) * b[1] + p[5] * b[2] - p[3] * b[0];
  r[5] = (p[2] - p[1]) * b[0] + p[3] * b[1] - p[4] * b[2];
}

// Solve (1 + beta) P - beta tr(P)/3 I - turn(P, b) = z in place.
//
// On traceless tensors L = turn(., b/|b|) has the eigenvalues 0, +-i and
// +-2i, so the inverse of (1 + beta) - |b| L is a polynomial of degree 4 in L.
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void rotate_tensor(Real z[6],
                                                            const Real b[3],
                                                            const Real beta) {
  const Real b2 = b[0] * b[0] + b[1] * b[1] + b[2] * b[2];
  const Real bMag = std::sqrt(b2);
  const Real invB = (bMag > 0.0) ? 1.0 / bMag : 0.0;
  const Real dir[3] = { b[0] * invB, b[1] * invB, b[2] * invB };
  const Real s = 1.0 + beta;

  // Even part s/(s^2 - b^2 m) and odd part b/(s^2 - b^2 m) of the inverse,
  // interpolated at m = L^2 = 0, -1, -4.
  const Real d1 = 1.0 / (s * s + b2);
  const Real d2 = 1.0 / (s * s + 4.0 * b2);
  const Real e0 = 1.0 / s;
  const Real a1 = s * d1 - e0;
  const Real e2 = (s * d2 - e0 - 4.0 * a1) / 12.0;
  const Real e1 = e2 - a1;
  const Real o1 = bMag * (d1 - d2) / 3.0;
  const Real o0 = bMag * d1 + o1;

  const Real mean = (z[0] + z[1] + z[2]) / 3.0;
  z[0] -= mean;
  z[1] -= mean;
  z[2] -= mean;

  Real l1[6], l2[6], l3[6], l4[6];
  turn_tensor(z, dir, l1);
  turn_tensor(l1, dir, l2);
  turn_tensor(l2, dir, l3);
  turn_tensor(l3, dir, l4);
  for (int n = 0; n < 6; ++n) {
    z[n] = e0 * z[n] + o0 * l1[n] + e1 * l2[n] + o1 * l3[n] + e2 * l4[n];
  }
  z[0] += mean;
  z[1] += mean;
  z[2] += mean;
}

// The product x * y, linearized around x0 * y0. A pass multiplies unknowns of
// the last pass only with values at the start of the step.
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE Real linearized(Real x, Real x0,
                                                         Real y, Real y0) {
  return x * y0 + x0 * (y - y0);
}

// The values of a cell that set its new pressure in a pass. 0 stands for the
// start of the step, the others are from the last pass.
template <int nP> struct PassCell {
  // Velocity, and its gradient [component][direction].
  Real u0[3], u[3], gu0[3][3], gu[3][3];
  // The stored pressure components and their gradients.
  Real p0[nP], p[nP], gp0[nP][3], gp[nP][3];
  // Rate of change by the dissipation.
  Real heat[nP];

  AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE Real div0() const {
    return gu0[0][0] + gu0[1][1] + gu0[2][2];
  }
  AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE Real div() const {
    return gu[0][0] + gu[1][1] + gu[2][2];
  }
  // Part d of u.grad(p) for the component c.
  AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE Real advection(int c, int d) const {
    return linearized(u[d], u0[d], gp[c][d], gp0[c][d]);
  }
};

// The midpoint pressure pn after a half step h2 for the three fluid models.
//
// Five moments: dp/dt = -u.grad(p) - gamma p div(u).
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void new_pressure_5(
    PassCell<1> const& cell, Real h2, Real pn[1]) {
  Real loss =
      gammaFluid * linearized(cell.p[0], cell.p0[0], cell.div(), cell.div0());
  for (int d = 0; d < nDim; ++d)
    loss += cell.advection(0, d);
  pn[0] = cell.p0[0] - h2 * (loss - cell.heat[0]);
}

// Six moments: the mean pressure p and the anisotropy q = p_par - p_perp. dir
// is the direction of the magnetic field, chi says how well the pressure
// follows it, and relax isotropizes.
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void new_pressure_6(
    PassCell<2> const& cell, Real h2, const Real dir[3], Real chi, Real relax,
    Real pn[2]) {
  const Real div = cell.div(), div0 = cell.div0();
  // Strain along the field without the compression.
  Real strain = -div / 3.0, strain0 = -div0 / 3.0;
  for (int c = 0; c < 3; ++c)
    for (int d = 0; d < nDim; ++d) {
      strain += dir[c] * dir[d] * cell.gu[c][d];
      strain0 += dir[c] * dir[d] * cell.gu0[c][d];
    }
  const Real p0 = cell.p0[0], p = cell.p[0], q0 = cell.p0[1], q = cell.p[1];
  Real lossP = gammaFluid * linearized(p, p0, div, div0) +
               2.0 / 3.0 * chi * linearized(q, q0, strain, strain0);
  Real lossQ = gammaFluid * linearized(q, q0, div, div0) +
               chi * linearized(3.0 * p + q, 3.0 * p0 + q0, strain, strain0);
  for (int d = 0; d < nDim; ++d) {
    lossP += cell.advection(0, d);
    lossQ += cell.advection(1, d);
  }
  pn[0] = p0 - h2 * (lossP - cell.heat[0]);
  pn[1] = (q0 - h2 * (lossQ - cell.heat[1])) / (1.0 + relax);
}

// Ten moments: the pressure tensor. b is q h2 / m times the magnetic field at
// the start of the step and db the same for its change.
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void new_pressure_10(
    PassCell<6> const& cell, Real h2, const Real b[3], const Real db[3],
    Real relax, Real pn[6]) {
  const auto &p0 = cell.p0, &p = cell.p;
  const auto &gu0 = cell.gu0, &gu = cell.gu;
  const Real div = cell.div(), div0 = cell.div0();
  turn_tensor(p0, db, pn);
  for (int m = 0; m < 3; ++m)
    for (int n = m; n < 3; ++n) {
      const int c = sym(m, n);
      Real loss = linearized(p[c], p0[c], div, div0);
      for (int d = 0; d < nDim; ++d) {
        const int md = sym(m, d), dn = sym(n, d);
        loss += cell.advection(c, d) +
                linearized(p[md], p0[md], gu[n][d], gu0[n][d]) +
                linearized(p[dn], p0[dn], gu[m][d], gu0[m][d]);
      }
      pn[c] += p0[c] - h2 * (loss - cell.heat[c]);
    }
  rotate_tensor(pn, b, relax);
}

// Smallest (isMax = false) or largest eigenvalue of a symmetric 3x3 matrix.
template <bool isMax>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE Real
extreme_eigenvalue(const Real p[6]) {
  const Real q = (p[0] + p[1] + p[2]) / 3.0;
  const Real xx = p[0] - q, yy = p[1] - q, zz = p[2] - q;
  const Real off = p[3] * p[3] + p[4] * p[4] + p[5] * p[5];
  const Real r2 = (xx * xx + yy * yy + zz * zz + 2.0 * off) / 6.0;
  if (r2 <= 0.0)
    return q;
  const Real r = std::sqrt(r2);
  const Real det = xx * (yy * zz - p[5] * p[5]) -
                   p[3] * (p[3] * zz - p[5] * p[4]) +
                   p[4] * (p[3] * p[5] - yy * p[4]);
  Real c = 0.5 * det / (r2 * r);
  c = (c < -1.0) ? -1.0 : ((c > 1.0) ? 1.0 : c);
  // 2 pi / 3
  constexpr Real shift = isMax ? 0.0 : 2.09439510239319549;
  return q + 2.0 * r * std::cos(std::acos(c) / 3.0 + shift);
}

// Unit vector along b. Returns 0 if there is no field, else 1.
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE Real unit_vector(const Real b[3],
                                                          Real dir[3]) {
  const Real b2 = b[0] * b[0] + b[1] * b[1] + b[2] * b[2];
  const Real invB = (b2 > 0.0) ? 1.0 / std::sqrt(b2) : 0.0;
  for (int c = 0; c < 3; ++c)
    dir[c] = b[c] * invB;
  return (b2 > 0.0) ? 1.0 : 0.0;
}

// Component c of the gyrotropic tensor p I + skew (dir dir - I/3).
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE Real gyrotropic(Real p, Real skew,
                                                         const Real dir[3],
                                                         int c) {
  if (c < 3)
    return p + skew * (dir[c] * dir[c] - 1.0 / 3.0);
  const int i = (c == 5) ? 1 : 0, j = (c == 3) ? 1 : 2;
  return skew * dir[i] * dir[j];
}

// Mean pressure of a state with nP pressure components.
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE Real
mean_pressure(Array4<Real const> const& s, int i, int j, int k, int nP) {
  if (nP < 6)
    return s(i, j, k, iP_);
  return (s(i, j, k, iP_) + s(i, j, k, iP_ + 1) + s(i, j, k, iP_ + 2)) / 3.0;
}

AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE Real
mean_pressure(Array4<Real const> const& s, IntVect const& c, int nP) {
  const Dim3 d = c.dim3();
  return mean_pressure(s, d.x, d.y, d.z, nP);
}

// Smallest internal energy that a step may leave in a cell with the old state.
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE Real
energy_floor(Array4<Real const> const& old, int i, int j, int k, int nP) {
  return floorRatio * 1.5 * mean_pressure(old, i, j, k, nP);
}

// False if a cell of the candidate has no density or too little internal energy
// (in the first pressure slot), or if it is not finite.
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE bool is_good_candidate(
    Array4<Real const> const& candidate, Array4<Real const> const& old, int i,
    int j, int k, int nP) {
  return candidate(i, j, k, iR_) > 0.0 &&
         candidate(i, j, k, iP_) >= energy_floor(old, i, j, k, nP);
}

// Component d of the mass flux of a cell at the midpoint. a is the state at the
// start of the step, y the midpoint state and rs the density that linearizes
// the momentum equation. The transport of mass, the current in the field
// equation and the energy all use this flux.
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE Real
mass_flux(Array4<Real const> const& a, Array4<Real const> const& y,
          Array4<Real const> const& rs, int i, int j, int k, int d) {
  return rs(i, j, k) * y(i, j, k, iU_ + d) +
         a(i, j, k, iU_ + d) * (y(i, j, k, iR_) - rs(i, j, k));
}

AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE Real
mass_flux(Array4<Real const> const& a, Array4<Real const> const& y,
          Array4<Real const> const& rs, IntVect const& c, int d) {
  const Dim3 i = c.dim3();
  return mass_flux(a, y, rs, i.x, i.y, i.z, d);
}

// Store the pressure tensor p with the nP components of a state, in the
// magnetic field b.
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void store_pressure(
    Array4<Real> const& a, int i, int j, int k, int nP, const Real p[6],
    const Real b[3]) {
  if (nP == 6) {
    for (int c = 0; c < 6; ++c)
      a(i, j, k, iP_ + c) = p[c];
    return;
  }
  const Real mean = (p[0] + p[1] + p[2]) / 3.0;
  a(i, j, k, iP_) = mean;
  if (nP == 2) {
    Real dir[3];
    const Real isOn = unit_vector(b, dir);
    Real along = 0.0;
    for (int c = 0; c < 3; ++c)
      for (int d = 0; d < 3; ++d)
        along += dir[c] * dir[d] * p[sym(c, d)];
    a(i, j, k, iP_ + 1) = isOn * 1.5 * (along - mean);
  }
}

// Pressure tensor of the particles of a cell from their mass, momentum and
// momentum flux densities m. Returns false for a cell without particles or with
// a single one, whose pressure is only roundoff.
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE bool particle_tensor(
    Array4<Real const> const& m, int i, int j, int k, Real p[6]) {
  const Real rho = m(i, j, k, 0);
  if (!(rho > 0.0))
    return false;
  for (int c = 0; c < 3; ++c)
    for (int d = c; d < 3; ++d)
      p[sym(c, d)] = m(i, j, k, 4 + sym(c, d)) -
                     m(i, j, k, 1 + c) * m(i, j, k, 1 + d) / rho;
  const Real flux = m(i, j, k, 4) + m(i, j, k, 5) + m(i, j, k, 6);
  constexpr Real roundoff = 100.0 * std::numeric_limits<Real>::epsilon();
  return p[0] + p[1] + p[2] > roundoff * flux;
}

// Fluid state from the mass, momentum and momentum flux densities m, in the
// magnetic field cb.
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void state_from_moments(
    Array4<Real const> const& m, Array4<Real const> const& cb,
    Array4<Real> const& a, int i, int j, int k, int nP) {
  const Real rho = m(i, j, k, 0);
  const Real inv = rho > 0.0 ? 1.0 / rho : 0.0;
  Real u[3], p[6];
  a(i, j, k, iR_) = rho;
  for (int c = 0; c < 3; ++c) {
    u[c] = inv * m(i, j, k, 1 + c);
    a(i, j, k, iU_ + c) = u[c];
  }
  for (int c = 0; c < 3; ++c)
    for (int d = c; d < 3; ++d)
      p[sym(c, d)] = m(i, j, k, 4 + sym(c, d)) - rho * u[c] * u[d];
  const Real b[3] = { cb(i, j, k, 0), cb(i, j, k, 1), cb(i, j, k, 2) };
  store_pressure(a, i, j, k, nP, p, b);
}

// rho c^2 of the fastest pressure wave along direction d.
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE Real
stiffness(Array4<Real const> const& s, IntVect const& c, int nP, int d) {
  if (nP == 1)
    return gammaFluid * s(c, iP_);
  // A plasma that is cold along d can have a negative pressure there from
  // roundoff.
  if (nP == 6)
    return 3.0 * amrex::max(s(c, iP_ + d), Real(0.0));
  const Real skew = s(c, iP_ + 1);
  return 3.0 * (s(c, iP_) + amrex::max(2.0 * skew, -skew) / 3.0);
}

// rho c^2 of the fastest wave in any direction.
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE Real
max_stiffness(Array4<Real const> const& s, IntVect const& c, int nP) {
  if (nP < 6)
    return stiffness(s, c, nP, 0);
  Real p[6];
  for (int n = 0; n < 6; ++n)
    p[n] = s(c, iP_ + n);
  return 3.0 * extreme_eigenvalue<true>(p);
}

// Number of cells per time that the flow plus sound speed crosses, for a cell
// with the given max_stiffness(). The averages over the corners damp oblique
// waves, so the sound speed counts once.
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE Real
transport_rate(Array4<Real const> const& s, IntVect const& c, Real stiff,
               InvDx const& invDx, GpuArray<bool, nDim3> const& active) {
  Real inv = 0.0;
  for (int d = 0; d < nDim; ++d)
    if (active[d])
      inv = amrex::max(inv, invDx[d]);
  Real rate = inv * std::sqrt(stiff / s(c, iR_));
  for (int d = 0; d < nDim; ++d)
    if (active[d])
      rate += std::abs(s(c, iU_ + d)) * invDx[d];
  return rate;
}

// Largest factor by which a pass multiplies a wave due to the nodal
// diffusivities, see MomentFluid::limit_diffusion().
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE Real
diffusion_number(Array4<Real const> const& diff, int i, int j, int k,
                 InvDx const& invDx, Real dt) {
  Real sum = 0.0, top = 0.0;
  for (int d = 0; d < nDim; ++d) {
    const Real rate = diff(i, j, k, d) * invDx[d] * invDx[d];
    sum += rate;
    top = amrex::max(top, rate);
  }
  return dt * (sum + top);
}

// adv = [G.(M v) + M.G v - v G.M] / 2 and div = G.M like bulk_advect(), but for
// a mass flux M on the nodes: a pair flux among the cells around each node.
inline void node_advect(Box const& box, Array4<Real const> const& flux,
                        Array4<Real const> const& vel, int iV,
                        Array4<Real> const& adv, Array4<Real> const& div,
                        InvDx const& invDx) {
  const Box nodeBox = amrex::surroundingNodes(box);
  FArrayBox nodeFab(nodeBox, 12, amrex::The_Async_Arena());
  const Array4<Real> node = nodeFab.array();
  parallel_for_omp(nodeBox, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
    for (int c = 0; c < 3; ++c) {
      const Real mean = corner_mean<-1>(vel, i, j, k, iV + c);
      Real sum = 0.0;
      for (int d = 0; d < nDim; ++d) {
        node(i, j, k, 3 * d + c) = flux(i, j, k, d) * mean;
        sum +=
            flux(i, j, k, d) * corner_diff<-1>(vel, i, j, k, iV + c, d, invDx);
      }
      node(i, j, k, 9 + c) = sum;
    }
  });
  const Array4<Real const> nd = nodeFab.const_array();
  parallel_for_omp(box, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
    Real divM = 0.0;
    for (int d = 0; d < nDim; ++d)
      divM += corner_diff<0>(flux, i, j, k, d, d, invDx);
    div(i, j, k) = divM;
    for (int c = 0; c < 3; ++c) {
      Real sum =
          corner_mean<0>(nd, i, j, k, 9 + c) - vel(i, j, k, iV + c) * divM;
      for (int d = 0; d < nDim; ++d)
        sum += corner_diff<0>(nd, i, j, k, 3 * d + c, d, invDx);
      adv(i, j, k, c) = 0.5 * sum;
    }
  });
}

// Mass flux that diffuses the density comp of rho: -diff grad(rho) on nodes.
inline void diffusive_flux(Box const& nodeBox, Array4<Real const> const& diff,
                           Array4<Real const> const& rho, int comp,
                           Array4<Real> const& flux, InvDx const& invDx) {
  parallel_for_omp(nodeBox, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
    for (int d = 0; d < 3; ++d)
      flux(i, j, k, d) =
          -diff(i, j, k, d) * corner_diff<-1>(rho, i, j, k, comp, d, invDx);
  });
}

// Numerical diffusion among the 2^nDim cells around a node.
//
// For direction d, a node splits its cells into two sides. A cell exchanges
// with the mean of the opposite side, at the rate
//   diff / dx_d^2 / nTrans * (mean(opposite) - f),  nTrans = 2^(nDim - 1).
// The pairs that exchange are the pairs that the transport couples, so the
// diffusion can be an upwind correction on every one of them, also for flow
// along a diagonal. In 1D this is ordinary diffusion through the faces.
//
// The part (mean(opposite) - mean(own side)) is the divergence of the nodal
// flux -diff grad(f). The rest, mean(own side) - f, is an exchange among the
// cells of one side.
constexpr int nTrans = 1 << (nDim - 1);

// Offset from a cell to the m-th cell (0 <= m < nTrans) on the opposite side
// of a node, or on its own side, where m = 0 is the cell itself. The bits of
// corner give the position of the node relative to the cell.
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE IntVect side_cell(int corner, int d,
                                                           int m,
                                                           bool isOpposite) {
  IntVect shift = IntVect::TheZeroVector();
  int bit = 0;
  for (int t = 0; t < nDim; ++t) {
    const int sign = ((corner >> t) & 1) ? 1 : -1;
    if (t == d) {
      shift[t] = isOpposite ? sign : 0;
    } else {
      shift[t] = ((m >> bit) & 1) ? sign : 0;
      ++bit;
    }
  }
  return shift;
}

AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE IntVect corner_node(IntVect const& c,
                                                             int corner) {
  IntVect node = c;
  for (int t = 0; t < nDim; ++t)
    node[t] += (corner >> t) & 1;
  return node;
}

// Call f(corner, node, d, coef) for the nodes of a cell and all directions.
// coef * diff is the rate of the exchange with one cell through this node.
template <class F>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void for_each_exchange(
    IntVect const& cell, InvDx const& invDx, F const& f) {
  for (int corner = 0; corner < nCorner; ++corner)
    for (int d = 0; d < nDim; ++d)
      f(corner, corner_node(cell, corner), d,
        invDx[d] * invDx[d] / (nTrans * nTrans));
}

// Number of valid cells on all processes for which the device function
// test(iBox, i, j, k) is true.
template <class F>
amrex::Long count_cells(amrex::MultiFab const& mf, F const& test) {
  amrex::Long n =
      amrex::ParReduce(amrex::TypeList<amrex::ReduceOpSum>{},
                       amrex::TypeList<amrex::Long>{}, mf, IntVect(0),
                       [=] AMREX_GPU_DEVICE(int iBox, int i, int j, int k)
                           noexcept -> amrex::GpuTuple<amrex::Long> {
                             return test(iBox, i, j, k) ? 1 : 0;
                           });
  amrex::ParallelDescriptor::ReduceLongSum(n);
  return n;
}

} // namespace moment_fluid

#endif
