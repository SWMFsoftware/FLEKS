#include <algorithm>
#include <cmath>
#include <iomanip>
#include <limits>

#include <AMReX_ParallelDescriptor.H>
#include <AMReX_ParallelReduce.H>
#include <AMReX_Print.H>

#include "FluidInterface.h"
#include "GridUtility.h"
#include "InitialCondition.h"
#include "MomentFluid.h"
#include "Timer.h"

using namespace amrex;

namespace {

constexpr Real gammaFluid = 5.0 / 3.0;
// Smallest internal energy relative to t_n, and smallest eigenvalue of the
// pressure tensor relative to its mean.
constexpr Real floorRatio = 1e-3;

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
void cells_to_nodes(Box const& nodeBox, Array4<Real const> const& cell,
                    int iCell, Array4<Real> const& node, int iNode, int nComp) {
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

// Pressure components of a species: 1 is the scalar pressure of five moments,
// 2 are the mean pressure p and the anisotropy p_par - p_perp of six moments,
// 6 is the tensor of ten moments.
constexpr int nTensor(int nP) { return (nP == 1) ? 1 : 6; }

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
template <int nP>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE Real
mean_pressure(Array4<Real const> const& s, int i, int j, int k, int iP) {
  if constexpr (nP < 6) {
    return s(i, j, k, iP);
  } else {
    return (s(i, j, k, iP) + s(i, j, k, iP + 1) + s(i, j, k, iP + 2)) / 3.0;
  }
}

template <int nP>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE Real
mean_pressure(Array4<Real const> const& s, IntVect const& c) {
  constexpr int iP = 4;
  if constexpr (nP < 6) {
    return s(c, iP);
  } else {
    return (s(c, iP) + s(c, iP + 1) + s(c, iP + 2)) / 3.0;
  }
}

// rho c^2 of the fastest pressure wave along direction d.
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE Real
stiffness(Array4<Real const> const& s, IntVect const& c, int nP, int d) {
  constexpr int iP = 4;
  if (nP == 1)
    return gammaFluid * s(c, iP);
  if (nP == 6)
    return 3.0 * s(c, iP + d);
  const Real skew = s(c, iP + 1);
  return 3.0 * (s(c, iP) + amrex::max(2.0 * skew, -skew) / 3.0);
}

// rho c^2 of the fastest wave in any direction.
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE Real
max_stiffness(Array4<Real const> const& s, IntVect const& c, int nP) {
  if (nP < 6)
    return stiffness(s, c, nP, 0);
  Real p[6];
  for (int n = 0; n < 6; ++n)
    p[n] = s(c, 4 + n);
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
  Real rate = inv * std::sqrt(stiff / s(c, 0));
  for (int d = 0; d < nDim; ++d)
    if (active[d])
      rate += std::abs(s(c, 1 + d)) * invDx[d];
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

// Pressure tensor of a six-moment state y (ghost cells of the box included)
// along the field cb + db, where db may be empty. gyro is the array gyration.
void gyrotropic_tensor(Array4<Real const> const& y,
                       Array4<Real const> const& cb,
                       Array4<Real const> const& db,
                       Array4<Real const> const& gyro, FArrayBox& tensorFab) {
  constexpr int iP = 4;
  const Array4<Real> out = tensorFab.array();
  parallel_for_omp(
      tensorFab.box(), [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
        Real b[3], dir[3];
        for (int c = 0; c < 3; ++c)
          b[c] = cb(i, j, k, c) + (db ? db(i, j, k, c) : Real(0.0));
        const Real skew =
            unit_vector(b, dir) * gyro(i, j, k, 0) * y(i, j, k, iP + 1);
        for (int c = 0; c < 6; ++c)
          out(i, j, k, c) = gyrotropic(y(i, j, k, iP), skew, dir, c);
      });
}

// adv = [G.(M v) + M.G v - v G.M] / 2 and div = G.M, where M (3 components)
// and v (3 components from iV) are given in one layer of ghost cells. adv
// approximates M.grad(v) and does no net work on v.
void bulk_advect(Box const& box, Array4<Real const> const& flux,
                 Array4<Real const> const& vel, int iV, Array4<Real> const& adv,
                 Array4<Real> const& div, InvDx const& invDx) {
  const Box gbox = amrex::grow(box, 1);
  const Box nodeBox = amrex::surroundingNodes(box);
  FArrayBox cellFab(gbox, 9, The_Async_Arena());
  FArrayBox nodeFab(nodeBox, 15, The_Async_Arena());
  const Array4<Real> mv = cellFab.array();
  const Array4<Real> node = nodeFab.array();
  parallel_for_omp(gbox, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
    for (int d = 0; d < 3; ++d)
      for (int c = 0; c < 3; ++c)
        mv(i, j, k, 3 * d + c) = flux(i, j, k, d) * vel(i, j, k, iV + c);
  });
  cells_to_nodes(nodeBox, cellFab.const_array(), 0, node, 0, 9);
  cells_to_nodes(nodeBox, flux, 0, node, 9, 3);
  cells_to_nodes(nodeBox, vel, iV, node, 12, 3);
  const Array4<Real const> nd = nodeFab.const_array();
  parallel_for_omp(box, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
    Real divM = 0.0;
    for (int d = 0; d < nDim; ++d)
      divM += corner_diff<0>(nd, i, j, k, 9 + d, d, invDx);
    div(i, j, k) = divM;
    for (int c = 0; c < 3; ++c) {
      Real sum = -vel(i, j, k, iV + c) * divM;
      for (int d = 0; d < nDim; ++d) {
        sum += corner_diff<0>(nd, i, j, k, 3 * d + c, d, invDx) +
               flux(i, j, k, d) * corner_diff<0>(nd, i, j, k, 12 + c, d, invDx);
      }
      adv(i, j, k, c) = 0.5 * sum;
    }
  });
}

// The same for a mass flux on the nodes, with a pair flux among the cells
// around each node.
void node_advect(Box const& box, Array4<Real const> const& flux,
                 Array4<Real const> const& vel, int iV, Array4<Real> const& adv,
                 Array4<Real> const& div, InvDx const& invDx) {
  const Box nodeBox = amrex::surroundingNodes(box);
  FArrayBox nodeFab(nodeBox, 12, The_Async_Arena());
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
void diffusive_flux(Box const& nodeBox, Array4<Real const> const& diff,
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

constexpr int nCorner = 1 << nDim;

// Density of the viscosity at a node: the mean of the cells around it, but at
// most room times the smallest one. A pass divides the viscous force by the
// density of the cell, so with the mean alone the velocity of a light cell
// next to a dense one would grow. See MomentFluid::limit_diffusion().
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE Real
visc_density(Array4<Real const> const& rho, IntVect const& node, Real room) {
  Real sum = 0.0, low = rho(node);
  for (int corner = 0; corner < nCorner; ++corner) {
    IntVect c = node;
    for (int t = 0; t < nDim; ++t)
      c[t] -= (corner >> t) & 1;
    sum += rho(c);
    low = amrex::min(low, rho(c));
  }
  return amrex::min(sum / nCorner, room * low);
}

// Fluid state with nP pressure components from the mass, momentum and momentum
// flux densities m, in the magnetic field cb.
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void state_from_moments(
    Array4<Real const> const& m, Array4<Real const> const& cb,
    Array4<Real> const& a, int i, int j, int k, int nP) {
  const Real rho = m(i, j, k, 0);
  const Real inv = rho > 0.0 ? 1.0 / rho : 0.0;
  Real u[3], p[6];
  for (int c = 0; c < 3; ++c)
    u[c] = inv * m(i, j, k, 1 + c);
  for (int c = 0; c < 3; ++c)
    for (int d = c; d < 3; ++d)
      p[sym(c, d)] = m(i, j, k, 4 + sym(c, d)) - rho * u[c] * u[d];
  a(i, j, k, 0) = rho;
  for (int c = 0; c < 3; ++c)
    a(i, j, k, 1 + c) = u[c];
  if (nP == 6) {
    for (int c = 0; c < 6; ++c)
      a(i, j, k, 4 + c) = p[c];
    return;
  }
  const Real mean = (p[0] + p[1] + p[2]) / 3.0;
  a(i, j, k, 4) = mean;
  if (nP == 2) {
    const Real b[3] = { cb(i, j, k, 0), cb(i, j, k, 1), cb(i, j, k, 2) };
    Real dir[3];
    const Real isOn = unit_vector(b, dir);
    Real along = 0.0;
    for (int c = 0; c < 3; ++c)
      for (int d = 0; d < 3; ++d)
        along += dir[c] * dir[d] * p[sym(c, d)];
    a(i, j, k, 4 + 1) = isOn * 1.5 * (along - mean);
  }
}

} // namespace

//==========================================================
MomentFluid::MomentFluid(const MomentFluidParam& paramIn,
                         const FluidInterface& fi)
    : param(paramIn) {
  hasRegion = !param.picRegion.empty();
  const int nS = fi.get_nS();
  if (static_cast<int>(param.nMoment.size()) > nS)
    Abort("Invalid #MOMENTFLUID: more nMoment lines than species.");
  for (int i = 0; i < nS; ++i) {
    const int nMom = param.n_moment(i);
    if (nMom == 0)
      continue;
    if (nMom != 5 && nMom != 6 && nMom != 10)
      Abort("Invalid #MOMENTFLUID: nMoment must be 0, 5, 6 or 10.");
    Species sp;
    sp.id = i;
    sp.charge = fi.get_species_charge(i);
    sp.mass = fi.get_species_mass(i);
    sp.qom = sp.charge / sp.mass;
    sp.nP = nMom - 4;
    hasGyrotropic = hasGyrotropic || sp.nP == 2;
    const int s = n_species();
    species.push_back(sp);
    if (sp.qom != 0.0 &&
        (iNeutralizer < 0 ||
         std::abs(sp.qom) > std::abs(species[iNeutralizer].qom)))
      iNeutralizer = s;
  }
  const int nFluid = n_species();
  if (nFluid == 0)
    Abort("Invalid #MOMENTFLUID: at least one nMoment must not be 0.");
  state.resize(nFluid);
  for (auto& s : state)
    s.resize(1);
  midState.resize(nFluid);
  newState.resize(nFluid);
  rhoStar.resize(nFluid);
  gradState.resize(nFluid);
  slowForce.resize(nFluid);
  ownDiff.resize(nFluid);
  gyration.resize(nFluid);
  totalFlux.resize(nFluid);
  extraFlux.resize(nFluid);
  gain.resize(nFluid);
  memory.resize(nFluid);
  for (auto& m : memory)
    m.resize(1);
}

//==========================================================
void MomentFluid::update_param(const MomentFluidParam& paramIn) {
  if (paramIn.useDissipation != param.useDissipation)
    Abort("#MOMENTFLUID: useDissipation cannot change in a later session, "
          "unless nMoment changes too.");
  if (paramIn.picRegion != param.picRegion)
    Abort("#PICREGION cannot change in a later session.");
  param = paramIn;
}

//==========================================================
void MomentFluid::define(const BoxArray& ba, const DistributionMapping& dm,
                         const Geometry& geomIn) {
  geom = geomIn;
  for (int d = 0; d < nDim; ++d) {
    invDx[d] = geom.InvCellSize(d);
    isActive[d] = geom.Domain().length(d) > 1;
  }

  const BoxArray nodeBA = amrex::convert(ba, IntVect::TheNodeVector());
  for (int s = 0; s < n_species(); ++s) {
    const int nP = species[s].nP;
    const int nState = iP_ + nP;
    // The copy to the new boxes also reads the ghost cells.
    if (!state[s][0].empty())
      state[s][0].FillBoundary(geom.periodicity());
    distribute_FabArray(state[s][0], ba, dm, nState, 2);
    distribute_FabArray(midState[s], ba, dm, nState, 1, false);
    distribute_FabArray(newState[s], ba, dm, nState, 1, false);
    distribute_FabArray(rhoStar[s], ba, dm, 1, 1, false);
    distribute_FabArray(gradState[s], ba, dm, 9 + 3 * nP + 1, 0, false);
    distribute_FabArray(slowForce[s], ba, dm, 3, 0, false);
    if (nP == 2)
      distribute_FabArray(gyration[s], ba, dm, 2, 1, false);
    if (param.useDissipation)
      distribute_FabArray(ownDiff[s], nodeBA, dm, 4, 0, false);
  }
  distribute_FabArray(cellB, ba, dm, 3, 1, false);
  distribute_FabArray(cellDB, ba, dm, 3, 1, false);
  distribute_FabArray(response, ba, dm, 9, 1, false);
  if (param.useDissipation) {
    distribute_FabArray(faceSwitch, ba, dm, 3, 1, false);
    distribute_FabArray(nodeMassDiff, nodeBA, dm, 3, 0, false);
    distribute_FabArray(forced, ba, dm, 1, 1, false);
    distribute_FabArray(cellWork, ba, dm, 1, 0, false);
    // Replaced, not defined again: a second define() does not release the old
    // maps, so AMReX would keep their communication data and use them for a
    // new map at the same address.
    isBoxDiffusive = LayoutData<int>(ba, dm);
  }
  if (hasRegion)
    define_region(ba, dm);
}

//==========================================================
void MomentFluid::init_state(const FluidInterface& fi,
                             const InitialCondition* ic,
                             const MultiFab& centerB) {
  // The hooks and the interface run on the host.
  HostFabCache hostB;
  Long nBad = 0;
  for (int s = 0; s < n_species(); ++s) {
    const int nP = species[s].nP;
    const int id = species[s].id;
    const Real mass = species[s].mass;
    for (MFIter mfi(state[s][0]); mfi.isValid(); ++mfi) {
      const Array4<Real const> cb = hostB.array(centerB, mfi);
      auto set_cell = [&](const MFIter&, int i, int j, int k,
                          const Array4<Real>& arr) {
        const IntVect ijk{ AMREX_D_DECL(i, j, k) };
        RealVect xyz;
        for (int d = 0; d < nDim; ++d)
          xyz[d] = geom.CellCenter(ijk[d], d);

        // The same hooks that modify the macroparticles of an initial
        // condition, evaluated at the cell center.
        ParticleICState ps;
        ps.iSpec = id;
        ps.nPerCell = 1;
        ps.x = xyz[0];
        ps.y = xyz[1];
        ps.z = (nDim > 2) ? xyz[nDim - 1] : 0.0;
        ps.charge = species[s].charge;
        ps.q = 1.0;
        if (ic && ic->modifies_weights())
          ic->modify_particle_weight(ps);

        const Real uth = fi.get_uth_iso(mfi, xyz, id, 0);
        ps.uThermal = ps.vThermal = ps.wThermal = uth;
        if (ic && ic->modifies_thermal_velocity())
          ic->modify_particle_thermal_velocity(ps);

        ps.temperature = uth * uth * mass;
        ps.uBulk = fi.get_ux(mfi, xyz, id, 0);
        ps.vBulk = fi.get_uy(mfi, xyz, id, 0);
        ps.wBulk = fi.get_uz(mfi, xyz, id, 0);
        if (ic && ic->modifies_velocities())
          ic->modify_particle_velocity(ps);

        const Real rho =
            mass * fi.get_number_density(mfi, xyz, id, 0) * ps.q * ps.qScale;
        arr(i, j, k, iR_) = rho;
        arr(i, j, k, iU_) = ps.uBulk;
        arr(i, j, k, iU_ + 1) = ps.vBulk;
        arr(i, j, k, iU_ + 2) = ps.wBulk;
        const Real p[3] = { rho * ps.uThermal * ps.uThermal,
                            rho * ps.vThermal * ps.vThermal,
                            rho * ps.wThermal * ps.wThermal };
        const Real mean = (p[0] + p[1] + p[2]) / 3.0;
        if (!(rho > 0.0 && mean > 0.0))
          ++nBad;
        if (nP < 6) {
          arr(i, j, k, iP_) = mean;
          if (nP == 2) {
            const Real b[3] = { cb(i, j, k, 0), cb(i, j, k, 1),
                                cb(i, j, k, 2) };
            Real dir[3];
            const Real isOn = unit_vector(b, dir);
            const Real along = dir[0] * dir[0] * p[0] + dir[1] * dir[1] * p[1] +
                               dir[2] * dir[2] * p[2];
            arr(i, j, k, iP_ + 1) = isOn * 1.5 * (along - mean);
          }
        } else {
          for (int c = 0; c < 6; ++c)
            arr(i, j, k, iP_ + c) = (c < 3) ? p[c] : 0.0;
        }
      };
      host_fill_fab(state[s][0], mfi, mfi.validbox(), set_cell);
    }
  }
  ParallelDescriptor::ReduceLongSum(nBad);
  if (nBad > 0)
    Abort("#MOMENTFLUID needs a positive initial density and temperature "
          "everywhere.");
  clear_particle_cells();
  isInitialized = true;
}

//==========================================================
MomentFluid::TransportRate MomentFluid::max_transport_rate() {
  Real norm2 = 0.0;
  for (int d = 0; d < nDim; ++d)
    if (isActive[d])
      norm2 += invDx[d] * invDx[d];
  const Real invLength = std::sqrt(norm2);
  const InvDx inv = invDx;
  const GpuArray<bool, nDim3> active = isActive;

  const TypeList<ReduceOpMax, ReduceOpMax> ops{};
  const TypeList<Real, Real> types{};
  Real rate[2] = { 0.0, 0.0 };
  for (int s = 0; s < n_species(); ++s) {
    state[s][0].FillBoundary(geom.periodicity());
    const int nP = species[s].nP;
    auto const& ma = state[s][0].const_arrays();
    const bool useMask = hasRegion;
    auto const& mm = (useMask ? mask : state[s][0]).const_arrays();
    const auto local =
        ParReduce(ops, types, state[s][0], IntVect(0),
                  [=] AMREX_GPU_DEVICE(int nb, int i, int j,
                                       int k) noexcept -> GpuTuple<Real, Real> {
                    Array4<Real const> const& a = ma[nb];
                    if (useMask && mm[nb](i, j, k) == 0.0)
                      return { 0.0, 0.0 };
                    // A dense or hot neighbor sets the bound of a light cell.
                    Real pOwn = 0.0, pMax = 0.0, rhoMin = a(i, j, k, 0);
                    Real flux[3] = { 0.0, 0.0, 0.0 };
                    const int kr = nDim > 2 ? 1 : 0;
                    for (int kk = -kr; kk <= kr; ++kk)
                      for (int jj = -1; jj <= 1; ++jj)
                        for (int ii = -1; ii <= 1; ++ii) {
                          const int i2 = i + ii, j2 = j + jj, k2 = k + kk;
                          if (useMask && mm[nb](i2, j2, k2) == 0.0)
                            continue;
                          const Real rho = a(i2, j2, k2, 0);
                          const IntVect c{ AMREX_D_DECL(i2, j2, k2) };
                          const Real p = max_stiffness(a, c, nP);
                          if (ii == 0 && jj == 0 && kk == 0)
                            pOwn = p;
                          pMax = amrex::max(pMax, p);
                          rhoMin = amrex::min(rhoMin, rho);
                          for (int d = 0; d < 3; ++d)
                            flux[d] = amrex::max(
                                flux[d], std::abs(rho * a(i2, j2, k2, 1 + d)));
                        }
                    Real sum = invLength * std::sqrt(pMax / rhoMin);
                    for (int d = 0; d < nDim; ++d)
                      if (active[d])
                        sum += flux[d] / a(i, j, k, 0) * inv[d];
                    const IntVect cell{ AMREX_D_DECL(i, j, k) };
                    return { transport_rate(a, cell, pOwn, inv, active), sum };
                  });
    rate[0] = std::max(rate[0], amrex::get<0>(local));
    rate[1] = std::max(rate[1], amrex::get<1>(local));
  }
  ParallelDescriptor::ReduceRealMax(rate, 2);
  return { rate[0], rate[1] };
}

//==========================================================
void MomentFluid::begin_step(const MultiFab& nodeB, Real dtIn) {
  timing_func("Fluid::begin_step");
  dt = dtIn;
  average_B(nodeB);
  for (int s = 0; s < n_species(); ++s)
    state[s][0].FillBoundary(geom.periodicity());
  if (param.useDissipation)
    forced.setVal(0.0);
}

//==========================================================
void MomentFluid::average_B(const MultiFab& nodeB) {
  for (MFIter mfi(cellB); mfi.isValid(); ++mfi) {
    const Array4<Real const> nb = nodeB[mfi].const_array();
    const Array4<Real> cb = cellB[mfi].array();
    parallel_for_omp(mfi.validbox(), 3,
                     [=] AMREX_GPU_DEVICE(int i, int j, int k, int n) noexcept {
                       cb(i, j, k, n) = corner_mean<0>(nb, i, j, k, n);
                     });
  }
  cellB.FillBoundary(geom.periodicity());
}

//==========================================================
// Dissipation switch on the faces, and the nodal diffusivities: a common one
// for mass and one per species for momentum and pressure.
void MomentFluid::calc_sensor() {
  isDiffusive = false;
  if (!param.useDissipation)
    return;

  const GpuArray<bool, nDim3> active = isActive;
  const InvDx inv = invDx;
  forced.FillBoundary(geom.periodicity());

  for (int s = 0; s < n_species(); ++s) {
    const int nP = species[s].nP;
    for (MFIter mfi(faceSwitch); mfi.isValid(); ++mfi) {
      const Array4<Real const> a = state[s][0][mfi].const_array();
      const Array4<Real const> flag = forced[mfi].const_array();
      const Array4<Real const> on =
          hasRegion ? mask[mfi].const_array() : Array4<Real const>();
      const Array4<Real> phi = faceSwitch[mfi].array();
      parallel_for_omp(
          mfi.validbox(), nDim,
          [=] AMREX_GPU_DEVICE(int i, int j, int k, int d) noexcept {
            if (s == 0)
              phi(i, j, k, d) = 0.0;
            if (!active[d])
              return;
            const IntVect e = IntVect::TheDimensionVector(d);
            const IntVect c1{ AMREX_D_DECL(i, j, k) };
            const IntVect c0 = c1 - e;
            if (on && on(c0) * on(c1) == 0.0)
              return;
            Real sw = amrex::max(flag(c0), flag(c1));
            // The noise of the particles is no steep gradient.
            if (on && on(c0 - e) * on(c1 + e) == 0.0) {
              phi(i, j, k, d) = amrex::max(phi(i, j, k, d), sw);
              return;
            }
            auto mean_p = [&](IntVect const& c) {
              return (nP < 6) ? mean_pressure<1>(a, c) : mean_pressure<6>(a, c);
            };
            auto bend = [&](IntVect const& c) {
              const Real r0 = a(c - e, iR_), r1 = a(c, iR_), r2 = a(c + e, iR_);
              const Real p0 = mean_p(c - e), p1 = mean_p(c), p2 = mean_p(c + e);
              return amrex::max(
                  std::abs(r2 - 2.0 * r1 + r0) / (r2 + 2.0 * r1 + r0),
                  std::abs(p2 - 2.0 * p1 + p0) / (p2 + 2.0 * p1 + p0));
            };
            auto sound2 = [&](IntVect const& c) {
              return stiffness(a, c, nP, d) / a(c, iR_);
            };
            const Real level = (amrex::max(bend(c0), bend(c1)) - 0.02) / 0.08;
            const Real speed = std::sqrt(amrex::min(sound2(c0), sound2(c1)));
            const Real squeeze = (a(c0, iU_ + d) - a(c1, iU_ + d)) / speed;
            sw = amrex::max(sw, level, squeeze - 1.0);
            phi(i, j, k, d) =
                amrex::max(phi(i, j, k, d), amrex::min(sw, Real(1.0)));
          });
    }
  }

  const Real phiMax = faceSwitch.norm0(0, nDim, IntVect(0));
  maxSwitch = std::max(maxSwitch, phiMax);
  isDiffusive = phiMax > 0.0 || hasRegion;
  if (!isDiffusive)
    return;
  faceSwitch.FillBoundary(geom.periodicity());
  // The nodes of a box touch the faces of its cells and of one ghost layer.
  for (MFIter mfi(faceSwitch); mfi.isValid(); ++mfi) {
    const Real top =
        faceSwitch[mfi].norm<RunOn::Device>(mfi.fabbox(), 0, 0, nDim);
    isBoxDiffusive[mfi] = top > 0.0 || (hasRegion && isBoxNearRegion[mfi]);
    if (!isBoxDiffusive[mfi]) {
      nodeMassDiff[mfi].setVal<RunOn::Device>(0.0);
      for (int s = 0; s < n_species(); ++s)
        ownDiff[s][mfi].setVal<RunOn::Device>(0.0);
    }
  }

  // A node takes the largest switch of the faces and the largest speed of the
  // cells that touch it.
  for (int s = 0; s < n_species(); ++s) {
    const int nP = species[s].nP;
    for (MFIter mfi(ownDiff[s]); mfi.isValid(); ++mfi) {
      if (!isBoxDiffusive[mfi])
        continue;
      const Array4<Real const> a = state[s][0][mfi].const_array();
      const Array4<Real const> phi = faceSwitch[mfi].const_array();
      const Array4<Real> diff = ownDiff[s][mfi].array();
      parallel_for_omp(
          mfi.validbox(), 3,
          [=] AMREX_GPU_DEVICE(int i, int j, int k, int d) noexcept {
            diff(i, j, k, d) = 0.0;
            if (!active[d])
              return;
            const IntVect node{ AMREX_D_DECL(i, j, k) };
            Real phiMax = 0.0, speed = 0.0;
            for (int corner = 0; corner < nCorner; ++corner) {
              IntVect c = node;
              for (int t = 0; t < nDim; ++t)
                c[t] -= (corner >> t) & 1;
              // The low face of a cell on the high side touches the node.
              if (!((corner >> d) & 1))
                phiMax = amrex::max(phiMax, phi(c, d));
              const Real c2 = stiffness(a, c, nP, d);
              speed = amrex::max(speed, std::abs(a(c, iU_ + d)) +
                                            std::sqrt(c2 / a(c, iR_)));
            }
            diff(i, j, k, d) = phiMax * 0.5 * speed / inv[d];
          });
    }
  }

  // Mass diffuses with the same coefficient in all species. Otherwise a
  // neutral density gradient would carry a current.
  for (MFIter mfi(nodeMassDiff); mfi.isValid(); ++mfi) {
    if (!isBoxDiffusive[mfi])
      continue;
    const Box gbox = amrex::grow(amrex::enclosedCells(mfi.validbox()), 1);
    FArrayBox speedFab(gbox, 8, The_Async_Arena());
    const Array4<Real> w = speedFab.array();
    parallel_for_omp(gbox, 8,
                     [=] AMREX_GPU_DEVICE(int i, int j, int k, int n)
                         noexcept { w(i, j, k, n) = 0.0; });
    // Components: 0-2 speeds, 3 mass density, 4-6 sum of rho c_d^2.
    for (int s = 0; s < n_species(); ++s) {
      const int nP = species[s].nP;
      const Array4<Real const> a = state[s][0][mfi].const_array();
      parallel_for_omp(
          gbox, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
            w(i, j, k, 3) += a(i, j, k, iR_);
            for (int d = 0; d < 3; ++d) {
              w(i, j, k, d) =
                  amrex::max(w(i, j, k, d), std::abs(a(i, j, k, iU_ + d)));
              w(i, j, k, 4 + d) +=
                  stiffness(a, IntVect{ AMREX_D_DECL(i, j, k) }, nP, d);
            }
          });
    }
    const Array4<Real const> phi = faceSwitch[mfi].const_array();
    const Array4<Real> diff = nodeMassDiff[mfi].array();
    parallel_for_omp(mfi.validbox(), 3,
                     [=] AMREX_GPU_DEVICE(int i, int j, int k, int d) noexcept {
                       diff(i, j, k, d) = 0.0;
                       if (!active[d])
                         return;
                       Real phiMax = 0.0, speed = 0.0;
                       const int km = nDim > 2 ? 1 : 0;
                       for (int kk = -km; kk <= 0; ++kk)
                         for (int jj = -1; jj <= 0; ++jj)
                           for (int ii = -1; ii <= 0; ++ii) {
                             const int i2 = i + ii, j2 = j + jj, k2 = k + kk;
                             // Faces that touch the node lie on its high side
                             // cells.
                             if ((d == 0 && ii == 0) || (d == 1 && jj == 0) ||
                                 (d == 2 && kk == 0))
                               phiMax = amrex::max(phiMax, phi(i2, j2, k2, d));
                             speed = amrex::max(
                                 speed, w(i2, j2, k2, d) +
                                            std::sqrt(w(i2, j2, k2, 4 + d) /
                                                      w(i2, j2, k2, 3)));
                           }
                       diff(i, j, k, d) = phiMax * 0.5 * speed / inv[d];
                     });
  }
  if (hasRegion)
    add_interface_diffusion();
  limit_diffusion();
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
// The last component of ownDiff is the room that b leaves for this ratio, see
// visc_density(). See Section 2.9 of the plan.
void MomentFluid::limit_diffusion() {
  const Real h = dt;
  const InvDx inv = invDx;
  const GpuArray<bool, nDim3> active = isActive;
  for (MFIter mfi(nodeMassDiff); mfi.isValid(); ++mfi) {
    if (!isBoxDiffusive[mfi])
      continue;
    const Box nodeBox = mfi.validbox();
    // Largest transport number of all species in the cells around a node.
    FArrayBox numberFab(nodeBox, 1, The_Async_Arena());
    numberFab.setVal<RunOn::Device>(0.0);
    const Array4<Real> number = numberFab.array();
    const Array4<Real const> massDiff = nodeMassDiff[mfi].const_array();
    for (int s = 0; s < n_species(); ++s) {
      const int nP = species[s].nP;
      const Array4<Real const> a = state[s][0][mfi].const_array();
      const Array4<Real const> diff = ownDiff[s][mfi].const_array();
      parallel_for_omp(
          nodeBox, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
            if (diffusion_number(massDiff, i, j, k, inv, h) == 0.0 &&
                diffusion_number(diff, i, j, k, inv, h) == 0.0)
              return;
            const IntVect node{ AMREX_D_DECL(i, j, k) };
            for (int corner = 0; corner < nCorner; ++corner) {
              const IntVect c = corner_node(node - 1, corner);
              const Real rate =
                  transport_rate(a, c, max_stiffness(a, c, nP), inv, active);
              number(i, j, k) = amrex::max(number(i, j, k), h * rate);
            }
          });
    }
    // The mass diffusion first, then the one of every species.
    for (int s = -1; s < n_species(); ++s) {
      const bool hasRoom = s >= 0;
      FArrayBox& diffFab = hasRoom ? ownDiff[s][mfi] : nodeMassDiff[mfi];
      const Array4<Real> diff = diffFab.array();
      parallel_for_omp(nodeBox, [=] AMREX_GPU_DEVICE(int i, int j,
                                                     int k) noexcept {
        const Real c = amrex::max(number(i, j, k), Real(1.0));
        const Real b = diffusion_number(diff, i, j, k, inv, h) * c * c;
        if (b > 1.0)
          for (int d = 0; d < 3; ++d)
            diff(i, j, k, d) /= b;
        if (hasRoom)
          diff(i, j, k, 3) = (b > 0.0) ? amrex::max(Real(1.0), 1.0 / b) : 1.0;
      });
    }
  }
}

//==========================================================
void MomentFluid::prepare() {
  timing_func("Fluid::prepare");
  calc_sensor();

  response.setVal(0.0);
  for (int s = 0; s < n_species(); ++s) {
    if (species[s].nP == 1)
      prepare_species<1>(s);
    else if (species[s].nP == 2)
      prepare_species<2>(s);
    else
      prepare_species<6>(s);
    MultiFab::Copy(midState[s], state[s][0], 0, 0, state[s][0].nComp(), 1);
  }
}

//==========================================================
template <int nP> void MomentFluid::prepare_species(int s) {
  const Real h2 = 0.5 * dt;
  const Real qom = species[s].qom;
  const InvDx inv = invDx;

  for (MFIter mfi(rhoStar[s]); mfi.isValid(); ++mfi) {
    const bool useDiff = isDiffusive && isBoxDiffusive[mfi];
    const Box& box = mfi.validbox();
    const Box gbox = amrex::grow(box, 1);
    const Box nodeBox = amrex::surroundingNodes(box);
    const Array4<Real const> a = state[s][0][mfi].const_array();
    FArrayBox cellFab(gbox, 3, The_Async_Arena());
    FArrayBox nodeFab(nodeBox, 6 + nP + 3, The_Async_Arena());
    const Array4<Real> mom = cellFab.array();
    const Array4<Real> node = nodeFab.array();
    parallel_for_omp(gbox, 3,
                     [=] AMREX_GPU_DEVICE(int i, int j, int k, int c) noexcept {
                       mom(i, j, k, c) = a(i, j, k, iR_) * a(i, j, k, iU_ + c);
                     });
    cells_to_nodes(nodeBox, cellFab.const_array(), 0, node, 0, 3);
    cells_to_nodes(nodeBox, a, iU_, node, 3, 3 + nP);
    if (useDiff) {
      const Array4<Real> flux(node, 6 + nP, 3);
      diffusive_flux(nodeBox, nodeMassDiff[mfi].const_array(), a, iR_, flux,
                     inv);
    }
    const Array4<Real const> nd = nodeFab.const_array();
    const Array4<Real> rs = rhoStar[s][mfi].array();
    const Array4<Real> grad = gradState[s][mfi].array();
    parallel_for_omp(box, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
      Real div = 0.0;
      for (int d = 0; d < nDim; ++d) {
        div += corner_diff<0>(nd, i, j, k, d, d, inv);
        if (useDiff)
          div += corner_diff<0>(nd, i, j, k, 6 + nP + d, d, inv);
      }
      // Only a weight in the momentum equation, so the bound does not affect
      // conservation.
      const Real rho = a(i, j, k, iR_);
      rs(i, j, k) = amrex::max(rho - h2 * div, Real(0.5) * rho);
      for (int c = 0; c < 3 + nP; ++c)
        for (int d = 0; d < 3; ++d)
          grad(i, j, k, 3 * c + d) = corner_diff<0>(nd, i, j, k, 3 + c, d, inv);
    });
  }
  rhoStar[s].FillBoundary(geom.periodicity());
  if constexpr (nP == 2)
    calc_gyration(s);

  for (MFIter mfi(rhoStar[s]); mfi.isValid(); ++mfi) {
    const Box& box = mfi.validbox();
    const Box gbox = amrex::grow(box, 1);
    const Box nodeBox = amrex::surroundingNodes(box);
    const Array4<Real const> a = state[s][0][mfi].const_array();
    const Array4<Real const> rs = rhoStar[s][mfi].const_array();
    const Array4<Real const> cb = cellB[mfi].const_array();
    const Array4<Real> resp = response[mfi].array();
    const Array4<Real const> on =
        hasRegion ? mask[mfi].const_array() : Array4<Real const>();
    // div(rhoStar u) and the 3x3 response of the current to E.
    FArrayBox cellFab(gbox, 3, The_Async_Arena());
    FArrayBox nodeFab(nodeBox, 3, The_Async_Arena());
    const Array4<Real> mom = cellFab.array();
    parallel_for_omp(gbox, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
      const Real b[3] = { h2 * qom * cb(i, j, k, 0), h2 * qom * cb(i, j, k, 1),
                          h2 * qom * cb(i, j, k, 2) };
      Real c0 = qom * rs(i, j, k) * h2 * qom /
                (1.0 + b[0] * b[0] + b[1] * b[1] + b[2] * b[2]);
      if (on)
        c0 *= on(i, j, k);
      resp(i, j, k, 0) += c0 * (1.0 + b[0] * b[0]);
      resp(i, j, k, 1) += c0 * (b[2] + b[0] * b[1]);
      resp(i, j, k, 2) += c0 * (-b[1] + b[0] * b[2]);
      resp(i, j, k, 3) += c0 * (-b[2] + b[1] * b[0]);
      resp(i, j, k, 4) += c0 * (1.0 + b[1] * b[1]);
      resp(i, j, k, 5) += c0 * (b[0] + b[1] * b[2]);
      resp(i, j, k, 6) += c0 * (b[1] + b[2] * b[0]);
      resp(i, j, k, 7) += c0 * (-b[0] + b[2] * b[1]);
      resp(i, j, k, 8) += c0 * (1.0 + b[2] * b[2]);
      for (int c = 0; c < 3; ++c)
        mom(i, j, k, c) = rs(i, j, k) * a(i, j, k, iU_ + c);
    });
    cells_to_nodes(nodeBox, cellFab.const_array(), 0, nodeFab.array(), 0, 3);
    const Array4<Real const> nd = nodeFab.const_array();
    const Array4<Real> grad = gradState[s][mfi].array();
    parallel_for_omp(box, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
      Real div = 0.0;
      for (int d = 0; d < nDim; ++d)
        div += corner_diff<0>(nd, i, j, k, d, d, inv);
      grad(i, j, k, 3 * (3 + nP)) = div;
    });
  }
}

//==========================================================
// Component 0: 1 where the gyration ties the pressure to the magnetic field, 0
// where the field is too weak or changes too fast in space. Component 1:
// relaxation rate of the anisotropy.
void MomentFluid::calc_gyration(int s) {
  const Real qom = std::abs(species[s].qom);
  const Real closure = param.closureK0;
  const InvDx inv = invDx;
  for (MFIter mfi(gyration[s]); mfi.isValid(); ++mfi) {
    const Box& box = mfi.validbox();
    const Box nodeBox = amrex::surroundingNodes(box);
    const Array4<Real const> a = state[s][0][mfi].const_array();
    const Array4<Real const> cb = cellB[mfi].const_array();
    const Array4<Real> out = gyration[s][mfi].array();
    FArrayBox nodeFab(nodeBox, 6, The_Async_Arena());
    cells_to_nodes(nodeBox, cb, 0, nodeFab.array(), 0, 3);
    cells_to_nodes(nodeBox, a, iU_, nodeFab.array(), 3, 3);
    const Array4<Real const> nd = nodeFab.const_array();
    parallel_for_omp(box, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
      Real b2 = 0.0, gradB2 = 0.0, gradU2 = 0.0;
      for (int c = 0; c < 3; ++c) {
        b2 += cb(i, j, k, c) * cb(i, j, k, c);
        for (int d = 0; d < nDim; ++d) {
          const Real gb = corner_diff<0>(nd, i, j, k, c, d, inv);
          const Real gu = corner_diff<0>(nd, i, j, k, 3 + c, d, inv);
          gradB2 += gb * gb;
          gradU2 += gu * gu;
        }
      }
      const Real rho = a(i, j, k, iR_);
      const Real vth =
          (rho > 0.0) ? std::sqrt(a(i, j, k, iP_) / rho) : Real(0.0);
      // Squared frequencies: motion in the nonuniform field, and gyration.
      const Real weak = qom * vth * std::sqrt(gradB2) + gradU2;
      const Real strong = qom * qom * b2;
      const Real ratio = (strong > 0.0) ? weak / strong : 0.0;
      const Real chi = (strong > 0.0) ? 1.0 / (1.0 + ratio * ratio) : 0.0;
      out(i, j, k, 0) = chi;
      out(i, j, k, 1) = closure * vth * qom * std::sqrt(fourPI * rho) +
                        (1.0 - chi) * std::sqrt(weak);
    });
  }
  gyration[s].FillBoundary(geom.periodicity());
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

    for (int corner = 0; corner < nCorner; ++corner) {
      const IntVect node = corner_node(c1, corner);
      for (int d = 0; d < nDim; ++d) {
        const Real pair = inv[d] * inv[d] / (nTrans * nTrans);
        const Real mass = pair * massDiff(node, d);
        if (mass > 0.0) {
          for (int m = 1; m < nTrans; ++m) {
            const IntVect c2 = c1 + side_cell(corner, d, m, false);
            divM -= mass * (neutral(c2) - neutral(c1));
          }
        }
        const Real kf = pair * kap(node, d);
        if (kf <= 0.0)
          continue;
        const Real visc = kf * visc_density(rs, node, kap(node, 3));
        for (int m = 0; m < nTrans; ++m) {
          const IntVect c2 = c1 + side_cell(corner, d, m, true);
          Real jump[3];
          for (int c = 0; c < 3; ++c) {
            out(i, j, k, c) -= visc * (y(c2, iU_ + c) - y(c1, iU_ + c));
            jump[c] = a(c2, iU_ + c) - a(c1, iU_ + c);
          }
          for (int c = 0; c < nP; ++c)
            out(i, j, k, 4 + c) += kf * (y(c2, iP_ + c) - y(c1, iP_ + c));
          // Heat of the viscosity, half in each cell of the pair.
          if (nP < 6) {
            const Real jump2 =
                jump[0] * jump[0] + jump[1] * jump[1] + jump[2] * jump[2];
            out(i, j, k, 4) += 0.5 * visc * (gammaFluid - 1.0) * jump2;
            if (nP == 2) {
              // The part along the field makes the pressure anisotropic.
              const Real b[3] = { cb(i, j, k, 0), cb(i, j, k, 1),
                                  cb(i, j, k, 2) };
              Real dir[3];
              const Real chi = unit_vector(b, dir) * gyro(i, j, k, 0);
              const Real along =
                  dir[0] * jump[0] + dir[1] * jump[1] + dir[2] * jump[2];
              out(i, j, k, 5) +=
                  chi * visc * (1.5 * along * along - 0.5 * jump2);
            }
          } else {
            for (int p = 0; p < 3; ++p)
              for (int q = p; q < 3; ++q)
                out(i, j, k, 4 + sym(p, q)) += visc * jump[p] * jump[q];
          }
        }
      }
    }
    out(i, j, k, 3) = divM;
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
void MomentFluid::transport(const MultiFab& nodeE, MultiFab& nodeJ) {
  timing_func("Fluid::transport");

  // Change of the magnetic field at the midpoint, averaged like cellB.
  const Real h2 = 0.5 * dt;
  const InvDx inv = invDx;
  for (MFIter mfi(cellDB); mfi.isValid(); ++mfi) {
    const Box& box = mfi.validbox();
    const Box gbox = amrex::grow(box, 1);
    const Box nodeBox = amrex::surroundingNodes(box);
    FArrayBox cellFab(gbox, 3, The_Async_Arena());
    FArrayBox nodeFab(nodeBox, 3, The_Async_Arena());
    const Array4<Real const> e = nodeE[mfi].const_array();
    const Array4<Real> cdb = cellFab.array();
    parallel_for_omp(gbox, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
      cdb(i, j, k, 0) = -h2 * (corner_diff<0>(e, i, j, k, 2, 1, inv) -
                               corner_diff<0>(e, i, j, k, 1, 2, inv));
      cdb(i, j, k, 1) = -h2 * (corner_diff<0>(e, i, j, k, 0, 2, inv) -
                               corner_diff<0>(e, i, j, k, 2, 0, inv));
      cdb(i, j, k, 2) = -h2 * (corner_diff<0>(e, i, j, k, 1, 0, inv) -
                               corner_diff<0>(e, i, j, k, 0, 1, inv));
    });
    cells_to_nodes(nodeBox, cellFab.const_array(), 0, nodeFab.array(), 0, 3);
    const Array4<Real const> nd = nodeFab.const_array();
    const Array4<Real> db = cellDB[mfi].array();
    parallel_for_omp(box, 3,
                     [=] AMREX_GPU_DEVICE(int i, int j, int k, int n) noexcept {
                       db(i, j, k, n) = corner_mean<0>(nd, i, j, k, n);
                     });
  }
  if (hasGyrotropic)
    cellDB.FillBoundary(geom.periodicity());

  for (int s = 0; s < n_species(); ++s) {
    if (species[s].nP == 1)
      transport_species<1>(s);
    else if (species[s].nP == 2)
      transport_species<2>(s);
    else
      transport_species<6>(s);
  }

  // Only now replace the last pass: the neutral mass exchange of a species uses
  // the densities of the others, and all of them must be from the same pass.
  for (int s = 0; s < n_species(); ++s) {
    std::swap(midState[s], newState[s]);
    midState[s].FillBoundary(geom.periodicity());

    const Real qom = species[s].qom;
    for (MFIter mfi(midState[s]); mfi.isValid(); ++mfi) {
      const bool useDiff = isDiffusive && isBoxDiffusive[mfi];
      const Box gbox = amrex::grow(mfi.validbox(), 1);
      const Box nodeBox = amrex::surroundingNodes(mfi.validbox());
      const Array4<Real const> a = state[s][0][mfi].const_array();
      const Array4<Real const> y = midState[s][mfi].const_array();
      const Array4<Real const> rs = rhoStar[s][mfi].const_array();
      FArrayBox cellFab(gbox, 3, The_Async_Arena());
      const Array4<Real> cur = cellFab.array();
      const Array4<Real const> on =
          hasRegion ? mask[mfi].const_array() : Array4<Real const>();
      parallel_for_omp(
          gbox, 3, [=] AMREX_GPU_DEVICE(int i, int j, int k, int c) noexcept {
            cur(i, j, k, c) =
                qom * (rs(i, j, k) * y(i, j, k, iU_ + c) +
                       a(i, j, k, iU_ + c) * (y(i, j, k, iR_) - rs(i, j, k)));
            if (on)
              cur(i, j, k, c) *= on(i, j, k);
          });
      const Array4<Real const> cc = cellFab.const_array();
      const Array4<Real> out = nodeJ[mfi].array();
      const Array4<Real const> diff =
          useDiff ? nodeMassDiff[mfi].const_array() : Array4<Real const>();
      parallel_for_omp(
          nodeBox, 3,
          [=] AMREX_GPU_DEVICE(int i, int j, int k, int c) noexcept {
            out(i, j, k, c) += corner_mean<-1>(cc, i, j, k, c);
            if (useDiff)
              out(i, j, k, c) -= qom * diff(i, j, k, c) *
                                 corner_diff<-1>(y, i, j, k, iR_, c, inv);
          });
    }
  }
}

//==========================================================
// The pressure forces and the mass diffusion are differences of large numbers,
// so the roundoff follows the flow plus sound speed, also without a flow.
Real MomentFluid::current_scale() const {
  Real sum = 0.0;
  for (int s = 0; s < n_species(); ++s) {
    const Real qom = species[s].qom;
    const int nP = species[s].nP;
    auto const& ma = state[s][0].const_arrays();
    auto const& my = midState[s].const_arrays();
    auto const& mr = rhoStar[s].const_arrays();
    const bool useMask = hasRegion;
    auto const& mm = (useMask ? mask : midState[s]).const_arrays();
    sum += ParReduce(
        TypeList<ReduceOpSum>{}, TypeList<Real>{}, midState[s], IntVect(0),
        [=] AMREX_GPU_DEVICE(int nb, int i, int j, int k)
            noexcept -> GpuTuple<Real> {
              if (useMask && mm[nb](i, j, k) == 0.0)
                return 0.0;
              Real u2 = 0.0;
              for (int c = 0; c < 3; ++c)
                u2 += my[nb](i, j, k, iU_ + c) * my[nb](i, j, k, iU_ + c);
              const IntVect cell{ AMREX_D_DECL(i, j, k) };
              const Real sound2 =
                  max_stiffness(ma[nb], cell, nP) / ma[nb](i, j, k, iR_);
              const Real speed = std::sqrt(u2) + std::sqrt(sound2);
              const Real flux = qom * mr[nb](i, j, k) * speed;
              return flux * flux;
            });
  }
  ParallelDescriptor::ReduceRealSum(sum);
  return std::sqrt(sum);
}

//==========================================================
template <int nP> void MomentFluid::transport_species(int s) {
  const Real h2 = 0.5 * dt;
  const Real qom = species[s].qom;
  const Real closure = param.closureK0;
  const InvDx inv = invDx;
  // Products on cells and nodes: rhoStar u (3), linearized rho u u (6), and
  // u0 rho (3).
  constexpr int nProd = 12;
  // First component of the pressure tensor on the nodes.
  constexpr int iT = (nP == 2) ? nProd + 3 + nP : nProd + 3;

  for (MFIter mfi(newState[s]); mfi.isValid(); ++mfi) {
    const bool useDiff = isDiffusive && isBoxDiffusive[mfi];
    const Box& box = mfi.validbox();
    const Box gbox = amrex::grow(box, 1);
    const Box nodeBox = amrex::surroundingNodes(box);
    const Array4<Real const> a = state[s][0][mfi].const_array();
    const Array4<Real const> y = midState[s][mfi].const_array();
    const Array4<Real const> rs = rhoStar[s][mfi].const_array();

    FArrayBox cellFab(gbox, nProd, The_Async_Arena());
    FArrayBox nodeFab(nodeBox, iT + nTensor(nP), The_Async_Arena());
    const Array4<Real> prod = cellFab.array();
    parallel_for_omp(gbox, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
      const Real r = rs(i, j, k);
      const Real u0 = a(i, j, k, iU_), v0 = a(i, j, k, iU_ + 1),
                 w0 = a(i, j, k, iU_ + 2);
      const Real u = y(i, j, k, iU_), v = y(i, j, k, iU_ + 1),
                 w = y(i, j, k, iU_ + 2);
      prod(i, j, k, 0) = r * u;
      prod(i, j, k, 1) = r * v;
      prod(i, j, k, 2) = r * w;
      prod(i, j, k, 3) = r * (2.0 * u - u0) * u0;
      prod(i, j, k, 4) = r * (2.0 * v - v0) * v0;
      prod(i, j, k, 5) = r * (2.0 * w - w0) * w0;
      prod(i, j, k, 6) = r * (u0 * v + u * v0 - u0 * v0);
      prod(i, j, k, 7) = r * (u0 * w + u * w0 - u0 * w0);
      prod(i, j, k, 8) = r * (v0 * w + v * w0 - v0 * w0);
      const Real rho = y(i, j, k, iR_);
      prod(i, j, k, 9) = u0 * rho;
      prod(i, j, k, 10) = v0 * rho;
      prod(i, j, k, 11) = w0 * rho;
    });
    cells_to_nodes(nodeBox, cellFab.const_array(), 0, nodeFab.array(), 0,
                   nProd);
    cells_to_nodes(nodeBox, y, iU_, nodeFab.array(), nProd, 3 + nP);
    if constexpr (nP == 2) {
      FArrayBox tensorFab(gbox, 6, The_Async_Arena());
      gyrotropic_tensor(y, cellB[mfi].const_array(), cellDB[mfi].const_array(),
                        gyration[s][mfi].const_array(), tensorFab);
      cells_to_nodes(nodeBox, tensorFab.const_array(), 0, nodeFab.array(), iT,
                     6);
    }

    FArrayBox diffFab;
    if (useDiff) {
      diffFab.resize(box, 4 + nP, The_Async_Arena());
      add_transport_diffusion(s, mfi, diffFab);
    }

    const Array4<Real const> nd = nodeFab.const_array();
    const Array4<Real const> diff =
        useDiff ? diffFab.const_array() : Array4<Real const>();
    const Array4<Real const> g0 = gradState[s][mfi].const_array();
    const Array4<Real const> cb = cellB[mfi].const_array();
    const Array4<Real const> db = cellDB[mfi].const_array();
    const Array4<Real> out = newState[s][mfi].array();
    const Array4<Real> force = slowForce[s][mfi].array();
    const Array4<Real const> gyro =
        (nP == 2) ? gyration[s][mfi].const_array() : Array4<Real const>();

    parallel_for_omp(box, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
      // CUDA cannot capture a variable first inside "if constexpr".
      amrex::ignore_unused(gyro, closure);
      const Real r = rs(i, j, k);
      Real u0[3], u[3], gu[3][3], gu0[3][3], gp[nP][3];
      for (int c = 0; c < 3; ++c) {
        u0[c] = a(i, j, k, iU_ + c);
        u[c] = y(i, j, k, iU_ + c);
        for (int d = 0; d < 3; ++d) {
          gu[c][d] = corner_diff<0>(nd, i, j, k, nProd + c, d, inv);
          gu0[c][d] = g0(i, j, k, 3 * c + d);
        }
      }
      for (int c = 0; c < nP; ++c)
        for (int d = 0; d < 3; ++d)
          gp[c][d] = corner_diff<0>(nd, i, j, k, nProd + 3 + c, d, inv);

      const Real div0 = g0(i, j, k, 3 * (3 + nP));
      Real divB = 0.0, divF = -div0;
      for (int d = 0; d < nDim; ++d) {
        divB += corner_diff<0>(nd, i, j, k, d, d, inv);
        divF += corner_diff<0>(nd, i, j, k, 9 + d, d, inv);
      }
      divF += divB;
      if (useDiff)
        divF += diff(i, j, k, 3);
      out(i, j, k, iR_) = a(i, j, k, iR_) - h2 * divF;

      // Velocity: linearized advection, pressure and the change of B.
      Real f[3];
      for (int c = 0; c < 3; ++c) {
        Real adv = -u[c] * div0 - u0[c] * divB + u0[c] * div0;
        for (int d = 0; d < nDim; ++d) {
          adv += corner_diff<0>(nd, i, j, k, 3 + sym(c, d), d, inv) +
                 r * (u0[d] * (gu[c][d] - gu0[c][d]) + u[d] * gu0[c][d]);
        }
        f[c] = 0.5 * adv;
        if constexpr (nP == 1) {
          f[c] += gp[0][c];
        } else {
          for (int d = 0; d < nDim; ++d)
            if constexpr (nP == 6)
              f[c] += gp[sym(c, d)][d];
            else
              f[c] += corner_diff<0>(nd, i, j, k, iT + sym(c, d), d, inv);
        }
        if (useDiff)
          f[c] += diff(i, j, k, c);
        force(i, j, k, c) = f[c];
      }
      const Real c0 = h2 * qom;
      const Real b[3] = { c0 * cb(i, j, k, 0), c0 * cb(i, j, k, 1),
                          c0 * cb(i, j, k, 2) };
      const Real b1[3] = { c0 * db(i, j, k, 0), c0 * db(i, j, k, 1),
                           c0 * db(i, j, k, 2) };
      const Real hr = h2 / r;
      const Real z[3] = { u0[0] + u0[1] * b1[2] - u0[2] * b1[1] - hr * f[0],
                          u0[1] + u0[2] * b1[0] - u0[0] * b1[2] - hr * f[1],
                          u0[2] + u0[0] * b1[1] - u0[1] * b1[0] - hr * f[2] };
      Real un[3];
      rotate_velocity(z, b, un);
      for (int c = 0; c < 3; ++c)
        out(i, j, k, iU_ + c) = un[c];

      // Pressure.
      const Real divU = gu[0][0] + gu[1][1] + gu[2][2];
      const Real divU0 = gu0[0][0] + gu0[1][1] + gu0[2][2];
      if constexpr (nP == 1) {
        const Real p0 = a(i, j, k, iP_), p = y(i, j, k, iP_);
        Real work = gammaFluid * (p * divU0 + p0 * (divU - divU0));
        for (int d = 0; d < nDim; ++d) {
          const Real gp0 = g0(i, j, k, 9 + d);
          work += u0[d] * (gp[0][d] - gp0) + u[d] * gp0;
        }
        if (useDiff)
          work -= diff(i, j, k, 4);
        out(i, j, k, iP_) = p0 - h2 * work;
      } else if constexpr (nP == 2) {
        // Strain along the midpoint field without the compression.
        Real bMid[3], dir[3];
        for (int c = 0; c < 3; ++c)
          bMid[c] = cb(i, j, k, c) + db(i, j, k, c);
        const Real chi = unit_vector(bMid, dir) * gyro(i, j, k, 0);
        Real strain = -divU / 3.0, strain0 = -divU0 / 3.0;
        for (int c = 0; c < 3; ++c)
          for (int d = 0; d < nDim; ++d) {
            strain += dir[c] * dir[d] * gu[c][d];
            strain0 += dir[c] * dir[d] * gu0[c][d];
          }
        const Real p0 = a(i, j, k, iP_), p = y(i, j, k, iP_);
        const Real q0 = a(i, j, k, iP_ + 1), q = y(i, j, k, iP_ + 1);
        const Real dDiv = divU - divU0, dStrain = strain - strain0;
        Real work = gammaFluid * (p * divU0 + p0 * dDiv) +
                    2.0 / 3.0 * chi * (q * strain0 + q0 * dStrain);
        Real skew = gammaFluid * (q * divU0 + q0 * dDiv) +
                    chi * ((3.0 * p + q) * strain0 + (3.0 * p0 + q0) * dStrain);
        for (int d = 0; d < nDim; ++d) {
          const Real gp0 = g0(i, j, k, 9 + d), gq0 = g0(i, j, k, 12 + d);
          work += u0[d] * (gp[0][d] - gp0) + u[d] * gp0;
          skew += u0[d] * (gp[1][d] - gq0) + u[d] * gq0;
        }
        if (useDiff) {
          work -= diff(i, j, k, 4);
          skew -= diff(i, j, k, 5);
        }
        out(i, j, k, iP_) = p0 - h2 * work;
        // The endpoint relaxes by exp(-nu dt) for any nu dt.
        out(i, j, k, iP_ + 1) =
            (q0 - h2 * skew) / (1.0 + std::tanh(h2 * gyro(i, j, k, 1)));
      } else {
        Real p0[6], p[6], pn[6];
        for (int c = 0; c < 6; ++c) {
          p0[c] = a(i, j, k, iP_ + c);
          p[c] = y(i, j, k, iP_ + c);
        }
        turn_tensor(p0, b1, pn);
        for (int m = 0; m < 3; ++m)
          for (int n = m; n < 3; ++n) {
            const int c = sym(m, n);
            Real work = p[c] * divU0 + p0[c] * (divU - divU0);
            for (int d = 0; d < nDim; ++d) {
              const Real gp0 = g0(i, j, k, 9 + 3 * c + d);
              const int md = sym(m, d), dn = sym(n, d);
              work += u0[d] * (gp[c][d] - gp0) + u[d] * gp0 +
                      p[md] * gu0[n][d] + p0[md] * (gu[n][d] - gu0[n][d]) +
                      p[dn] * gu0[m][d] + p0[dn] * (gu[m][d] - gu0[m][d]);
            }
            if (useDiff)
              work -= diff(i, j, k, 4 + c);
            pn[c] += p0[c] - h2 * work;
          }
        // The endpoint relaxes by exp(-nu dt) for any nu dt.
        Real beta = 0.0;
        if (closure > 0.0) {
          const Real rho = a(i, j, k, iR_);
          const Real vth = std::sqrt(
              amrex::max(p0[0] + p0[1] + p0[2], Real(0.0)) / (3.0 * rho));
          const Real wp = std::abs(qom) * std::sqrt(fourPI * rho);
          beta = std::tanh(h2 * vth * closure * wp);
        }
        rotate_tensor(pn, b, beta);
        for (int c = 0; c < 6; ++c)
          out(i, j, k, iP_ + c) = pn[c];
      }
    });
  }
}

//==========================================================
void MomentFluid::apply_response(const MultiFab& nodeE, MultiFab& outMF,
                                 Real coef) const {
  for (MFIter mfi(response); mfi.isValid(); ++mfi) {
    const Box gbox = amrex::grow(mfi.validbox(), 1);
    const Box nodeBox = amrex::surroundingNodes(mfi.validbox());
    FArrayBox cellFab(gbox, 3, The_Async_Arena());
    const Array4<Real> cur = cellFab.array();
    const Array4<Real const> e = nodeE[mfi].const_array();
    const Array4<Real const> m = response[mfi].const_array();
    parallel_for_omp(gbox, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
      const Real ex = coef * corner_mean<0>(e, i, j, k, 0);
      const Real ey = coef * corner_mean<0>(e, i, j, k, 1);
      const Real ez = coef * corner_mean<0>(e, i, j, k, 2);
      cur(i, j, k, 0) =
          m(i, j, k, 0) * ex + m(i, j, k, 1) * ey + m(i, j, k, 2) * ez;
      cur(i, j, k, 1) =
          m(i, j, k, 3) * ex + m(i, j, k, 4) * ey + m(i, j, k, 5) * ez;
      cur(i, j, k, 2) =
          m(i, j, k, 6) * ex + m(i, j, k, 7) * ey + m(i, j, k, 8) * ez;
    });
    cells_to_nodes(nodeBox, cellFab.const_array(), 0, outMF[mfi].array(), 0, 3);
  }
}

//==========================================================
void MomentFluid::add_field_kick(const MultiFab& nodeE) {
  for (int s = 0; s < n_species(); ++s) {
    const Real c0 = 0.5 * dt * species[s].qom;
    for (MFIter mfi(midState[s]); mfi.isValid(); ++mfi) {
      const Array4<Real> y = midState[s][mfi].array();
      const Array4<Real const> e = nodeE[mfi].const_array();
      const Array4<Real const> cb = cellB[mfi].const_array();
      parallel_for_omp(mfi.fabbox(),
                       [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
                         Real z[3], b[3], v[3];
                         for (int c = 0; c < 3; ++c) {
                           z[c] = c0 * corner_mean<0>(e, i, j, k, c);
                           b[c] = c0 * cb(i, j, k, c);
                         }
                         rotate_velocity(z, b, v);
                         for (int c = 0; c < 3; ++c)
                           y(i, j, k, iU_ + c) += v[c];
                       });
    }
  }
}

//==========================================================
Long MomentFluid::make_candidate(const MultiFab& nodeE) {
  timing_func("Fluid::make_candidate");
  const InvDx inv = invDx;

  if (isDiffusive) {
    // Work on the diffusive charge flux, divided by the total pressure at the
    // start of the step. The species share it in proportion to their pressure.
    cellWork.setVal(0.0);
    MultiFab nodeWork(nodeMassDiff.boxArray(), nodeMassDiff.DistributionMap(),
                      1, 0);
    nodeWork.setVal(0.0);
    MultiFab pressure(cellWork.boxArray(), cellWork.DistributionMap(), 1, 0);
    pressure.setVal(0.0);
    for (int s = 0; s < n_species(); ++s) {
      const Real qom = species[s].qom;
      const int nP = species[s].nP;
      for (MFIter mfi(cellWork); mfi.isValid(); ++mfi) {
        if (!isBoxDiffusive[mfi])
          continue;
        const Array4<Real const> a = state[s][0][mfi].const_array();
        const Array4<Real const> y = midState[s][mfi].const_array();
        const Array4<Real const> e = nodeE[mfi].const_array();
        const Array4<Real const> diff = nodeMassDiff[mfi].const_array();
        const Array4<Real> work = nodeWork[mfi].array();
        const Array4<Real> pTot = pressure[mfi].array();
        parallel_for_omp(amrex::surroundingNodes(mfi.validbox()),
                         [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
                           for (int d = 0; d < 3; ++d)
                             work(i, j, k) -=
                                 qom * diff(i, j, k, d) * e(i, j, k, d) *
                                 corner_diff<-1>(y, i, j, k, iR_, d, inv);
                         });
        parallel_for_omp(
            mfi.validbox(), [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
              pTot(i, j, k) += (nP < 6) ? mean_pressure<1>(a, i, j, k, iP_)
                                        : mean_pressure<6>(a, i, j, k, iP_);
            });
      }
    }
    for (MFIter mfi(cellWork); mfi.isValid(); ++mfi) {
      if (!isBoxDiffusive[mfi])
        continue;
      const Array4<Real const> work = nodeWork[mfi].const_array();
      const Array4<Real const> pTot = pressure[mfi].const_array();
      const Array4<Real> out = cellWork[mfi].array();
      parallel_for_omp(
          mfi.validbox(), [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
            out(i, j, k) = corner_mean<0>(work, i, j, k, 0) / pTot(i, j, k);
          });
    }
  }

  for (int s = 0; s < n_species(); ++s) {
    const Real qom = species[s].qom;
    // Work of E on the mass flux of the cells, kept in the pressure slot.
    for (MFIter mfi(newState[s]); mfi.isValid(); ++mfi) {
      const Array4<Real const> a = state[s][0][mfi].const_array();
      const Array4<Real const> y = midState[s][mfi].const_array();
      const Array4<Real const> rs = rhoStar[s][mfi].const_array();
      const Array4<Real const> e = nodeE[mfi].const_array();
      const Array4<Real> out = newState[s][mfi].array();
      parallel_for_omp(
          mfi.validbox(), [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
            Real work = 0.0;
            for (int c = 0; c < 3; ++c) {
              const Real flux =
                  rs(i, j, k) * y(i, j, k, iU_ + c) +
                  a(i, j, k, iU_ + c) * (y(i, j, k, iR_) - rs(i, j, k));
              work += flux * corner_mean<0>(e, i, j, k, c);
            }
            out(i, j, k, iP_) = qom * work;
          });
    }
    if (species[s].nP == 1)
      candidate_species<1>(s);
    else if (species[s].nP == 2)
      candidate_species<2>(s);
    else
      candidate_species<6>(s);
  }

  Long nBad = 0;
  for (int s = 0; s < n_species(); ++s) {
    const int nP = species[s].nP;
    auto const& ma = newState[s].const_arrays();
    auto const& mb = state[s][0].const_arrays();
    const bool useMask = hasRegion;
    auto const& mm = (useMask ? mask : state[s][0]).const_arrays();
    nBad += ParReduce(
        TypeList<ReduceOpSum>{}, TypeList<Long>{}, newState[s], IntVect(0),
        [=] AMREX_GPU_DEVICE(int nb, int i, int j, int k)
            noexcept -> GpuTuple<Long> {
              if (useMask && mm[nb](i, j, k) == 0.0)
                return 0;
              const Real p0 = (nP < 6) ? mean_pressure<1>(mb[nb], i, j, k, iP_)
                                       : mean_pressure<6>(mb[nb], i, j, k, iP_);
              const bool isGood = ma[nb](i, j, k, iR_) > 0.0 &&
                                  ma[nb](i, j, k, iP_) >= floorRatio * 1.5 * p0;
              return isGood ? 0 : 1;
            });
  }
  ParallelDescriptor::ReduceLongSum(nBad);
  return nBad;
}

//==========================================================
// New density, velocity and internal energy (in the first pressure slot).
template <int nP> void MomentFluid::candidate_species(int s) {
  const Real h = dt;
  const InvDx inv = invDx;

  // Energy change without the kinetic energy flux of the new velocity.
  MultiFab energy(newState[s].boxArray(), newState[s].DistributionMap(), 1, 0);

  for (MFIter mfi(newState[s]); mfi.isValid(); ++mfi) {
    const bool useDiff = isDiffusive && isBoxDiffusive[mfi];
    const Box& box = mfi.validbox();
    const Box gbox = amrex::grow(box, 1);
    const Box nodeBox = amrex::surroundingNodes(box);
    const Array4<Real const> a = state[s][0][mfi].const_array();
    const Array4<Real const> y = midState[s][mfi].const_array();
    const Array4<Real const> rs = rhoStar[s][mfi].const_array();
    const Array4<Real const> force = slowForce[s][mfi].const_array();
    const Array4<Real> out = newState[s][mfi].array();
    const Array4<Real> en = energy[mfi].array();

    // Mass flux and flux of internal energy.
    FArrayBox cellFab(gbox, 6, The_Async_Arena());
    const Array4<Real> flux = cellFab.array();
    parallel_for_omp(gbox, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
      const Real eInt = 1.5 * mean_pressure<nP>(y, i, j, k, iP_);
      for (int c = 0; c < 3; ++c) {
        flux(i, j, k, c) =
            rs(i, j, k) * y(i, j, k, iU_ + c) +
            a(i, j, k, iU_ + c) * (y(i, j, k, iR_) - rs(i, j, k));
        flux(i, j, k, 3 + c) = eInt * y(i, j, k, iU_ + c);
      }
    });
    FArrayBox nodeFab(nodeBox, 3 + 3 + nTensor(nP), The_Async_Arena());
    cells_to_nodes(nodeBox, cellFab.const_array(), 3, nodeFab.array(), 0, 3);
    cells_to_nodes(nodeBox, y, iU_, nodeFab.array(), 3, 3);
    // Pressure of the midpoint: one or six components.
    FArrayBox tensorFab;
    Array4<Real const> pMid(y, iP_, nTensor(nP == 2 ? 1 : nP));
    if constexpr (nP == 2) {
      tensorFab.resize(gbox, 6, The_Async_Arena());
      gyrotropic_tensor(y, cellB[mfi].const_array(), cellDB[mfi].const_array(),
                        gyration[s][mfi].const_array(), tensorFab);
      pMid = tensorFab.const_array();
    }
    cells_to_nodes(nodeBox, pMid, 0, nodeFab.array(), 6, nTensor(nP));

    // adv: 0-2 M.grad(u) and 3 div(M), 4-7 the same for u0, 8-15 for the
    // diffusive mass flux.
    FArrayBox advFab(box, 16, The_Async_Arena());
    const Array4<Real> adv = advFab.array();
    bulk_advect(box, cellFab.const_array(), y, iU_, Array4<Real>(adv, 0, 3),
                Array4<Real>(adv, 3, 1), inv);
    bulk_advect(box, cellFab.const_array(), a, iU_, Array4<Real>(adv, 4, 3),
                Array4<Real>(adv, 7, 1), inv);
    if (useDiff) {
      FArrayBox fluxFab(nodeBox, 3, The_Async_Arena());
      diffusive_flux(nodeBox, nodeMassDiff[mfi].const_array(), y, iR_,
                     fluxFab.array(), inv);
      node_advect(box, fluxFab.const_array(), y, iU_, Array4<Real>(adv, 8, 3),
                  Array4<Real>(adv, 11, 1), inv);
      node_advect(box, fluxFab.const_array(), a, iU_, Array4<Real>(adv, 12, 3),
                  Array4<Real>(adv, 15, 1), inv);
    }
    FArrayBox neutralFab;
    if (useDiff) {
      neutralFab.resize(gbox, 1, The_Async_Arena());
      fill_neutral_density(s, mfi, neutralFab);
    }
    const Array4<Real const> neutral =
        useDiff ? neutralFab.const_array() : Array4<Real const>();
    const Array4<Real const> massDiff =
        useDiff ? nodeMassDiff[mfi].const_array() : Array4<Real const>();

    const Array4<Real const> nd = nodeFab.const_array();
    const Array4<Real const> ad = advFab.const_array();
    const Array4<Real const> kap =
        useDiff ? ownDiff[s][mfi].const_array() : Array4<Real const>();
    const Array4<Real const> share =
        useDiff ? cellWork[mfi].const_array() : Array4<Real const>();
    FArrayBox exchangeFab;
    if (isExchanged) {
      exchangeFab.resize(box, 5, The_Async_Arena());
      interface_divergence<nP>(s, mfi, false, exchangeFab);
    }
    const Array4<Real const> cross =
        isExchanged ? exchangeFab.const_array() : Array4<Real const>();
    parallel_for_omp(box, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
      // CUDA cannot capture a variable first inside "if constexpr".
      amrex::ignore_unused(nd, pMid);
      const IntVect c1{ AMREX_D_DECL(i, j, k) };
      Real u0[3], u[3], gp[3], push[3];
      Real divM = ad(i, j, k, 3), heat = 0.0;
      for (int c = 0; c < 3; ++c) {
        u0[c] = a(i, j, k, iU_ + c);
        u[c] = y(i, j, k, iU_ + c);
      }
      // Pressure force and pressure work.
      for (int c = 0; c < 3; ++c) {
        gp[c] = 0.0;
        if constexpr (nP == 1) {
          gp[c] = corner_diff<0>(nd, i, j, k, 6, c, inv);
          heat += pMid(i, j, k) * corner_diff<0>(nd, i, j, k, 3 + c, c, inv);
        } else {
          for (int d = 0; d < nDim; ++d) {
            gp[c] += corner_diff<0>(nd, i, j, k, 6 + sym(c, d), d, inv);
            heat += pMid(i, j, k, sym(c, d)) *
                    corner_diff<0>(nd, i, j, k, 3 + c, d, inv);
          }
        }
        heat += u[c] * gp[c];
        push[c] = ad(i, j, k, c) + u[c] * divM + gp[c];
        // Kinetic energy flux of the old velocity.
        heat += 0.5 * u0[c] * (ad(i, j, k, 4 + c) + 0.5 * u0[c] * divM);
      }
      for (int d = 0; d < nDim; ++d)
        heat += corner_diff<0>(nd, i, j, k, d, d, inv);

      Real divAll = divM, work = out(i, j, k, iP_);
      if (useDiff) {
        const Real divD = ad(i, j, k, 11);
        divAll += divD;
        for (int c = 0; c < 3; ++c) {
          push[c] += ad(i, j, k, 8 + c) + u[c] * divD;
          heat += 0.5 * u0[c] * (ad(i, j, k, 12 + c) + 0.5 * u0[c] * divD);
        }
        work += share(i, j, k) * mean_pressure<nP>(a, i, j, k, iP_);
        for (int corner = 0; corner < nCorner; ++corner) {
          const IntVect node = corner_node(c1, corner);
          for (int d = 0; d < nDim; ++d) {
            const Real pair = inv[d] * inv[d] / (nTrans * nTrans);
            const Real rate = pair * massDiff(node, d);
            if (rate > 0.0) {
              // The neutral mass carries the mean momentum of its two cells.
              for (int m = 1; m < nTrans; ++m) {
                const IntVect c2 = c1 + side_cell(corner, d, m, false);
                const Real mass = -rate * (neutral(c2) - neutral(c1));
                divAll += mass;
                for (int c = 0; c < 3; ++c) {
                  push[c] += 0.5 * mass * (y(c2, iU_ + c) + u[c]);
                  heat += 0.25 * mass * a(c2, iU_ + c) * u0[c];
                }
              }
            }
            const Real kf = pair * kap(node, d);
            if (kf <= 0.0)
              continue;
            const Real visc = kf * visc_density(rs, node, kap(node, 3));
            for (int m = 0; m < nTrans; ++m) {
              const IntVect c2 = c1 + side_cell(corner, d, m, true);
              for (int c = 0; c < 3; ++c) {
                const Real v = y(c2, iU_ + c);
                push[c] -= visc * (v - u[c]);
                heat -= 0.5 * visc * (v * v - u[c] * u[c]);
              }
              heat -= 1.5 * kf *
                      (mean_pressure<nP>(y, c2) - mean_pressure<nP>(y, c1));
            }
          }
        }
      }

      if (cross) {
        divAll += cross(i, j, k, 0);
        for (int c = 0; c < 3; ++c)
          push[c] += cross(i, j, k, 1 + c);
        heat += cross(i, j, k, 4);
      }

      const Real rho0 = a(i, j, k, iR_), rho = y(i, j, k, iR_);
      const Real rho1 = rho0 - h * divAll;
      out(i, j, k, iR_) = rho1;
      const Real inv1 = (rho1 > 0.0) ? 1.0 / rho1 : 0.0;
      Real ke0 = 0.0;
      for (int c = 0; c < 3; ++c) {
        // Lorentz impulse per unit mass, from the solved midpoint velocity.
        const Real impulse =
            2.0 * (u[c] - u0[c]) + h * force(i, j, k, c) / rs(i, j, k);
        out(i, j, k, iU_ + c) =
            inv1 * (rho0 * u0[c] + rho * impulse - h * push[c]);
        ke0 += 0.5 * u0[c] * u0[c];
      }
      en(i, j, k) = rho0 * ke0 + 1.5 * mean_pressure<nP>(a, i, j, k, iP_) +
                    h * (work - heat);
    });
  }
  if (hasRegion) {
    // The kinetic energy flux among the fluid cells next to the PIC cells also
    // contains the velocity there.
    for (MFIter mfi(newState[s]); mfi.isValid(); ++mfi) {
      const Array4<Real const> a = state[s][0][mfi].const_array();
      const Array4<Real const> on = mask[mfi].const_array();
      const Array4<Real> out = newState[s][mfi].array();
      parallel_for_omp(mfi.validbox(), 3,
                       [=] AMREX_GPU_DEVICE(int i, int j, int k, int c)
                           noexcept {
                             if (on(i, j, k) == 0.0)
                               out(i, j, k, iU_ + c) = a(i, j, k, iU_ + c);
                           });
    }
  }
  newState[s].FillBoundary(iU_, 3, IntVect(1), geom.periodicity());

  for (MFIter mfi(newState[s]); mfi.isValid(); ++mfi) {
    const bool useDiff = isDiffusive && isBoxDiffusive[mfi];
    const Box& box = mfi.validbox();
    const Box gbox = amrex::grow(box, 1);
    const Array4<Real const> a = state[s][0][mfi].const_array();
    const Array4<Real const> y = midState[s][mfi].const_array();
    const Array4<Real const> rs = rhoStar[s][mfi].const_array();
    const Array4<Real> out = newState[s][mfi].array();
    const Array4<Real const> en = energy[mfi].const_array();
    FArrayBox cellFab(gbox, 3, The_Async_Arena());
    const Array4<Real> flux = cellFab.array();
    parallel_for_omp(gbox, 3,
                     [=] AMREX_GPU_DEVICE(int i, int j, int k, int c) noexcept {
                       flux(i, j, k, c) = rs(i, j, k) * y(i, j, k, iU_ + c) +
                                          a(i, j, k, iU_ + c) *
                                              (y(i, j, k, iR_) - rs(i, j, k));
                     });
    FArrayBox advFab(box, 8, The_Async_Arena());
    const Array4<Real> adv = advFab.array();
    const Array4<Real const> vel = newState[s][mfi].const_array();
    bulk_advect(box, cellFab.const_array(), vel, iU_, Array4<Real>(adv, 0, 3),
                Array4<Real>(adv, 3, 1), inv);
    if (useDiff) {
      const Box nodeBox = amrex::surroundingNodes(box);
      FArrayBox fluxFab(nodeBox, 3, The_Async_Arena());
      diffusive_flux(nodeBox, nodeMassDiff[mfi].const_array(), y, iR_,
                     fluxFab.array(), inv);
      node_advect(box, fluxFab.const_array(), vel, iU_, Array4<Real>(adv, 4, 3),
                  Array4<Real>(adv, 7, 1), inv);
    }
    FArrayBox neutralFab;
    if (useDiff) {
      neutralFab.resize(gbox, 1, The_Async_Arena());
      fill_neutral_density(s, mfi, neutralFab);
    }
    const Array4<Real const> neutral =
        useDiff ? neutralFab.const_array() : Array4<Real const>();
    const Array4<Real const> massDiff =
        useDiff ? nodeMassDiff[mfi].const_array() : Array4<Real const>();
    const Array4<Real const> ad = advFab.const_array();
    FArrayBox exchangeFab;
    if (isExchanged) {
      exchangeFab.resize(box, 5, The_Async_Arena());
      interface_divergence<nP>(s, mfi, true, exchangeFab);
    }
    const Array4<Real const> cross =
        isExchanged ? exchangeFab.const_array() : Array4<Real const>();
    parallel_for_omp(box, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
      Real heat = cross ? cross(i, j, k, 4) : Real(0.0), ke = 0.0;
      for (int c = 0; c < 3; ++c) {
        const Real v = out(i, j, k, iU_ + c);
        heat += 0.5 * v * (ad(i, j, k, c) + 0.5 * v * ad(i, j, k, 3));
        if (useDiff)
          heat += 0.5 * v * (ad(i, j, k, 4 + c) + 0.5 * v * ad(i, j, k, 7));
        ke += 0.5 * v * v;
      }
      if (useDiff) {
        const IntVect c1{ AMREX_D_DECL(i, j, k) };
        for (int corner = 0; corner < nCorner; ++corner) {
          const IntVect node = corner_node(c1, corner);
          for (int d = 0; d < nDim; ++d) {
            const Real rate =
                inv[d] * inv[d] / (nTrans * nTrans) * massDiff(node, d);
            if (rate <= 0.0)
              continue;
            for (int m = 1; m < nTrans; ++m) {
              const IntVect c2 = c1 + side_cell(corner, d, m, false);
              const Real mass = -rate * (neutral(c2) - neutral(c1));
              for (int c = 0; c < 3; ++c)
                heat += 0.25 * mass * vel(c2, iU_ + c) * vel(c1, iU_ + c);
            }
          }
        }
      }
      out(i, j, k, iP_) = en(i, j, k) - h * heat - out(i, j, k, iR_) * ke;
    });
  }
}

//==========================================================
void MomentFluid::force_dissipation(int nLayer) {
  ++nRetry;
  MultiFab flag(forced.boxArray(), forced.DistributionMap(), 1, 1);
  flag.setVal(0.0);
  for (int s = 0; s < n_species(); ++s) {
    const int nP = species[s].nP;
    for (MFIter mfi(flag); mfi.isValid(); ++mfi) {
      const Array4<Real const> a = state[s][0][mfi].const_array();
      const Array4<Real const> n = newState[s][mfi].const_array();
      const Array4<Real> f = flag[mfi].array();
      const Array4<Real const> on =
          hasRegion ? mask[mfi].const_array() : Array4<Real const>();
      parallel_for_omp(
          mfi.validbox(), [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
            if (on && on(i, j, k) == 0.0)
              return;
            const Real p0 = (nP < 6) ? mean_pressure<1>(a, i, j, k, iP_)
                                     : mean_pressure<6>(a, i, j, k, iP_);
            if (!(n(i, j, k, iR_) > 0.0 &&
                  n(i, j, k, iP_) >= floorRatio * 1.5 * p0))
              f(i, j, k) = 1.0;
          });
    }
  }
  for (int layer = 0; layer < nLayer; ++layer) {
    flag.FillBoundary(geom.periodicity());
    MultiFab old(flag.boxArray(), flag.DistributionMap(), 1, 1);
    MultiFab::Copy(old, flag, 0, 0, 1, 1);
    for (MFIter mfi(flag); mfi.isValid(); ++mfi) {
      const Array4<Real const> f0 = old[mfi].const_array();
      const Array4<Real> f = flag[mfi].array();
      parallel_for_omp(
          mfi.validbox(), [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
            const int kr = nDim > 2 ? 1 : 0;
            Real top = 0.0;
            for (int kk = -kr; kk <= kr; ++kk)
              for (int jj = -1; jj <= 1; ++jj)
                for (int ii = -1; ii <= 1; ++ii)
                  top = amrex::max(top, f0(i + ii, j + jj, k + kk));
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
  const GpuArray<bool, nDim3> active = isActive;
  int nSide = 0;
  for (int d = 0; d < nDim; ++d)
    nSide += active[d] ? 2 : 0;

  // Only a finite state with positive density can be repaired. The minimum of a
  // MultiFab may ignore NaN, so count the cells.
  Long nBad = 0;
  for (int s = 0; s < n_species(); ++s) {
    auto const& ma = newState[s].const_arrays();
    const bool useMask = hasRegion;
    auto const& mm = (useMask ? mask : newState[s]).const_arrays();
    nBad += ParReduce(
        TypeList<ReduceOpSum>{}, TypeList<Long>{}, newState[s], IntVect(0),
        [=] AMREX_GPU_DEVICE(int nb, int i, int j, int k)
            noexcept -> GpuTuple<Long> {
              if (useMask && mm[nb](i, j, k) == 0.0)
                return 0;
              constexpr Real big = std::numeric_limits<Real>::max();
              const Real rho = ma[nb](i, j, k, iR_);
              const Real e = ma[nb](i, j, k, iP_);
              return (rho > 0.0 && rho <= big && std::abs(e) <= big) ? 0 : 1;
            });
  }
  ParallelDescriptor::ReduceLongSum(nBad);
  if (nBad > 0 || nSide == 0) {
    reason = (nBad > 0)
                 ? "the density is not positive or the state is not finite"
                 : "the internal energy is too small";
    return false;
  }

  for (int s = 0; s < n_species(); ++s) {
    const int nP = species[s].nP;
    // Components: 0 energy above the floor, 1 is 1 in the cells that exchange
    // energy with all their neighbors, 2 the same for the next iteration.
    MultiFab excess(newState[s].boxArray(), newState[s].DistributionMap(), 3,
                    1);
    excess.setVal(0.0);
    // At most half of the difference to the neighbors leaves a cell.
    const Real rate = 0.5 / nSide;
    bool isDone = false;
    // The limit is on purpose: this moves energy by about 10 cells. If that is
    // not enough, the solution is wrong in a wide region.
    for (int iter = 0; iter < 400; ++iter) {
      auto const& mo = state[s][0].const_arrays();
      auto const& mn = newState[s].const_arrays();
      auto const& mx = excess.arrays();
      const bool useMask = hasRegion;
      auto const& mm = (useMask ? mask : excess).const_arrays();
      Long nShort = ParReduce(
          TypeList<ReduceOpSum>{}, TypeList<Long>{}, excess, IntVect(0),
          [=] AMREX_GPU_DEVICE(int nb, int i, int j, int k)
              noexcept -> GpuTuple<Long> {
                Array4<Real> const& x = mx[nb];
                if (useMask && mm[nb](i, j, k) == 0.0)
                  return 0;
                const Real p0 = (nP < 6)
                                    ? mean_pressure<1>(mo[nb], i, j, k, iP_)
                                    : mean_pressure<6>(mo[nb], i, j, k, iP_);
                const Real low = floorRatio * 1.5 * p0;
                x(i, j, k, 0) = mn[nb](i, j, k, iP_) - low;
                // A shortfall of the size of roundoff needs no repair.
                const bool isShort = x(i, j, k, 0) < -1e-9 * low;
                x(i, j, k, 1) = isShort ? Real(1.0) : x(i, j, k, 2);
                return isShort ? 1 : 0;
              });
      ParallelDescriptor::ReduceLongSum(nShort);
      isDone = nShort == 0;
      if (isDone)
        break;
      excess.FillBoundary(0, 2, IntVect(1), geom.periodicity());
      for (MFIter mfi(excess); mfi.isValid(); ++mfi) {
        const Array4<Real> n = newState[s][mfi].array();
        const Array4<Real> x = excess[mfi].array();
        const Array4<Real const> on =
            hasRegion ? mask[mfi].const_array() : Array4<Real const>();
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
                  if (on && on(c) * on(c2) == 0.0)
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
    if (!isDone) {
      reason = "the internal energy near a cell is too small";
      return false;
    }
  }
  return true;
}

//==========================================================
void MomentFluid::accept() {
  for (int s = 0; s < n_species(); ++s) {
    if (species[s].nP == 1)
      accept_species<1>(s);
    else if (species[s].nP == 2)
      accept_species<2>(s);
    else
      accept_species<6>(s);
  }
  isExchanged = false;
  clear_particle_cells();
}

template <int nP> void MomentFluid::accept_species(int s) {
  auto const& mNew = newState[s].arrays();
  auto const& mMid = midState[s].const_arrays();
  auto const& mOld = state[s][0].arrays();
  const bool useMask = hasRegion;
  auto const& mm = (useMask ? mask : midState[s]).const_arrays();
  Long nMix = ParReduce(
      TypeList<ReduceOpSum>{}, TypeList<Long>{}, newState[s], IntVect(0),
      [=] AMREX_GPU_DEVICE(int nb, int i, int j, int k)
          noexcept -> GpuTuple<Long> {
            Array4<Real> const& a = mOld[nb];
            Array4<Real const> const& y = mMid[nb];
            Array4<Real> const& n = mNew[nb];
            if (useMask && mm[nb](i, j, k) == 0.0)
              return 0;
            const Real pMean = n(i, j, k, iP_) / 1.5;
            for (int c = 0; c < iP_; ++c)
              a(i, j, k, c) = n(i, j, k, c);
            if constexpr (nP == 1) {
              a(i, j, k, iP_) = pMean;
              return 0;
            } else if constexpr (nP == 2) {
              // Same shape with the conservative energy. Both pressures are
              // positive for -3/2 < (p_par - p_perp)/p < 3.
              const Real old = 2.0 * y(i, j, k, iP_) - a(i, j, k, iP_);
              const Real skew = 2.0 * y(i, j, k, iP_ + 1) - a(i, j, k, iP_ + 1);
              const Real shape = (old > 0.0) ? skew / old : 0.0;
              const Real safe =
                  amrex::max(-1.5 * (1.0 - floorRatio),
                             amrex::min(shape, 3.0 * (1.0 - floorRatio)));
              a(i, j, k, iP_) = pMean;
              a(i, j, k, iP_ + 1) = pMean * safe;
              return (safe != shape || !(old > 0.0)) ? 1 : 0;
            } else {
              // Shape of the extrapolated tensor with the conservative trace.
              Real p[6];
              for (int c = 0; c < 6; ++c)
                p[c] = 2.0 * y(i, j, k, iP_ + c) - a(i, j, k, iP_ + c);
              const Real old = (p[0] + p[1] + p[2]) / 3.0;
              for (int c = 0; c < 6; ++c)
                p[c] = (old > 0.0) ? p[c] / old : ((c < 3) ? 1.0 : 0.0);
              const Real low = extreme_eigenvalue<false>(p);
              Real mix = 0.0;
              if (low < floorRatio)
                mix = (floorRatio - low) / (1.0 - low);
              for (int c = 0; c < 6; ++c)
                a(i, j, k, iP_ + c) =
                    pMean * ((1.0 - mix) * p[c] + ((c < 3) ? mix : 0.0));
              return (mix > 0.0 || !(old > 0.0)) ? 1 : 0;
            }
          });
  nMixed += nMix;
}

//==========================================================
// Relax the anisotropy of the six-moment species to the thresholds of the
// firehose and mirror instabilities, summed over these species. A common factor
// for their anisotropies keeps the mean pressures and thus the energy.
void MomentFluid::limit_anisotropy(const MultiFab& centerB) {
  if (!hasGyrotropic || param.limiterRate <= 0.0)
    return;

  // The slowest gyration sets the growth rate of the instabilities.
  Real qomMin = 0.0;
  Vector<int> list;
  for (int s = 0; s < n_species(); ++s) {
    const Real qom = std::abs(species[s].qom);
    if (qom > 0.0)
      qomMin = (qomMin > 0.0) ? std::min(qomMin, qom) : qom;
    if (species[s].nP == 2)
      list.push_back(s);
  }
  const Real rate = dt * param.limiterRate * qomMin;
  const int nList = static_cast<int>(list.size());

  MultiFab factor(centerB.boxArray(), centerB.DistributionMap(), 1, 0);
  for (MFIter mfi(factor); mfi.isValid(); ++mfi) {
    const Box& box = mfi.validbox();
    // Pressure and anisotropy of every six-moment species.
    FArrayBox allFab(box, 2 * nList, The_Async_Arena());
    const Array4<Real> all = allFab.array();
    for (int m = 0; m < nList; ++m) {
      const Array4<Real const> a = state[list[m]][0][mfi].const_array();
      parallel_for_omp(
          box, 2, [=] AMREX_GPU_DEVICE(int i, int j, int k, int c) noexcept {
            all(i, j, k, 2 * m + c) = a(i, j, k, iP_ + c);
          });
    }
    const Array4<Real const> cb = centerB[mfi].const_array();
    const Array4<Real> out = factor[mfi].array();
    parallel_for_omp(box, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
      const Real b2 = cb(i, j, k, 0) * cb(i, j, k, 0) +
                      cb(i, j, k, 1) * cb(i, j, k, 1) +
                      cb(i, j, k, 2) * cb(i, j, k, 2);
      const Real tension = b2 / fourPI;
      auto is_unstable = [&](Real scale) {
        Real fire = -tension, mirror = -0.5 * tension;
        for (int m = 0; m < nList; ++m) {
          const Real p = all(i, j, k, 2 * m);
          const Real skew = scale * all(i, j, k, 2 * m + 1);
          const Real par = p + 2.0 / 3.0 * skew, perp = p - skew / 3.0;
          fire += skew;
          if (par > 0.0) // no fluid in the PIC cells
            mirror += perp * (perp / par - 1.0);
        }
        return fire > 0.0 || mirror > 0.0;
      };
      out(i, j, k) = 1.0;
      if (!is_unstable(1.0))
        return;
      Real low = 0.0, high = 1.0;
      for (int iter = 0; iter < 40; ++iter) {
        const Real mid = 0.5 * (low + high);
        if (is_unstable(mid))
          high = mid;
        else
          low = mid;
      }
      out(i, j, k) =
          1.0 - (1.0 - low) * (1.0 - std::exp(-rate * std::sqrt(b2)));
    });
    for (int m = 0; m < nList; ++m) {
      const Array4<Real> a = state[list[m]][0][mfi].array();
      parallel_for_omp(box, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
        a(i, j, k, iP_ + 1) *= out(i, j, k);
      });
    }
  }
}

//==========================================================
Real MomentFluid::fill_node_moments(int s, const MultiFab& nodeB,
                                    MultiFab& nodeMoments, bool addBulk) {
  const int nP = species[s].nP;
  state[s][0].FillBoundary(geom.periodicity());
  if (nP == 2) {
    // begin_step() calculates both again.
    average_B(nodeB);
    calc_gyration(s);
  }
  nodeMoments.setVal(0.0);
  for (MFIter mfi(state[s][0]); mfi.isValid(); ++mfi) {
    const Box gbox = amrex::grow(mfi.validbox(), 1);
    const Box nodeBox = amrex::surroundingNodes(mfi.validbox());
    const Array4<Real const> a = state[s][0][mfi].const_array();
    const Array4<Real> out = nodeMoments[mfi].array();
    FArrayBox cellFab(gbox, 3, The_Async_Arena());
    const Array4<Real> mom = cellFab.array();
    parallel_for_omp(gbox, 3,
                     [=] AMREX_GPU_DEVICE(int i, int j, int k, int c) noexcept {
                       mom(i, j, k, c) = a(i, j, k, iR_) * a(i, j, k, iU_ + c);
                     });
    cells_to_nodes(nodeBox, a, iR_, out, iRho_, 1);
    cells_to_nodes(nodeBox, cellFab.const_array(), 0, out, iMx_, 3);
    if (nP == 6) {
      cells_to_nodes(nodeBox, a, iP_, out, iPxx_, 6);
    } else if (nP == 2) {
      // The same tensor that acts on the fluid.
      FArrayBox tensorFab(gbox, 6, The_Async_Arena());
      gyrotropic_tensor(a, cellB[mfi].const_array(), Array4<Real const>(),
                        gyration[s][mfi].const_array(), tensorFab);
      cells_to_nodes(nodeBox, tensorFab.const_array(), 0, out, iPxx_, 6);
    } else {
      for (int c = 0; c < 3; ++c)
        cells_to_nodes(nodeBox, a, iP_, out, iPxx_ + c, 1);
    }
    if (addBulk) {
      FArrayBox bulkFab(gbox, 6, The_Async_Arena());
      const Array4<Real> bulk = bulkFab.array();
      parallel_for_omp(gbox, [=] AMREX_GPU_DEVICE(int i, int j,
                                                  int k) noexcept {
        for (int c = 0; c < 3; ++c)
          for (int d = c; d < 3; ++d)
            bulk(i, j, k, sym(c, d)) = mom(i, j, k, c) * a(i, j, k, iU_ + d);
      });
      const Array4<Real const> b = bulkFab.const_array();
      parallel_for_omp(
          nodeBox, 6,
          [=] AMREX_GPU_DEVICE(int i, int j, int k, int c) noexcept {
            out(i, j, k, iPxx_ + c) += corner_mean<-1>(b, i, j, k, c);
          });
    }
  }
  nodeMoments.FillBoundary(geom.periodicity());

  auto const& ma = state[s][0].const_arrays();
  const Real sum = ParReduce(
      TypeList<ReduceOpSum>{}, TypeList<Real>{}, state[s][0], IntVect(0),
      [=] AMREX_GPU_DEVICE(int nb, int i, int j, int k)
          noexcept -> GpuTuple<Real> {
            Array4<Real const> const& a = ma[nb];
            const Real p = (nP < 6) ? mean_pressure<1>(a, i, j, k, iP_)
                                    : mean_pressure<6>(a, i, j, k, iP_);
            const Real u2 = a(i, j, k, iU_) * a(i, j, k, iU_) +
                            a(i, j, k, iU_ + 1) * a(i, j, k, iU_ + 1) +
                            a(i, j, k, iU_ + 2) * a(i, j, k, iU_ + 2);
            return 1.5 * p + 0.5 * a(i, j, k, iR_) * u2;
          });
  Real volume = 1.0;
  for (int d = 0; d < nDim; ++d)
    volume *= geom.CellSize(d);
  return sum * volume;
}

//==========================================================
void MomentFluid::fill_net_charge(MultiFab& centerCharge) {
  centerCharge.setVal(0.0);
  add_net_charge(centerCharge);
  centerCharge.FillBoundary(geom.periodicity());
}

//==========================================================
void MomentFluid::add_net_charge(MultiFab& centerCharge) const {
  for (int s = 0; s < n_species(); ++s)
    MultiFab::Saxpy(centerCharge, species[s].qom, state[s][0], iR_, 0, 1, 0);
}

//==========================================================
Real MomentFluid::sum_mass(int s) const {
  Real volume = 1.0;
  for (int d = 0; d < nDim; ++d)
    volume *= geom.CellSize(d);
  return state[s][0].sum(iR_, true) * volume;
}

//==========================================================
GpuArray<Real, 5> MomentFluid::total_moments(int s) const {
  const int nP = species[s].nP;
  auto const& ma = state[s][0].const_arrays();
  const auto sums = ParReduce(
      TypeList<ReduceOpSum, ReduceOpSum, ReduceOpSum, ReduceOpSum,
               ReduceOpSum>{},
      TypeList<Real, Real, Real, Real, Real>{}, state[s][0], IntVect(0),
      [=] AMREX_GPU_DEVICE(int nb, int i, int j, int k)
          noexcept -> GpuTuple<Real, Real, Real, Real, Real> {
            Array4<Real const> const& a = ma[nb];
            const Real rho = a(i, j, k, iR_);
            const Real u = a(i, j, k, iU_), v = a(i, j, k, iU_ + 1),
                       w = a(i, j, k, iU_ + 2);
            const Real p = (nP < 6) ? mean_pressure<1>(a, i, j, k, iP_)
                                    : mean_pressure<6>(a, i, j, k, iP_);
            return { rho, rho * u, rho * v, rho * w,
                     1.5 * p + 0.5 * rho * (u * u + v * v + w * w) };
          });
  Real volume = 1.0;
  for (int d = 0; d < nDim; ++d)
    volume *= geom.CellSize(d);
  GpuArray<Real, 5> total = { amrex::get<0>(sums), amrex::get<1>(sums),
                              amrex::get<2>(sums), amrex::get<3>(sums),
                              amrex::get<4>(sums) };
  for (auto& x : total)
    x *= volume;
  ParallelDescriptor::ReduceRealSum(total.data(), 5);
  return total;
}

//==========================================================
void MomentFluid::get_tensor_state(int s, const MultiFab& nodeB,
                                   MultiFab& stateMF) {
  const int nP = species[s].nP;
  state[s][0].FillBoundary(geom.periodicity());
  if (nP == 2) {
    // begin_step() calculates both again.
    average_B(nodeB);
    calc_gyration(s);
  }
  MultiFab::Copy(stateMF, state[s][0], iR_, 0, 4, 0);
  if (nP == 6) {
    MultiFab::Copy(stateMF, state[s][0], iP_, 4, 6, 0);
    return;
  }
  for (MFIter mfi(stateMF); mfi.isValid(); ++mfi) {
    const Box& box = mfi.validbox();
    const Array4<Real const> a = state[s][0][mfi].const_array();
    const Array4<Real> out = stateMF[mfi].array();
    if (nP == 2) {
      // The same tensor that acts on the fluid.
      FArrayBox tensorFab(box, 6, The_Async_Arena());
      gyrotropic_tensor(a, cellB[mfi].const_array(), Array4<Real const>(),
                        gyration[s][mfi].const_array(), tensorFab);
      const Array4<Real const> t = tensorFab.const_array();
      parallel_for_omp(box, 6,
                       [=] AMREX_GPU_DEVICE(int i, int j, int k, int c)
                           noexcept { out(i, j, k, 4 + c) = t(i, j, k, c); });
    } else {
      parallel_for_omp(
          box, 6, [=] AMREX_GPU_DEVICE(int i, int j, int k, int c) noexcept {
            out(i, j, k, 4 + c) = (c < 3) ? a(i, j, k, iP_) : 0.0;
          });
    }
  }
}

//==========================================================
Long MomentFluid::set_from_moments(int s, const MultiFab& nodeB,
                                   const MultiFab& momentMF) {
  const int nP = species[s].nP;
  average_B(nodeB);
  for (MFIter mfi(momentMF); mfi.isValid(); ++mfi) {
    const Array4<Real const> m = momentMF[mfi].const_array();
    const Array4<Real const> cb = cellB[mfi].const_array();
    const Array4<Real> a = state[s][0][mfi].array();
    parallel_for_omp(mfi.validbox(),
                     [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
                       state_from_moments(m, cb, a, i, j, k, nP);
                     });
  }
  isInitialized = true;

  auto const& ma = state[s][0].const_arrays();
  Long nBad = ParReduce(
      TypeList<ReduceOpSum>{}, TypeList<Long>{}, state[s][0], IntVect(0),
      [=] AMREX_GPU_DEVICE(int nb, int i, int j, int k)
          noexcept -> GpuTuple<Long> {
            const Real p = (nP < 6) ? mean_pressure<1>(ma[nb], i, j, k, iP_)
                                    : mean_pressure<6>(ma[nb], i, j, k, iP_);
            return (ma[nb](i, j, k, iR_) > 0.0 && p > 0.0) ? 0 : 1;
          });
  ParallelDescriptor::ReduceLongSum(nBad);
  return nBad;
}

//==========================================================
Real MomentFluid::sum_absolute_charge() const {
  Real sum = 0.0;
  for (int s = 0; s < n_species(); ++s)
    sum += std::abs(species[s].qom) * state[s][0].sum(iR_, true);
  ParallelDescriptor::ReduceRealSum(sum);
  return sum;
}

//==========================================================
// The cells of the PIC region and the distance from it.
void MomentFluid::define_region(const BoxArray& ba,
                                const DistributionMapping& dm) {
  // A crossing particle is traced back over up to three cells.
  constexpr int nGrow = 4;
  const Box domain = geom.Domain();
  distribute_FabArray(mask, ba, dm, 2, nGrow, false);
  // Replaced, not defined again; see define().
  isBoxNearRegion = LayoutData<int>(ba, dm);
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
      Real xyz[nDim];
      for (int d = 0; d < nDim; ++d) {
        const int n = domain.length(d);
        const int m = (cell[d] - domain.smallEnd(d)) % n;
        xyz[d] = geom.CellCenter(domain.smallEnd(d) + (m < 0 ? m + n : m), d);
      }
      inside(i, j, k) = picRegion.is_inside(xyz) ? 1 : 0;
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
  if (nPIC == 0 || nPIC == ba.numPts())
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
    const bool useMask = hasRegion;
    auto const& mm = (useMask ? mask : state[s][0]).const_arrays();
    nBad += ParReduce(
        TypeList<ReduceOpSum>{}, TypeList<Long>{}, state[s][0], IntVect(0),
        [=] AMREX_GPU_DEVICE(int nb, int i, int j, int k)
            noexcept -> GpuTuple<Long> {
              const bool isFluid = !useMask || mm[nb](i, j, k) > 0.0;
              return (isFluid == (ma[nb](i, j, k, iR_) > 0.0)) ? 0 : 1;
            });
  }
  ParallelDescriptor::ReduceLongSum(nBad);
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
    const Array4<Real const> m = momentMF[mfi].const_array();
    const Array4<Real const> cb = cellB[mfi].const_array();
    const Array4<Real const> on = mask[mfi].const_array();
    const Array4<Real> a = state[s][0][mfi].array();
    parallel_for_omp(mfi.validbox(),
                     [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
                       if (on(i, j, k) == 0.0)
                         state_from_moments(m, cb, a, i, j, k, nP);
                     });
  }
  // An empty cell, or one with a single particle, has no pressure. The state
  // only enters the stencils of the fluid cells next to it.
  constexpr Real tiny = 1e-10;
  for (MFIter mfi(momentMF); mfi.isValid(); ++mfi) {
    const Array4<Real const> on = mask[mfi].const_array();
    const Array4<Real> a = state[s][0][mfi].array();
    parallel_for_omp(
        mfi.validbox(), [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
          if (on(i, j, k) != 0.0)
            return;
          const Real p = (nP < 6) ? mean_pressure<1>(a, i, j, k, iP_)
                                  : mean_pressure<6>(a, i, j, k, iP_);
          if (a(i, j, k, iR_) > 0.0 && p > 0.0)
            return;
          if (!(a(i, j, k, iR_) > 0.0))
            for (int c = 0; c < iP_; ++c)
              a(i, j, k, c) = (c == iR_) ? tiny : 0.0;
          for (int c = 0; c < nP; ++c)
            a(i, j, k, iP_ + c) =
                (c == 0 || (nP == 6 && c < 3)) ? tiny * a(i, j, k, iR_) : 0.0;
        });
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
void MomentFluid::add_interface_diffusion() {
  constexpr Real upwind = 0.3; // 0 is centered, 1 is upwind
  const GpuArray<bool, nDim3> active = isActive;
  const InvDx inv = invDx;
  for (MFIter mfi(nodeMassDiff); mfi.isValid(); ++mfi) {
    if (!isBoxNearRegion[mfi])
      continue;
    const Array4<Real const> on = mask[mfi].const_array();
    const Box nodeBox = mfi.validbox();
    // Mean flow (3) and thermal speed, the largest of all species.
    FArrayBox speedFab(nodeBox, 4, The_Async_Arena());
    speedFab.setVal<RunOn::Device>(0.0);
    const Array4<Real> speed = speedFab.array();
    for (int s = 0; s < n_species(); ++s) {
      const int nP = species[s].nP;
      const Array4<Real const> a = state[s][0][mfi].const_array();
      parallel_for_omp(
          nodeBox, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
            const int km = nDim > 2 ? 1 : 0;
            Real rho = 0.0, p = 0.0, m[3] = { 0.0, 0.0, 0.0 };
            for (int kk = -2 * km; kk <= km; ++kk)
              for (int jj = -2; jj <= 1; ++jj)
                for (int ii = -2; ii <= 1; ++ii) {
                  const int i2 = i + ii, j2 = j + jj, k2 = k + kk;
                  const Real w = on(i2, j2, k2) * a(i2, j2, k2, iR_);
                  rho += w;
                  p += on(i2, j2, k2) *
                       ((nP < 6) ? mean_pressure<1>(a, i2, j2, k2, iP_)
                                 : mean_pressure<6>(a, i2, j2, k2, iP_));
                  for (int d = 0; d < 3; ++d)
                    m[d] += w * a(i2, j2, k2, iU_ + d);
                }
            if (rho > 0.0) {
              for (int d = 0; d < 3; ++d)
                speed(i, j, k, d) =
                    amrex::max(speed(i, j, k, d), std::abs(m[d] / rho));
              speed(i, j, k, 3) = amrex::max(
                  speed(i, j, k, 3), std::sqrt(amrex::max(p, Real(0.0)) / rho));
            }
          });
    }
    auto update = [&](FArrayBox& fab, Real thermal) {
      const Array4<Real> diff = fab.array();
      parallel_for_omp(
          nodeBox, 3,
          [=] AMREX_GPU_DEVICE(int i, int j, int k, int d) noexcept {
            const IntVect node{ AMREX_D_DECL(i, j, k) };
            Real layer = nLayer + 1;
            for (int corner = 0; corner < nCorner; ++corner)
              layer = amrex::min(layer, on(corner_node(node - 1, corner), 1));
            if (layer == 0.0)
              diff(i, j, k, d) = 0.0;
            else if (layer <= nLayer && active[d])
              diff(i, j, k, d) = amrex::max(
                  diff(i, j, k, d),
                  upwind * 0.5 / inv[d] *
                      (speed(i, j, k, d) + thermal * speed(i, j, k, 3)));
          });
    };
    update(nodeMassDiff[mfi], 1.0);
    for (int s = 0; s < n_species(); ++s)
      update(ownDiff[s][mfi], 0.0);
  }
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
                       const Real flux = rs(i, j, k) * y(i, j, k, iU_ + c) +
                                         a(i, j, k, iU_ + c) *
                                             (y(i, j, k, iR_) - rs(i, j, k));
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
    const Box gbox = amrex::grow(mfi.validbox(), 1);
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
    FArrayBox tensorFab;
    if (nP == 2) {
      tensorFab.resize(gbox, 6, The_Async_Arena());
      gyrotropic_tensor(endFab.const_array(), cellB[mfi].const_array(),
                        cellDB[mfi].const_array(),
                        gyration[s][mfi].const_array(), tensorFab);
    }
    const Array4<Real const> t =
        (nP == 2) ? tensorFab.const_array() : Array4<Real const>();
    parallel_for_omp(gbox, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
      out(i, j, k, 0) = a(i, j, k, iR_);
      for (int c = 0; c < 3; ++c)
        out(i, j, k, 1 + c) = end(i, j, k, iU_ + c);
      for (int c = 0; c < 6; ++c)
        out(i, j, k, 4 + c) = (nP == 6)   ? end(i, j, k, iP_ + c)
                              : (nP == 2) ? t(i, j, k, c)
                              : (c < 3)   ? end(i, j, k, iP_)
                                          : 0.0;
    });
  }
}

//==========================================================
// Divergence that candidate_species() has to add in the fluid cells next to the
// PIC cells: mass, momentum (3) and energy.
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
template <int nP>
void MomentFluid::interface_divergence(int s, const MFIter& mfi,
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
  if constexpr (nP == 2) {
    gyrotropic_tensor(y, cellB[mfi].const_array(), cellDB[mfi].const_array(),
                      gyration[s][mfi].const_array(), tensorFab);
  } else {
    const Array4<Real> t = tensorFab.array();
    parallel_for_omp(gbox, 6,
                     [=] AMREX_GPU_DEVICE(int i, int j, int k, int c) noexcept {
                       if constexpr (nP == 6)
                         t(i, j, k, c) = y(i, j, k, iP_ + c);
                       else
                         t(i, j, k, c) = (c < 3) ? y(i, j, k, iP_) : 0.0;
                     });
  }
  const Array4<Real const> press = tensorFab.const_array();

  parallel_for_omp(box, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
    for (int c = 0; c < 5; ++c)
      out(i, j, k, c) = 0.0;
    if (on(i, j, k, 1) != 1.0)
      return;
    if (!useNewVelocity)
      for (int c = 0; c < 4; ++c)
        out(i, j, k, 1 + c) = -invDt * in(i, j, k, c);

    const IntVect c1{ AMREX_D_DECL(i, j, k) };
    auto mass_flux = [&](IntVect const& c, int d) {
      return rs(c) * y(c, iU_ + d) + a(c, iU_ + d) * (y(c, iR_) - rs(c));
    };
    // Mean flux f along d between the cell and those on the opposite side:
    // momentum and energy. withExtra adds the change of the mass flux.
    auto pair_flux = [&](IntVect const& c, int corner, int d, Real massExtra,
                         Real f[4]) {
      for (int n = 0; n < 4; ++n)
        f[n] = 0.0;
      for (int m = 0; m < nTrans; ++m) {
        const IntVect r = c + side_cell(corner, d, m, true);
        const Real mass = 0.5 * (mass_flux(c, d) + mass_flux(r, d)) + massExtra;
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

//==========================================================
void MomentFluid::report(const std::string& prefix) {
  ParallelDescriptor::ReduceLongSum(nMixed);
  Print() << prefix << "moment fluid: largest dissipation switch "
          << std::setprecision(3) << maxSwitch << ", retries " << nRetry
          << ", energy repairs " << nBorrow << ", isotropized cells " << nMixed
          << ", change in the last pass " << maxPassChange << std::endl;
  if (maxPassChange > 1e-3)
    Print() << prefix
            << "moment fluid: warning: the passes did not converge. Increase "
               "nPass in #MOMENTFLUID or reduce the time step.\n";
  nRetry = nBorrow = nMixed = 0;
  maxSwitch = maxPassChange = 0.0;
}
