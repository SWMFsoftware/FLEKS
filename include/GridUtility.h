#ifndef _GRIDUTILITY_H_
#define _GRIDUTILITY_H_

#include <algorithm>
#include <limits>
#include <string>
#include <vector>

#include <AMReX_DistributionMapping.H>
#include <AMReX_FabArray.H>
#include <AMReX_FillPatchUtil.H>
#include <AMReX_MultiFab.H>
#include <AMReX_MultiFabUtil.H>
#include <AMReX_ParticleInterpolators.H>
#include <AMReX_PhysBCFunct.H>

#include "Bit.h"
#include "Constants.h"
#include "GridInfo.h"
#include "UInterp.h"
#include "Utility.h"

void curl_center_to_node(const amrex::MultiFab& centerMF,
                         amrex::MultiFab& nodeMF, const amrex::Real* invDx);

void curl_node_to_center(const amrex::MultiFab& nodeMF,
                         amrex::MultiFab& centerMF, const amrex::Real* invDx);

void lap_node_to_node(const amrex::MultiFab& srcMF, amrex::MultiFab& dstMF,
                      const amrex::DistributionMapping& dm,
                      const amrex::Geometry& gm,
                      amrex::MultiFab* scratchCenterMF = nullptr);

void grad_node_to_center(const amrex::MultiFab& nodeMF,
                         amrex::MultiFab& centerMF, const amrex::Real* invDx);

void grad_center_to_node(const amrex::MultiFab& centerMF,
                         amrex::MultiFab& nodeMF, const amrex::Real* invDx);

// Divergence of a cell-centered 6-component symmetric tensor
// (xx, yy, zz, xy, xz, yz) onto grid nodes using the compact staggered stencil
// of grad_center_to_node().
void div_sym_tensor_center_to_node(const amrex::MultiFab& centerTensorMF,
                                   amrex::MultiFab& nodeVecMF,
                                   const amrex::Real* invDx);

void jacobian_center_to_node(const amrex::MultiFab& centerVecMF,
                             amrex::MultiFab& nodeJacMF,
                             const amrex::Real* invDx);

void div_center_to_node(const amrex::MultiFab& centerMF,
                        amrex::MultiFab& nodeMF, const amrex::Real* invDx);

void div_node_to_center(const amrex::MultiFab& nodeMF,
                        amrex::MultiFab& centerMF, const amrex::Real* invDx);

void div_center_to_center(const amrex::MultiFab& srcMF, amrex::MultiFab& dstMF,
                          const amrex::Real* invDx);

// Cell-centered 7-point (5-point in 2D) Laplacian on a cell-centered field.
void lap_center_to_center(const amrex::MultiFab& centerMF,
                          amrex::MultiFab& centerMFout,
                          const amrex::Real* invDx);

void average_center_to_node(const amrex::MultiFab& centerMF,
                            amrex::MultiFab& nodeMF);

void average_node_to_center(const amrex::MultiFab& nodeMF,
                            amrex::MultiFab& centerMF);

void print_MultiFab(const amrex::iMultiFab& data, const std::string& tag,
                    int nshift = 0);

void print_MultiFab(const amrex::MultiFab& data, const std::string& tag,
                    const int iVarStart, const int iVarEnd, int nshift = 0);

void print_MultiFab(const amrex::MultiFab& data, const std::string& tag,
                    amrex::Geometry& gm, int nshift = 0);

inline int get_local_node_or_cell_number(const amrex::MultiFab& MF) {
  int nTotal = 0;
  if (!MF.empty())
    for (amrex::MFIter mfi(MF); mfi.isValid(); ++mfi) {
      nTotal += mfi.validbox().numPts();
    }
  return nTotal;
}

/**
 * @brief Finds the node index and shift for a given position.
 *
 * This function calculates the node index (`loIdx`) and the shift (`dShift`)
 * for a given position (`xyz`) based on the provided problem lower bounds
 * (`plo`) and inverse cell size (`invDx`).
 *
 * @param xyz The position vector.
 * @param plo The problem lower bounds.
 * @param invDx The inverse cell size.
 * @param loIdx The calculated node index.
 * @param dShift The calculated shift.
 */
namespace amrex::ParticleInterpolator {

namespace detail {
template <typename P>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE amrex::Real get_particle_pos(
    const P& p, int dim) {
  if constexpr (std::is_same_v<std::decay_t<P>, amrex::RealVect>) {
    return p[dim];
  } else {
    return p.pos(dim);
  }
}
} // namespace detail

/**
 * \brief A class that implements linear (CIC/trilinear) node-centered
 * particle/mesh interpolation.
 *
 * Stencil width is 2. The lower node index is floor((pos - plo) * invDx),
 * and weights are (1 - dShift, dShift) along each dimension.
 */
struct NodeLinear : public Base<NodeLinear, amrex::Real> {
  static constexpr int stencil_width = 2;

  static constexpr int nx = (AMREX_SPACEDIM >= 1) ? stencil_width - 1 : 0;
  static constexpr int ny = (AMREX_SPACEDIM >= 2) ? stencil_width - 1 : 0;
  static constexpr int nz = (AMREX_SPACEDIM >= 3) ? stencil_width - 1 : 0;

  amrex::Real weights[3 * stencil_width];

  template <typename P>
  AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE NodeLinear(
      const P& p, amrex::GpuArray<amrex::Real, AMREX_SPACEDIM> const& plo,
      amrex::GpuArray<amrex::Real, AMREX_SPACEDIM> const& dxi) {
    w = &weights[0];
    for (int i = 0; i < AMREX_SPACEDIM; ++i) {
      amrex::Real pos = detail::get_particle_pos(p, i);
      amrex::Real l = (pos - plo[i]) * dxi[i];
      index[i] = static_cast<int>(amrex::Math::floor(l));
      amrex::Real lint = l - index[i];
      w[stencil_width * i + 0] = 1.0 - lint;
      w[stencil_width * i + 1] = lint;
    }
    for (int i = AMREX_SPACEDIM; i < 3; ++i) {
      index[i] = 0;
      w[stencil_width * i + 0] = 1.0;
      w[stencil_width * i + 1] = 0.0;
    }
  }

  template <typename P>
  AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE NodeLinear(const P& p,
                                                      const amrex::Real* plo,
                                                      const amrex::Real* dxi) {
    w = &weights[0];
    for (int i = 0; i < AMREX_SPACEDIM; ++i) {
      amrex::Real pos = detail::get_particle_pos(p, i);
      amrex::Real l = (pos - plo[i]) * dxi[i];
      index[i] = static_cast<int>(amrex::Math::floor(l));
      amrex::Real lint = l - index[i];
      w[stencil_width * i + 0] = 1.0 - lint;
      w[stencil_width * i + 1] = lint;
    }
    for (int i = AMREX_SPACEDIM; i < 3; ++i) {
      index[i] = 0;
      w[stencil_width * i + 0] = 1.0;
      w[stencil_width * i + 1] = 0.0;
    }
  }
};

/**
 * \brief A class that implements linear (CIC/trilinear) cell-centered
 * particle/mesh interpolation supporting both Particle types and RealVect.
 */
struct CellLinear : public Base<CellLinear, amrex::Real> {
  static constexpr int stencil_width = 2;

  static constexpr int nx = (AMREX_SPACEDIM >= 1) ? stencil_width - 1 : 0;
  static constexpr int ny = (AMREX_SPACEDIM >= 2) ? stencil_width - 1 : 0;
  static constexpr int nz = (AMREX_SPACEDIM >= 3) ? stencil_width - 1 : 0;

  amrex::Real weights[3 * stencil_width];

  template <typename P>
  AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE CellLinear(
      const P& p, amrex::GpuArray<amrex::Real, AMREX_SPACEDIM> const& plo,
      amrex::GpuArray<amrex::Real, AMREX_SPACEDIM> const& dxi) {
    w = &weights[0];
    for (int i = 0; i < AMREX_SPACEDIM; ++i) {
      amrex::Real pos = detail::get_particle_pos(p, i);
      amrex::Real l = (pos - plo[i]) * dxi[i] + 0.5;
      index[i] = static_cast<int>(amrex::Math::floor(l)) - 1;
      amrex::Real lint = l - (index[i] + 1);
      w[stencil_width * i + 0] = 1.0 - lint;
      w[stencil_width * i + 1] = lint;
    }
    for (int i = AMREX_SPACEDIM; i < 3; ++i) {
      index[i] = 0;
      w[stencil_width * i + 0] = 1.0;
      w[stencil_width * i + 1] = 0.0;
    }
  }

  template <typename P>
  AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE CellLinear(const P& p,
                                                      const amrex::Real* plo,
                                                      const amrex::Real* dxi) {
    w = &weights[0];
    for (int i = 0; i < AMREX_SPACEDIM; ++i) {
      amrex::Real pos = detail::get_particle_pos(p, i);
      amrex::Real l = (pos - plo[i]) * dxi[i] + 0.5;
      index[i] = static_cast<int>(amrex::Math::floor(l)) - 1;
      amrex::Real lint = l - (index[i] + 1);
      w[stencil_width * i + 0] = 1.0 - lint;
      w[stencil_width * i + 1] = lint;
    }
    for (int i = AMREX_SPACEDIM; i < 3; ++i) {
      index[i] = 0;
      w[stencil_width * i + 0] = 1.0;
      w[stencil_width * i + 1] = 0.0;
    }
  }
};

} // namespace amrex::ParticleInterpolator

// A list of boxes that a kernel can query. The boxes are in device memory in
// a GPU build (see BoxListStorage); contains() is a linear search, so use it
// for short lists such as the (simplified) active region.
struct BoxListView {
  const amrex::Box* boxes = nullptr;
  int n = 0;

  AMREX_GPU_HOST_DEVICE bool contains(const amrex::IntVect& iv) const {
    for (int i = 0; i < n; ++i) {
      if (boxes[i].contains(iv))
        return true;
    }
    return false;
  }
};

// Device copy of the boxes of a BoxArray for BoxListView. The memory is
// released only after the kernels that use it have finished.
class BoxListStorage {
public:
  explicit BoxListStorage(const amrex::BoxArray& ba)
      : boxes(ba.boxList().data().data(), ba.size()), n(ba.size()) {}

  BoxListView view() const { return BoxListView{ boxes.data(), n }; }

private:
  amrex::Gpu::AsyncArray<amrex::Box> boxes;
  int n;
};

AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void find_node_index(
    const amrex::RealVect& xyz, const amrex::Real* const plo,
    const amrex::Real* const invDx, amrex::IntVect& loIdx,
    amrex::RealVect& dShift) {
  for (int i = 0; i < nDim; ++i) {
    dShift[i] = (xyz[i] - plo[i]) * invDx[i];
    loIdx[i] = fastfloor(dShift[i]);
    dShift[i] = dShift[i] - loIdx[i];
  }
}

AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void find_cell_index(
    const amrex::RealVect& xyz, const amrex::Real* const plo,
    const amrex::Real* const invDx, amrex::IntVect& loIdx,
    amrex::RealVect& dShift) {
  for (int i = 0; i < nDim; ++i) {
    // plo is the corner location => -0.5
    dShift[i] = (xyz[i] - plo[i]) * invDx[i] - 0.5;
    loIdx[i] = fastfloor(dShift[i]);
    dShift[i] = dShift[i] - loIdx[i];
  }
}

AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void find_cell_index_exp(
    const amrex::RealVect& xyz, const amrex::Real* const plo,
    const amrex::Real* const invDx, amrex::IntVect& loIdx,
    amrex::RealVect& dShift) {
  find_node_index(xyz, plo, invDx, loIdx, dShift);
}

AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void find_node_interpolation(
    const amrex::RealVect& xyz, const amrex::Real* const plo,
    const amrex::Real* const invDx, amrex::IntVect& loIdx,
    amrex::RealVect& dShift, amrex::Real (&coef)[2][2][2]) {
  amrex::ParticleInterpolator::NodeLinear interp(xyz, plo, invDx);
  loIdx = amrex::IntVect(
      AMREX_D_DECL(interp.index[0], interp.index[1], interp.index[2]));
  dShift = amrex::RealVect(AMREX_D_DECL(interp.w[1], interp.w[3], interp.w[5]));
  linear_interpolation_coef(dShift, coef);
}

AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void find_cell_interpolation(
    const amrex::RealVect& xyz, const amrex::Real* const plo,
    const amrex::Real* const invDx, amrex::IntVect& loIdx,
    amrex::RealVect& dShift, amrex::Real (&coef)[2][2][2]) {
  amrex::ParticleInterpolator::CellLinear interp(xyz, plo, invDx);
  loIdx = amrex::IntVect(
      AMREX_D_DECL(interp.index[0], interp.index[1], interp.index[2]));
  dShift = amrex::RealVect(AMREX_D_DECL(interp.w[1], interp.w[3], interp.w[5]));
  linear_interpolation_coef(dShift, coef);
}

/**
 * Gather @c NField vector fields that share one set of interpolation weights.
 *
 * All fields must be defined on the same index space (they are in every
 * current use: B and E of one grid level, or B and the co-moving background
 * velocity), so that the stencil cell index and the interpolation weight are
 * evaluated once per stencil cell instead of once per stencil cell per field.
 * That is exactly the work a sequence of @c interpolate_vector_field calls
 * would duplicate. The accumulation order per component is unchanged, so the
 * result is bit-identical to gathering the fields one by one.
 *
 * @param fields Fields to gather, each with at least @c nDim3 components.
 * @param loIdx  Lower corner of the interpolation stencil.
 * @param coef   Trilinear interpolation weights.
 * @param lo     First stencil offset @c coef is indexed with.
 * @param hi     Last stencil offset @c coef is indexed with.
 * @param values One output vector per field; overwritten, not accumulated into.
 */
template <int NCoef, int NField>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void interpolate_vector_fields(
    const amrex::Array4<const amrex::Real> (&fields)[NField],
    const amrex::IntVect& loIdx, const amrex::Real (&coef)[NCoef][NCoef][NCoef],
    const amrex::Dim3& lo, const amrex::Dim3& hi,
    amrex::Real* (&values)[NField]) {
  if (NCoef == 2 && lo.x == 0 && hi.x == 1) {
    const int i0 = loIdx[ix_];
    const int j0 = loIdx[iy_];
#if (AMREX_SPACEDIM > 2)
    const int k0 = loIdx[iz_];
#else
    constexpr int k0 = 0;
#endif
    for (int iField = 0; iField < NField; ++iField) {
      const amrex::Array4<const amrex::Real>& field = fields[iField];
      amrex::Real* AMREX_RESTRICT value = values[iField];
      for (int iDim = 0; iDim < nDim3; ++iDim) {
        amrex::Real acc = 0.0;
        for (int k = lo.z; k <= hi.z; ++k) {
          for (int j = lo.y; j <= hi.y; ++j) {
            const amrex::Real* AMREX_RESTRICT p =
                field.ptr(i0, j0 + j, k0 + k, iDim);
            acc += p[0] * coef[0][j][k] + p[1] * coef[1][j][k];
          }
        }
        value[iDim] = acc;
      }
    }
  } else {
    for (int iField = 0; iField < NField; ++iField)
      for (int iDim = 0; iDim < nDim3; ++iDim)
        values[iField][iDim] = 0.0;

    for (int k = lo.z; k <= hi.z; ++k)
      for (int j = lo.y; j <= hi.y; ++j)
        for (int i = lo.x; i <= hi.x; ++i) {
          const amrex::IntVect ijk = { AMREX_D_DECL(
              loIdx[ix_] + i, loIdx[iy_] + j, loIdx[iz_] + k) };
          const amrex::Real c = coef[i][j][k];
          for (int iField = 0; iField < NField; ++iField) {
            const amrex::Array4<const amrex::Real>& field = fields[iField];
            amrex::Real* AMREX_RESTRICT value = values[iField];
            for (int iDim = 0; iDim < nDim3; ++iDim)
              value[iDim] += field(ijk, iDim) * c;
          }
        }
  }
}

/**
 * Gather a single vector field. Thin wrapper over @c interpolate_vector_fields.
 */
template <int NCoef>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void interpolate_vector_field(
    const amrex::Array4<const amrex::Real>& field, const amrex::IntVect& loIdx,
    const amrex::Real (&coef)[NCoef][NCoef][NCoef], const amrex::Dim3& lo,
    const amrex::Dim3& hi, amrex::Real (&value)[nDim3]) {
  const amrex::Array4<const amrex::Real> fields[1] = { field };
  amrex::Real* values[1] = { value };
  interpolate_vector_fields(fields, loIdx, coef, lo, hi, values);
}

template <int NCoef>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void deposit_vector_field(
    const amrex::Array4<amrex::Real>& field, const amrex::IntVect& loIdx,
    const amrex::Real (&coef)[NCoef][NCoef][NCoef], const amrex::Dim3& lo,
    const amrex::Dim3& hi, const amrex::Real* AMREX_RESTRICT value, int nComp) {
  if (NCoef == 2 && lo.x == 0 && hi.x == 1) {
    const int i0 = loIdx[ix_];
    const int j0 = loIdx[iy_];
#if (AMREX_SPACEDIM > 2)
    const int k0 = loIdx[iz_];
#else
    constexpr int k0 = 0;
#endif
    for (int iDim = 0; iDim < nComp; ++iDim) {
      const amrex::Real v = value[iDim];
      for (int k = lo.z; k <= hi.z; ++k) {
        for (int j = lo.y; j <= hi.y; ++j) {
          amrex::Real* AMREX_RESTRICT p = field.ptr(i0, j0 + j, k0 + k, iDim);
          p[0] += coef[0][j][k] * v;
          p[1] += coef[1][j][k] * v;
        }
      }
    }
  } else {
    for (int k = lo.z; k <= hi.z; ++k)
      for (int j = lo.y; j <= hi.y; ++j)
        for (int i = lo.x; i <= hi.x; ++i) {
          const amrex::IntVect ijk = { AMREX_D_DECL(
              loIdx[ix_] + i, loIdx[iy_] + j, loIdx[iz_] + k) };
          for (int iDim = 0; iDim < nComp; ++iDim)
            field(ijk, iDim) += coef[i][j][k] * value[iDim];
        }
  }
}

// skipNearRefinement = false (single-solve div(E) correction) keeps the
// particles next to a resolution change in the correction; the other
// exclusions stay.
inline bool skip_particle_for_dive_cleaning(
    const amrex::RealVect& xyz, const amrex::Geometry& Geom, int iLev,
    const amrex::Array4<int const>& status, bool skipLevEdge0 = false,
    bool skipNearRefinement = true) {

  amrex::IntVect iv;
  amrex::RealVect rv;
  find_cell_index_exp(xyz, Geom.ProbLo(), Geom.InvCellSize(), iv, rv);

  const int st = status(iv);
  if (bit::is_refined(st) || bit::is_lev_boundary(st)) {
    return true;
  }
  if (skipLevEdge0 && iLev == 0 && bit::is_lev_edge(st)) {
    return true;
  }

  // Keep a symmetric 0.25*dx margin on both sides of interior coarse-fine
  // interfaces so div(E) shifts cannot step across the interface while
  // matching the mass-matrix assembly in sum_to_center_amr().
  const bool checkCoarseSide =
      skipNearRefinement && bit::is_refined_neighbour(st);
  const bool checkFineSide =
      skipNearRefinement && !skipLevEdge0 && (iLev > 0) && bit::is_lev_edge(st);
  if (checkCoarseSide || checkFineSide) {
    constexpr amrex::Real fac = 0.25;
    const bool loX = (rv[0] <= fac);
    const bool hiX = (rv[0] >= (1.0 - fac));
#if (AMREX_SPACEDIM > 1)
    const bool loY = (rv[1] <= fac);
    const bool hiY = (rv[1] >= (1.0 - fac));
#else
    constexpr bool loY = false;
    constexpr bool hiY = false;
#endif
#if (AMREX_SPACEDIM > 2)
    const bool loZ = (rv[2] <= fac);
    const bool hiZ = (rv[2] >= (1.0 - fac));
#else
    constexpr bool loZ = false;
    constexpr bool hiZ = false;
#endif
    if (loX || hiX || loY || hiY || loZ || hiZ) {
      const int i = iv[0];
#if (AMREX_SPACEDIM > 1)
      const int j = iv[1];
#else
      constexpr int j = 0;
#endif
#if (AMREX_SPACEDIM > 2)
      const int k = iv[2];
#else
      constexpr int k = 0;
#endif
      const int diMin = loX ? -1 : 0, diMax = hiX ? 1 : 0;
      const int djMin = loY ? -1 : 0, djMax = hiY ? 1 : 0;
      const int dkMin = loZ ? -1 : 0, dkMax = hiZ ? 1 : 0;
      for (int dk = dkMin; dk <= dkMax; ++dk) {
        for (int dj = djMin; dj <= djMax; ++dj) {
          for (int di = diMin; di <= diMax; ++di) {
            if (di == 0 && dj == 0 && dk == 0)
              continue;
            const int neiSt = status(i + di, j + dj, k + dk);
            if ((checkCoarseSide && bit::is_refined(neiSt)) ||
                (checkFineSide && bit::is_lev_boundary(neiSt) &&
                 !bit::is_domain_boundary(neiSt))) {
              return true;
            }
          }
        }
      }
    }
  }

  return false;
}

inline amrex::Real get_value_at_loc(const amrex::MultiFab& mf,
                                    const amrex::MFIter& mfi,
                                    const amrex::Geometry& gm,
                                    const amrex::RealVect xyz, const int iVar) {
  amrex::IntVect loIdx;
  amrex::RealVect dx;
  find_node_index(xyz, gm.ProbLo(), gm.InvCellSize(), loIdx, dx);

  amrex::Real interpX[2] = { dx[0], 1 - dx[0] };
  amrex::Real interpY[2] = { dx[1], 1 - dx[1] };
  amrex::Real interpZ[2] = { nDim > 2 ? dx[2] : 0, nDim > 2 ? 1 - dx[2] : 1 };

  const auto& arr = mf.array(mfi);

  amrex::Real c000 =
      arr(loIdx[ix_], loIdx[iy_], nDim > 2 ? loIdx[iz_] : 0, iVar);
  amrex::Real c100 =
      arr(loIdx[ix_] + 1, loIdx[iy_], nDim > 2 ? loIdx[iz_] : 0, iVar);
  amrex::Real c010 =
      arr(loIdx[ix_], loIdx[iy_] + 1, nDim > 2 ? loIdx[iz_] : 0, iVar);
  amrex::Real c110 =
      arr(loIdx[ix_] + 1, loIdx[iy_] + 1, nDim > 2 ? loIdx[iz_] : 0, iVar);
  amrex::Real c001 =
      nDim > 2 ? arr(loIdx[ix_], loIdx[iy_], loIdx[iz_] + 1, iVar) : 0;
  amrex::Real c101 =
      nDim > 2 ? arr(loIdx[ix_] + 1, loIdx[iy_], loIdx[iz_] + 1, iVar) : 0;
  amrex::Real c011 =
      nDim > 2 ? arr(loIdx[ix_], loIdx[iy_] + 1, loIdx[iz_] + 1, iVar) : 0;
  amrex::Real c111 =
      nDim > 2 ? arr(loIdx[ix_] + 1, loIdx[iy_] + 1, loIdx[iz_] + 1, iVar) : 0;

  // Interpolate along x-axis
  amrex::Real c00 = c000 * interpX[1] + c100 * interpX[0];
  amrex::Real c01 = c010 * interpX[1] + c110 * interpX[0];
  amrex::Real c10 = c001 * interpX[1] + c101 * interpX[0];
  amrex::Real c11 = c011 * interpX[1] + c111 * interpX[0];

  // Interpolate along y-axis
  amrex::Real c0 = c00 * interpY[1] + c01 * interpY[0];
  amrex::Real c1 = c10 * interpY[1] + c11 * interpY[0];

  // Interpolate along z-axis
  return c0 * interpZ[1] + c1 * interpZ[0];
}

inline amrex::Real get_value_at_loc(const amrex::MultiFab& mf,
                                    const amrex::Geometry& gm,
                                    const amrex::RealVect xyz, const int iVar) {
  auto idx = gm.CellIndex(xyz.begin());

  for (amrex::MFIter mfi(mf); mfi.isValid(); ++mfi) {
    // Cell box
    const amrex::Box& bx =
        amrex::convert(mfi.validbox(), { AMREX_D_DECL(0, 0, 0) });
    if (bx.contains(idx))
      return get_value_at_loc(mf, mfi, gm, xyz, iVar);
  }

  amrex::AllPrint() << "xyz = " << xyz << std::endl;

  amrex::Abort("Error: can not find this point!");
  return -1; // To suppress compiler warnings.
}

inline amrex::Real get_decay_at_loc(const amrex::MultiFab& mf,
                                    const amrex::MFIter& mfi,
                                    const amrex::Geometry& gm,
                                    const amrex::RealVect xyz, const int iVar,
                                    const amrex::Real dt) {
  amrex::IntVect loIdx;
  amrex::RealVect dx;
  find_node_index(xyz, gm.ProbLo(), gm.InvCellSize(), loIdx, dx);

  amrex::Real interpX[2] = { dx[0], 1 - dx[0] };
  amrex::Real interpY[2] = { dx[1], 1 - dx[1] };
  amrex::Real interpZ[2] = { nDim > 2 ? dx[2] : 0, nDim > 2 ? 1 - dx[2] : 1 };

  const auto& arr = mf.array(mfi);

  auto decay = [dt](amrex::Real nu) {
    return (nu > 0.0) ? std::exp(-nu * dt) : 1.0;
  };

  amrex::Real c000 =
      decay(arr(loIdx[ix_], loIdx[iy_], nDim > 2 ? loIdx[iz_] : 0, iVar));
  amrex::Real c100 =
      decay(arr(loIdx[ix_] + 1, loIdx[iy_], nDim > 2 ? loIdx[iz_] : 0, iVar));
  amrex::Real c010 =
      decay(arr(loIdx[ix_], loIdx[iy_] + 1, nDim > 2 ? loIdx[iz_] : 0, iVar));
  amrex::Real c110 = decay(
      arr(loIdx[ix_] + 1, loIdx[iy_] + 1, nDim > 2 ? loIdx[iz_] : 0, iVar));
  amrex::Real c001 =
      nDim > 2 ? decay(arr(loIdx[ix_], loIdx[iy_], loIdx[iz_] + 1, iVar)) : 1.0;
  amrex::Real c101 =
      nDim > 2 ? decay(arr(loIdx[ix_] + 1, loIdx[iy_], loIdx[iz_] + 1, iVar))
               : 1.0;
  amrex::Real c011 =
      nDim > 2 ? decay(arr(loIdx[ix_], loIdx[iy_] + 1, loIdx[iz_] + 1, iVar))
               : 1.0;
  amrex::Real c111 =
      nDim > 2
          ? decay(arr(loIdx[ix_] + 1, loIdx[iy_] + 1, loIdx[iz_] + 1, iVar))
          : 1.0;

  // Interpolate along x-axis
  amrex::Real c00 = c000 * interpX[1] + c100 * interpX[0];
  amrex::Real c01 = c010 * interpX[1] + c110 * interpX[0];
  amrex::Real c10 = c001 * interpX[1] + c101 * interpX[0];
  amrex::Real c11 = c011 * interpX[1] + c111 * interpX[0];

  // Interpolate along y-axis
  amrex::Real c0 = c00 * interpY[1] + c01 * interpY[0];
  amrex::Real c1 = c10 * interpY[1] + c11 * interpY[0];

  // Interpolate along z-axis
  return c0 * interpZ[1] + c1 * interpZ[0];
}

inline void add_to_mf(const amrex::Real& val, amrex::MultiFab& mf,
                      const amrex::MFIter& mfi, const amrex::Geometry& gm,
                      const amrex::RealVect xyz, const int iVar) {
  const auto plo = gm.ProbLo();

  const auto invDx = gm.InvCellSize();

  int loIdx[3] = { 0, 0, 0 };
  amrex::Real dx[3] = { 0, 0, 0 };
  for (int i = 0; i < nDim; ++i) {
    dx[i] = (xyz[i] - plo[i]) * invDx[i];
    loIdx[i] = fastfloor(dx[i]);
    dx[i] = dx[i] - loIdx[i];
  }

  amrex::Real interpX[2] = { dx[0], 1 - dx[0] };
  amrex::Real interpY[2] = { dx[1], 1 - dx[1] };
  amrex::Real interpZ[2] = { nDim > 2 ? dx[2] : 0, nDim > 2 ? 1 - dx[2] : 1 };

  const auto& arr = mf.array(mfi);
  // coef[k][j][i]
  amrex::Real coef[2][2][2];
  coef[0][0][0] = interpX[1] * interpY[1] * interpZ[1] * val;
  coef[0][0][1] = interpX[0] * interpY[1] * interpZ[1] * val;
  coef[0][1][0] = interpX[1] * interpY[0] * interpZ[1] * val;
  coef[0][1][1] = interpX[0] * interpY[0] * interpZ[1] * val;
  coef[1][0][0] = interpX[1] * interpY[1] * interpZ[0] * val;
  coef[1][0][1] = interpX[0] * interpY[1] * interpZ[0] * val;
  coef[1][1][0] = interpX[1] * interpY[0] * interpZ[0] * val;
  coef[1][1][1] = interpX[0] * interpY[0] * interpZ[0] * val;

  int kz = nDim > 2 ? loIdx[iz_] : 0;
  arr(loIdx[ix_], loIdx[iy_], kz, iVar) += coef[0][0][0];
  arr(loIdx[ix_] + 1, loIdx[iy_], kz, iVar) += coef[0][0][1];
  arr(loIdx[ix_], loIdx[iy_] + 1, kz, iVar) += coef[0][1][0];
  arr(loIdx[ix_] + 1, loIdx[iy_] + 1, kz, iVar) += coef[0][1][1];
  if (nDim > 2) {
    arr(loIdx[ix_], loIdx[iy_], kz + 1, iVar) += coef[1][0][0];
    arr(loIdx[ix_] + 1, loIdx[iy_], kz + 1, iVar) += coef[1][0][1];
    arr(loIdx[ix_], loIdx[iy_] + 1, kz + 1, iVar) += coef[1][1][0];
    arr(loIdx[ix_] + 1, loIdx[iy_] + 1, kz + 1, iVar) += coef[1][1][1];
  }

  return;
}

template <class FAB> class PhysBCFunctNoOpFab {
public:
  void operator()(amrex::FabArray<FAB>& /*mf*/, int /*dcomp*/, int /*ncomp*/,
                  amrex::IntVect const& /*nghost*/, amrex::Real /*time*/,
                  int /*bccomp*/) {}
};

template <class FAB>
void distribute_FabArray(amrex::FabArray<FAB>& fa, const amrex::BoxArray& baNew,
                         const amrex::DistributionMapping& dm, int nComp,
                         int nGst, bool doCopy = true,
                         amrex::Real initVal = cUninitialized) {
  // Assume 'dm' is the new dm.
  // 'initVal' is the value given to the cells created by the regrid.
  // Arrays whose "no data" value must be physical pass 0 explicitly.
  using T = typename FAB::value_type;
  const T initValT =
      std::numeric_limits<T>::is_integer ? T(0) : static_cast<T>(initVal);

  amrex::FabArray<FAB> tmp;

  if (!baNew.empty()) {
    tmp.define(baNew, dm, nComp, nGst);
    tmp.setVal(initValT);
    if (doCopy && !fa.empty()) {
      // Copy outer-to-inner so valid cells (ng = 0) and evolved layer-1
      // ghosts (ng = 1, e.g. Faraday centerB) always win over neighbor ghosts.
      const int nCompCopy = std::min(nComp, fa.nComp());
      const int srcGrow = std::min(nGst, fa.nGrow());
      for (int ng = srcGrow; ng >= 0; --ng) {
        tmp.ParallelCopy(fa, 0, 0, nCompCopy, ng, nGst);
      }
    } else {
      tmp.setVal(0);
    }
  }

  fa = std::move(tmp);
}

template <class FAB>
void distribute_FabArray(amrex::FabArray<FAB>& fa, const amrex::BoxArray& baNew,
                         const amrex::DistributionMapping& dm,
                         bool doCopy = true) {

  distribute_FabArray(fa, baNew, dm, fa.nComp(), fa.nGrow(), doCopy);
}

// Interpolate from coarse lev to fine lev.
//
// A coarse patch is built under each fine box and filled with one parallel
// copy from the coarse level, then AMReX interpolates from the patch.
//
// doCopyGhost = false: only the valid coarse cells are copied.
//
// doCopyGhost = true: the coarse boxes at a non-periodic boundary of the domain
// are extended outward by their ghost cells (a local copy), so the same single
// parallel copy also carries the coarse cells outside the domain, which hold
// the boundary condition of the coarse level (for example the MHD solution at
// a coupled face). These are needed by the cell interpolation next to the
// boundary, and the fine ghost cells outside the domain are interpolated from
// them too. Inside the domain nothing changes: ghost cells are not copied.
// The coarse ghost cells outside the domain have to be set before the call.
// By default it is done whenever the domain has a non-periodic direction.
template <class FAB, class Interp>
void interp_from_coarse_to_fine(amrex::FabArray<FAB>& coarse,
                                amrex::FabArray<FAB>& fine, const int iStart,
                                const int nComp, const amrex::IntVect ratio,
                                const amrex::Geometry& cgeom,
                                const amrex::Geometry& fgeom, Interp* mapper,
                                int nGst = 0, int iCopyGhost = -1) {
  BL_PROFILE("interp_from_coarse_to_fine");
  amrex::FabArray<FAB> f(fine, amrex::make_alias, iStart, nComp);
  amrex::FabArray<FAB> c(coarse, amrex::make_alias, iStart, nComp);

  int lo_bc[3] = { amrex::BCType::int_dir, amrex::BCType::int_dir,
                   amrex::BCType::int_dir };
  int hi_bc[3] = { amrex::BCType::int_dir, amrex::BCType::int_dir,
                   amrex::BCType::int_dir };

  amrex::Vector<amrex::BCRec> bcs(nComp, amrex::BCRec(lo_bc, hi_bc));

  const amrex::IntVect cGhost = c.nGrowVect();
  const bool doCopyGhost = (iCopyGhost < 0)
                               ? (!cgeom.isAllPeriodic() && cGhost.max() > 0)
                               : (iCopyGhost > 0 && cGhost.max() > 0);

  const amrex::BoxArray& ba = f.boxArray();
  const amrex::DistributionMapping& dm = f.DistributionMap();
  const amrex::IndexType typ = ba.ixType();
  const auto& coarsener = mapper->BoxCoarsener(ratio);
  const amrex::Box cdomain = amrex::convert(cgeom.Domain(), typ);

  // The fine region to fill: the ghost cells in the periodic directions, and
  // with doCopyGhost as many layers outside the domain as the ghost cells of
  // the coarse level can provide.
  amrex::Box fdomain_g = amrex::convert(fgeom.Domain(), typ);
  for (int d = 0; d < AMREX_SPACEDIM; ++d) {
    if (fgeom.isPeriodic(d)) {
      fdomain_g.grow(d, nGst);
    } else if (doCopyGhost) {
      for (int n = nGst; n > 0; --n) {
        amrex::Box b = amrex::convert(fgeom.Domain(), typ);
        b.grow(d, n);
        if (cdomain.smallEnd(d) - coarsener.doit(b).smallEnd(d) <= cGhost[d]) {
          fdomain_g.grow(d, n);
          break;
        }
      }
    }
  }

  amrex::BoxArray baPatch(ba.size());
  for (int i = 0, n = ba.size(); i < n; ++i) {
    amrex::Box bx = amrex::convert(amrex::grow(ba[i], nGst), typ);
    bx &= fdomain_g;
    baPatch.set(i, coarsener.doit(bx));
  }
  amrex::FabArray<FAB> patch(baPatch, dm, nComp, 0);

  if (doCopyGhost) {
    // Coarse level with the boxes at the boundary extended by the ghost cells.
    const amrex::BoxArray& cba = c.boxArray();
    amrex::BoxList bl(typ);
    bl.reserve(cba.size());
    for (int i = 0, n = cba.size(); i < n; ++i) {
      amrex::Box b = cba[i];
      for (int d = 0; d < AMREX_SPACEDIM; ++d) {
        if (cgeom.isPeriodic(d))
          continue;
        if (b.smallEnd(d) == cdomain.smallEnd(d))
          b.growLo(d, cGhost[d]);
        if (b.bigEnd(d) == cdomain.bigEnd(d))
          b.growHi(d, cGhost[d]);
      }
      bl.push_back(b);
    }
    amrex::FabArray<FAB> cExt(amrex::BoxArray(std::move(bl)),
                              c.DistributionMap(), nComp, 0);
    for (amrex::MFIter mfi(cExt); mfi.isValid(); ++mfi) {
      const amrex::Box& bx = mfi.validbox();
      cExt[mfi].template copy<amrex::RunOn::Host>(c[mfi.index()], bx, 0, bx, 0,
                                                  nComp);
    }
    patch.ParallelCopy(cExt, 0, 0, nComp, amrex::IntVect(0), amrex::IntVect(0),
                       cgeom.periodicity());
  } else {
    patch.ParallelCopy(c, 0, 0, nComp, amrex::IntVect(0), amrex::IntVect(0),
                       cgeom.periodicity());
  }

  // In fake 2D (one periodic cell in z) the periodic copy shifts by one cell
  // only, so the layers of the patch further out in z are not set. They are
  // copies of the layer inside the domain.
  if (AMREX_SPACEDIM > 2 && cgeom.isPeriodic(2) &&
      cgeom.Domain().length(2) == 1) {
    const int klo = cdomain.smallEnd(2);
    const int khi = cdomain.bigEnd(2);
    for (amrex::MFIter mfi(patch); mfi.isValid(); ++mfi) {
      const auto arr = patch[mfi].array();
      amrex::LoopOnCpu(mfi.validbox(), nComp, [&](int i, int j, int k, int n) {
        const int kc = std::clamp(k, klo, khi);
        if (kc != k)
          arr(i, j, k, n) = arr(i, j, kc, n);
      });
    }
  }

  // Patch cells that the coarse level does not cover (outside the domain
  // without doCopyGhost, or beyond the coarse ghost cells) take the nearest
  // covered value, so the slopes of the interpolation are always defined.
  if (!cgeom.isAllPeriodic()) {
    amrex::Box cover = cdomain;
    for (int d = 0; d < AMREX_SPACEDIM; ++d) {
      if (cgeom.isPeriodic(d)) {
        cover.grow(d, 1 << 20);
      } else if (doCopyGhost) {
        cover.grow(d, cGhost[d]);
      }
    }
    for (amrex::MFIter mfi(patch); mfi.isValid(); ++mfi) {
      const amrex::Box& bx = mfi.validbox();
      if (cover.contains(bx))
        continue;
      const amrex::Box in = bx & cover;
      if (!in.ok())
        continue;
      const auto arr = patch[mfi].array();
      const amrex::Dim3 lo = amrex::lbound(in);
      const amrex::Dim3 hi = amrex::ubound(in);
      amrex::LoopOnCpu(bx, nComp, [&](int i, int j, int k, int n) {
        const int ic = std::clamp(i, lo.x, hi.x);
        const int jc = std::clamp(j, lo.y, hi.y);
        const int kc = std::clamp(k, lo.z, hi.z);
        if (ic != i || jc != j || kc != k)
          arr(i, j, k, n) = arr(ic, jc, kc, n);
      });
    }
  }

  amrex::FillPatchInterp(f, 0, patch, 0, nComp, amrex::IntVect(nGst), cgeom,
                         fgeom, fdomain_g, ratio, mapper, bcs, 0);

  // In fake 2D (where the coarse z domain has only 1 cell and is periodic),
  // AMReX's periodicity only shifts by 1 cell, leaving coarse ghost cells
  // beyond 1 cell uninitialized. Clamping/replicating along z fills fine ghost
  // cells consistently and prevents NaNs from uninitialized coarse z-ghosts.
  if (AMREX_SPACEDIM > 2 && cgeom.isPeriodic(2) &&
      cgeom.Domain().length(2) == 1) {
    const int numComp = f.nComp();
    for (amrex::MFIter mfi(f, stream_ordered_mfi()); mfi.isValid(); ++mfi) {
      const auto& vbox = mfi.validbox();
      const auto& fbox = mfi.fabbox();
      auto farr = f[mfi].array();
      const int klo = vbox.smallEnd(2);
      const int khi = vbox.bigEnd(2);
      parallel_for_omp(fbox,
                       [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
                         const int k_src = std::clamp(k, klo, khi);
                         if (k != k_src) {
                           for (int n = 0; n < numComp; ++n) {
                             farr(i, j, k, n) = farr(i, j, k_src, n);
                           }
                         }
                       });
    }
  }
}

// Coarsen a BoxArray and materialize the coarsened box coordinates via
// uniqify() (resetting crseRatio to 1). AMReX's BoxArray::coarsen() is lazy
// and leaves crseRatio > 1 on the shared BARef; when such a BoxArray is used
// in ParallelCopy/ParallelAdd/SumBoundary (e.g. multi-level coarsening or
// fine box widths not divisible by the cumulative ratio),
// BoxArray::intersections() hashes on the fine boxes and can produce
// asymmetric CPC send/recv tags (MPI_ERR_TRUNCATE).
inline amrex::BoxArray coarsen_box_array(amrex::BoxArray ba,
                                         const amrex::IntVect& ratio) {
  ba.coarsen(ratio);
  ba.uniqify();
  return ba;
}

// Sum from fine level to coarse level for nodes at the interface of two levels.
template <class FAB>
void sum_fine_to_coarse_lev_bny_node(
    amrex::FabArray<FAB>& coarse, amrex::FabArray<FAB>& fine, const int iStart,
    const int nComp, const amrex::IntVect ratio,
    const amrex::Periodicity& period = amrex::Periodicity::NonPeriodic()) {
  BL_PROFILE("sum_fine_to_coarse_lev_bny_node");
  amrex::FabArray<FAB> f(fine, amrex::make_alias, iStart, nComp);
  amrex::FabArray<FAB> c(coarse, amrex::make_alias, iStart, nComp);

  amrex::FabArray<FAB> ctmp(c.boxArray(), c.DistributionMap(), nComp, 0);
  ctmp.setVal(0.0);

  // Restrict the fine level to its own coarsened layout, then copy it to the
  // coarse level with the periodicity. A coarse node on a periodic face
  // exists twice, on both sides of the domain: where the fine level touches
  // the face on one side only, the copy without periodicity
  // (amrex::average_down_nodal straight into ctmp) left the node on the other
  // side without the fine contribution.
  amrex::FabArray<FAB> cfine(coarsen_box_array(f.boxArray(), ratio),
                             f.DistributionMap(), nComp, 0);
  // coarsen_box_array() preserves box order and DistributionMap, so direct
  // MFIter averaging is safe even though uniqify() breaks SameRefs().
  amrex::average_down_nodal(f, cfine, ratio, 0, true);
  ctmp.ParallelCopy(cfine, 0, 0, nComp, amrex::IntVect(0), amrex::IntVect(0),
                    period);

  // This is the Add() declared in AMReX_FabArray.H, and it works for any FAB.
  amrex::Add(c, ctmp, 0, 0, nComp, 0);
}

template <class Array4Type, class U> struct ScaleFabKernel {
  Array4Type arr;
  U scale;
  AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void operator()(
      int i, int j, int k, int c) const noexcept {
    arr(i, j, k, c) *= scale;
  }
};

// Scale all elements in FabArray by scalar
template <class FAB, typename U,
          std::enable_if_t<std::is_arithmetic_v<U>, int> = 0>
inline amrex::FabArray<FAB>& operator*=(amrex::FabArray<FAB>& fa, U m) {
  for (amrex::MFIter mfi(fa, stream_ordered_mfi()); mfi.isValid(); ++mfi) {
    const auto arr = fa[mfi].array();
    const auto& bx = mfi.fabbox();
    const int ncomp = fa.nComp();
    parallel_for_omp(bx, ncomp, ScaleFabKernel<decltype(arr), U>{ arr, m });
  }
  return fa;
}

template <class FAB>
void skip_cells_divE_correction(amrex::FabArray<FAB>& dst,
                                const amrex::iMultiFab& fstatus, int iLev,
                                bool skipLevEdge0 = false) {
  const int nComp = dst.nComp();
  const bool skipEdge = skipLevEdge0 && (iLev == 0);
  for (amrex::MFIter mfi(dst, stream_ordered_mfi()); mfi.isValid(); ++mfi) {
    const auto& box = mfi.fabbox();
    auto data = dst[mfi].array();
    const auto statusArr = fstatus[mfi].array();

    parallel_for_omp(box, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
      if (bit::is_lev_boundary(statusArr(i, j, k)) ||
          (skipEdge && bit::is_lev_edge(statusArr(i, j, k))) ||
          bit::is_refined(statusArr(i, j, k))) {
        for (int iVar = 0; iVar < nComp; ++iVar) {
          data(i, j, k, iVar) = 0.0;
        }
      }
    });
  }
}

// Zero every component of 'dst' on the cells/nodes that belong to the
// absorbing inner body (see the #BODY command). Use the cell status mask for
// cell-centered data and the node status mask for node-centered data.
template <class FAB>
void mask_body(amrex::FabArray<FAB>& dst, const amrex::iMultiFab& fstatus) {
  const int nComp = dst.nComp();
  for (amrex::MFIter mfi(dst, stream_ordered_mfi()); mfi.isValid(); ++mfi) {
    const auto& box = mfi.fabbox();
    auto data = dst[mfi].array();
    const auto statusArr = fstatus[mfi].array();

    parallel_for_omp(box, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
      if (bit::is_body(statusArr(i, j, k))) {
        for (int iVar = 0; iVar < nComp; ++iVar) {
          data(i, j, k, iVar) = 0.0;
        }
      }
    });
  }
}

// Is 'var' one of the plot variables that are derived from the particles?
//
// Those are zero inside the absorbing inner body (see the #BODY command),
// where there is no plasma, both in the .out files (Pic::get_var) and in the
// AMReX/HDF5 plotfiles (Pic::write_plots). The comparison is case insensitive
// and strips the species tag ('S0' in the PC component, 'Pop1' in the OH-PT
// component), so the same list works for every spelling of the variables.
bool is_body_moment_var(const std::string& var);

// Zero the components of 'dst' that hold a particle-derived variable on the
// cells/nodes that hold a particle-derived variable on the
// cells/nodes that belong to the absorbing inner body (see the #BODY command).
// 'varNames' names the components of 'dst' in order, as Pic::write_plots
// builds them. Use the cell status for cell-centered data and the node status
// for node-centered data.
void mask_body_vars(amrex::MultiFab& dst, const amrex::iMultiFab& fstatus,
                    const amrex::Vector<std::string>& varNames);

// Zero every component of 'dst' on the cells/nodes that belong to the interior
// of the absorbing inner body, i.e. the body minus its one-cell-thick surface
// layer (see the #BODY command).
template <class FAB>
void mask_body_interior(amrex::FabArray<FAB>& dst,
                        const amrex::iMultiFab& fstatus) {
  const int nComp = dst.nComp();
  for (amrex::MFIter mfi(dst, stream_ordered_mfi()); mfi.isValid(); ++mfi) {
    const auto& box = mfi.fabbox();
    auto data = dst[mfi].array();
    const auto statusArr = fstatus[mfi].array();

    parallel_for_omp(box, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
      if (bit::is_body_interior(statusArr(i, j, k))) {
        for (int iVar = 0; iVar < nComp; ++iVar) {
          data(i, j, k, iVar) = 0.0;
        }
      }
    });
  }
}

// Undo the geometric dilution of the node-centered moments at the staircase
// surface of the inner body (see the #BODY command).
//
// A node-centered CIC moment is the average over the 2^nDim cells around the
// node, and the cells inside the body are empty, so a node on the staircase
// surface reports only a fraction of the plasma density (1/2 or 3/4 in 2D).
// Dividing by the fraction of the surrounding cells that are outside the body
// restores the density of the plasma that really is there, for the moments
// (nodePlasma), the current (jHat) and the mass matrix (nodeMM).
//
// 'cellDomain' is the index range of the cells, used to clamp the look-up at
// the domain boundary (and for the fake-2D runs, where the nodes along z
// outnumber the cells).
template <class FAB>
void rescale_body_surface_nodes(amrex::FabArray<FAB>& dst,
                                const amrex::iMultiFab& cellStatus,
                                const amrex::iMultiFab& nodeStatus,
                                const amrex::Box& cellDomain, const int nDim) {
  const int nComp = dst.nComp();
  const int clo[3] = { AMREX_D_DECL(
      cellDomain.smallEnd(0), cellDomain.smallEnd(1), cellDomain.smallEnd(2)) };
  const int chi[3] = { AMREX_D_DECL(cellDomain.bigEnd(0), cellDomain.bigEnd(1),
                                    cellDomain.bigEnd(2)) };

  for (amrex::MFIter mfi(dst, stream_ordered_mfi()); mfi.isValid(); ++mfi) {
    const auto& box = mfi.fabbox();
    auto data = dst[mfi].array();
    const auto cellArr = cellStatus[mfi].array();
    // The node box (with ghosts) reaches one cell beyond the ghost cells of
    // cellStatus: clamp to the cells this tile holds as well as the domain.
    const auto cLo = amrex::lbound(cellStatus[mfi].box());
    const auto cHi = amrex::ubound(cellStatus[mfi].box());
    const auto nodeArr = nodeStatus[mfi].array();

    parallel_for_omp(box, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
      // The nodes inside the body are not part of the plasma domain.
      if (bit::is_body(nodeArr(i, j, k)))
        return;

      const int nCombo = 1 << nDim;
      int nOut = 0;
      for (int iCombo = 0; iCombo < nCombo; ++iCombo) {
        int ii = i - ((iCombo & 1) != 0 ? 1 : 0);
        int jj = j - ((iCombo & 2) != 0 ? 1 : 0);
        int kk = k - ((iCombo & 4) != 0 ? 1 : 0);

        ii = amrex::min(amrex::max(ii, amrex::max(clo[0], cLo.x)),
                        amrex::min(chi[0], cHi.x));
        jj = amrex::min(amrex::max(jj, amrex::max(clo[1], cLo.y)),
                        amrex::min(chi[1], cHi.y));
        kk = amrex::min(amrex::max(kk, amrex::max(clo[2], cLo.z)),
                        amrex::min(chi[2], cHi.z));

        if (!bit::is_body(cellArr(ii, jj, kk)))
          ++nOut;
      }

      if (nOut == 0 || nOut == nCombo)
        return;

      const amrex::Real scale = amrex::Real(nCombo) / nOut;
      for (int iVar = 0; iVar < nComp; ++iVar) {
        data(i, j, k, iVar) *= scale;
      }
    });
  }
}

// Divide node values by the fraction of the 2^nDim cells around the node that
// are outside the inner body, and zero them where no cell is outside. Unlike
// rescale_body_surface_nodes() it also acts on the body nodes (onlyBodyNodes
// restricts it to them). Used for the source terms: a node's production must
// reach the plasma cells, which are the only ones that receive particles.
template <class FAB>
void scale_by_body_outside_fraction(amrex::FabArray<FAB>& dst,
                                    const amrex::iMultiFab& cellStatus,
                                    const amrex::iMultiFab& nodeStatus,
                                    const amrex::Box& cellDomain,
                                    const int nDim, const bool onlyBodyNodes) {
  const int nComp = dst.nComp();
  const int clo[3] = { AMREX_D_DECL(
      cellDomain.smallEnd(0), cellDomain.smallEnd(1), cellDomain.smallEnd(2)) };
  const int chi[3] = { AMREX_D_DECL(cellDomain.bigEnd(0), cellDomain.bigEnd(1),
                                    cellDomain.bigEnd(2)) };

  for (amrex::MFIter mfi(dst, stream_ordered_mfi()); mfi.isValid(); ++mfi) {
    const auto& box = mfi.validbox();
    auto data = dst[mfi].array();
    const auto cellArr = cellStatus[mfi].array();
    // The node box (with ghosts) reaches one cell beyond the ghost cells of
    // cellStatus: clamp to the cells this tile holds as well as the domain.
    const auto cLo = amrex::lbound(cellStatus[mfi].box());
    const auto cHi = amrex::ubound(cellStatus[mfi].box());
    const auto nodeArr = nodeStatus[mfi].array();

    parallel_for_omp(box, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
      if (onlyBodyNodes && !bit::is_body(nodeArr(i, j, k)))
        return;

      const int nCombo = 1 << nDim;
      int nOut = 0;
      for (int iCombo = 0; iCombo < nCombo; ++iCombo) {
        int ii = i - ((iCombo & 1) != 0 ? 1 : 0);
        int jj = j - ((iCombo & 2) != 0 ? 1 : 0);
        int kk = k - ((iCombo & 4) != 0 ? 1 : 0);
        ii = amrex::min(amrex::max(ii, amrex::max(clo[0], cLo.x)),
                        amrex::min(chi[0], cHi.x));
        jj = amrex::min(amrex::max(jj, amrex::max(clo[1], cLo.y)),
                        amrex::min(chi[1], cHi.y));
        kk = amrex::min(amrex::max(kk, amrex::max(clo[2], cLo.z)),
                        amrex::min(chi[2], cHi.z));
        if (!bit::is_body(cellArr(ii, jj, kk)))
          ++nOut;
      }

      if (nOut == nCombo)
        return;
      const amrex::Real scale = nOut > 0 ? amrex::Real(nCombo) / nOut : 0.0;
      for (int iVar = 0; iVar < nComp; ++iVar)
        data(i, j, k, iVar) *= scale;
    });
  }
}

template <class FAB, class Interp>
void fill_fine_lev_bny_from_coarse(amrex::FabArray<FAB>& coarse,
                                   amrex::FabArray<FAB>& fine, const int iStart,
                                   const int nComp, const amrex::IntVect ratio,
                                   const amrex::Geometry& cgeom,
                                   const amrex::Geometry& fgeom,
                                   const amrex::iMultiFab& fstatus,
                                   Interp& mapper, amrex::Real mult = 1.0) {
  BL_PROFILE("fill_fine_lev_bny_from_coarse");

  amrex::FabArray<FAB> f(fine, amrex::make_alias, iStart, nComp);
  amrex::FabArray<FAB> c(coarse, amrex::make_alias, iStart, nComp);

  amrex::FabArray<FAB> ftmp(f.boxArray(), f.DistributionMap(), nComp,
                            fine.nGrow());
  ftmp.setVal(0.0);

  interp_from_coarse_to_fine(c, ftmp, 0, nComp, ratio, cgeom, fgeom, &mapper,
                             f.nGrow());

  const int numComp = f.nComp();
  for (amrex::MFIter mfi(f, stream_ordered_mfi()); mfi.isValid(); ++mfi) {
    const auto& box = mfi.fabbox();
    auto data = f[mfi].array();
    const auto statusArr = fstatus[mfi].array();
    const auto tmp = ftmp[mfi].array();

    parallel_for_omp(box, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
      if (bit::is_lev_boundary(statusArr(i, j, k))) {
        for (int iVar = 0; iVar < numComp; ++iVar) {
          data(i, j, k, iVar) = mult * tmp(i, j, k, iVar);
        }
      }
    });
  }
}

// Same as fill_fine_lev_bny_from_coarse, but the level-boundary ghost cells
// within nKeep layers of the valid box are left untouched (they are evolved
// by the caller, e.g. the hybrid Faraday update of the first ghost layer).
template <class FAB, class Interp>
void fill_fine_lev_outer_bny_from_coarse(
    amrex::FabArray<FAB>& coarse, amrex::FabArray<FAB>& fine, const int iStart,
    const int nComp, const amrex::IntVect ratio, const amrex::Geometry& cgeom,
    const amrex::Geometry& fgeom, const amrex::iMultiFab& fstatus,
    Interp& mapper, const int nKeep) {
  BL_PROFILE("fill_fine_lev_outer_bny_from_coarse");

  if (fine.nGrow() <= nKeep)
    return;

  amrex::FabArray<FAB> f(fine, amrex::make_alias, iStart, nComp);
  amrex::FabArray<FAB> c(coarse, amrex::make_alias, iStart, nComp);

  amrex::FabArray<FAB> ftmp(f.boxArray(), f.DistributionMap(), nComp,
                            fine.nGrow());
  ftmp.setVal(0.0);

  interp_from_coarse_to_fine(c, ftmp, 0, nComp, ratio, cgeom, fgeom, &mapper,
                             f.nGrow());

  const int numComp = f.nComp();
  for (amrex::MFIter mfi(f, stream_ordered_mfi()); mfi.isValid(); ++mfi) {
    const auto& box = mfi.fabbox();
    const amrex::Box keepBox = amrex::grow(mfi.validbox(), nKeep);
    auto data = f[mfi].array();
    const auto statusArr = fstatus[mfi].array();
    const auto tmp = ftmp[mfi].array();

    parallel_for_omp(box, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
      if (bit::is_lev_boundary(statusArr(i, j, k)) &&
          !keepBox.contains(amrex::IntVect(AMREX_D_DECL(i, j, k)))) {
        for (int iVar = 0; iVar < numComp; ++iVar) {
          data(i, j, k, iVar) = tmp(i, j, k, iVar);
        }
      }
    });
  }
}

template <class FAB, class Interp>
void fill_fine_lev_new_from_coarse(
    amrex::FabArray<FAB>& coarse, amrex::FabArray<FAB>& fine, const int iStart,
    const int nComp, const amrex::IntVect ratio, const amrex::Geometry& cgeom,
    const amrex::Geometry& fgeom, const amrex::iMultiFab& fstatus,
    Interp& mapper, amrex::Real mult = 1.0, bool fillAll = false) {
  BL_PROFILE("fill_fine_lev_bny_from_coarse");

  amrex::FabArray<FAB> f(fine, amrex::make_alias, iStart, nComp);
  amrex::FabArray<FAB> c(coarse, amrex::make_alias, iStart, nComp);

  amrex::FabArray<FAB> ftmp(f.boxArray(), f.DistributionMap(), nComp,
                            fine.nGrow());
  ftmp.setVal(0.0);

  interp_from_coarse_to_fine(c, ftmp, 0, nComp, ratio, cgeom, fgeom, &mapper,
                             f.nGrow());

  const int numComp = f.nComp();
  for (amrex::MFIter mfi(f, stream_ordered_mfi()); mfi.isValid(); ++mfi) {
    const auto& box = mfi.validbox();
    auto data = f[mfi].array();
    const auto statusArr = fstatus[mfi].array();
    const auto tmp = ftmp[mfi].array();

    parallel_for_omp(box, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
      if (fillAll || bit::is_new(statusArr(i, j, k))) {
        for (int iVar = 0; iVar < numComp; ++iVar) {
          data(i, j, k, iVar) = mult * tmp(i, j, k, iVar);
        }
      }
    });
  }
}

template <class FAB, class Interp>
void fill_fine_lev_edge_from_coarse(
    amrex::FabArray<FAB>& coarse, amrex::FabArray<FAB>& fine, const int iStart,
    const int nComp, const amrex::IntVect ratio, const amrex::Geometry& cgeom,
    const amrex::Geometry& fgeom, const amrex::iMultiFab& fstatus,
    Interp& mapper, amrex::Real mult = 1.0) {
  BL_PROFILE("fill_fine_lev_bny_from_coarse");

  amrex::FabArray<FAB> f(fine, amrex::make_alias, iStart, nComp);
  amrex::FabArray<FAB> c(coarse, amrex::make_alias, iStart, nComp);

  amrex::FabArray<FAB> ftmp(f.boxArray(), f.DistributionMap(), nComp,
                            fine.nGrow());
  ftmp.setVal(0.0);

  interp_from_coarse_to_fine(c, ftmp, 0, nComp, ratio, cgeom, fgeom, &mapper,
                             f.nGrow());

  const int numComp = f.nComp();
  for (amrex::MFIter mfi(f, stream_ordered_mfi()); mfi.isValid(); ++mfi) {
    const auto& box = mfi.fabbox();
    auto data = f[mfi].array();
    const auto statusArr = fstatus[mfi].array();
    const auto tmp = ftmp[mfi].array();

    parallel_for_omp(box, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
      if (bit::is_lev_edge(statusArr(i, j, k))) {
        for (int iVar = 0; iVar < numComp; ++iVar) {
          data(i, j, k, iVar) = mult * tmp(i, j, k, iVar);
        }
      }
    });
  }
}

// Sum from coarse level to fine level for nodes at the boundary of two levels.
template <class FAB>
void sum_coarse_to_fine_lev_bny_node(
    amrex::FabArray<FAB>& coarse, amrex::FabArray<FAB>& fine, const int iStart,
    const int nComp, const amrex::IntVect ratio, const amrex::Geometry& cgeom,
    const amrex::Geometry& fgeom, const amrex::iMultiFab& fstatus) {
  BL_PROFILE("sum_coarse_to_fine_lev_bny_node");

  amrex::FabArray<FAB> f(fine, amrex::make_alias, iStart, nComp);
  amrex::FabArray<FAB> c(coarse, amrex::make_alias, iStart, nComp);

  amrex::FabArray<FAB> ftmp(f.boxArray(), f.DistributionMap(), nComp, 0);
  ftmp.setVal(0.0);
  if constexpr (std::is_same_v<FAB, amrex::FArrayBox>) {
    interp_from_coarse_to_fine(c, ftmp, 0, nComp, ratio, cgeom, fgeom,
                               &amrex::node_bilinear_interp);
  } else {
    amrex::UNodeBilinear<typename FAB::value_type> mapper;
    interp_from_coarse_to_fine(c, ftmp, 0, nComp, ratio, cgeom, fgeom, &mapper);
  }

  const int numComp = f.nComp();
  for (amrex::MFIter mfi(f, stream_ordered_mfi()); mfi.isValid(); ++mfi) {
    const auto& box = mfi.validbox();
    auto data = f[mfi].array();
    const auto statusArr = fstatus[mfi].array();
    const auto tmp = ftmp[mfi].array();

    parallel_for_omp(box, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
      if (bit::is_lev_edge(statusArr(i, j, k))) {
        for (int iVar = 0; iVar < numComp; ++iVar) {
          data(i, j, k, iVar) = tmp(i, j, k, iVar);
        }
      }
    });
  }
}

// Sum from fine level to coarse level for cell-centered data.
// Uses amrex::average_down (volume-weighted, cell-centered) to coarsen the fine
// contribution and Add() it to the coarse level. This is the cell-centered
// analogue of sum_fine_to_coarse_lev_bny_node (which uses average_down_nodal).
template <class FAB>
void sum_fine_to_coarse_lev_bny_cell(amrex::FabArray<FAB>& coarse,
                                     amrex::FabArray<FAB>& fine,
                                     const int iStart, const int nComp,
                                     const amrex::IntVect ratio) {
  BL_PROFILE("sum_fine_to_coarse_lev_bny_cell");
  amrex::FabArray<FAB> f(fine, amrex::make_alias, iStart, nComp);
  amrex::FabArray<FAB> c(coarse, amrex::make_alias, iStart, nComp);

  amrex::FabArray<FAB> ctmp(c.boxArray(), c.DistributionMap(), nComp, 0);
  ctmp.setVal(0.0);

  amrex::average_down(f, ctmp, 0, nComp, ratio);

  amrex::Add(c, ctmp, 0, 0, nComp, 0);
}

// Sum from coarse level to fine level for cell-centered data at level edges.
// Interpolates coarse values to the fine grid and overwrites the fine
// level-edge cells (which are unreliable after particle deposit because
// particles near the coarse-fine boundary deposit across both levels).
// Uses cell_bilinear_interp (2nd-order conservative) as the mapper.
template <class FAB, class Interp>
void sum_coarse_to_fine_lev_bny_cell(
    amrex::FabArray<FAB>& coarse, amrex::FabArray<FAB>& fine, const int iStart,
    const int nComp, const amrex::IntVect ratio, const amrex::Geometry& cgeom,
    const amrex::Geometry& fgeom, const amrex::iMultiFab& fstatus,
    Interp& mapper) {
  BL_PROFILE("sum_coarse_to_fine_lev_bny_cell");

  amrex::FabArray<FAB> f(fine, amrex::make_alias, iStart, nComp);
  amrex::FabArray<FAB> c(coarse, amrex::make_alias, iStart, nComp);

  amrex::FabArray<FAB> ftmp(f.boxArray(), f.DistributionMap(), nComp, 0);
  ftmp.setVal(0.0);

  interp_from_coarse_to_fine(c, ftmp, 0, nComp, ratio, cgeom, fgeom, &mapper);

  const int numComp = f.nComp();
  for (amrex::MFIter mfi(f, stream_ordered_mfi()); mfi.isValid(); ++mfi) {
    const auto& box = mfi.validbox();
    auto data = f[mfi].array();
    const auto statusArr = fstatus[mfi].array();
    const auto tmp = ftmp[mfi].array();

    parallel_for_omp(box, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
      if (bit::is_lev_edge(statusArr(i, j, k))) {
        for (int iVar = 0; iVar < numComp; ++iVar) {
          data(i, j, k, iVar) = tmp(i, j, k, iVar);
        }
      }
    });
  }
}

// Sum from coarse level to fine level for domain boundary edge nodes
template <class FAB>
void interp_from_coarse_to_fine_for_domain_edge(
    amrex::FabArray<FAB>& coarse, amrex::FabArray<FAB>& fine, const int iStart,
    const int nComp, const amrex::IntVect ratio, const amrex::Geometry& cgeom,
    const amrex::Geometry& fgeom, const amrex::iMultiFab& fstatus) {
  BL_PROFILE("interp_from_coarse_to_fine_for_domain_edge");

  amrex::FabArray<FAB> f(fine, amrex::make_alias, iStart, nComp);
  amrex::FabArray<FAB> c(coarse, amrex::make_alias, iStart, nComp);

  amrex::FabArray<FAB> ftmp(f.boxArray(), f.DistributionMap(), nComp, 0);
  ftmp.setVal(0.0);

  interp_from_coarse_to_fine(c, ftmp, 0, nComp, ratio, cgeom, fgeom,
                             &amrex::node_bilinear_interp);

  const int numComp = f.nComp();
  for (amrex::MFIter mfi(f, stream_ordered_mfi()); mfi.isValid(); ++mfi) {
    const auto& box = mfi.validbox();
    auto data = f[mfi].array();
    const auto statusArr = fstatus[mfi].array();
    const auto tmp = ftmp[mfi].array();

    parallel_for_omp(box, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
      if (bit::is_domain_edge(statusArr(i, j, k))) {
        for (int iVar = 0; iVar < numComp; ++iVar) {
          data(i, j, k, iVar) = tmp(i, j, k, iVar);
        }
      }
    });
  }
}

template <class FAB>
void sum_two_lev_interface_node(amrex::FabArray<FAB>& coarse,
                                amrex::FabArray<FAB>& fine, int iStart,
                                const int nComp, const amrex::IntVect ratio,
                                const amrex::Geometry& cgeom,
                                const amrex::Geometry& fgeom,
                                const amrex::iMultiFab& fstatus) {
  BL_PROFILE("sum_two_lev_interface_node");
  sum_fine_to_coarse_lev_bny_node(coarse, fine, iStart, nComp, ratio,
                                  cgeom.periodicity());
  sum_coarse_to_fine_lev_bny_node(coarse, fine, iStart, nComp, ratio, cgeom,
                                  fgeom, fstatus);
  // amrex::FabArray<FAB> f(fine, amrex::make_alias, iStart, nComp);
  // amrex::FabArray<FAB> c(coarse, amrex::make_alias, iStart, nComp);
  // amrex::FabArray<FAB> ftmp(f.boxArray(), f.DistributionMap(), nComp, 0);
  // ftmp.setVal(0.0);
  // amrex::UNodeBilinear<typename FAB::value_type> mapper;
  // interp_from_coarse_to_fine(c, ftmp, 0, nComp, ratio, cgeom, fgeom,
  // &mapper); for (amrex::MFIter mfi(f); mfi.isValid(); ++mfi) {
  //   FAB& fab = f[mfi];
  //   const auto& box = mfi.validbox();
  //   const auto& data = fab.array();
  //   const auto& statusArr = fstatus[mfi].array();
  //   const auto& tmp = ftmp[mfi].array();
  //   const auto lo = amrex::lbound(box);
  //   const auto hi = amrex::ubound(box);
  //   for (int iVar = 0; iVar < f.nComp(); iVar++)
  //     for (int k = lo.z; k <= hi.z; ++k)
  //       for (int j = lo.y; j <= hi.y; ++j)
  //         for (int i = lo.x; i <= hi.x; ++i) {
  //           if (bit::is_lev_edge(statusArr(i, j, k))) {
  //             data(i, j, k, iVar) = data(i, j, k, iVar) + tmp(i, j, k, iVar);
  //           }
  //         }
  // }
  // average_down_nodal(f, c, ratio);
}

// This function is called recursively to combine active patahces into larger
// boxes. The number of boxes should be minimized.
inline void get_boxlist_from_region(amrex::BoxList& bl, GridInfo& gridInfo,
                                    amrex::IntVect imin, amrex::IntVect imax) {

  amrex::IntVect patchSize;
  for (int i = 0; i < nDim; ++i) {
    patchSize[i] = gridInfo.get_patch_size(i);
  }

  amrex::IntVect patchLen = imax - imin + 1;

  for (int i = 0; i < nDim; ++i) {
    if ((patchLen[i] % patchSize[i]) != 0)
      amrex::Abort("Error: the sub-region range is wrong!");
    patchLen[i] /= patchSize[i];
  }

  if (patchLen == 1) {
    if (gridInfo.get_status(AMREX_D_DECL(imin[ix_], imin[iy_], imin[iz_])) ==
        GridInfo::iPicOn_) {
      bl.push_back(amrex::Box(imin, imax, { AMREX_D_DECL(0, 0, 0) }));
    }
    return;
  }

  amrex::IntVect dhalf;
  for (int i = 0; i < nDim; ++i) {
    dhalf[i] = ceil(patchLen[i] / 2.0) * patchSize[i];
  }

  amrex::BoxList blLoc;
  AMREX_D_TERM(for (int i = imin[ix_]; i <= imax[ix_]; i += dhalf[ix_]),
               for (int j = imin[iy_]; j <= imax[iy_]; j += dhalf[iy_]),
               for (int k = imin[iz_]; k <= imax[iz_]; k += dhalf[iz_])) {
    amrex::IntVect iminsub = { AMREX_D_DECL(i, j, k) };
    amrex::IntVect imaxsub = iminsub + dhalf - 1;

    for (int i = 0; i < nDim; ++i) {
      if (imaxsub[i] > imax[i])
        imaxsub[i] = imax[i];
    }
    get_boxlist_from_region(blLoc, gridInfo, iminsub, imaxsub);
  }

  // The number '3' is chosen based on numerical experiments.
  for (int i = 0; i < 3; ++i)
    blLoc.simplify();

  bl.join(blLoc);

  for (int i = 0; i < 3; ++i)
    bl.simplify();
}

// True when node (i,j,k) is a corner of at least one active (in-level,
// uncovered, outside-body) cell on this level.
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE bool touches_active_cell(
    const amrex::Array4<int const>& cStat, const int i, const int j,
    const int k, const bool hasBody, const bool hasFiner) noexcept {
  const int kmin = (nDim > 2) ? k - 1 : k;
  const int jmin = (nDim > 1) ? j - 1 : j;
  for (int kk = kmin; kk <= k; ++kk) {
    for (int jj = jmin; jj <= j; ++jj) {
      for (int ii = i - 1; ii <= i; ++ii) {
        const int st = cStat(ii, jj, kk);
        if (!bit::is_lev_boundary(st) && !(hasBody && bit::is_body(st)) &&
            !(hasFiner && bit::is_refined(st))) {
          return true;
        }
      }
    }
  }
  return false;
}

// True when node (i,j,k) lies outside #BODY and touches at least one active
// (in-level, uncovered, outside-body) cell on this level.
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE bool is_active_cfl_node(
    const amrex::Array4<int const>& cStat,
    const amrex::Array4<int const>& nStat, const int i, const int j,
    const int k, const bool hasBody, const bool hasFiner) noexcept {
  if (hasBody && bit::is_body(nStat(i, j, k)))
    return false;
  return touches_active_cell(cStat, i, j, k, hasBody, hasFiner);
}

#endif
