#include <iostream>
#include <string>

#include "Constants.h"
#include "GridUtility.h"
#include "Timer.h"

using namespace amrex;

// Prefixes of the plot variables that are derived from the particles. The
// species tag is stripped before the comparison, so the entries are the bare
// names ('rho', 'ux', ...) without the trailing 'S0' / 'Pop1'.
static const std::vector<std::string>& body_moment_prefixes() {
  static const std::vector<std::string> prefixes = {
    "rho", "ux",  "uy", "uz",  "pxx",   "pyy",   "pzz",   "pxy", "pxz",
    "pyz", "ppc", "p",  "num", "jhatx", "jhaty", "jhatz", "nmm"
  };
  return prefixes;
}

bool is_body_moment_var(const std::string& var) {
  std::string name(var);
  for (char& c : name) {
    if (c >= 'A' && c <= 'Z')
      c = c - 'A' + 'a';
  }

  // Remove the species tag: digits, preceded by 'S' (PC) or 'Pop' (OH-PT).
  std::size_t iEnd = name.size();
  while (iEnd > 0 && name[iEnd - 1] >= '0' && name[iEnd - 1] <= '9')
    --iEnd;
  if (iEnd > 0 && name[iEnd - 1] == 's') {
    --iEnd;
  } else if (iEnd >= 3 && name.compare(iEnd - 3, 3, "pop") == 0) {
    iEnd -= 3;
  }
  name.resize(iEnd);

  for (const auto& prefix : body_moment_prefixes()) {
    if (name.compare(0, prefix.size(), prefix) == 0)
      return true;
  }
  return false;
}

void mask_body_vars(amrex::MultiFab& dst, const amrex::iMultiFab& fstatus,
                    const amrex::Vector<std::string>& varNames) {
  const int nComp =
      std::min<int>(dst.nComp(), static_cast<int>(varNames.size()));

  for (int iVar = 0; iVar < nComp; ++iVar) {
    if (!is_body_moment_var(varNames[iVar]))
      continue;

    for (amrex::MFIter mfi(dst, stream_ordered_mfi()); mfi.isValid(); ++mfi) {
      const auto& box = mfi.fabbox();
      auto data = dst[mfi].array();
      const auto statusArr = fstatus[mfi].array();

      parallel_for_omp(box, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
        if (bit::is_body(statusArr(i, j, k)))
          data(i, j, k, iVar) = 0.0;
      });
    }
  }
}

void lap_node_to_node(const MultiFab& srcMF, MultiFab& dstMF,
                      const DistributionMapping& dm, const Geometry& gm,
                      MultiFab* scratchCenterMF) {
  const Real* invDx = gm.InvCellSize();

  MultiFab localCenterMF;
  MultiFab& centerMF = scratchCenterMF ? *scratchCenterMF : localCenterMF;
  if (!scratchCenterMF) {
    BoxArray centerBA =
        convert(srcMF.boxArray(), IntVect{ AMREX_D_DECL(0, 0, 0) });
    localCenterMF.define(centerBA, dm, 3, 1);
  }
  centerMF.setVal(0.0);

  for (int i = 0; i < srcMF.nComp(); ++i) {
    MultiFab srcAliasMF(srcMF, make_alias, i, 1);
    grad_node_to_center(srcAliasMF, centerMF, invDx);

    // centerMF.FillBoundary(gm.periodicity());
    MultiFab dstAliasMF(dstMF, make_alias, i, 1);
    div_center_to_node(centerMF, dstAliasMF, invDx);
  }
}

void grad_node_to_center(const MultiFab& nodeMF, MultiFab& centerMF,
                         const Real* invDx) {
  timing_func("grad_node_to_center");
  const Real invDx_x = invDx[ix_];
  const Real invDx_y = invDx[iy_];
  const Real invDx_z = (nDim > 2) ? invDx[iz_] : 0.0;

  for (MFIter mfi(centerMF, stream_ordered_mfi(doTiling)); mfi.isValid();
       ++mfi) {
    Box box = mfi.validbox();
    box.grow(std::min(1, centerMF.nGrow()));

    const Array4<Real> center = centerMF[mfi].array();
    const Array4<Real const> node = nodeMF[mfi].const_array();

    parallel_for_omp(box, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
      int kp1 = nDim > 2 ? k + 1 : k;
      center(i, j, k, ix_) =
          0.25 * invDx_x *
          (node(i + 1, j, k) - node(i, j, k) + node(i + 1, j, kp1) -
           node(i, j, kp1) + node(i + 1, j + 1, k) - node(i, j + 1, k) +
           node(i + 1, j + 1, kp1) - node(i, j + 1, kp1));
      center(i, j, k, iy_) =
          0.25 * invDx_y *
          (node(i, j + 1, k) - node(i, j, k) + node(i, j + 1, kp1) -
           node(i, j, kp1) + node(i + 1, j + 1, k) - node(i + 1, j, k) +
           node(i + 1, j + 1, kp1) - node(i + 1, j, kp1));

      if (nDim > 2) {
        center(i, j, k, iz_) =
            0.25 * invDx_z *
            (node(i, j, kp1) - node(i, j, k) + node(i + 1, j, kp1) -
             node(i + 1, j, k) + node(i, j + 1, kp1) - node(i, j + 1, k) +
             node(i + 1, j + 1, kp1) - node(i + 1, j + 1, k));
      } else {
        center(i, j, k, iz_) = 0.0;
      }
    });
  }
}

void grad_center_to_node(const MultiFab& centerMF, MultiFab& nodeMF,
                         const Real* invDx) {
  const Real invDx_x = invDx[ix_];
  const Real invDx_y = invDx[iy_];
  const Real invDx_z = (nDim > 2) ? invDx[iz_] : 0.0;

  parallel_for_mf_omp(
      nodeMF, [](const MFIter& mfi) { return mfi.validbox(); },
      [&](const MFIter& mfi) {
        const Array4<Real> node = nodeMF[mfi].array();
        const Array4<Real const> center = centerMF[mfi].const_array();
        return [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
          int km1 = nDim > 2 ? k - 1 : k;

          node(i, j, k, ix_) =
              0.25 * invDx_x *
              (center(i, j, k) - center(i - 1, j, k) + center(i, j, km1) -
               center(i - 1, j, km1) + center(i, j - 1, k) -
               center(i - 1, j - 1, k) + center(i, j - 1, km1) -
               center(i - 1, j - 1, km1));
          node(i, j, k, iy_) =
              0.25 * invDx_y *
              (center(i, j, k) - center(i, j - 1, k) + center(i, j, km1) -
               center(i, j - 1, km1) + center(i - 1, j, k) -
               center(i - 1, j - 1, k) + center(i - 1, j, km1) -
               center(i - 1, j - 1, km1));
          if (nDim > 2) {
            node(i, j, k, iz_) =
                0.25 * invDx_z *
                (center(i, j, k) - center(i, j, km1) + center(i - 1, j, k) -
                 center(i - 1, j, km1) + center(i, j - 1, k) -
                 center(i, j - 1, km1) + center(i - 1, j - 1, k) -
                 center(i - 1, j - 1, km1));
          } else {
            node(i, j, k, iz_) = 0.0;
          }
        };
      });
}

void div_sym_tensor_center_to_node(const MultiFab& centerTensorMF,
                                   MultiFab& nodeVecMF, const Real* invDx) {
  const Real invDx_x = invDx[ix_];
  const Real invDx_y = invDx[iy_];
  const Real invDx_z = (nDim > 2) ? invDx[iz_] : 0.0;

  parallel_for_mf_omp(
      nodeVecMF, [](const MFIter& mfi) { return mfi.validbox(); },
      [&](const MFIter& mfi) {
        const Array4<Real> node = nodeVecMF[mfi].array();
        const Array4<Real const> c = centerTensorMF[mfi].const_array();
        return [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
          const int km1 = nDim > 2 ? k - 1 : k;
          auto dx_comp = [&](int comp) noexcept -> Real {
            return 0.25 * invDx_x *
                   (c(i, j, k, comp) - c(i - 1, j, k, comp) +
                    c(i, j, km1, comp) - c(i - 1, j, km1, comp) +
                    c(i, j - 1, k, comp) - c(i - 1, j - 1, k, comp) +
                    c(i, j - 1, km1, comp) - c(i - 1, j - 1, km1, comp));
          };
          auto dy_comp = [&](int comp) noexcept -> Real {
            return 0.25 * invDx_y *
                   (c(i, j, k, comp) - c(i, j - 1, k, comp) +
                    c(i, j, km1, comp) - c(i, j - 1, km1, comp) +
                    c(i - 1, j, k, comp) - c(i - 1, j - 1, k, comp) +
                    c(i - 1, j, km1, comp) - c(i - 1, j - 1, km1, comp));
          };
          auto dz_comp = [&](int comp) noexcept -> Real {
            amrex::ignore_unused(comp, invDx_z);
            if constexpr (nDim > 2) {
              return 0.25 * invDx_z *
                     (c(i, j, k, comp) - c(i, j, km1, comp) +
                      c(i - 1, j, k, comp) - c(i - 1, j, km1, comp) +
                      c(i, j - 1, k, comp) - c(i, j - 1, km1, comp) +
                      c(i - 1, j - 1, k, comp) - c(i - 1, j - 1, km1, comp));
            }
            return 0.0;
          };

          // Symmetric tensor slot order: 0=xx, 1=yy, 2=zz, 3=xy, 4=xz, 5=yz.
          node(i, j, k, ix_) = dx_comp(0) + dy_comp(3) + dz_comp(4);
          node(i, j, k, iy_) = dx_comp(3) + dy_comp(1) + dz_comp(5);
          node(i, j, k, iz_) = dx_comp(4) + dy_comp(5) + dz_comp(2);
        };
      });
}

void jacobian_center_to_node(const MultiFab& centerVecMF, MultiFab& nodeJacMF,
                             const Real* invDx) {
  for (int iDim = 0; iDim < 3; ++iDim) {
    const MultiFab centerComp(centerVecMF, amrex::make_alias, iDim, 1);
    MultiFab nodeGradComp(nodeJacMF, amrex::make_alias, iDim * 3, 3);
    grad_center_to_node(centerComp, nodeGradComp, invDx);
  }
}

void div_center_to_node(const MultiFab& centerMF, MultiFab& nodeMF,
                        const Real* invDx) {
  const Real invDx_x = invDx[ix_];
  const Real invDx_y = invDx[iy_];
  const Real invDx_z = (nDim > 2) ? invDx[iz_] : 0.0;

  for (MFIter mfi(nodeMF, stream_ordered_mfi(doTiling)); mfi.isValid(); ++mfi) {
    const Box& box = mfi.validbox();

    const Array4<Real const> center = centerMF[mfi].const_array();
    const Array4<Real> node = nodeMF[mfi].array();

    parallel_for_omp(box, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
      amrex::ignore_unused(invDx_z);
      int km1 = nDim > 2 ? k - 1 : k;
      const Real compX =
          0.25 * invDx_x *
          (center(i, j, k, ix_) - center(i - 1, j, k, ix_) +
           center(i, j, km1, ix_) - center(i - 1, j, km1, ix_) +
           center(i, j - 1, k, ix_) - center(i - 1, j - 1, k, ix_) +
           center(i, j - 1, km1, ix_) - center(i - 1, j - 1, km1, ix_));

      const Real compY =
          0.25 * invDx_y *
          (center(i, j, k, iy_) - center(i, j - 1, k, iy_) +
           center(i, j, km1, iy_) - center(i, j - 1, km1, iy_) +
           center(i - 1, j, k, iy_) - center(i - 1, j - 1, k, iy_) +
           center(i - 1, j, km1, iy_) - center(i - 1, j - 1, km1, iy_));

      Real compZ = 0.0;
      if (nDim > 2) {
        compZ = 0.25 * invDx_z *
                (center(i, j, k, iz_) - center(i, j, km1, iz_) +
                 center(i - 1, j, k, iz_) - center(i - 1, j, km1, iz_) +
                 center(i, j - 1, k, iz_) - center(i, j - 1, km1, iz_) +
                 center(i - 1, j - 1, k, iz_) - center(i - 1, j - 1, km1, iz_));
      }
      node(i, j, k) = compX + compY + compZ;
    });
  }
}

void div_node_to_center(const MultiFab& nodeMF, MultiFab& centerMF,
                        const Real* invDx) {
  const Real invDx_x = invDx[ix_];
  const Real invDx_y = invDx[iy_];
  const Real invDx_z = (nDim > 2) ? invDx[iz_] : 0.0;

  parallel_for_mf_omp(
      centerMF, [](const MFIter& mfi) { return mfi.fabbox(); },
      [&](const MFIter& mfi) {
        const Array4<Real const> node = nodeMF[mfi].const_array();
        const Array4<Real> center = centerMF[mfi].array();
        return [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
          int kp1 = nDim > 2 ? k + 1 : k;

          const Real compX =
              0.25 * invDx_x *
              (node(i + 1, j, k, ix_) - node(i, j, k, ix_) +
               node(i + 1, j, kp1, ix_) - node(i, j, kp1, ix_) +
               node(i + 1, j + 1, k, ix_) - node(i, j + 1, k, ix_) +
               node(i + 1, j + 1, kp1, ix_) - node(i, j + 1, kp1, ix_));

          const Real compY =
              0.25 * invDx_y *
              (node(i, j + 1, k, iy_) - node(i, j, k, iy_) +
               node(i, j + 1, kp1, iy_) - node(i, j, kp1, iy_) +
               node(i + 1, j + 1, k, iy_) - node(i + 1, j, k, iy_) +
               node(i + 1, j + 1, kp1, iy_) - node(i + 1, j, kp1, iy_));

          Real compZ = 0.0;
          if (nDim > 2) {
            compZ = 0.25 * invDx_z *
                    (node(i, j, kp1, iz_) - node(i, j, k, iz_) +
                     node(i + 1, j, kp1, iz_) - node(i + 1, j, k, iz_) +
                     node(i, j + 1, kp1, iz_) - node(i, j + 1, k, iz_) +
                     node(i + 1, j + 1, kp1, iz_) - node(i + 1, j + 1, k, iz_));
          }
          center(i, j, k) = compX + compY + compZ;
        };
      });
}

void div_center_to_center(const MultiFab& srcMF, MultiFab& dstMF,
                          const Real* invDx) {
  const Real invDx_x = invDx[ix_];
  const Real invDx_y = invDx[iy_];
  const Real invDx_z = (nDim > 2) ? invDx[iz_] : 0.0;

  for (MFIter mfi(dstMF, stream_ordered_mfi(doTiling)); mfi.isValid(); ++mfi) {
    Box box = mfi.validbox();
    box.grow(std::min(1, dstMF.nGrow()));

    const Array4<Real const> srcArr = srcMF[mfi].const_array();
    const Array4<Real> dstArr = dstMF[mfi].array();

    parallel_for_omp(box, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
      amrex::ignore_unused(invDx_z);
      int km1 = nDim > 2 ? k - 1 : k;
      int kp1 = nDim > 2 ? k + 1 : k;
      Real compX = 0;
      for (int kk = -1; kk < 2; ++kk) {
        int k0 = nDim > 2 ? k + kk : 0;
        for (int jj = -1; jj < 2; ++jj) {
          compX +=
              srcArr(i + 1, j + jj, k0, ix_) - srcArr(i - 1, j + jj, k0, ix_);
        }
      }
      compX *= 0.5 * invDx_x;

      Real compY = 0;
      for (int kk = -1; kk < 2; ++kk) {
        int k0 = nDim > 2 ? k + kk : 0;
        for (int ii = -1; ii < 2; ++ii) {
          compY +=
              srcArr(i + ii, j + 1, k0, iy_) - srcArr(i + ii, j - 1, k0, iy_);
        }
      }
      compY *= 0.5 * invDx_y;

      Real compZ = 0.0;
      if constexpr (nDim > 2) {
        for (int jj = -1; jj < 2; ++jj)
          for (int ii = -1; ii < 2; ++ii) {
            compZ += srcArr(i + ii, j + jj, kp1, iz_) -
                     srcArr(i + ii, j + jj, km1, iz_);
          }
        compZ *= 0.5 * invDx_z;
      }

      dstArr(i, j, k) = (compX + compY + compZ) / 9;
    });
  }
}

void print_MultiFab(const MultiFab& data, const std::string& tag, Geometry& gm,
                    int nshift) {
  AllPrint() << "-----" << tag << " begin-----" << std::endl;
  Real sum = 0;
  Real sum2 = 0;

  bool isCenter = data.ixType().cellCentered();
  bool isNode = !isCenter;

  const Box& gbx = convert(gm.Domain(), data.boxArray().ixType());

  for (MFIter mfi(data); mfi.isValid(); ++mfi) {
    const FArrayBox& fab = data[mfi];
    const Box& box = mfi.validbox();
    const Array4<const Real>& data = fab.array();

    const auto lo = lbound(box);
    const auto hi = ubound(box);

    // Avoid double counting the share edges.
    int iMax = hi.x, jMax = hi.y, kMax = hi.z;
    int iMin = lo.x, jMin = lo.y, kMin = lo.z;

    if (isNode) {
      // Avoid double counting the shared edges.
      iMax--;
      jMax--;
      kMax--;

      if ((!gm.isPeriodic(ix_)) && gbx.bigEnd(ix_) == hi.x)
        iMax++;
      if ((!gm.isPeriodic(iy_)) && gbx.bigEnd(iy_) == hi.y)
        jMax++;
      if (nDim > 2 && (!gm.isPeriodic(iz_)) && gbx.bigEnd(iz_) == hi.z)
        kMax++;
    }

    if (!gm.isPeriodic(ix_) && gbx.bigEnd(ix_) == hi.x) {
      iMax += nshift;
    }

    if (!gm.isPeriodic(iy_) && gbx.bigEnd(iy_) == hi.y) {
      jMax += nshift;
    }

    if (nDim > 2 && !gm.isPeriodic(iz_) && gbx.bigEnd(iz_) == hi.z) {
      kMax += nshift;
    }

    if (!gm.isPeriodic(ix_) && gbx.smallEnd(ix_) == lo.x) {
      iMin -= nshift;
    }

    if (!gm.isPeriodic(iy_) && gbx.smallEnd(iy_) == lo.y) {
      jMin -= nshift;
    }

    if (nDim > 2 && !gm.isPeriodic(iz_) && gbx.smallEnd(iz_) == lo.z) {
      kMin -= nshift;
    }

    for (int i = iMin; i <= iMax; ++i)
      for (int j = jMin; j <= jMax; ++j)
        for (int k = kMin; k <= kMax; ++k)
          for (int iVar = 0; iVar < data.nComp(); iVar++) {
            const Real value = data(i, j, k, iVar);
            AllPrint() << " i = " << i << " j = " << j << " k = " << k
                       << " iVar = " << iVar << " data = " << value
                       << std::endl;
            sum += value;
            sum2 += value * value;
          }
  }
  AllPrint() << "sum = " << sum << " sum2 = " << sqrt(sum2)
             << " on proc = " << ParallelDescriptor::MyProc() << std::endl;
  AllPrint() << "-----" << tag << " end-----" << std::endl;
}

void print_MultiFab(const MultiFab& data, const std::string& tag,
                    const int iVarStart, const int iVarEnd, int nshift) {
  AllPrint() << "-----" << tag << " begin-----" << std::endl;
  Real sum = 0;
  Real sum2 = 0;

  for (MFIter mfi(data); mfi.isValid(); ++mfi) {
    const FArrayBox& fab = data[mfi];
    const Box& box = mfi.validbox();
    const Array4<const Real>& data = fab.array();

    const auto lo = lbound(box);
    const auto hi = ubound(box);

    AllPrint() << "--------------------------------" << std::endl;
    for (int i = lo.x - nshift; i <= hi.x + nshift; ++i)
      for (int j = lo.y - nshift; j <= hi.y + nshift; ++j)
        for (int k = lo.z; k <= hi.z; ++k)
          for (int iVar = iVarStart; iVar < iVarEnd; iVar++) {
            const Real value = data(i, j, k, iVar);
            AllPrint() << " i = " << i << " j = " << j << " k = " << k
                       << " iVar = " << iVar << " data = " << value
                       << std::endl;
            sum += value;
            sum2 += value * value;
          }
  }
  AllPrint() << "sum = " << sum << " sum2 = " << sqrt(sum2)
             << " on proc = " << ParallelDescriptor::MyProc() << std::endl;
  AllPrint() << "-----" << tag << " end-----" << std::endl;
}

void print_MultiFab(const iMultiFab& data, const std::string& tag, int nshift) {
  AllPrint() << "-----" << tag << " begin-----" << std::endl;
  Real sum = 0;
  Real sum2 = 0;

  for (MFIter mfi(data); mfi.isValid(); ++mfi) {
    const IArrayBox& fab = data[mfi];
    const Box& box = mfi.validbox();
    const Array4<const int>& dataArr = fab.array();

    const auto lo = lbound(box);
    const auto hi = ubound(box);

    AllPrint() << "box = " << box << std::endl;

    for (int i = lo.x - nshift; i <= hi.x + nshift; ++i)
      for (int j = lo.y - nshift; j <= hi.y + nshift; ++j)
        for (int k = lo.z - nshift; k <= hi.z + nshift; ++k)
          for (int iVar = 0; iVar < data.nComp(); iVar++) {
            const Real value = dataArr(i, j, k, iVar);
            AllPrint() << " i = " << i << " j = " << j << " k = " << k
                       << " iVar = " << iVar << " data = " << value
                       << std::endl;
            sum += value;
            sum2 += value * value;
          }
  }
  AllPrint() << "sum = " << sum << " sum2 = " << sqrt(sum2)
             << " on proc = " << ParallelDescriptor::MyProc() << std::endl;
  AllPrint() << "-----" << tag << " end-----" << std::endl;
}

void curl_center_to_node(const MultiFab& centerMF, MultiFab& nodeMF,
                         const Real* invDx) {
  const Real invDx_x = invDx[ix_];
  const Real invDx_y = invDx[iy_];
  const Real invDx_z = (nDim > 2) ? invDx[iz_] : 0.0;

  const int ng = std::min(nodeMF.nGrow(), std::max(0, centerMF.nGrow() - 1));
  if constexpr (fleksUseGpu) {
    auto const& nodeArrs = nodeMF.arrays();
    auto const& centerArrs = centerMF.const_arrays();
    amrex::ParallelFor(
        nodeMF, IntVect(ng),
        [=] AMREX_GPU_DEVICE(int nb, int i, int j, int k) noexcept {
          const auto nodeArr = nodeArrs[nb];
          const auto centerArr = centerArrs[nb];
          int km1 = nDim > 2 ? k - 1 : k;
          const Real cZDY =
              0.25 * invDx_y *
              (centerArr(i, j, k, iz_) - centerArr(i, j - 1, k, iz_) +
               centerArr(i, j, km1, iz_) - centerArr(i, j - 1, km1, iz_) +
               centerArr(i - 1, j, k, iz_) - centerArr(i - 1, j - 1, k, iz_) +
               centerArr(i - 1, j, km1, iz_) -
               centerArr(i - 1, j - 1, km1, iz_));
          Real cYDZ = 0.0;
          if (nDim > 2) {
            cYDZ =
                0.25 * invDx_z *
                (centerArr(i, j, k, iy_) - centerArr(i, j, km1, iy_) +
                 centerArr(i - 1, j, k, iy_) - centerArr(i - 1, j, km1, iy_) +
                 centerArr(i, j - 1, k, iy_) - centerArr(i, j - 1, km1, iy_) +
                 centerArr(i - 1, j - 1, k, iy_) -
                 centerArr(i - 1, j - 1, km1, iy_));
          }
          Real cXDZ = 0.0;
          if (nDim > 2) {
            cXDZ =
                0.25 * invDx_z *
                (centerArr(i, j, k, ix_) - centerArr(i, j, km1, ix_) +
                 centerArr(i - 1, j, k, ix_) - centerArr(i - 1, j, km1, ix_) +
                 centerArr(i, j - 1, k, ix_) - centerArr(i, j - 1, km1, ix_) +
                 centerArr(i - 1, j - 1, k, ix_) -
                 centerArr(i - 1, j - 1, km1, ix_));
          }
          const Real cZDX =
              0.25 * invDx_x *
              (centerArr(i, j, k, iz_) - centerArr(i - 1, j, k, iz_) +
               centerArr(i, j, km1, iz_) - centerArr(i - 1, j, km1, iz_) +
               centerArr(i, j - 1, k, iz_) - centerArr(i - 1, j - 1, k, iz_) +
               centerArr(i, j - 1, km1, iz_) -
               centerArr(i - 1, j - 1, km1, iz_));
          const Real cYDX =
              0.25 * invDx_x *
              (centerArr(i, j, k, iy_) - centerArr(i - 1, j, k, iy_) +
               centerArr(i, j, km1, iy_) - centerArr(i - 1, j, km1, iy_) +
               centerArr(i, j - 1, k, iy_) - centerArr(i - 1, j - 1, k, iy_) +
               centerArr(i, j - 1, km1, iy_) -
               centerArr(i - 1, j - 1, km1, iy_));
          const Real cXDY =
              0.25 * invDx_y *
              (centerArr(i, j, k, ix_) - centerArr(i, j - 1, k, ix_) +
               centerArr(i, j, km1, ix_) - centerArr(i, j - 1, km1, ix_) +
               centerArr(i - 1, j, k, ix_) - centerArr(i - 1, j - 1, k, ix_) +
               centerArr(i - 1, j, km1, ix_) -
               centerArr(i - 1, j - 1, km1, ix_));

          nodeArr(i, j, k, ix_) = cZDY - cYDZ;
          nodeArr(i, j, k, iy_) = cXDZ - cZDX;
          nodeArr(i, j, k, iz_) = cYDX - cXDY;
        });
  } else {
    parallel_for_mf_omp(
        nodeMF,
        [ng](const MFIter& mfi) { return amrex::grow(mfi.validbox(), ng); },
        [&](const MFIter& mfi) {
          const Array4<Real> nodeArr = nodeMF[mfi].array();
          const Array4<Real const> centerArr = centerMF[mfi].const_array();
          return [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
            int km1 = nDim > 2 ? k - 1 : k;
            const Real cZDY =
                0.25 * invDx_y *
                (centerArr(i, j, k, iz_) - centerArr(i, j - 1, k, iz_) +
                 centerArr(i, j, km1, iz_) - centerArr(i, j - 1, km1, iz_) +
                 centerArr(i - 1, j, k, iz_) - centerArr(i - 1, j - 1, k, iz_) +
                 centerArr(i - 1, j, km1, iz_) -
                 centerArr(i - 1, j - 1, km1, iz_));
            Real cYDZ = 0.0;
            if (nDim > 2) {
              cYDZ =
                  0.25 * invDx_z *
                  (centerArr(i, j, k, iy_) - centerArr(i, j, km1, iy_) +
                   centerArr(i - 1, j, k, iy_) - centerArr(i - 1, j, km1, iy_) +
                   centerArr(i, j - 1, k, iy_) - centerArr(i, j - 1, km1, iy_) +
                   centerArr(i - 1, j - 1, k, iy_) -
                   centerArr(i - 1, j - 1, km1, iy_));
            }
            // curl - Y
            Real cXDZ = 0.0;
            if (nDim > 2) {
              cXDZ =
                  0.25 * invDx_z *
                  (centerArr(i, j, k, ix_) - centerArr(i, j, km1, ix_) +
                   centerArr(i - 1, j, k, ix_) - centerArr(i - 1, j, km1, ix_) +
                   centerArr(i, j - 1, k, ix_) - centerArr(i, j - 1, km1, ix_) +
                   centerArr(i - 1, j - 1, k, ix_) -
                   centerArr(i - 1, j - 1, km1, ix_));
            }

            const Real cZDX =
                0.25 * invDx_x *
                (centerArr(i, j, k, iz_) - centerArr(i - 1, j, k, iz_) +
                 centerArr(i, j, km1, iz_) - centerArr(i - 1, j, km1, iz_) +
                 centerArr(i, j - 1, k, iz_) - centerArr(i - 1, j - 1, k, iz_) +
                 centerArr(i, j - 1, km1, iz_) -
                 centerArr(i - 1, j - 1, km1, iz_));

            // curl - Z
            const Real cYDX =
                0.25 * invDx_x *
                (centerArr(i, j, k, iy_) - centerArr(i - 1, j, k, iy_) +
                 centerArr(i, j, km1, iy_) - centerArr(i - 1, j, km1, iy_) +
                 centerArr(i, j - 1, k, iy_) - centerArr(i - 1, j - 1, k, iy_) +
                 centerArr(i, j - 1, km1, iy_) -
                 centerArr(i - 1, j - 1, km1, iy_));

            const Real cXDY =
                0.25 * invDx_y *
                (centerArr(i, j, k, ix_) - centerArr(i, j - 1, k, ix_) +
                 centerArr(i, j, km1, ix_) - centerArr(i, j - 1, km1, ix_) +
                 centerArr(i - 1, j, k, ix_) - centerArr(i - 1, j - 1, k, ix_) +
                 centerArr(i - 1, j, km1, ix_) -
                 centerArr(i - 1, j - 1, km1, ix_));

            nodeArr(i, j, k, ix_) = cZDY - cYDZ;
            nodeArr(i, j, k, iy_) = cXDZ - cZDX;
            nodeArr(i, j, k, iz_) = cYDX - cXDY;
          };
        });
  }
}

void curl_node_to_center(const MultiFab& nodeMF, MultiFab& centerMF,
                         const Real* invDx) {
  const Real invDx_x = invDx[ix_];
  const Real invDx_y = invDx[iy_];
  const Real invDx_z = (nDim > 2) ? invDx[iz_] : 0.0;

  const int ng = std::min(centerMF.nGrow(), std::max(0, nodeMF.nGrow() - 1));
  if constexpr (fleksUseGpu) {
    auto const& centerArrs = centerMF.arrays();
    auto const& nodeArrs = nodeMF.const_arrays();
    amrex::ParallelFor(
        centerMF, IntVect(ng),
        [=] AMREX_GPU_DEVICE(int nb, int i, int j, int k) noexcept {
          const auto centerArr = centerArrs[nb];
          const auto nodeArr = nodeArrs[nb];
          int kp1 = nDim > 2 ? k + 1 : k;
          const Real cZDY =
              0.25 * invDx_y *
              (nodeArr(i, j + 1, k, iz_) - nodeArr(i, j, k, iz_) +
               nodeArr(i, j + 1, kp1, iz_) - nodeArr(i, j, kp1, iz_) +
               nodeArr(i + 1, j + 1, k, iz_) - nodeArr(i + 1, j, k, iz_) +
               nodeArr(i + 1, j + 1, kp1, iz_) - nodeArr(i + 1, j, kp1, iz_));
          Real cYDZ = 0.0;
          if (nDim > 2) {
            cYDZ = 0.25 * invDx_z *
                   (nodeArr(i, j, kp1, iy_) - nodeArr(i, j, k, iy_) +
                    nodeArr(i + 1, j, kp1, iy_) - nodeArr(i + 1, j, k, iy_) +
                    nodeArr(i, j + 1, kp1, iy_) - nodeArr(i, j + 1, k, iy_) +
                    nodeArr(i + 1, j + 1, kp1, iy_) -
                    nodeArr(i + 1, j + 1, k, iy_));
          }
          Real cXDZ = 0.0;
          if (nDim > 2) {
            cXDZ = 0.25 * invDx_z *
                   (nodeArr(i, j, kp1, ix_) - nodeArr(i, j, k, ix_) +
                    nodeArr(i + 1, j, kp1, ix_) - nodeArr(i + 1, j, k, ix_) +
                    nodeArr(i, j + 1, kp1, ix_) - nodeArr(i, j + 1, k, ix_) +
                    nodeArr(i + 1, j + 1, kp1, ix_) -
                    nodeArr(i + 1, j + 1, k, ix_));
          }
          const Real cZDX =
              0.25 * invDx_x *
              (nodeArr(i + 1, j, k, iz_) - nodeArr(i, j, k, iz_) +
               nodeArr(i + 1, j, kp1, iz_) - nodeArr(i, j, kp1, iz_) +
               nodeArr(i + 1, j + 1, k, iz_) - nodeArr(i, j + 1, k, iz_) +
               nodeArr(i + 1, j + 1, kp1, iz_) - nodeArr(i, j + 1, kp1, iz_));
          const Real cYDX =
              0.25 * invDx_x *
              (nodeArr(i + 1, j, k, iy_) - nodeArr(i, j, k, iy_) +
               nodeArr(i + 1, j, kp1, iy_) - nodeArr(i, j, kp1, iy_) +
               nodeArr(i + 1, j + 1, k, iy_) - nodeArr(i, j + 1, k, iy_) +
               nodeArr(i + 1, j + 1, kp1, iy_) - nodeArr(i, j + 1, kp1, iy_));
          const Real cXDY =
              0.25 * invDx_y *
              (nodeArr(i, j + 1, k, ix_) - nodeArr(i, j, k, ix_) +
               nodeArr(i, j + 1, kp1, ix_) - nodeArr(i, j, kp1, ix_) +
               nodeArr(i + 1, j + 1, k, ix_) - nodeArr(i + 1, j, k, ix_) +
               nodeArr(i + 1, j + 1, kp1, ix_) - nodeArr(i + 1, j, kp1, ix_));

          centerArr(i, j, k, ix_) = cZDY - cYDZ;
          centerArr(i, j, k, iy_) = cXDZ - cZDX;
          centerArr(i, j, k, iz_) = cYDX - cXDY;
        });
  } else {
    parallel_for_mf_omp(
        centerMF,
        [ng](const MFIter& mfi) { return amrex::grow(mfi.validbox(), ng); },
        [&](const MFIter& mfi) {
          const Array4<Real> centerArr = centerMF[mfi].array();
          const Array4<Real const> nodeArr = nodeMF[mfi].const_array();
          return [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
            int kp1 = nDim > 2 ? k + 1 : k;
            const Real cZDY =
                0.25 * invDx_y *
                (nodeArr(i, j + 1, k, iz_) - nodeArr(i, j, k, iz_) +
                 nodeArr(i, j + 1, kp1, iz_) - nodeArr(i, j, kp1, iz_) +
                 nodeArr(i + 1, j + 1, k, iz_) - nodeArr(i + 1, j, k, iz_) +
                 nodeArr(i + 1, j + 1, kp1, iz_) - nodeArr(i + 1, j, kp1, iz_));
            Real cYDZ = 0.0;
            if (nDim > 2) {
              cYDZ = 0.25 * invDx_z *
                     (nodeArr(i, j, kp1, iy_) - nodeArr(i, j, k, iy_) +
                      nodeArr(i + 1, j, kp1, iy_) - nodeArr(i + 1, j, k, iy_) +
                      nodeArr(i, j + 1, kp1, iy_) - nodeArr(i, j + 1, k, iy_) +
                      nodeArr(i + 1, j + 1, kp1, iy_) -
                      nodeArr(i + 1, j + 1, k, iy_));
            }
            // curl - Y
            Real cXDZ = 0.0;
            if (nDim > 2) {
              cXDZ = 0.25 * invDx_z *
                     (nodeArr(i, j, kp1, ix_) - nodeArr(i, j, k, ix_) +
                      nodeArr(i + 1, j, kp1, ix_) - nodeArr(i + 1, j, k, ix_) +
                      nodeArr(i, j + 1, kp1, ix_) - nodeArr(i, j + 1, k, ix_) +
                      nodeArr(i + 1, j + 1, kp1, ix_) -
                      nodeArr(i + 1, j + 1, k, ix_));
            }

            const Real cZDX =
                0.25 * invDx_x *
                (nodeArr(i + 1, j, k, iz_) - nodeArr(i, j, k, iz_) +
                 nodeArr(i + 1, j, kp1, iz_) - nodeArr(i, j, kp1, iz_) +
                 nodeArr(i + 1, j + 1, k, iz_) - nodeArr(i, j + 1, k, iz_) +
                 nodeArr(i + 1, j + 1, kp1, iz_) - nodeArr(i, j + 1, kp1, iz_));

            // curl - Z
            const Real cYDX =
                0.25 * invDx_x *
                (nodeArr(i + 1, j, k, iy_) - nodeArr(i, j, k, iy_) +
                 nodeArr(i + 1, j, kp1, iy_) - nodeArr(i, j, kp1, iy_) +
                 nodeArr(i + 1, j + 1, k, iy_) - nodeArr(i, j + 1, k, iy_) +
                 nodeArr(i + 1, j + 1, kp1, iy_) - nodeArr(i, j + 1, kp1, iy_));

            const Real cXDY =
                0.25 * invDx_y *
                (nodeArr(i, j + 1, k, ix_) - nodeArr(i, j, k, ix_) +
                 nodeArr(i, j + 1, kp1, ix_) - nodeArr(i, j, kp1, ix_) +
                 nodeArr(i + 1, j + 1, k, ix_) - nodeArr(i + 1, j, k, ix_) +
                 nodeArr(i + 1, j + 1, kp1, ix_) - nodeArr(i + 1, j, kp1, ix_));

            centerArr(i, j, k, ix_) = cZDY - cYDZ;
            centerArr(i, j, k, iy_) = cXDZ - cZDX;
            centerArr(i, j, k, iz_) = cYDX - cXDY;
          };
        });
  }
}

void average_center_to_node(const MultiFab& centerMF, MultiFab& nodeMF) {
  const int ng = std::min(nodeMF.nGrow(), std::max(0, centerMF.nGrow() - 1));
  if constexpr (fleksUseGpu) {
    auto const& nodeArrs = nodeMF.arrays();
    auto const& centerArrs = centerMF.const_arrays();
    amrex::ParallelFor(
        nodeMF, IntVect(ng), centerMF.nComp(),
        [=] AMREX_GPU_DEVICE(int nb, int i, int j, int k, int iVar) noexcept {
          const auto nodeArr = nodeArrs[nb];
          const auto centerArr = centerArrs[nb];
          int km1 = nDim > 2 ? k - 1 : k;
          nodeArr(i, j, k, iVar) =
              0.125 *
              (centerArr(i - 1, j - 1, km1, iVar) +
               centerArr(i - 1, j - 1, k, iVar) +
               centerArr(i - 1, j, km1, iVar) + centerArr(i - 1, j, k, iVar) +
               centerArr(i, j - 1, km1, iVar) + centerArr(i, j - 1, k, iVar) +
               centerArr(i, j, km1, iVar) + centerArr(i, j, k, iVar));
        });
  } else {
    parallel_for_mf_omp(
        nodeMF, centerMF.nComp(),
        [ng](const MFIter& mfi) { return amrex::grow(mfi.validbox(), ng); },
        [&](const MFIter& mfi) {
          const Array4<Real> nodeArr = nodeMF[mfi].array();
          const Array4<Real const> centerArr = centerMF[mfi].const_array();
          return [=] AMREX_GPU_DEVICE(int i, int j, int k, int iVar) noexcept {
            int km1 = nDim > 2 ? k - 1 : k;
            nodeArr(i, j, k, iVar) =
                0.125 *
                (centerArr(i - 1, j - 1, km1, iVar) +
                 centerArr(i - 1, j - 1, k, iVar) +
                 centerArr(i - 1, j, km1, iVar) + centerArr(i - 1, j, k, iVar) +
                 centerArr(i, j - 1, km1, iVar) + centerArr(i, j - 1, k, iVar) +
                 centerArr(i, j, km1, iVar) + centerArr(i, j, k, iVar));
          };
        });
  }
}

void average_node_to_center(const MultiFab& nodeMF, MultiFab& centerMF) {
  // Average the 2^nDim corner nodes into each cell center. The node index at a
  // cell (i,j,k) is: (i,j,k), (i+1,j,k), (i,j+1,k), ... For 2D (nDim == 2) the
  // z extent is a dummy (k is constant), so the average reduces to the 4 corner
  // nodes. The factor is 1/(2^nDim).
  const Real inv2d = (nDim > 2) ? 0.125 : 0.25;
  for (MFIter mfi(centerMF, stream_ordered_mfi(doTiling)); mfi.isValid();
       ++mfi) {
    Box box = mfi.validbox();

    const Array4<Real> centerArr = centerMF[mfi].array();
    const Array4<Real const> nodeArr = nodeMF[mfi].const_array();

    parallel_for_omp(
        box, centerMF.nComp(),
        [=] AMREX_GPU_DEVICE(int i, int j, int k, int iVar) noexcept {
          if (nDim > 2) {
            centerArr(i, j, k, iVar) =
                inv2d *
                (nodeArr(i, j, k, iVar) + nodeArr(i + 1, j, k, iVar) +
                 nodeArr(i, j + 1, k, iVar) + nodeArr(i + 1, j + 1, k, iVar) +
                 nodeArr(i, j, k + 1, iVar) + nodeArr(i + 1, j, k + 1, iVar) +
                 nodeArr(i, j + 1, k + 1, iVar) +
                 nodeArr(i + 1, j + 1, k + 1, iVar));
          } else {
            centerArr(i, j, k, iVar) =
                inv2d *
                (nodeArr(i, j, k, iVar) + nodeArr(i + 1, j, k, iVar) +
                 nodeArr(i, j + 1, k, iVar) + nodeArr(i + 1, j + 1, k, iVar));
          }
        });
  }
}

void lap_center_to_center(const MultiFab& centerMF, MultiFab& centerMFout,
                          const Real* invDx) {
  const Real ix2 = invDx[ix_] * invDx[ix_];
  const Real iy2 = invDx[iy_] * invDx[iy_];
  const Real iz2 = (nDim > 2) ? invDx[iz_] * invDx[iz_] : 0.0;

  for (MFIter mfi(centerMFout, stream_ordered_mfi(doTiling)); mfi.isValid();
       ++mfi) {
    const int ng =
        std::min(centerMFout.nGrow(), std::max(0, centerMF.nGrow() - 1));
    Box box = mfi.validbox();
    box.grow(ng);

    const Array4<Real> outArr = centerMFout[mfi].array();
    const Array4<Real const> inArr = centerMF[mfi].const_array();

    parallel_for_omp(
        box, centerMF.nComp(),
        [=] AMREX_GPU_DEVICE(int i, int j, int k, int iVar) noexcept {
          Real lap =
              ix2 * (inArr(i + 1, j, k, iVar) - 2.0 * inArr(i, j, k, iVar) +
                     inArr(i - 1, j, k, iVar)) +
              iy2 * (inArr(i, j + 1, k, iVar) - 2.0 * inArr(i, j, k, iVar) +
                     inArr(i, j - 1, k, iVar));
          if (nDim > 2) {
            lap +=
                iz2 * (inArr(i, j, k + 1, iVar) - 2.0 * inArr(i, j, k, iVar) +
                       inArr(i, j, k - 1, iVar));
          }
          outArr(i, j, k, iVar) = lap;
        });
  }
}
