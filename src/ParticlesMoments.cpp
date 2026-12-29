#include <cstdlib>

#include <AMReX_ParReduce.H>
#include <AMReX_ParticleInterpolators.H>
#include <AMReX_ParticleReduce.H>

#include "GpuBackend.h"
#include "GridUtility.h"
#include "InitialCondition.h"
#include "Morton.h"
#include "Particles.h"
#include "SWMFInterface.h"
#include "Timer.h"
#include "Utility.h"

using namespace amrex;

namespace fleks_deposit_detail {

inline int ceil_log2_u32(std::uint32_t v) noexcept {
  int bits = 0;
  std::uint32_t p = 1;
  while (p < v && bits < 32) {
    p <<= 1;
    ++bits;
  }
  return bits > 0 ? bits : 1;
}

AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void fill_particle_moments(
    Real up, Real vp, Real wp, Real qp, Real pMoments[nMoments]) noexcept {
  pMoments[iNum_] = Real(1.0);
  pMoments[iRho_] = qp;
  const Real mx = qp * up;
  const Real my = qp * vp;
  const Real mz = qp * wp;
  pMoments[iMx_] = mx;
  pMoments[iMy_] = my;
  pMoments[iMz_] = mz;
  pMoments[iPxx_] = mx * up;
  pMoments[iPyy_] = my * vp;
  pMoments[iPzz_] = mz * wp;
  pMoments[iPxy_] = mx * vp;
  pMoments[iPxz_] = mx * wp;
  pMoments[iPyz_] = my * wp;
}

} // namespace fleks_deposit_detail

namespace {

AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void deposit_charge(
    Array4<Real> const& chargeArr, const IntVect& loIdx,
    const Real coef[2][2][2], Real charge, const Dim3& lo, const Dim3& hi) {
  for (int kk = lo.z; kk <= hi.z; ++kk)
    for (int jj = lo.y; jj <= hi.y; ++jj)
      for (int ii = lo.x; ii <= hi.x; ++ii) {
        const IntVect ijk = { AMREX_D_DECL(loIdx[ix_] + ii, loIdx[iy_] + jj,
                                           loIdx[iz_] + kk) };
        chargeArr(ijk) += coef[ii][jj][kk] * charge;
      }
}

} // namespace

template <int NStructReal, int NStructInt>
void Particles<NStructReal, NStructInt>::sum_to_center(MultiFab& netChargeMF,
                                                       CenterMMFab& centerMM,
                                                       bool doNetChargeOnly,
                                                       int iLev) {
  timing_func("Pts::sum_to_center");

  const auto plo = Geom(iLev).ProbLoArray();
  const auto dxi = Geom(iLev).InvCellSizeArray();
  const Real invV = invVol[iLev];
  const int iqp = iqp_;

  const auto fabTable =
      build_local_fab_table(netChargeMF, [&](const MFIter& mfi) {
        return std::pair{ netChargeMF[mfi].array(), centerMM[mfi].array() };
      });

  deposit_cell_tiles_colored(
      *this, iLev, 3,
      [&](const auto& item, int /*ord*/, auto checkHomeTag,
          bool strayPass) -> bool {
        const auto& [chargeArr, mmArr] = fabTable[item.grid];
        const AoS& particles = item.ptile->GetArrayOfStructs();
        bool foundStray = false;

        for (const auto& p : particles) {
          /*
          Q: Why do not check p.id() < 0?
          A: IDs of ghost cell particles are set to -1 inside
          divE_correct_position(), but these particles should be take into
          account here.
          */
          ParticleInterpolator::Linear interp(p, plo, dxi);
          const IntVect loIdx(
              AMREX_D_DECL(interp.index[0], interp.index[1], interp.index[2]));
          if constexpr (decltype(checkHomeTag)::value) {
            const bool isHome = AMREX_D_TERM(
                (loIdx[0] == item.cell[0] - 1 || loIdx[0] == item.cell[0]),
                &&(loIdx[1] == item.cell[1] - 1 || loIdx[1] == item.cell[1]),
                &&(loIdx[2] == item.cell[2] - 1 || loIdx[2] == item.cell[2]));
            if (!strayPass) {
              if (!isHome) {
                foundStray = true;
                continue;
              }
            } else if (isHome) {
              continue;
            }
          }

          // Plain host lambda: deposit_cell_tiles_colored runs on CPU only.
          interp.ParticleToMesh(p, chargeArr, 0, 0, 1,
                                [=](const ParticleType& part, int /*comp*/) {
                                  return part.rdata(iqp) * invV;
                                });

          if (!doNetChargeOnly) {
            const RealVect dShift(
                AMREX_D_DECL(interp.w[1], interp.w[3], interp.w[5]));
            accumulate_mass_matrix_contribution(iLev, loIdx, dShift,
                                                p.rdata(iqp), mmArr);
          }
        } // for p
        return foundStray;
      });
}

//==========================================================

template <int NStructReal, int NStructInt>
void Particles<NStructReal, NStructInt>::sum_to_center_amr(
    MultiFab& netChargeMF, MultiFab& jc, MultiFab& jf, CenterMMFab& centerMM,
    bool doNetChargeOnly, int iLev) {
  timing_func("Pts::sum_to_center");

  int finer_level = iLev + 1;
  int coarser_level = iLev - 1;
  if (iLev == 0) {
    coarser_level = iLev;
  }
  if (iLev == (n_lev() - 1)) {
    finer_level = iLev;
  }
  for (int nLev = finer_level; nLev >= coarser_level; nLev--) {
    if (iLev == nLev) {
      deposit_cell_tiles_colored(
          *this, nLev, 3,
          [&](const auto& item, int /*ord*/, bool strayPass) -> bool {
            Array4<Real> const& chargeArr = netChargeMF[item.grid].array();
            Array4<RealCMM> const& mmArr = centerMM[item.grid].array();
            const Array4<int const>& status =
                cell_status(nLev)[item.grid].array();
            const AoS& particles = item.ptile->GetArrayOfStructs();
            const Dim3 lo = init_dim3(0);
            const Dim3 hi = init_dim3(1);
            bool foundStray = false;
            for (const auto& p : particles) {
              const Real qp = p.rdata(iqp_);
              IntVect loIdx;
              RealVect dShift;
              Real coef[2][2][2];
              find_cell_interpolation(p.pos(), Geom(iLev).ProbLo(),
                                      Geom(iLev).InvCellSize(), loIdx, dShift,
                                      coef);
              const bool isHome = AMREX_D_TERM(
                  (loIdx[0] == item.cell[0] - 1 || loIdx[0] == item.cell[0]),
                  &&(loIdx[1] == item.cell[1] - 1 || loIdx[1] == item.cell[1]),
                  &&(loIdx[2] == item.cell[2] - 1 || loIdx[2] == item.cell[2]));
              if (!strayPass) {
                if (!isHome) {
                  foundStray = true;
                  continue;
                }
              } else if (isHome) {
                continue;
              }
              const Real cTmp = qp * invVol[iLev];
              deposit_charge(chargeArr, loIdx, coef, cTmp, lo, hi);

              bool skipParticle = false;
              if (n_lev() > 1) {
                skipParticle = skip_particle_for_dive_cleaning(
                    p.pos(), Geom(iLev), iLev, status,
                    bc.has(ParticleBC::coupled), diveSkipNearRefinement);
              }
              if (!doNetChargeOnly && !skipParticle) {
                accumulate_mass_matrix_contribution(iLev, loIdx, dShift, qp,
                                                    mmArr);
              }
            }
            return foundStray;
          });
    }
    if (nLev > iLev) {
      deposit_cell_tiles_colored(
          *this, nLev, 6,
          [&](const auto& item, int /*ord*/, bool strayPass) -> bool {
            Array4<Real> const& chargeArr = jf[item.grid].array();
            const Array4<int const>& status =
                cell_status(nLev)[item.grid].array();
            const AoS& particles = item.ptile->GetArrayOfStructs();
            const Dim3 lo = init_dim3(0);
            const Dim3 hi = init_dim3(1);
            const IntVect cCell = amrex::coarsen(item.cell, 2);
            bool foundStray = false;
            for (const auto& p : particles) {
              const Real qp = p.rdata(iqp_);
              IntVect loIdx;
              RealVect dShift;
              IntVect realIdx;
              RealVect tmprv;
              find_cell_index_exp(p.pos(), Geom(nLev).ProbLo(),
                                  Geom(nLev).InvCellSize(), realIdx, tmprv);
              if (nLev == iLev || (bit::is_refined_neighbour(status(realIdx)) ||
                                   bit::is_lev_edge(status(realIdx)))) {
                Real coef[2][2][2];
                find_cell_interpolation(p.pos(), Geom(iLev).ProbLo(),
                                        Geom(iLev).InvCellSize(), loIdx, dShift,
                                        coef);
                const bool isHome = AMREX_D_TERM(
                    (loIdx[0] == cCell[0] - 1 || loIdx[0] == cCell[0]),
                    &&(loIdx[1] == cCell[1] - 1 || loIdx[1] == cCell[1]),
                    &&(loIdx[2] == cCell[2] - 1 || loIdx[2] == cCell[2]));
                if (!strayPass) {
                  if (!isHome) {
                    foundStray = true;
                    continue;
                  }
                } else if (isHome) {
                  continue;
                }
                const Real cTmp = qp * invVol[iLev];
                deposit_charge(chargeArr, loIdx, coef, cTmp, lo, hi);
              }
            }
            return foundStray;
          });
    }
    if (nLev < iLev) {
      deposit_cell_tiles_colored(
          *this, nLev, 3,
          [&](const auto& item, int /*ord*/, bool strayPass) -> bool {
            Array4<Real> const& chargeArr = jc[item.grid].array();
            const Array4<int const>& status =
                cell_status(nLev)[item.grid].array();
            const AoS& particles = item.ptile->GetArrayOfStructs();
            const Dim3 lo = init_dim3(0);
            const Dim3 hi = init_dim3(1);
            bool foundStray = false;
            for (const auto& p : particles) {
              const Real qp = p.rdata(iqp_);
              IntVect loIdx;
              RealVect dShift;
              IntVect realIdx;
              RealVect tmprv;
              find_cell_index_exp(p.pos(), Geom(nLev).ProbLo(),
                                  Geom(nLev).InvCellSize(), realIdx, tmprv);
              if (nLev == iLev || (bit::is_refined_neighbour(status(realIdx)) ||
                                   bit::is_lev_edge(status(realIdx)))) {
                Real coef[2][2][2];
                find_cell_interpolation(p.pos(), Geom(iLev).ProbLo(),
                                        Geom(iLev).InvCellSize(), loIdx, dShift,
                                        coef);
                const bool isHome =
                    AMREX_D_TERM((loIdx[0] >= 2 * item.cell[0] - 1 &&
                                  loIdx[0] <= 2 * item.cell[0] + 1),
                                 &&(loIdx[1] >= 2 * item.cell[1] - 1 &&
                                    loIdx[1] <= 2 * item.cell[1] + 1),
                                 &&(loIdx[2] >= 2 * item.cell[2] - 1 &&
                                    loIdx[2] <= 2 * item.cell[2] + 1));
                if (!strayPass) {
                  if (!isHome) {
                    foundStray = true;
                    continue;
                  }
                } else if (isHome) {
                  continue;
                }
                const Real cTmp = qp * invVol[iLev];
                deposit_charge(chargeArr, loIdx, coef, cTmp, lo, hi);
              }
            }
            return foundStray;
          });
    }
  }
}

//==========================================================

template <int NStructReal, int NStructInt>
std::array<Real, 5> Particles<NStructReal, NStructInt>::total_moments(
    bool localOnly) {
  timing_func("Pts::total_moments");

  const int iup = iup_;
  const int ivp = ivp_;
  const int iwp = iwp_;
  const int iqp = iqp_;

  amrex::ReduceOps<ReduceOpSum, ReduceOpSum, ReduceOpSum, ReduceOpSum,
                   ReduceOpSum>
      reduce_ops;

  Real sum0 = 0.0, sum1 = 0.0, sum2 = 0.0, sum3 = 0.0, sum4 = 0.0;

  for (int iLev = 0; iLev < n_lev(); ++iLev) {
    if constexpr (!fleksUseGpu) {
      // CPU: thread-count independent summation order.
      const auto r = deterministic_particle_sum<5>(
          *this, iLev, [=](const ParticleType& p, std::array<Real, 5>& s) {
            if (p.id() < 0)
              return;
            const Real up = p.rdata(iup);
            const Real vp = p.rdata(ivp);
            const Real wp = p.rdata(iwp);
            const Real qp = p.rdata(iqp);
            s[0] += qp;
            s[1] += qp * up;
            s[2] += qp * vp;
            s[3] += qp * wp;
            s[4] += 0.5 * qp * (up * up + vp * vp + wp * wp);
          });
      sum0 += r[0];
      sum1 += r[1];
      sum2 += r[2];
      sum3 += r[3];
      sum4 += r[4];
      continue;
    }
    auto r = amrex::ParticleReduce<ReduceData<Real, Real, Real, Real, Real> >(
        *this, iLev,
        [=] AMREX_GPU_DEVICE(const ParticleType& p)
            noexcept -> amrex::GpuTuple<Real, Real, Real, Real, Real> {
              if (p.id() < 0) {
                return { 0.0, 0.0, 0.0, 0.0, 0.0 };
              }
              const Real up = p.rdata(iup);
              const Real vp = p.rdata(ivp);
              const Real wp = p.rdata(iwp);
              const Real qp = p.rdata(iqp);
              return { qp, qp * up, qp * vp, qp * wp,
                       0.5 * qp * (up * up + vp * vp + wp * wp) };
            },
        reduce_ops);

    sum0 += amrex::get<0>(r);
    sum1 += amrex::get<1>(r);
    sum2 += amrex::get<2>(r);
    sum3 += amrex::get<3>(r);
    sum4 += amrex::get<4>(r);
  }

  const Real factor = qomSign * get_mass();
  std::array<Real, 5> sum = { sum0 * factor, sum1 * factor, sum2 * factor,
                              sum3 * factor, sum4 * factor };

  if (!localOnly) {
    ParallelDescriptor::ReduceRealSum(sum.data(), sum.size(),
                                      ParallelDescriptor::IOProcessorNumber());
  }

  return sum;
}

//==========================================================

//==========================================================
// Mirror boundary condition for a node-centered deposit at non-periodic
// uncoupled walls (see the comment in sum_moments): double the edge node (or
// clear it for an odd component at a reflecting wall) and clear the first
// ghost-node layer. At a reflecting wall the ghost layer is first folded onto
// the first interior node with the same parity: it holds the part of the
// charge-conserving current of a particle that crossed the wall before it was
// mirrored, and the folded current is that of the reflected path (image
// method). isVector selects the parity rule: components (x, y, z) of a vector
// (odd: the normal one) instead of the moment layout (odd: normal momentum
// and normal-shear stresses).
template <int NStructReal, int NStructInt>
void Particles<NStructReal, NStructInt>::fold_wall_ghost_nodes(MultiFab& mf,
                                                               int iLev,
                                                               bool isVector) {
  if (Geom(iLev).isAllPeriodic() || mf.nGrow() == 0)
    return;

  const Box& dom = Geom(iLev).Domain();
  const int nCompMF = mf.nComp();
  for (MFIter mfi(mf, stream_ordered_mfi()); mfi.isValid(); ++mfi) {
    const Box& bx = mfi.validbox();
    Array4<Real> const& arr = mf[mfi].array();

    for (int iDim = 0; iDim < nDim; ++iDim) {
      if (Geom(iLev).isPeriodic(iDim))
        continue;

      for (int side = 0; side < 2; ++side) {
        const bool isLo = (side == 0);
        const int faceBc = isLo ? bc.lo[iDim] : bc.hi[iDim];
        // A particle face can no longer be `conducting`: that is a
        // field-only type, and on the particle side it is mapped to
        // `reflect` at parse time. The fold set covers all uncoupled,
        // non-periodic faces (reflect, inflow, outflow, vacuum, absorb)
        // where no exterior ghost particles exist to deposit into the
        // boundary node.
        const bool doFold =
            (faceBc == ParticleBC::reflect || faceBc == ParticleBC::inflow ||
             ParticleBC::is_outflow(static_cast<ParticleBC::Type>(faceBc)) ||
             faceBc == ParticleBC::vacuum || faceBc == ParticleBC::absorb);
        if (!doFold)
          continue;

        // NOTE: momentsMF is NODE-centered (nGrids = convert(cGrids,
        // nodeVector)), whose domain box extends one node beyond the
        // cell-centered Geometry box on the hi side.  The edge NODE is
        // dom.smallEnd (lo) or dom.bigEnd+1 (hi); using dom.bigEnd would
        // hit the second-last node and skip the real edge tile.
        const int domEdge = isLo ? dom.smallEnd(iDim) : dom.bigEnd(iDim) + 1;
        const int tileEdge = isLo ? bx.smallEnd(iDim) : bx.bigEnd(iDim);
        if (tileEdge != domEdge)
          continue;

        // Strip of the first ghost-node layer just outside the domain,
        // spanning the full transverse extent of this FAB (valid +
        // transverse ghosts).  Mirror the edge node into it, fold it into
        // the edge node (doubling), then clear the ghost.
        const Box& fbx = mfi.fabbox();
        IntVect gs = fbx.smallEnd();
        IntVect ge = fbx.bigEnd();
        gs[iDim] = domEdge + (isLo ? -1 : 1);
        ge[iDim] = gs[iDim];
        const Box strip(gs, ge);

        const bool isReflect = (faceBc == ParticleBC::reflect);

        parallel_for_omp(
            strip, nCompMF, [=] AMREX_GPU_DEVICE(int i, int j, int k, int c) {
              // Odd parity components relative to iDim under
              // specular reflection: normal momentum and
              // off-diagonal normal-shear stresses.
              bool isOdd = false;
              if (isVector) {
                isOdd = (c == iDim);
              } else if (iDim == 0) {
                isOdd = (c == iMx_ || c == iPxy_ || c == iPxz_);
              } else if (iDim == 1) {
                isOdd = (c == iMy_ || c == iPxy_ || c == iPyz_);
              } else if (iDim == 2) {
                isOdd = (c == iMz_ || c == iPxz_ || c == iPyz_);
              }

#if (AMREX_SPACEDIM == 2)
              int ei = i, ej = j;
              if (iDim == 0)
                ei = domEdge;
              if (iDim == 1)
                ej = domEdge;
              const Real val = arr(ei, ej, 0, c);
              if (isReflect && isOdd) {
                arr(ei, ej, 0, c) = 0.0;
              } else {
                arr(ei, ej, 0, c) += val; // fold mirror back -> 2x
              }
              if (isReflect) {
                const int ii = iDim == 0 ? 2 * domEdge - i : i;
                const int jj = iDim == 1 ? 2 * domEdge - j : j;
                arr(ii, jj, 0, c) += isOdd ? -arr(i, j, 0, c) : arr(i, j, 0, c);
              }
              arr(i, j, 0, c) = 0.0; // zero the ghost layer
#elif (AMREX_SPACEDIM == 3)
                int ei = i, ej = j, ek = k;
                if (iDim == 0) ei = domEdge;
                if (iDim == 1) ej = domEdge;
                if (iDim == 2) ek = domEdge;
                const Real val = arr(ei, ej, ek, c);
                if (isReflect && isOdd) {
                  arr(ei, ej, ek, c) = 0.0;
                } else {
                  arr(ei, ej, ek, c) += val; // fold mirror back -> 2x
                }
                if (isReflect) {
                  const int ii = iDim == 0 ? 2 * domEdge - i : i;
                  const int jj = iDim == 1 ? 2 * domEdge - j : j;
                  const int kk = iDim == 2 ? 2 * domEdge - k : k;
                  arr(ii, jj, kk, c) +=
                      isOdd ? -arr(i, j, k, c) : arr(i, j, k, c);
                }
                arr(i, j, k, c) = 0.0; // zero the ghost layer
#endif
            });
      }
    }
  }
}

//==========================================================
template <int NStructReal, int NStructInt>
Real Particles<NStructReal, NStructInt>::sum_moments(
    Vector<MultiFab>& momentsMF, Vector<MultiFab>& /*nodeBMF*/, Real /*dt*/) {
  timing_func("Pts::sum_moments");

  Real energy = 0;
  for (int iLev = 0; iLev < n_lev(); iLev++) {
    timing_func("Pts::sum_moments_node_deposit");
    momentsMF[iLev].setVal(0.0);
    const Real* const ploLev = Geom(iLev).ProbLo();
    const Real* const invDxLev = Geom(iLev).InvCellSize();

    if constexpr (fleksUseGpu) {
      const Real ploTile[3] = { ploLev[0], ploLev[1],
                                nDim > 2 ? ploLev[2] : Real(0.0) };
      const Real invDxTile[3] = { invDxLev[0], invDxLev[1],
                                  nDim > 2 ? invDxLev[2] : Real(0.0) };
      const int iup = iup_;
      const int ivp = ivp_;
      const int iwp = iwp_;
      const int iqp = iqp_;
      const Dim3 lo = init_dim3(0);
      const Dim3 hi = init_dim3(1);

      // Level-batched cell-binned CUB radix sort + corner-per-thread sub-warp
      // cooperative load with __shfl_sync + parity checkerboard (0 global
      // atomics and 0 shared-memory atomics for in-box particles).
      auto& sc = depositScratch;
      sc.hBoxMeta.clear();
      sc.hPartPtrs.clear();
      sc.hMomArrs.clear();

      const Box dom = Geom(iLev).Domain();
      int totalNP = 0;
      int totalKeys = 0;
      int maxBinNy = 1;
      int maxBinNz = 1;
      for (PIter pti(*this, iLev, stream_ordered_pti()); pti.isValid(); ++pti) {
        const int np = static_cast<int>(pti.numParticles());
        if (np == 0)
          continue;
        Box bBox = pti.validbox();
        for (int d = 0; d < AMREX_SPACEDIM; ++d) {
          if (dom.length(d) > 1)
            bBox.grow(d, 1);
        }
        const Box mBox = momentsMF[iLev][pti].box();
        const Box safeCellBox(mBox.smallEnd(),
                              mBox.bigEnd() - IntVect::TheUnitVector());
        bBox &= safeCellBox;
        if (bBox.isEmpty())
          continue;
        const Dim3 bLo = amrex::lbound(bBox);
        const Dim3 bLen = amrex::length(bBox);
        const int nBins = bLen.x * bLen.y * bLen.z;
        sc.hBoxMeta.push_back(DepositBoxMeta{ pti.index(), np, totalNP,
                                              totalKeys, nBins, bLo, bLen });
        sc.hPartPtrs.push_back(
            reinterpret_cast<std::uintptr_t>(pti.GetArrayOfStructs()().data()));
        sc.hMomArrs.push_back(momentsMF[iLev][pti].array());
        totalNP += np;
        totalKeys += nBins;
        maxBinNy = std::max(maxBinNy, bLen.y);
        maxBinNz = std::max(maxBinNz, bLen.z);
      }

      const int nBoxes = static_cast<int>(sc.hBoxMeta.size());
      if (nBoxes > 0 && totalNP > 0 && totalKeys > 0) {
        sc.dBoxMeta.resize(nBoxes);
        sc.dPartPtrs.resize(nBoxes);
        sc.dMomArrs.resize(nBoxes);
        sc.dFallbackEnergy.resize(2);
        sc.keysIn.resize(totalNP);
        sc.keysOut.resize(totalNP);
        sc.valsIn.resize(totalNP);
        sc.valsOut.resize(totalNP);
        sc.cellStart.resize(totalKeys);
        sc.cellEnd.resize(totalKeys);
        sc.cellEnergy.resize(totalKeys);

        amrex::Gpu::copyAsync(amrex::Gpu::hostToDevice, sc.hBoxMeta.begin(),
                              sc.hBoxMeta.end(), sc.dBoxMeta.begin());
        amrex::Gpu::copyAsync(amrex::Gpu::hostToDevice, sc.hPartPtrs.begin(),
                              sc.hPartPtrs.end(), sc.dPartPtrs.begin());
        amrex::Gpu::copyAsync(amrex::Gpu::hostToDevice, sc.hMomArrs.begin(),
                              sc.hMomArrs.end(), sc.dMomArrs.begin());

        Real* const dFallbackE = sc.dFallbackEnergy.data();
        std::uint32_t* const keysInPtr = sc.keysIn.data();
        std::uint32_t* const keysOutPtr = sc.keysOut.data();
        int* const valsInPtr = sc.valsIn.data();
        int* const valsOutPtr = sc.valsOut.data();
        int* const startPtr = sc.cellStart.data();
        int* const endPtr = sc.cellEnd.data();
        Real* const cellEPtr = sc.cellEnergy.data();
        const std::uintptr_t* const partPtrs = sc.dPartPtrs.data();
        const Array4<Real>* const momArrs = sc.dMomArrs.data();
        const DepositBoxMeta* const boxMetaPtr = sc.dBoxMeta.data();
        const std::uint32_t sentinel = static_cast<std::uint32_t>(totalKeys);

        amrex::ParallelFor(2, [=] AMREX_GPU_DEVICE(int i)
                                  noexcept { dFallbackE[i] = Real(0); });

        for (int bi = 0; bi < nBoxes; ++bi) {
          const DepositBoxMeta meta = sc.hBoxMeta[bi];
          amrex::ParallelFor(meta.np, [=] AMREX_GPU_DEVICE(int ip) noexcept {
            const ParticleType* const pData =
                reinterpret_cast<const ParticleType*>(partPtrs[bi]);
            const ParticleType& p = pData[ip];
            const int gip = meta.partOff + ip;
            valsInPtr[gip] = ip;
            if (p.id() < 0) {
              keysInPtr[gip] = sentinel;
              return;
            }
            const RealVect pos = p.pos();
            int i0 = static_cast<int>(
                amrex::Math::floor((pos[0] - ploTile[0]) * invDxTile[0]));
            int j0 = static_cast<int>(
                amrex::Math::floor((pos[1] - ploTile[1]) * invDxTile[1]));
#if (AMREX_SPACEDIM > 2)
            int k0 = static_cast<int>(
                amrex::Math::floor((pos[2] - ploTile[2]) * invDxTile[2]));
#else
            constexpr int k0 = 0;
#endif
            const int lx = i0 - meta.binLo.x;
            const int ly = j0 - meta.binLo.y;
            const int lz = k0 - meta.binLo.z;
            if (lx < 0 || lx >= meta.binLen.x || ly < 0 ||
                ly >= meta.binLen.y ||
                (nDim > 2 && (lz < 0 || lz >= meta.binLen.z))) {
              const Real up = p.rdata(iup);
              const Real vp = p.rdata(ivp);
              const Real wp = p.rdata(iwp);
              const Real qp = p.rdata(iqp);
              IntVect loIdx;
              RealVect dShift;
              Real coef[2][2][2];
              find_node_interpolation(pos, ploTile, invDxTile, loIdx, dShift,
                                      coef);
              Real pMoments[nMoments];
              fleks_deposit_detail::fill_particle_moments(up, vp, wp, qp,
                                                          pMoments);
              const Array4<Real> mArr = momArrs[bi];
              const int mi0 = loIdx[ix_];
              const int mj0 = loIdx[iy_];
#if (AMREX_SPACEDIM > 2)
              const int mk0 = loIdx[iz_];
#else
              constexpr int mk0 = 0;
#endif
              for (int iVar = 0; iVar < nMoments; ++iVar) {
                const Real mVal = pMoments[iVar];
                for (int kk = lo.z; kk <= hi.z; ++kk)
                  for (int jj = lo.y; jj <= hi.y; ++jj)
                    for (int ii = lo.x; ii <= hi.x; ++ii)
                      deposit_add(&mArr(mi0 + ii, mj0 + jj, mk0 + kk, iVar),
                                  coef[ii][jj][kk] * mVal);
              }
              deposit_add(&dFallbackE[0], qp * (up * up + vp * vp + wp * wp));
              keysInPtr[gip] = sentinel;
              return;
            }
            const int lb = lx + meta.binLen.x * (ly + meta.binLen.y * lz);
            keysInPtr[gip] = static_cast<std::uint32_t>(meta.binOff + lb);
          });
        }

        const int endBit = fleks_deposit_detail::ceil_log2_u32(
            static_cast<std::uint32_t>(totalKeys + 1));
        gpu_radix_sort_pairs_u32_i32(keysInPtr, keysOutPtr, valsInPtr,
                                     valsOutPtr, totalNP, endBit, sc.cubTemp);

        amrex::ParallelFor(totalKeys, [=] AMREX_GPU_DEVICE(int b) noexcept {
          startPtr[b] = 0;
          endPtr[b] = 0;
          cellEPtr[b] = Real(0);
        });
        amrex::ParallelFor(totalNP, [=] AMREX_GPU_DEVICE(int idx) noexcept {
          const std::uint32_t key = keysOutPtr[idx];
          if (key >= sentinel)
            return;
          if (idx == 0 || keysOutPtr[idx - 1] != key)
            startPtr[key] = idx;
          if (idx + 1 == totalNP || keysOutPtr[idx + 1] != key)
            endPtr[key] = idx + 1;
        });

        // Build parity-color metadata across all boxes in one pinned buffer.
        const int cyMax = (maxBinNy > 1) ? 2 : 1;
        const int czMax = (nDim > 2 && maxBinNz > 1) ? 2 : 1;
        int colorMetaOff[8] = {};
        int colorMetaCnt[8] = {};
        int colorCellCnt[8] = {};
        int nColors = 0;
        sc.hColorMeta.clear();
        for (int cz = 0; cz < czMax; ++cz) {
          for (int cy = 0; cy < cyMax; ++cy) {
            for (int cx = 0; cx < 2; ++cx) {
              const int c = nColors++;
              colorMetaOff[c] = static_cast<int>(sc.hColorMeta.size());
              int cCells = 0;
              for (int bi = 0; bi < nBoxes; ++bi) {
                const auto& m = sc.hBoxMeta[bi];
                const int iFirst = m.binLo.x + ((cx - (m.binLo.x & 1)) & 1);
                const int iLast = m.binLo.x + m.binLen.x - 1;
                const int nxC =
                    (iFirst <= iLast) ? ((iLast - iFirst) / 2 + 1) : 0;
                int jFirst = m.binLo.y;
                int nyC = m.binLen.y;
                if (cyMax > 1) {
                  jFirst = m.binLo.y + ((cy - (m.binLo.y & 1)) & 1);
                  const int jLast = m.binLo.y + m.binLen.y - 1;
                  nyC = (jFirst <= jLast) ? ((jLast - jFirst) / 2 + 1) : 0;
                }
                int kFirst = m.binLo.z;
                int nzC = m.binLen.z;
                if (czMax > 1) {
                  kFirst = m.binLo.z + ((cz - (m.binLo.z & 1)) & 1);
                  const int kLast = m.binLo.z + m.binLen.z - 1;
                  nzC = (kFirst <= kLast) ? ((kLast - kFirst) / 2 + 1) : 0;
                }
                const int nC = nxC * nyC * nzC;
                if (nC <= 0)
                  continue;
                sc.hColorMeta.push_back(DepositColorBoxMeta{
                    bi, iFirst, jFirst, kFirst, nxC, nyC, nzC, cCells });
                cCells += nC;
              }
              colorMetaCnt[c] =
                  static_cast<int>(sc.hColorMeta.size()) - colorMetaOff[c];
              colorCellCnt[c] = cCells;
            }
          }
        }

        const int totalColorMeta = static_cast<int>(sc.hColorMeta.size());
        sc.dColorMeta.resize(totalColorMeta);
        if (totalColorMeta > 0) {
          amrex::Gpu::copyAsync(amrex::Gpu::hostToDevice, sc.hColorMeta.begin(),
                                sc.hColorMeta.end(), sc.dColorMeta.begin());
        }
        const DepositColorBoxMeta* const cMetaPtr = sc.dColorMeta.data();

        constexpr int nCorners = (AMREX_SPACEDIM == 3) ? 8 : 4;
        const bool useHighPpcBlock =
            (static_cast<long long>(totalNP) >= 128LL * totalKeys);

        for (int c = 0; c < nColors; ++c) {
          const int cCells = colorCellCnt[c];
          const int cOff = colorMetaOff[c];
          const int cBoxCnt = colorMetaCnt[c];
          if (cCells <= 0 || cBoxCnt <= 0)
            continue;

          if (!useHighPpcBlock) {
            amrex::ParallelFor(cCells * nCorners, [=] AMREX_GPU_DEVICE(
                                                      int tid) noexcept {
              const int cellOrd = tid / nCorners;
              const int lane = tid % nCorners;
              const int ii = lane & 1;
              const int jj = (lane >> 1) & 1;
              const int kk = (nDim > 2) ? ((lane >> 2) & 1) : 0;

              int loB = 0;
              int hiB = cBoxCnt - 1;
              while (loB < hiB) {
                const int mid = (loB + hiB + 1) >> 1;
                if (cMetaPtr[cOff + mid].cellOff <= cellOrd)
                  loB = mid;
                else
                  hiB = mid - 1;
              }
              const DepositColorBoxMeta cm = cMetaPtr[cOff + loB];
              const DepositBoxMeta bm = boxMetaPtr[cm.bi];
              const int localOrd = cellOrd - cm.cellOff;
              const int ixC = localOrd % cm.nxC;
              const int iyC = (localOrd / cm.nxC) % cm.nyC;
              const int izC = localOrd / (cm.nxC * cm.nyC);
              const int i0 = cm.iFirst + 2 * ixC;
              const int j0 = cm.jFirst + (cyMax > 1 ? 2 * iyC : iyC);
              const int k0 = cm.kFirst + (czMax > 1 ? 2 * izC : izC);
              const int lb = (i0 - bm.binLo.x) +
                             bm.binLen.x * ((j0 - bm.binLo.y) +
                                            bm.binLen.y * (k0 - bm.binLo.z));
              const int gb = bm.binOff + lb;
              const int beg = startPtr[gb];
              const int end = endPtr[gb];
              if (beg >= end)
                return;

              const ParticleType* const pData =
                  reinterpret_cast<const ParticleType*>(partPtrs[cm.bi]);
              Real acc[nMoments];
              for (int v = 0; v < nMoments; ++v)
                acc[v] = Real(0);
              Real eAcc = Real(0);

              for (int base = beg; base < end; base += nCorners) {
                const int cnt = amrex::min(nCorners, end - base);
                Real fxL = Real(0), fyL = Real(0);
#if (AMREX_SPACEDIM > 2)
                Real fzL = Real(0);
#endif
                Real qpL = Real(0), mxL = Real(0), myL = Real(0);
                Real mzL = Real(0), pxxL = Real(0), pyyL = Real(0);
                Real pzzL = Real(0), pxyL = Real(0), pxzL = Real(0);
                Real pyzL = Real(0);
                if (lane < cnt) {
                  const int pidx = valsOutPtr[base + lane];
                  const ParticleType& p = pData[pidx];
                  const Real up = p.rdata(iup);
                  const Real vp = p.rdata(ivp);
                  const Real wp = p.rdata(iwp);
                  qpL = p.rdata(iqp);
                  fxL = (p.pos(0) - ploTile[0]) * invDxTile[0] - i0;
                  fyL = (p.pos(1) - ploTile[1]) * invDxTile[1] - j0;
#if (AMREX_SPACEDIM > 2)
                  fzL = (p.pos(2) - ploTile[2]) * invDxTile[2] - k0;
#endif
                  mxL = qpL * up;
                  myL = qpL * vp;
                  mzL = qpL * wp;
                  pxxL = mxL * up;
                  pyyL = myL * vp;
                  pzzL = mzL * wp;
                  pxyL = mxL * vp;
                  pxzL = mxL * wp;
                  pyzL = myL * wp;
                  eAcc += qpL * (up * up + vp * vp + wp * wp);
                }
                for (int r = 0; r < cnt; ++r) {
                  const Real fx = gpu_subwarp_shfl<nCorners>(fxL, r);
                  const Real fy = gpu_subwarp_shfl<nCorners>(fyL, r);
                  Real w =
                      (ii ? fx : (Real(1) - fx)) * (jj ? fy : (Real(1) - fy));
#if (AMREX_SPACEDIM > 2)
                  const Real fz = gpu_subwarp_shfl<nCorners>(fzL, r);
                  w *= (kk ? fz : (Real(1) - fz));
#endif
                  acc[iRho_] += w * gpu_subwarp_shfl<nCorners>(qpL, r);
                  acc[iMx_] += w * gpu_subwarp_shfl<nCorners>(mxL, r);
                  acc[iMy_] += w * gpu_subwarp_shfl<nCorners>(myL, r);
                  acc[iMz_] += w * gpu_subwarp_shfl<nCorners>(mzL, r);
                  acc[iPxx_] += w * gpu_subwarp_shfl<nCorners>(pxxL, r);
                  acc[iPyy_] += w * gpu_subwarp_shfl<nCorners>(pyyL, r);
                  acc[iPzz_] += w * gpu_subwarp_shfl<nCorners>(pzzL, r);
                  acc[iPxy_] += w * gpu_subwarp_shfl<nCorners>(pxyL, r);
                  acc[iPxz_] += w * gpu_subwarp_shfl<nCorners>(pxzL, r);
                  acc[iPyz_] += w * gpu_subwarp_shfl<nCorners>(pyzL, r);
                  acc[iNum_] += w;
                }
              }
              for (int off = nCorners / 2; off >= 1; off >>= 1)
                eAcc += gpu_subwarp_shfl<nCorners>(eAcc, lane ^ off);

              const Array4<Real> mArr = momArrs[cm.bi];
              for (int v = 0; v < nMoments; ++v)
                mArr(i0 + ii, j0 + jj, k0 + kk, v) += acc[v];
              if (lane == 0)
                cellEPtr[gb] = eAcc;
            });
          } else {
            constexpr int nThreads = 128;
            constexpr int nSubWarps = nThreads / nCorners;
            constexpr std::size_t smemBytes =
                static_cast<std::size_t>(nSubWarps * nCorners *
                                         (nMoments + 1)) *
                sizeof(Real);
            launch_tiled_smem_gpu<nThreads>(
                cCells, smemBytes, [=] AMREX_GPU_DEVICE() noexcept {
                  const int cellOrd = gpu_block_idx_x();
                  const int tid = gpu_thread_idx_x();
                  const int lane = tid % nCorners;
                  const int subW = tid / nCorners;
                  const int ii = lane & 1;
                  const int jj = (lane >> 1) & 1;
                  const int kk = (nDim > 2) ? ((lane >> 2) & 1) : 0;

                  int loB = 0;
                  int hiB = cBoxCnt - 1;
                  while (loB < hiB) {
                    const int mid = (loB + hiB + 1) >> 1;
                    if (cMetaPtr[cOff + mid].cellOff <= cellOrd)
                      loB = mid;
                    else
                      hiB = mid - 1;
                  }
                  const DepositColorBoxMeta cm = cMetaPtr[cOff + loB];
                  const DepositBoxMeta bm = boxMetaPtr[cm.bi];
                  const int localOrd = cellOrd - cm.cellOff;
                  const int ixC = localOrd % cm.nxC;
                  const int iyC = (localOrd / cm.nxC) % cm.nyC;
                  const int izC = localOrd / (cm.nxC * cm.nyC);
                  const int i0 = cm.iFirst + 2 * ixC;
                  const int j0 = cm.jFirst + (cyMax > 1 ? 2 * iyC : iyC);
                  const int k0 = cm.kFirst + (czMax > 1 ? 2 * izC : izC);
                  const int lb =
                      (i0 - bm.binLo.x) +
                      bm.binLen.x *
                          ((j0 - bm.binLo.y) + bm.binLen.y * (k0 - bm.binLo.z));
                  const int gb = bm.binOff + lb;
                  const int beg = startPtr[gb];
                  const int end = endPtr[gb];

                  Real acc[nMoments];
                  for (int v = 0; v < nMoments; ++v)
                    acc[v] = Real(0);
                  Real eAcc = Real(0);

                  if (beg < end) {
                    const ParticleType* const pData =
                        reinterpret_cast<const ParticleType*>(partPtrs[cm.bi]);
                    for (int base = beg + subW * nCorners; base < end;
                         base += nSubWarps * nCorners) {
                      const int cnt = amrex::min(nCorners, end - base);
                      Real fxL = Real(0), fyL = Real(0);
#if (AMREX_SPACEDIM > 2)
                      Real fzL = Real(0);
#endif
                      Real qpL = Real(0), mxL = Real(0), myL = Real(0);
                      Real mzL = Real(0), pxxL = Real(0), pyyL = Real(0);
                      Real pzzL = Real(0), pxyL = Real(0), pxzL = Real(0);
                      Real pyzL = Real(0);
                      if (lane < cnt) {
                        const int pidx = valsOutPtr[base + lane];
                        const ParticleType& p = pData[pidx];
                        const Real up = p.rdata(iup);
                        const Real vp = p.rdata(ivp);
                        const Real wp = p.rdata(iwp);
                        qpL = p.rdata(iqp);
                        fxL = (p.pos(0) - ploTile[0]) * invDxTile[0] - i0;
                        fyL = (p.pos(1) - ploTile[1]) * invDxTile[1] - j0;
#if (AMREX_SPACEDIM > 2)
                        fzL = (p.pos(2) - ploTile[2]) * invDxTile[2] - k0;
#endif
                        mxL = qpL * up;
                        myL = qpL * vp;
                        mzL = qpL * wp;
                        pxxL = mxL * up;
                        pyyL = myL * vp;
                        pzzL = mzL * wp;
                        pxyL = mxL * vp;
                        pxzL = mxL * wp;
                        pyzL = myL * wp;
                        eAcc += qpL * (up * up + vp * vp + wp * wp);
                      }
                      for (int r = 0; r < cnt; ++r) {
                        const Real fx = gpu_subwarp_shfl<nCorners>(fxL, r);
                        const Real fy = gpu_subwarp_shfl<nCorners>(fyL, r);
                        Real w = (ii ? fx : (Real(1) - fx)) *
                                 (jj ? fy : (Real(1) - fy));
#if (AMREX_SPACEDIM > 2)
                        const Real fz = gpu_subwarp_shfl<nCorners>(fzL, r);
                        w *= (kk ? fz : (Real(1) - fz));
#endif
                        acc[iRho_] += w * gpu_subwarp_shfl<nCorners>(qpL, r);
                        acc[iMx_] += w * gpu_subwarp_shfl<nCorners>(mxL, r);
                        acc[iMy_] += w * gpu_subwarp_shfl<nCorners>(myL, r);
                        acc[iMz_] += w * gpu_subwarp_shfl<nCorners>(mzL, r);
                        acc[iPxx_] += w * gpu_subwarp_shfl<nCorners>(pxxL, r);
                        acc[iPyy_] += w * gpu_subwarp_shfl<nCorners>(pyyL, r);
                        acc[iPzz_] += w * gpu_subwarp_shfl<nCorners>(pzzL, r);
                        acc[iPxy_] += w * gpu_subwarp_shfl<nCorners>(pxyL, r);
                        acc[iPxz_] += w * gpu_subwarp_shfl<nCorners>(pxzL, r);
                        acc[iPyz_] += w * gpu_subwarp_shfl<nCorners>(pyzL, r);
                        acc[iNum_] += w;
                      }
                    }
                  }

                  Real* const smem = gpu_shared_mem<Real>();
                  const int slot = (subW * nCorners + lane) * (nMoments + 1);
                  for (int v = 0; v < nMoments; ++v)
                    smem[slot + v] = acc[v];
                  smem[slot + nMoments] = eAcc;
                  gpu_block_sync();

                  for (int off = nSubWarps / 2; off >= 1; off >>= 1) {
                    if (subW < off) {
                      const int dst = (subW * nCorners + lane) * (nMoments + 1);
                      const int src =
                          ((subW + off) * nCorners + lane) * (nMoments + 1);
                      for (int v = 0; v <= nMoments; ++v)
                        smem[dst + v] += smem[src + v];
                    }
                    gpu_block_sync();
                  }

                  if (subW == 0 && beg < end) {
                    const Array4<Real> mArr = momArrs[cm.bi];
                    const int dst = lane * (nMoments + 1);
                    for (int v = 0; v < nMoments; ++v)
                      mArr(i0 + ii, j0 + jj, k0 + kk, v) += smem[dst + v];
                    if (lane == 0) {
                      Real eTot = smem[dst + nMoments];
                      for (int l = 1; l < nCorners; ++l)
                        eTot += smem[l * (nMoments + 1) + nMoments];
                      cellEPtr[gb] = eTot;
                    }
                  }
                });
          }
        }

        Real hostFallback = Real(0);
        energy += gpu_sum_real_device(cellEPtr, totalKeys, &dFallbackE[1],
                                      sc.cubTemp, dFallbackE, &hostFallback);
        energy += hostFallback;
      }
    } else {
      auto depositDirect = [&](const AoS& particles,
                               const Array4<Real>& momentsArr) -> Real {
        const Real ploTile[3] = { ploLev[0], ploLev[1],
                                  nDim > 2 ? ploLev[2] : 0.0 };
        const Real invDxTile[3] = { invDxLev[0], invDxLev[1],
                                    nDim > 2 ? invDxLev[2] : 0.0 };
        const int iup = iup_;
        const int ivp = ivp_;
        const int iwp = iwp_;
        const int iqp = iqp_;
        const Dim3 lo = init_dim3(0);
        const Dim3 hi = init_dim3(1);
        Real localEnergy = 0.0;

        for (const auto& p : particles) {
          if (p.id() < 0)
            continue;

          const Real up = p.rdata(iup);
          const Real vp = p.rdata(ivp);
          const Real wp = p.rdata(iwp);
          const Real qp = p.rdata(iqp);
          localEnergy += qp * (up * up + vp * vp + wp * wp);

          IntVect loIdx;
          RealVect dShift;
          Real coef[2][2][2];
          find_node_interpolation(p.pos(), ploTile, invDxTile, loIdx, dShift,
                                  coef);

          Real pMoments[nMoments];
          pMoments[iNum_] = 1;
          pMoments[iRho_] = qp;
          {
            const Real mx = qp * up;
            const Real my = qp * vp;
            const Real mz = qp * wp;
            pMoments[iMx_] = mx;
            pMoments[iMy_] = my;
            pMoments[iMz_] = mz;
            pMoments[iPxx_] = mx * up;
            pMoments[iPyy_] = my * vp;
            pMoments[iPzz_] = mz * wp;
            pMoments[iPxy_] = mx * vp;
            pMoments[iPxz_] = mx * wp;
            pMoments[iPyz_] = my * wp;
          }

          const int i0 = loIdx[ix_];
          const int j0 = loIdx[iy_];
#if (AMREX_SPACEDIM > 2)
          const int k0 = loIdx[iz_];
#else
          constexpr int k0 = 0;
#endif
          for (int iVar = 0; iVar < nMoments; iVar++) {
            const Real mVal = pMoments[iVar];
            for (int kk = lo.z; kk <= hi.z; ++kk) {
              for (int jj = lo.y; jj <= hi.y; ++jj) {
                Real* AMREX_RESTRICT mPtr =
                    momentsArr.ptr(i0, j0 + jj, k0 + kk, iVar);
                mPtr[0] += coef[0][jj][kk] * mVal;
                mPtr[1] += coef[1][jj][kk] * mVal;
              }
            }
          }
        }
        return localEnergy;
      };

      energy += deposit_moments_omp(
          *this, iLev, momentsMF[iLev], nMoments,
          [&](const auto& ptile, const Array4<Real>& momentsArr) -> Real {
            return depositDirect(ptile.GetArrayOfStructs(), momentsArr);
          });
    }

    // Exclude the number density.
    mf_mult(momentsMF[iLev], invVol[iLev], 0, nMoments - 1,
            momentsMF[iLev].nGrow());

    //----- Mirror boundary condition for the node-centered deposit ------------
    // A node-centered CIC deposit at a non-periodic wall leaves the boundary
    // node with only ~half the charge of an interior node: with the node at the
    // domain face, a particle in the edge cell deposits its weight between that
    // edge node and the next interior node, and NO particle lies on the
    // exterior side to contribute the complementary weight.  This is why the
    // reflecting-wall node of the 1D shock test showed rhoS0 ~ 6.25 instead of
    // ~12.5 before this fold was introduced.
    //
    // The physically correct boundary condition for a reflecting wall (and an
    // open-inflow face, whose injected particles live just inside the edge
    // cell) is MIRROR SYMMETRY across the boundary node: the ghost node
    // must carry the same moment value as the edge node (Neumann mirror).  We
    // therefore copy the edge node into the first ghost node and fold the ghost
    // back into the edge node (equivalent to doubling the edge node), then zero
    // the ghost layer so SumBoundary does not re-use it.  We apply this ONLY at
    // reflect / inflow faces (`conducting` is a field-only type; on the
    // particle side it is mapped to `reflect` at parse time).  At coupled
    // (MHD-AEPIC), outflow, vacuum, absorb, and periodic faces the
    // ghost layer may hold real injected/leaving particles, so we leave it
    // untouched to avoid double counting.  Periodic directions are skipped
    // (SumBoundary wraps them).
    // NOTE: the fold runs BEFORE SumBoundary on purpose so a transverse ghost
    // target that lies in a tile-neighbour's valid region is combined exactly
    // once.
    fold_wall_ghost_nodes(momentsMF[iLev], iLev, false);

    momentsMF[iLev].SumBoundary(Geom(iLev).periodicity());
  }

  for (int iLev = n_lev() - 2; iLev >= 0; iLev--) {
    timing_func("Pts::sum_moments_coarse_fine_interface");
    sum_two_lev_interface_node(
        momentsMF[iLev], momentsMF[iLev + 1], 0, momentsMF[iLev].nComp(),
        get_ref_ratio(iLev), Geom(iLev), Geom(iLev + 1), node_status(iLev + 1));
  }

  // Correct domain edge nodes
  for (int iLev = 0; iLev < n_lev() - 1; iLev++) {
    timing_func("Pts::sum_moments_domain_edge_correction");
    interp_from_coarse_to_fine_for_domain_edge(
        momentsMF[iLev], momentsMF[iLev + 1], 0, momentsMF[iLev].nComp(),
        get_ref_ratio(iLev), Geom(iLev), Geom(iLev + 1), node_status(iLev + 1));
  }

  energy *= 0.5 * qomSign * get_mass();

  return energy;
}

//==========================================================

template <int NStructReal, int NStructInt>
Real Particles<NStructReal, NStructInt>::calc_max_thermal_velocity(
    const MultiFab& momentsMF, bool isFluidMoments, bool includeBulk,
    Real nFloor, const iMultiFab* cellStat, const iMultiFab* nodeStat,
    bool hasBody, bool hasFiner, Real* uFallbackOut,
    bool* hasAboveFloorOut) const {

  if (momentsMF.empty()) {
    if (uFallbackOut)
      *uFallbackOut = 0.0;
    if (hasAboveFloorOut)
      *hasAboveFloorOut = false;
    return 0.0;
  }

  constexpr Real c1over3 = 1.0 / 3.0;
  const bool useMask = (cellStat != nullptr && nodeStat != nullptr &&
                        !cellStat->empty() && !nodeStat->empty());
  const Real invMass = (get_mass() > 0.0) ? Real(1.0) / get_mass() : Real(1.0);
  auto const& ma = momentsMF.const_arrays();
  auto const& ca =
      useMask ? cellStat->const_arrays() : decltype(cellStat->const_arrays()){};
  auto const& na =
      useMask ? nodeStat->const_arrays() : decltype(nodeStat->const_arrays()){};
  const int iRho = iRho_;
  const int iUx = iUx_;
  const int iUy = iUy_;
  const int iUz = iUz_;
  const int iPxx = iPxx_;
  const int iPyy = iPyy_;
  const int iPzz = iPzz_;

  if (nFloor <= 0.0) {
    Real uthSq3Max = ParReduce(
        TypeList<ReduceOpMax>{}, TypeList<Real>{}, momentsMF,
        IntVect(0), // zero ghost cells
        [=] AMREX_GPU_DEVICE(int nb, int i, int j,
                             int k) noexcept -> GpuTuple<Real> {
          if (useMask &&
              !is_active_cfl_node(ca[nb], na[nb], i, j, k, hasBody, hasFiner))
            return Real(0.0);
          Array4<Real const> const& arr = ma[nb];
          const Real rho = arr(i, j, k, iRho);
          const Real nNode = isFluidMoments ? (rho * invMass) : std::abs(rho);
          if (nNode <= 0.0 || rho == 0.0)
            return Real(0.0);
          Real p3 =
              arr(i, j, k, iPxx) + arr(i, j, k, iPyy) + arr(i, j, k, iPzz);
          if (isFluidMoments && includeBulk) {
            const Real mx = arr(i, j, k, iUx);
            const Real my = arr(i, j, k, iUy);
            const Real mz = arr(i, j, k, iUz);
            p3 += (mx * mx + my * my + mz * mz) / rho;
          }
          const Real uthSq3 = p3 / rho;
          return (uthSq3 > 0.0) ? uthSq3 : Real(0.0);
        });
    const Real uMax = (uthSq3Max > 0.0) ? std::sqrt(uthSq3Max * c1over3) : 0.0;
    if (uFallbackOut)
      *uFallbackOut = uMax;
    if (hasAboveFloorOut)
      *hasAboveFloorOut = (uMax > 0.0);
    return uMax;
  }

  auto redTuple = ParReduce(
      TypeList<ReduceOpMax, ReduceOpMax, ReduceOpMax>{},
      TypeList<Real, Real, Real>{}, momentsMF, IntVect(0),
      [=] AMREX_GPU_DEVICE(int nb, int i, int j,
                           int k) noexcept -> GpuTuple<Real, Real, Real> {
        if (useMask &&
            !is_active_cfl_node(ca[nb], na[nb], i, j, k, hasBody, hasFiner))
          return { Real(0.0), Real(0.0), Real(0.0) };
        Array4<Real const> const& arr = ma[nb];
        const Real rho = arr(i, j, k, iRho);
        const Real nNode = isFluidMoments ? (rho * invMass) : std::abs(rho);
        if (nNode <= 0.0 || rho == 0.0)
          return { Real(0.0), Real(0.0), Real(0.0) };
        Real p3 = arr(i, j, k, iPxx) + arr(i, j, k, iPyy) + arr(i, j, k, iPzz);
        if (isFluidMoments && includeBulk) {
          const Real mx = arr(i, j, k, iUx);
          const Real my = arr(i, j, k, iUy);
          const Real mz = arr(i, j, k, iUz);
          p3 += (mx * mx + my * my + mz * mz) / rho;
        }
        const Real uthSq3 = p3 / rho;
        const Real val = (uthSq3 > 0.0) ? uthSq3 : Real(0.0);
        if (nNode >= nFloor) {
          return { val, val, Real(1.0) };
        }
        return { Real(0.0), val, Real(0.0) };
      });

  const Real uFilt2 = amrex::get<0>(redTuple);
  const Real uFall2 = amrex::get<1>(redTuple);
  const Real hasAbove = amrex::get<2>(redTuple);
  const Real uFilt = (uFilt2 > 0.0) ? std::sqrt(uFilt2 * c1over3) : 0.0;
  if (uFallbackOut)
    *uFallbackOut = (uFall2 > 0.0) ? std::sqrt(uFall2 * c1over3) : 0.0;
  if (hasAboveFloorOut)
    *hasAboveFloorOut = (hasAbove > 0.0);
  return uFilt;
}

//==========================================================

template <int NStructReal, int NStructInt>
void Particles<NStructReal, NStructInt>::convert_to_fluid_moments(
    Vector<MultiFab>& momentsMF) {

  for (int iLev = 0; iLev < n_lev(); iLev++) {
    MultiFab tmpMF(momentsMF[iLev], make_alias, iRho_, iPyz_ - iRho_ + 1);
    tmpMF.mult(qomSign * get_mass(), tmpMF.nGrow());

    for (MFIter mfi(momentsMF[iLev], stream_ordered_mfi()); mfi.isValid();
         ++mfi) {
      FArrayBox& fab = momentsMF[iLev][mfi];
      const Box& box = mfi.fabbox();
      const Array4<Real>& arr = fab.array();

      parallel_for_omp(box, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
        const Real rho = arr(i, j, k, iRho_);
        if (rho > 0) {
          const Real invRho = 1.0 / rho;
          const Real ux = arr(i, j, k, iUx_) * invRho;
          const Real uy = arr(i, j, k, iUy_) * invRho;
          const Real uz = arr(i, j, k, iUz_) * invRho;
          arr(i, j, k, iPxx_) = arr(i, j, k, iPxx_) - rho * ux * ux;
          arr(i, j, k, iPyy_) = arr(i, j, k, iPyy_) - rho * uy * uy;
          arr(i, j, k, iPzz_) = arr(i, j, k, iPzz_) - rho * uz * uz;

          arr(i, j, k, iPxy_) = arr(i, j, k, iPxy_) - rho * ux * uy;
          arr(i, j, k, iPxz_) = arr(i, j, k, iPxz_) - rho * ux * uz;
          arr(i, j, k, iPyz_) = arr(i, j, k, iPyz_) - rho * uy * uz;
        }
      });
    }
  }
}

//==========================================================

template void PicParticles::sum_to_center(MultiFab&, CenterMMFab&, bool, int);
template void PicParticles::sum_to_center_amr(MultiFab&, MultiFab&, MultiFab&,
                                              CenterMMFab&, bool, int);
template std::array<Real, 5> PicParticles::total_moments(bool);
template Real PicParticles::sum_moments(Vector<MultiFab>&, Vector<MultiFab>&,
                                        Real);
template void PicParticles::fold_wall_ghost_nodes(MultiFab&, int, bool);
template Real PicParticles::calc_max_thermal_velocity(const MultiFab&, bool,
                                                      bool, Real,
                                                      const iMultiFab*,
                                                      const iMultiFab*, bool,
                                                      bool, Real*, bool*) const;
template void PicParticles::convert_to_fluid_moments(Vector<MultiFab>&);
