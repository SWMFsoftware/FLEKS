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

          interp.ParticleToMesh(
              p, chargeArr, 0, 0, 1,
              [=] AMREX_GPU_DEVICE(const ParticleType& part, int /*comp*/) {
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
                    bc.has(ParticleBC::coupled));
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
  for (MFIter mfi(mf); mfi.isValid(); ++mfi) {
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
std::pair<Real, Long>
Particles<NStructReal, NStructInt>::calc_active_number_density_sum(
    const MultiFab& momentsMF, bool isFluidMoments, const iMultiFab* cellStat,
    const iMultiFab* nodeStat, bool hasBody, bool hasFiner) const {

  if (momentsMF.empty())
    return { 0.0, 0 };

  const bool useMask = (cellStat != nullptr && nodeStat != nullptr &&
                        !cellStat->empty() && !nodeStat->empty());
  const Real invMass = (get_mass() > 0.0) ? Real(1.0) / get_mass() : Real(1.0);
  const int iRhoComp = iRho_;
  auto const& ma = momentsMF.const_arrays();
  auto const& ca =
      useMask ? cellStat->const_arrays() : decltype(cellStat->const_arrays()){};
  auto const& na =
      useMask ? nodeStat->const_arrays() : decltype(nodeStat->const_arrays()){};

  auto redTuple = ParReduce(
      TypeList<ReduceOpSum, ReduceOpSum>{}, TypeList<Real, Long>{}, momentsMF,
      IntVect(0),
      [=] AMREX_GPU_DEVICE(int nb, int i, int j, int k)
          noexcept -> GpuTuple<Real, Long> {
            if (useMask &&
                !is_active_cfl_node(ca[nb], na[nb], i, j, k, hasBody, hasFiner))
              return { Real(0.0), Long(0) };
            const Real rho = ma[nb](i, j, k, iRhoComp);
            const Real nNode = isFluidMoments ? (rho * invMass) : std::abs(rho);
            return { (nNode > 0.0) ? nNode : Real(0.0), Long(1) };
          });

  const Real sumN = amrex::get<0>(redTuple);
  const Long nActive = amrex::get<1>(redTuple);
  return { (sumN > 0.0) ? sumN : Real(0.0), (nActive > 0) ? nActive : Long(0) };
}

//==========================================================

template <int NStructReal, int NStructInt>
Real Particles<NStructReal, NStructInt>::calc_max_thermal_velocity(
    const MultiFab& momentsMF, Real nFloor, bool isFluidMoments,
    const iMultiFab* cellStat, const iMultiFab* nodeStat, bool hasBody,
    bool hasFiner, Real* uFallbackOut, bool* hasAboveFloorOut) const {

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
  const int iRhoComp = iRho_;
  const int iPxxComp = iPxx_;
  const int iPyyComp = iPyy_;
  const int iPzzComp = iPzz_;
  auto const& ma = momentsMF.const_arrays();
  auto const& ca =
      useMask ? cellStat->const_arrays() : decltype(cellStat->const_arrays()){};
  auto const& na =
      useMask ? nodeStat->const_arrays() : decltype(nodeStat->const_arrays()){};

  if (nFloor <= 0.0) {
    Real uthSq3Max = ParReduce(
        TypeList<ReduceOpMax>{}, TypeList<Real>{}, momentsMF, IntVect(0),
        [=] AMREX_GPU_DEVICE(int nb, int i, int j,
                             int k) noexcept -> GpuTuple<Real> {
          if (useMask &&
              !is_active_cfl_node(ca[nb], na[nb], i, j, k, hasBody, hasFiner))
            return Real(0.0);
          Array4<Real const> const& arr = ma[nb];
          const Real rho = arr(i, j, k, iRhoComp);
          const Real nNode = isFluidMoments ? (rho * invMass) : std::abs(rho);
          if (nNode <= 0.0 || rho == 0.0)
            return Real(0.0);
          const Real p3 = arr(i, j, k, iPxxComp) + arr(i, j, k, iPyyComp) +
                          arr(i, j, k, iPzzComp);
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
      [=] AMREX_GPU_DEVICE(int nb, int i, int j, int k)
          noexcept -> GpuTuple<Real, Real, Real> {
            if (useMask &&
                !is_active_cfl_node(ca[nb], na[nb], i, j, k, hasBody, hasFiner))
              return { Real(0.0), Real(0.0), Real(0.0) };
            Array4<Real const> const& arr = ma[nb];
            const Real rho = arr(i, j, k, iRhoComp);
            const Real nNode = isFluidMoments ? (rho * invMass) : std::abs(rho);
            if (nNode <= 0.0 || rho == 0.0)
              return { Real(0.0), Real(0.0), Real(0.0) };
            const Real p3 = arr(i, j, k, iPxxComp) + arr(i, j, k, iPyyComp) +
                            arr(i, j, k, iPzzComp);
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
Real Particles<NStructReal, NStructInt>::calc_max_thermal_velocity(
    MultiFab& momentsMF) {
  return calc_max_thermal_velocity(momentsMF, 0.0, false, nullptr, nullptr,
                                   false, false, nullptr, nullptr);
}

//==========================================================

template <int NStructReal, int NStructInt>
void Particles<NStructReal, NStructInt>::accum_thermal_velocity_hist(
    const MultiFab& momentsMF, Real nFloor, bool isFluidMoments,
    const iMultiFab* cellStat, const iMultiFab* nodeStat, bool hasBody,
    bool hasFiner, Real uMin, Real uMax, Long* bins, int nBins) const {

  if (momentsMF.empty() || nBins <= 0 || !(uMax > uMin) || uMin <= 0.0)
    return;

  constexpr Real c1over3 = 1.0 / 3.0;
  const bool useMask = (cellStat != nullptr && nodeStat != nullptr &&
                        !cellStat->empty() && !nodeStat->empty());
  const Real invMass = (get_mass() > 0.0) ? Real(1.0) / get_mass() : Real(1.0);
  const Real invLogSpan = Real(nBins) / std::log(uMax / uMin);
  const int iRhoComp = iRho_;
  const int iPxxComp = iPxx_;
  const int iPyyComp = iPyy_;
  const int iPzzComp = iPzz_;

  accumulate_mf_histogram(momentsMF, nBins, bins, [&](const MFIter& mfi) {
    Array4<Real const> const arr = momentsMF[mfi].const_array();
    Array4<int const> const cArr =
        useMask ? (*cellStat)[mfi].const_array() : Array4<int const>{};
    Array4<int const> const nArr =
        useMask ? (*nodeStat)[mfi].const_array() : Array4<int const>{};
    return [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept -> int {
      if (useMask &&
          !is_active_cfl_node(cArr, nArr, i, j, k, hasBody, hasFiner))
        return -1;
      const Real rho = arr(i, j, k, iRhoComp);
      const Real nNode = isFluidMoments ? (rho * invMass) : std::abs(rho);
      if (nNode <= 0.0 || rho == 0.0 || (nFloor > 0.0 && nNode < nFloor))
        return -1;
      const Real p3 = arr(i, j, k, iPxxComp) + arr(i, j, k, iPyyComp) +
                      arr(i, j, k, iPzzComp);
      const Real uthSq3 = p3 / rho;
      const Real u = (uthSq3 > 0.0) ? std::sqrt(uthSq3 * c1over3) : Real(0.0);
      if (u <= uMin)
        return 0;
      if (u >= uMax)
        return nBins - 1;
      int b = static_cast<int>(std::log(u / uMin) * invLogSpan);
      if (b < 0)
        b = 0;
      else if (b >= nBins)
        b = nBins - 1;
      return b;
    };
  });
}

//==========================================================

template <int NStructReal, int NStructInt>
void Particles<NStructReal, NStructInt>::convert_to_fluid_moments(
    Vector<MultiFab>& momentsMF) {

  for (int iLev = 0; iLev < n_lev(); iLev++) {
    MultiFab tmpMF(momentsMF[iLev], make_alias, iRho_, iPyz_ - iRho_ + 1);
    tmpMF.mult(qomSign * get_mass(), tmpMF.nGrow());

    for (MFIter mfi(momentsMF[iLev]); mfi.isValid(); ++mfi) {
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
template std::pair<Real, Long> PicParticles::calc_active_number_density_sum(
    const MultiFab&, bool, const iMultiFab*, const iMultiFab*, bool,
    bool) const;
template Real PicParticles::calc_max_thermal_velocity(const MultiFab&, Real,
                                                      bool, const iMultiFab*,
                                                      const iMultiFab*, bool,
                                                      bool, Real*, bool*) const;
template Real PicParticles::calc_max_thermal_velocity(MultiFab&);
template void PicParticles::accum_thermal_velocity_hist(const MultiFab&, Real,
                                                        bool, const iMultiFab*,
                                                        const iMultiFab*, bool,
                                                        bool, Real, Real, Long*,
                                                        int) const;
template void PicParticles::convert_to_fluid_moments(Vector<MultiFab>&);
