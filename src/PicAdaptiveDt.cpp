#include <algorithm>
#include <cmath>
#include <limits>

#include <AMReX_Algorithm.H>
#include <AMReX_ParReduce.H>

#include "GridUtility.h"
#include "Pic.h"
#include "Timer.h"

using namespace amrex;

//==========================================================
bool Pic::use_physics_adaptive_dt() const {
  if (!usePIC || useHybridPIC || useExplicitPIC || !solveEM || fixedUMax >= 0.0)
    return false;
  if (!tc || tc->get_cfl() <= 0.0)
    return false;
  const auto mode = tc->get_dt_mode();
  if (mode == TimeCtr::AdaptiveDtMode::Physics)
    return true;
  if (mode == TimeCtr::AdaptiveDtMode::Legacy)
    return false;
  // Auto: physics-based for standalone runs, legacy for SWMF coupled runs.
  return !(fi && fi->is_init_from_swmf());
}

//==========================================================
void Pic::calc_fullpic_dt(Real& dtNext, bool& doImmediateCut, bool doReport) {
  std::string nameFunc = "Pic::calc_fullpic_dt";
  timing_func(nameFunc);

  const int nLev = n_lev();
  const Real cfl = tc->get_cfl();
  const Real cLightMax = tc->get_c_light_max();
  const Real dtOld = tc->get_dt();
  const bool hasBody = use_body();

  constexpr Real thetaGyroIon = 0.30;
  constexpr Real cflBnd = 0.80;
  constexpr Real cflAbsorb = 0.90;
  constexpr Real cflUpwindB = 0.80;
  constexpr int gmresIterTarget = 25;
  constexpr int gmresIterHi = 50;
  constexpr Real dBRelMax = 0.05;
  constexpr Real divEClampMax = 0.05;
  constexpr Real dtGrowthMax = 1.10;
  constexpr Real dtShrinkMin = 0.80;
  constexpr Real deadbandLo = 0.95;
  constexpr Real deadbandHi = 1.05;
  constexpr Real kPi = 3.14159265358979323846;

  //----------------------------------------------------------------------
  // Pass 1: Per-species active-node ion advection speed and diagnostic
  //         max(uth), packed into a single MPI reduction.
  //----------------------------------------------------------------------
  Vector<Real> dxMin(nLev, 0.0);
  Real dxMinAll = std::numeric_limits<Real>::max();
  for (int iLev = 0; iLev < nLev; ++iLev) {
    const auto& dx = Geom(iLev).CellSize();
    dxMin[iLev] = min(AMREX_D_DECL(dx[ix_], dx[iy_], dx[iz_]));
    dxMinAll = amrex::min(dxMinAll, dxMin[iLev]);
  }

  const int nPair = nLev * nSpecies;
  const int pass2Offset = 5 * nPair;
  const int bndOffset = pass2Offset + 5;
  // Packed MPI max buffer across Pass 1, Pass 2, and Pass 3:
  //   [0 .. 5*nPair-1]    : per-(iLev, iSpecies) {ionFilt, ionFB, uthFilt,
  //                         uthFB, aboveFloor}
  //   [pass2Offset + 0..4]: {maxB, waveFilt, waveFB, waveAbove, upwindB}
  //   [bndOffset]         : maxBndInvDt
  Vector<Real> allMax(bndOffset + 1, 0.0);
  Vector<Real> ionMassFloors(nSpecies, 0.0);
  Real minPositiveIonMassFloor = std::numeric_limits<Real>::max();
  Real maxIonAbsQom = 0.0;

  constexpr int maxEleSpecies = 4;
  int eleIdx[maxEleSpecies] = { -1, -1, -1, -1 };
  Real eleQom2[maxEleSpecies] = { 0.0, 0.0, 0.0, 0.0 };
  Real eleAbsQom[maxEleSpecies] = { 0.0, 0.0, 0.0, 0.0 };
  int nEle = 0;

  for (int i = 0; i < nSpecies; ++i) {
    const Real q = parts[i]->get_charge();
    const Real m = parts[i]->get_mass();
    const Real vacFloor = parts[i]->get_vacuum();
    const Real rhoFloor = (vacFloor > 0.0 && m > 0.0) ? vacFloor * m : 0.0;
    ionMassFloors[i] = rhoFloor;
    if (q > 0.0 && m > 0.0) {
      maxIonAbsQom = amrex::max(maxIonAbsQom, std::abs(q / m));
      if (rhoFloor > 0.0) {
        minPositiveIonMassFloor = amrex::min(minPositiveIonMassFloor, rhoFloor);
      }
    } else if (q < 0.0 && m > 0.0) {
      if (nEle < maxEleSpecies) {
        eleIdx[nEle] = i;
        eleQom2[nEle] = (q / m) * (q / m);
        eleAbsQom[nEle] = std::abs(q / m);
        ++nEle;
      }
    }
  }
  const Real waveRhoFloor =
      (minPositiveIonMassFloor < std::numeric_limits<Real>::max())
          ? minPositiveIonMassFloor
          : Real(0.0);

  const int iRhoC = iRho_;
  const int iUxC = iUx_;
  const int iUyC = iUy_;
  const int iUzC = iUz_;
  const int iPxxC = iPxx_;
  const int iPyyC = iPyy_;
  const int iPzzC = iPzz_;

  for (int iLev = 0; iLev < nLev; ++iLev) {
    const bool hasFiner = (iLev < finestLevel());
    auto const& cStatArrs = cell_status(iLev).const_arrays();
    auto const& nStatArrs = node_status(iLev).const_arrays();

    for (int i = 0; i < nSpecies; ++i) {
      const bool isIon =
          (parts[i]->get_charge() > 0.0 && parts[i]->get_mass() > 0.0);
      if (!isIon && !doReport)
        continue;
      const Real rhoFloor = ionMassFloors[i];
      const MultiFab& momMF = nodePlasma[i][iLev];
      auto const& ma = momMF.const_arrays();

      auto red = ParReduce(
          TypeList<ReduceOpMax, ReduceOpMax, ReduceOpMax, ReduceOpMax,
                   ReduceOpMax>{},
          TypeList<Real, Real, Real, Real, Real>{}, momMF, IntVect(0),
          [=] AMREX_GPU_DEVICE(int nb, int ii, int jj, int kk) noexcept
          -> GpuTuple<Real, Real, Real, Real, Real> {
            if (!is_active_cfl_node(cStatArrs[nb], nStatArrs[nb], ii, jj, kk,
                                    hasBody, hasFiner)) {
              return { Real(0.0), Real(0.0), Real(0.0), Real(0.0), Real(0.0) };
            }
            Array4<Real const> const& arr = ma[nb];
            const Real rho = arr(ii, jj, kk, iRhoC);
            if (rho <= 0.0) {
              return { Real(0.0), Real(0.0), Real(0.0), Real(0.0), Real(0.0) };
            }
            const Real invRho = Real(1.0) / rho;
            const Real p3 = arr(ii, jj, kk, iPxxC) + arr(ii, jj, kk, iPyyC) +
                            arr(ii, jj, kk, iPzzC);
            const Real vth =
                (p3 > 0.0) ? std::sqrt(p3 * invRho * (Real(1.0) / Real(3.0)))
                           : Real(0.0);
            Real uIon = 0.0;
            if (isIon) {
              const Real mx = arr(ii, jj, kk, iUxC);
              const Real my = arr(ii, jj, kk, iUyC);
              const Real mz = arr(ii, jj, kk, iUzC);
              const Real uBulk =
                  std::sqrt(mx * mx + my * my + mz * mz) * invRho;
              uIon = uBulk + Real(3.0) * vth;
            }
            const bool above = (rhoFloor <= 0.0 || rho >= rhoFloor);
            return { above ? uIon : Real(0.0), uIon, above ? vth : Real(0.0),
                     vth, above ? Real(1.0) : Real(0.0) };
          });

      const int idx = iLev * nSpecies + i;
      allMax[5 * idx + 0] = amrex::get<0>(red);
      allMax[5 * idx + 1] = amrex::get<1>(red);
      allMax[5 * idx + 2] = amrex::get<2>(red);
      allMax[5 * idx + 3] = amrex::get<3>(red);
      allMax[5 * idx + 4] = amrex::get<4>(red);
    }
  }

  //----------------------------------------------------------------------
  // Pass 2: Fused nodal ParReduce per level for:
  //   - max |B_tot| (ion gyrofrequency)
  //   - plasma fast magnetosonic + peak Hall-whistler wave speed
  //   - explicit #UPWINDB rate (Tier 1)
  //   - volume-weighted L2 ||dBdt||^2 and ||B_tot||^2 (Tier 3)
  //----------------------------------------------------------------------
  const bool useTier3 =
      (tc->get_cycle() > 0 && !wasStepDtTruncated && lastFullPicStepDt > 0.0);
  const bool isFake2D = is_fake_2d();
  const Real fixedUpVel = fixedUpwindVel;
  const bool doUpwindB = useUpwindB;
  const bool doCurlUpB = useCurlUpwindB;

  Real maxBAll = 0.0;
  Real maxWaveInvDtFilt = 0.0;
  Real maxWaveInvDtFallback = 0.0;
  Real hasWaveAboveFloor = 0.0;
  Real maxUpwindBInvDt = 0.0;
  Real sumDB2Vol = 0.0;
  Real sumB2Vol = 0.0;

  for (int iLev = 0; iLev < nLev; ++iLev) {
    const bool hasFiner = (iLev < finestLevel());
    const Box& domBox = Geom(iLev).Domain();
    const auto dx = Geom(iLev).CellSize();
    Real dxActiveMin = std::numeric_limits<Real>::max();
    Real cellVol = 1.0;
    GpuArray<bool, 3> activeDir = { false, false, false };
    GpuArray<Real, 3> invDxDir = { 0.0, 0.0, 0.0 };
    for (int d = 0; d < nDim; ++d) {
      cellVol *= dx[d];
      const bool isActive = (domBox.length(d) >= 2) && !(isFake2D && d == iz_);
      activeDir[d] = isActive;
      if (isActive) {
        invDxDir[d] = Real(1.0) / dx[d];
        dxActiveMin = amrex::min(dxActiveMin, dx[d]);
      }
    }
    if (dxActiveMin >= std::numeric_limits<Real>::max()) {
      dxActiveMin = dxMin[iLev];
    }
    const Real kMax = kPi / dxActiveMin;
    const Real invDxMin = Real(1.0) / dxMin[iLev];

    const MultiFab& totMF = nodePlasma[nSpecies][iLev];
    auto const& totArrs = totMF.const_arrays();
    auto const& cStatArrs = cell_status(iLev).const_arrays();
    auto const& nStatArrs = node_status(iLev).const_arrays();

    const bool hasB = !nodeB[iLev].empty();
    const bool hasB0 = hasB && use_intrinsic_B() && !nodeB0[iLev].empty();
    const bool hasDBdt = useTier3 && !dBdt[iLev].empty();
    const bool hasUBg = doUpwindB && (fixedUpVel <= 0.0) && !uBg[iLev].empty();

    auto const& bArrs = hasB ? nodeB[iLev].const_arrays() : totArrs;
    auto const& b0Arrs = hasB0 ? nodeB0[iLev].const_arrays() : totArrs;
    auto const& dbdtArrs = hasDBdt ? dBdt[iLev].const_arrays() : totArrs;
    auto const& uBgArrs = hasUBg ? uBg[iLev].const_arrays() : totArrs;

    auto const& eleArr0 =
        (nEle > 0) ? nodePlasma[eleIdx[0]][iLev].const_arrays() : totArrs;
    auto const& eleArr1 =
        (nEle > 1) ? nodePlasma[eleIdx[1]][iLev].const_arrays() : totArrs;
    auto const& eleArr2 =
        (nEle > 2) ? nodePlasma[eleIdx[2]][iLev].const_arrays() : totArrs;
    auto const& eleArr3 =
        (nEle > 3) ? nodePlasma[eleIdx[3]][iLev].const_arrays() : totArrs;

    const Real eq0 = eleQom2[0], eq1 = eleQom2[1], eq2 = eleQom2[2],
               eq3 = eleQom2[3];
    const Real ea0 = eleAbsQom[0], ea1 = eleAbsQom[1], ea2 = eleAbsQom[2],
               ea3 = eleAbsQom[3];
    const int nEleLocal = nEle;

    auto redLev = ParReduce(
        TypeList<ReduceOpMax, ReduceOpMax, ReduceOpMax, ReduceOpMax,
                 ReduceOpMax, ReduceOpSum, ReduceOpSum>{},
        TypeList<Real, Real, Real, Real, Real, Real, Real>{}, totMF, IntVect(0),
        [=] AMREX_GPU_DEVICE(int nb, int ii, int jj, int kk)
            noexcept -> GpuTuple<Real, Real, Real, Real, Real, Real, Real> {
              if (!is_active_cfl_node(cStatArrs[nb], nStatArrs[nb], ii, jj, kk,
                                      hasBody, hasFiner)) {
                return { Real(0.0), Real(0.0), Real(0.0), Real(0.0),
                         Real(0.0), Real(0.0), Real(0.0) };
              }

              Real bx = 0.0, by = 0.0, bz = 0.0;
              if (hasB) {
                bx = bArrs[nb](ii, jj, kk, ix_);
                by = bArrs[nb](ii, jj, kk, iy_);
                bz = bArrs[nb](ii, jj, kk, iz_);
                if (hasB0) {
                  bx += b0Arrs[nb](ii, jj, kk, ix_);
                  by += b0Arrs[nb](ii, jj, kk, iy_);
                  bz += b0Arrs[nb](ii, jj, kk, iz_);
                }
              }
              const Real b2 = bx * bx + by * by + bz * bz;
              const Real bMag = std::sqrt(b2);

              Real db2 = 0.0;
              if (hasDBdt) {
                const Real dbx = dbdtArrs[nb](ii, jj, kk, ix_);
                const Real dby = dbdtArrs[nb](ii, jj, kk, iy_);
                const Real dbz = dbdtArrs[nb](ii, jj, kk, iz_);
                db2 = dbx * dbx + dby * dby + dbz * dbz;
              }

              const Array4<Real const>& tArr = totArrs[nb];
              const Real rhoTot = tArr(ii, jj, kk, iRhoC);
              const Real invRhoTot =
                  (rhoTot > 0.0) ? (Real(1.0) / rhoTot) : Real(0.0);
              const Real u0x = tArr(ii, jj, kk, iUxC) * invRhoTot;
              const Real u0y = tArr(ii, jj, kk, iUyC) * invRhoTot;
              const Real u0z = tArr(ii, jj, kk, iUzC) * invRhoTot;

              Real upRate = 0.0;
              if (doUpwindB) {
                const Real uxUp =
                    (fixedUpVel > 0.0)
                        ? fixedUpVel
                        : (hasUBg ? std::abs(uBgArrs[nb](ii, jj, kk, ix_))
                                  : std::abs(u0x));
                const Real uyUp =
                    (fixedUpVel > 0.0)
                        ? fixedUpVel
                        : (hasUBg ? std::abs(uBgArrs[nb](ii, jj, kk, iy_))
                                  : std::abs(u0y));
                const Real uzUp =
                    (fixedUpVel > 0.0)
                        ? fixedUpVel
                        : (hasUBg ? std::abs(uBgArrs[nb](ii, jj, kk, iz_))
                                  : std::abs(u0z));
                const Real rx = activeDir[0] ? (uxUp * invDxDir[0]) : Real(0.0);
                const Real ry = activeDir[1] ? (uyUp * invDxDir[1]) : Real(0.0);
                const Real rz = activeDir[2] ? (uzUp * invDxDir[2]) : Real(0.0);
                if (doCurlUpB) {
                  upRate = amrex::max(rx, amrex::max(ry, rz));
                } else {
                  upRate = rx + ry + rz;
                }
              }

              Real waveInvDt = 0.0;
              bool aboveFloor = false;
              if (rhoTot > 0.0) {
                Real rhoE = 0.0;
                Real pE = 0.0;
                Real wpe2 = 0.0;
                Real maxEleQom = 0.0;
                auto accum_ele = [&](const Array4<Real const>& eArr, Real qom2,
                                     Real absQom) {
                  const Real re = eArr(ii, jj, kk, iRhoC);
                  if (re > 0.0) {
                    rhoE += re;
                    const Real pe3 = eArr(ii, jj, kk, iPxxC) +
                                     eArr(ii, jj, kk, iPyyC) +
                                     eArr(ii, jj, kk, iPzzC);
                    if (pe3 > 0.0) {
                      pE += pe3 * (Real(1.0) / Real(3.0));
                    }
                    wpe2 += fourPI * qom2 * re;
                    maxEleQom = amrex::max(maxEleQom, absQom);
                  }
                };
                if (nEleLocal > 0)
                  accum_ele(eleArr0[nb], eq0, ea0);
                if (nEleLocal > 1)
                  accum_ele(eleArr1[nb], eq1, ea1);
                if (nEleLocal > 2)
                  accum_ele(eleArr2[nb], eq2, ea2);
                if (nEleLocal > 3)
                  accum_ele(eleArr3[nb], eq3, ea3);

                const Real rhoIon = amrex::max(rhoTot - rhoE, Real(0.0));
                if (rhoIon > 0.0) {
                  const Real pTot = amrex::max((tArr(ii, jj, kk, iPxxC) +
                                                tArr(ii, jj, kk, iPyyC) +
                                                tArr(ii, jj, kk, iPzzC)) *
                                                   (Real(1.0) / Real(3.0)),
                                               Real(0.0));
                  const Real pIon = amrex::max(pTot - pE, Real(0.0));
                  const Real u0 = std::sqrt(u0x * u0x + u0y * u0y + u0z * u0z);

                  const Real vA2 = b2 / (fourPI * rhoTot);
                  const Real sigmaI = vA2;
                  const Real vAEff2 = vA2 / (Real(1.0) + sigmaI);

                  const Real lambdaD2 = (rhoE > 0.0 && wpe2 > 0.0)
                                            ? (pE / (rhoE * wpe2))
                                            : Real(0.0);
                  const Real csIon2 = gamma0 * pIon * invRhoTot;
                  const Real csEle2 = (gamma0 * pE * invRhoTot) /
                                      (Real(1.0) + kMax * kMax * lambdaD2);
                  const Real csEff2 = csIon2 + (rhoIon * invRhoTot) * csEle2;
                  const Real vFastEff =
                      amrex::min(std::sqrt(vAEff2 + csEff2), Real(1.0));
                  const Real cEffFast =
                      (cfl + sigmaI * cLightMax) / (Real(1.0) + sigmaI);
                  const Real invDtFast = (u0 + vFastEff) * invDxMin / cEffFast;

                  Real invDtW = 0.0;
                  const Real omegaCe = maxEleQom * bMag;
                  if (wpe2 > 0.0 && omegaCe > 0.0) {
                    const Real wpe = std::sqrt(wpe2);
                    const Real kStar = amrex::min(kMax, wpe);
                    const Real vPhiW =
                        (kStar * omegaCe) / (wpe2 + kStar * kStar);
                    const Real sigmaE = vPhiW * vPhiW;
                    const Real vPhiWEff = vPhiW / std::sqrt(Real(1.0) + sigmaE);
                    const Real cEffW =
                        (cfl + sigmaE * cLightMax) / (Real(1.0) + sigmaE);
                    invDtW = (u0 + vPhiWEff) * invDxMin / cEffW;
                  }

                  waveInvDt = amrex::max(invDtFast, invDtW);
                  aboveFloor = (waveRhoFloor <= 0.0 || rhoIon >= waveRhoFloor);
                }
              }

              return { bMag,      aboveFloor ? waveInvDt : Real(0.0),
                       waveInvDt, aboveFloor ? Real(1.0) : Real(0.0),
                       upRate,    db2,
                       b2 };
            });

    maxBAll = amrex::max(maxBAll, amrex::get<0>(redLev));
    maxWaveInvDtFilt = amrex::max(maxWaveInvDtFilt, amrex::get<1>(redLev));
    maxWaveInvDtFallback =
        amrex::max(maxWaveInvDtFallback, amrex::get<2>(redLev));
    hasWaveAboveFloor = amrex::max(hasWaveAboveFloor, amrex::get<3>(redLev));
    maxUpwindBInvDt = amrex::max(maxUpwindBInvDt, amrex::get<4>(redLev));
    sumDB2Vol += amrex::get<5>(redLev) * cellVol;
    sumB2Vol += amrex::get<6>(redLev) * cellVol;
  }

  allMax[pass2Offset + 0] = maxBAll;
  allMax[pass2Offset + 1] = maxWaveInvDtFilt;
  allMax[pass2Offset + 2] = maxWaveInvDtFallback;
  allMax[pass2Offset + 3] = hasWaveAboveFloor;
  allMax[pass2Offset + 4] = maxUpwindBInvDt;

  //----------------------------------------------------------------------
  // Pass 3: Open / inflow boundary-face injection guard (on by default).
  //         Scans only domain boundary node slices where open/inflow BCs exist.
  //----------------------------------------------------------------------
  Real maxBndInvDt = 0.0;
  bool anyOpenOrInflow = false;
  for (int i = 0; i < nSpecies && !anyOpenOrInflow; ++i) {
    const auto& pbc = parts[i]->get_bc();
    for (int d = 0; d < nDim; ++d) {
      if (Geom(0).Domain().length(d) < 2 || (isFake2D && d == iz_))
        continue;
      if (pbc.lo[d] == ParticleBC::open || pbc.lo[d] == ParticleBC::inflow ||
          pbc.hi[d] == ParticleBC::open || pbc.hi[d] == ParticleBC::inflow) {
        anyOpenOrInflow = true;
        break;
      }
    }
  }

  if (anyOpenOrInflow) {
    for (int iLev = 0; iLev < nLev; ++iLev) {
      const Box& dom = Geom(iLev).Domain();
      const auto dx = Geom(iLev).CellSize();
      const bool hasFiner = (iLev < finestLevel());
      const auto& cStatMF = cell_status(iLev);
      const auto& nStatMF = node_status(iLev);

      for (int i = 0; i < nSpecies; ++i) {
        const auto& pbc = parts[i]->get_bc();
        const Real rhoFloor = ionMassFloors[i];
        const MultiFab& momMF = nodePlasma[i][iLev];

        for (int d = 0; d < nDim; ++d) {
          if (dom.length(d) < 2 || (isFake2D && d == iz_))
            continue;
          const Real invDxN = Real(1.0) / dx[d];

          for (int side = 0; side < 2; ++side) {
            const int bcType = (side == 0) ? pbc.lo[d] : pbc.hi[d];
            if (bcType != ParticleBC::open && bcType != ParticleBC::inflow)
              continue;

            const int domEdge =
                (side == 0) ? dom.smallEnd(d) : (dom.bigEnd(d) + 1);
            for (MFIter mfi(momMF); mfi.isValid(); ++mfi) {
              const Box& bx = mfi.validbox();
              if (bx.smallEnd(d) > domEdge || bx.bigEnd(d) < domEdge)
                continue;

              Box slice = bx;
              slice.setSmall(d, domEdge);
              slice.setBig(d, domEdge);

              const Array4<Real const> arr = momMF[mfi].const_array();
              const Array4<int const> cArr = cStatMF[mfi].const_array();
              const Array4<int const> nArr = nStatMF[mfi].const_array();

              Real localMax = 0.0;
              amrex::Loop(slice, [&](int ii, int jj, int kk) noexcept {
                if (!is_active_cfl_node(cArr, nArr, ii, jj, kk, hasBody,
                                        hasFiner))
                  return;
                const Real rho = arr(ii, jj, kk, iRhoC);
                if (rho <= 0.0 || (rhoFloor > 0.0 && rho < rhoFloor))
                  return;
                const Real invRho = Real(1.0) / rho;
                const Real mx = arr(ii, jj, kk, iUxC);
                const Real my = arr(ii, jj, kk, iUyC);
                const Real mz = arr(ii, jj, kk, iUzC);
                const Real uBulk =
                    std::sqrt(mx * mx + my * my + mz * mz) * invRho;
                const Real p3 = arr(ii, jj, kk, iPxxC) +
                                arr(ii, jj, kk, iPyyC) + arr(ii, jj, kk, iPzzC);
                const Real vth =
                    (p3 > 0.0)
                        ? std::sqrt(p3 * invRho * (Real(1.0) / Real(3.0)))
                        : Real(0.0);
                const Real vFlux = amrex::min(uBulk + vth, Real(1.0));
                localMax = amrex::max(localMax, vFlux * invDxN);
              });
              maxBndInvDt = amrex::max(maxBndInvDt, localMax);
            }
          }
        }
      }
    }
    allMax[bndOffset] = maxBndInvDt;
  }

  // Single MPI max collective for Pass 1, Pass 2, and Pass 3, plus optional
  // Tier 3 L2 sum collective.
  ParallelDescriptor::ReduceRealMax(allMax.data(), allMax.size());

  Real pass2Sum[2] = { sumDB2Vol, sumB2Vol };
  if (useTier3) {
    ParallelDescriptor::ReduceRealSum(pass2Sum, 2);
  }
  sumDB2Vol = pass2Sum[0];
  sumB2Vol = pass2Sum[1];

  if (doReport) {
    maxUthSpecies.assign(nPair, 0.0);
  }

  Real dtIonAdv = std::numeric_limits<Real>::max();
  for (int iLev = 0; iLev < nLev; ++iLev) {
    Real maxIonSpeedLev = 0.0;
    for (int i = 0; i < nSpecies; ++i) {
      const int idx = iLev * nSpecies + i;
      const bool useFiltered = (allMax[5 * idx + 4] > 0.0);
      const Real ionSp =
          useFiltered ? allMax[5 * idx + 0] : allMax[5 * idx + 1];
      const Real uthSp =
          useFiltered ? allMax[5 * idx + 2] : allMax[5 * idx + 3];
      maxIonSpeedLev = amrex::max(maxIonSpeedLev, ionSp);
      if (doReport) {
        maxUthSpecies[idx] = uthSp;
        if (!doCompact) {
          Print() << printPrefix << std::setprecision(5) << "lev " << iLev
                  << " Species " << i << ": max(uth) = " << uthSp << std::endl;
        }
      }
    }
    if (maxIonSpeedLev > 0.0) {
      dtIonAdv = amrex::min(dtIonAdv, cfl * dxMin[iLev] / maxIonSpeedLev);
    }
  }

  maxBAll = allMax[pass2Offset + 0];
  const Real maxWaveInvDt = (allMax[pass2Offset + 3] > 0.0)
                                ? allMax[pass2Offset + 1]
                                : allMax[pass2Offset + 2];
  maxUpwindBInvDt = allMax[pass2Offset + 4];
  maxBndInvDt = allMax[bndOffset];

  const Real dtIonGyro = (maxIonAbsQom > 0.0 && maxBAll > 0.0)
                             ? thetaGyroIon / (maxIonAbsQom * maxBAll)
                             : std::numeric_limits<Real>::max();
  const Real dtWave = (maxWaveInvDt > 0.0) ? (Real(1.0) / maxWaveInvDt)
                                           : std::numeric_limits<Real>::max();
  const Real dtUpwindB = (doUpwindB && maxUpwindBInvDt > 0.0)
                             ? (cflUpwindB / maxUpwindBInvDt)
                             : std::numeric_limits<Real>::max();
  const Real dtBnd = (maxBndInvDt > 0.0) ? (cflBnd / maxBndInvDt)
                                         : std::numeric_limits<Real>::max();

  //----------------------------------------------------------------------
  // Tier 1: Hard stability bounds (absorbing BC, upwind B, solver failure)
  //----------------------------------------------------------------------
  Real dtAbsorb = std::numeric_limits<Real>::max();
  if (hasAbsorbBC_) {
    const Real cAbsorb = (absorbCharSpeed > 0.0) ? absorbCharSpeed : Real(1.0);
    for (int iLev = 0; iLev < nLev; ++iLev) {
      const auto& dx = Geom(iLev).CellSize();
      const Box& domBox = Geom(iLev).Domain();
      for (int d = 0; d < nDim; ++d) {
        if (domBox.length(d) < 2 || (isFake2D && d == iz_))
          continue;
        if (bcField.face(d, 0) == FieldBC::absorb ||
            bcField.face(d, 1) == FieldBC::absorb) {
          dtAbsorb = amrex::min(dtAbsorb, cflAbsorb * dx[d] / cAbsorb);
        }
      }
    }
  }

  const Real dtGmresFail = (useTier3 && lastESolverFailed)
                               ? (Real(0.5) * lastFullPicStepDt)
                               : std::numeric_limits<Real>::max();

  Real dtTier1 = std::numeric_limits<Real>::max();
  std::string tier1Reason;
  auto pick_tier1 = [&](Real cand, const char* reason) {
    if (cand < dtTier1) {
      dtTier1 = cand;
      tier1Reason = reason;
    }
  };
  pick_tier1(dtAbsorb, "absorb BC stability");
  pick_tier1(dtUpwindB, "upwindB stability");
  pick_tier1(dtGmresFail, "GMRES non-convergence");

  //----------------------------------------------------------------------
  // Tier 2: Physical macro, wave, boundary, and light-wave limits
  //----------------------------------------------------------------------
  const Real dtCLight = (dxMinAll < std::numeric_limits<Real>::max())
                            ? (cLightMax * dxMinAll)
                            : tc->get_dummy_dt();

  Real dtTier2 = std::numeric_limits<Real>::max();
  std::string tier2Reason = "light-wave cap";
  auto pick_tier2 = [&](Real cand, const char* reason) {
    if (cand < dtTier2) {
      dtTier2 = cand;
      tier2Reason = reason;
    }
  };
  pick_tier2(dtIonAdv, "ion advection");
  pick_tier2(dtIonGyro, "ion gyrofrequency");
  pick_tier2(dtWave, "fast/whistler wave");
  pick_tier2(dtBnd, "boundary injection");
  pick_tier2(dtCLight, "light-wave cap");

  //----------------------------------------------------------------------
  // Tier 3: A-posteriori implicit-solver and accuracy feedback
  //----------------------------------------------------------------------
  Real dtTier3 = std::numeric_limits<Real>::max();
  std::string tier3Reason;
  Real epsB = 0.0;
  if (useTier3) {
    if (lastESolverMaxIter > gmresIterHi) {
      const Real cand = lastFullPicStepDt * std::sqrt(Real(gmresIterTarget) /
                                                      Real(lastESolverMaxIter));
      if (cand < dtTier3) {
        dtTier3 = cand;
        tier3Reason = "GMRES iterations";
      }
    }
    Real b2VolMin = 0.0;
    if (momentFluid) {
      // Without noise, B of an unmagnetized plasma is only roundoff, and its
      // relative change means nothing.
      Real energy = plasmaEnergy[iTot];
      ParallelDescriptor::ReduceRealSum(energy);
      b2VolMin = 1e-12 * 2.0 * fourPI * energy;
    }
    if (sumB2Vol > b2VolMin) {
      epsB = lastFullPicStepDt * std::sqrt(sumDB2Vol / sumB2Vol);
      if (epsB > dBRelMax) {
        const Real cand = lastFullPicStepDt * (dBRelMax / epsB);
        if (cand < dtTier3) {
          dtTier3 = cand;
          tier3Reason = "dB/B accuracy";
        }
      }
    }
    if (use_divE_correction() && lastDivEClampFrac > divEClampMax) {
      const Real cand =
          lastFullPicStepDt * std::sqrt(divEClampMax / lastDivEClampFrac);
      if (cand < dtTier3) {
        dtTier3 = cand;
        tier3Reason = "divE clamp";
      }
    }
  }

  //----------------------------------------------------------------------
  // Arbitration, deadband, and asymmetric smoothing
  //----------------------------------------------------------------------
  Real dtTarget = dtTier2;
  std::string reason = tier2Reason;
  if (dtTier3 < dtTarget) {
    dtTarget = dtTier3;
    reason = tier3Reason;
  }
  if (dtTier1 < dtTarget) {
    dtTarget = dtTier1;
    reason = tier1Reason;
  }

  const Real dtMaxCap = tc->get_dt_max();
  if (dtMaxCap > 0.0 && dtTarget > dtMaxCap) {
    dtTarget = dtMaxCap;
    reason = "dtMax cap";
  }

  if (dtOld <= 0.0) {
    dtNext = dtTarget;
    doImmediateCut = true;
  } else if (dtTier1 < dtOld) {
    dtNext = dtTarget;
    doImmediateCut = true;
  } else {
    doImmediateCut = false;
    if (dtTarget >= deadbandLo * dtOld && dtTarget <= deadbandHi * dtOld) {
      dtNext = dtOld;
    } else {
      dtNext = amrex::Clamp(dtTarget, dtShrinkMin * dtOld, dtGrowthMax * dtOld);
    }
    if (dtMaxCap > 0.0 && dtNext > dtMaxCap) {
      dtNext = dtMaxCap;
    }
  }

  dtLimitingReason = reason;
  maxCFL = (dxMinAll > 0.0 && dxMinAll < std::numeric_limits<Real>::max())
               ? (dtNext / dxMinAll)
               : Real(0.0);

  if (doReport && !doCompact) {
    Print() << printPrefix << std::setprecision(4)
            << "physics dt: c*dt/dxMin = " << maxCFL
            << ", GMRES maxIter = " << lastESolverMaxIter << ", epsB = " << epsB
            << ", divEClamp = " << lastDivEClampFrac
            << ", reason = " << dtLimitingReason << std::endl;
  }
}
