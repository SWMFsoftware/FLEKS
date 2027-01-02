#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <numeric>

#include <AMReX_ParReduce.H>
#include <AMReX_Scan.H>

#include "GpuBackend.h"
#include "InitialCondition.h"
#include "Morton.h"
#include "Particles.h"
#include "RandNumHD.h"
#include "SWMFInterface.h"
#include "Timer.h"
#include "Utility.h"

using namespace amrex;

namespace {

template <class AoSType>
bool validate_merged_weights(const AoSType& particles, const Vector<int>& idx_I,
                             const Vector<Real>& x, int nPartCombine,
                             int nPartNew, Real mergeRatioMax) {
  const Real c0 = Real(nPartCombine) / nPartNew * mergeRatioMax;
  for (int ip = 0; ip < nPartNew; ip++) {
    const Real pold = particles[idx_I[ip]].rdata(PicParticles::iqp_);
    const Real pnew = x[ip];
    const bool sameSign =
        (pold > 0.0 && pnew > 0.0) || (pold < 0.0 && pnew < 0.0);
    if (!std::isfinite(pnew) || !sameSign) {
      return false;
    }
    const Real apold = std::abs(pold);
    const Real apnew = std::abs(pnew);
    if (apnew > c0 * apold || apold > c0 * apnew) {
      return false;
    }
  }
  return true;
}

} // namespace

// External-linkage namespace: CUDA 12.6 rejects AMREX_GPU_DEVICE lambdas
// inside anonymous namespaces or static functions.
namespace fleks_resample_detail {

AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void shift_presplit_uniform(
    Real& pos1, Real& pos2, Real lo, Real hi, int nSub,
    bool useUniformWrap) noexcept {
  const Real span = hi - lo;
  if (span <= Real(0.0))
    return;
  const Real c = amrex::max(lo, amrex::min(hi, pos1));
  const int bins = (nSub > 1) ? nSub : 1;
  if (!useUniformWrap) {
    // Along the dominant flow axis, use a small CoM-preserving symmetric shift
    // so splitting near the upstream collar edge never creates a half-cell
    // steady-state flux deficit.
    const Real halfSep = amrex::min(Real(0.05) * span / static_cast<Real>(bins),
                                    amrex::min(c - lo, hi - c));
    pos1 = c - halfSep;
    pos2 = c + halfSep;
    return;
  }
  const Real subSpan = span / static_cast<Real>(bins);
  const Real step = Real(0.5) * subSpan;
  int subIdx = 0;
  if (bins > 1) {
    subIdx = static_cast<int>((c - lo) / subSpan);
    if (subIdx < 0)
      subIdx = 0;
    if (subIdx >= bins)
      subIdx = bins - 1;
  }
  const Real subMid = lo + (static_cast<Real>(subIdx) + Real(0.5)) * subSpan;
  const Real shifted = (c < subMid) ? (c + step) : (c - step);
  pos1 = c;
  pos2 = amrex::max(lo, amrex::min(hi, shifted));
}

AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void presplit_split_axis_and_bins(
    Real absWeight, Real targetWeight, Real up, Real vp, Real wp,
    int nActiveDim, int iCycle, int ip, int& ax, int& nSub,
    bool& useUniformWrap) noexcept {
  const int dim = (nActiveDim > 1) ? nActiveDim : 1;
  const Real velAbs[3] = { amrex::Math::abs(up), amrex::Math::abs(vp),
                           amrex::Math::abs(wp) };
  int axFlow = 0;
  for (int d = 1; d < dim; ++d) {
    if (velAbs[d] > velAbs[axFlow])
      axFlow = d;
  }
  const Real ratio =
      (targetWeight > Real(0.0)) ? (absWeight / targetWeight) : Real(1.0);
  const int rlog =
      (ratio > Real(1.0)) ? static_cast<int>(llround(log2(ratio))) : 0;
  if (dim == 1) {
    ax = 0;
    useUniformWrap = false;
    const int shift = (rlog >= 1) ? ((rlog - 1 < 10) ? (rlog - 1) : 10) : 0;
    nSub = static_cast<int>(1ULL << shift);
  } else if (rlog >= 1) {
    const int k = rlog - 1;
    const int slot = k % dim;
    ax = (axFlow + slot) % dim;
    useUniformWrap = (slot != 0);
    const int pass = k / dim;
    const int shift = (pass < 10) ? pass : 10;
    nSub = static_cast<int>(1ULL << shift);
  } else {
    ax = (axFlow + 1 + ((iCycle + ip) % (dim - 1))) % dim;
    nSub = 1;
    useUniformWrap = true;
  }
}

AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE Real effective_limit_weight_ratio(
    Real maxRatio, bool isPreSplitCell, bool isNeutral) noexcept {
  constexpr Real kPreSplitMaxWeightRatio = Real(1.95);
  return (isPreSplitCell && !isNeutral)
             ? amrex::min(maxRatio, kPreSplitMaxWeightRatio)
             : maxRatio;
}

AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE int find_resample_box(
    const ResampleBoxGpuMeta* boxMeta, int nBoxes, int globalIdx,
    bool byBin) noexcept {
  int loB = 0;
  int hiB = nBoxes - 1;
  while (loB < hiB) {
    const int mid = (loB + hiB + 1) >> 1;
    const int off = byBin ? boxMeta[mid].binOff : boxMeta[mid].partOff;
    if (off <= globalIdx)
      loB = mid;
    else
      hiB = mid - 1;
  }
  return loB;
}

AMREX_GPU_DEVICE AMREX_FORCE_INLINE bool split_key_less(
    const ResampleSortKey& a, const ResampleSortKey& b,
    bool sortByWeight) noexcept {
  if (b.ip < 0)
    return a.ip >= 0;
  if (a.ip < 0)
    return false;
  if (sortByWeight) {
    if (amrex::Math::abs(a.qAbs - b.qAbs) > Real(1e-9) * (a.qAbs + b.qAbs))
      return a.qAbs > b.qAbs;
  }
  if (amrex::Math::abs(a.x - b.x) >
      Real(1e-9) * (amrex::Math::abs(a.x) + amrex::Math::abs(b.x)))
    return a.x > b.x;
  if (amrex::Math::abs(a.u - b.u) >
      Real(1e-9) * (amrex::Math::abs(a.u) + amrex::Math::abs(b.u)))
    return a.u > b.u;
  return a.ip < b.ip;
}

AMREX_GPU_DEVICE AMREX_FORCE_INLINE void shell_sort_keys(
    ResampleSortKey* keys, int n, bool sortByWeight) noexcept {
  if (n <= 1)
    return;
  int gap = 1;
  while (gap < n / 3)
    gap = 3 * gap + 1;
  while (gap >= 1) {
    for (int i = gap; i < n; ++i) {
      const ResampleSortKey val = keys[i];
      int j = i;
      while (j >= gap && split_key_less(val, keys[j - gap], sortByWeight)) {
        keys[j] = keys[j - gap];
        j -= gap;
      }
      keys[j] = val;
    }
    gap /= 3;
  }
}

template <class ParticleType>
AMREX_GPU_DEVICE AMREX_FORCE_INLINE void split_one_particle_device(
    ParticleType* pData, int pIdx, int ip, int outIdx, int addBeg,
    std::size_t oldN, std::size_t boxAddBase, int iup, int ivp, int iwp,
    int iqp, int iSupID, bool isPreSplitCell, Real refWeight, int nActiveDim,
    int iCycle, Real dl, Real xMin, Real xMax, Real yMin, Real yMax, Real zMin,
    Real zMax, long startId, int startSupId, long wrapAt, int myProc) noexcept {
  const Real cellMin[3] = { xMin, yMin, zMin };
  const Real cellMax[3] = { xMax, yMax, zMax };

  ParticleType& p = pData[pIdx];
  const Real qp1 = p.rdata(iqp);
  const Real up1 = p.rdata(iup);
  const Real vp1 = p.rdata(ivp);
  const Real wp1 = p.rdata(iwp);
  Real xp1 = p.pos(0);
  Real yp1 = p.pos(1);
#if (AMREX_SPACEDIM > 2)
  Real zp1 = p.pos(2);
#else
  Real zp1 = Real(0);
#endif
  const Real halfQ = qp1 * Real(0.5);
  p.rdata(iqp) = halfQ;

  ParticleType pnew{};
  if (isPreSplitCell) {
    pnew.pos(0) = xp1;
    pnew.pos(1) = yp1;
#if (AMREX_SPACEDIM > 2)
    pnew.pos(2) = zp1;
#endif
    int ax = 0;
    int nSub = 1;
    bool useUniformWrap = true;
    presplit_split_axis_and_bins(amrex::Math::abs(qp1), refWeight, up1, vp1,
                                 wp1, nActiveDim, iCycle, ip, ax, nSub,
                                 useUniformWrap);
    shift_presplit_uniform(p.pos(ax), pnew.pos(ax), cellMin[ax], cellMax[ax],
                           nSub, useUniformWrap);
  } else {
    const Real u2 = up1 * up1 + vp1 * vp1 + wp1 * wp1;
    const Real coef = (u2 < Real(1e-13)) ? Real(0.0) : (dl / sqrt(u2));
    const Real dpx = coef * up1;
    const Real dpy = coef * vp1;
    const Real dpz = coef * wp1;

    const Real xp2 = amrex::max(xMin, amrex::min(xMax, xp1 + dpx));
    const Real yp2 = amrex::max(yMin, amrex::min(yMax, yp1 + dpy));
    const Real zp2 = amrex::max(zMin, amrex::min(zMax, zp1 + dpz));

    xp1 = amrex::max(xMin, amrex::min(xMax, xp1 - dpx));
    yp1 = amrex::max(yMin, amrex::min(yMax, yp1 - dpy));
    zp1 = amrex::max(zMin, amrex::min(zMax, zp1 - dpz));

    p.pos(0) = xp1;
    p.pos(1) = yp1;
#if (AMREX_SPACEDIM > 2)
    p.pos(2) = zp1;
#endif

    pnew.pos(0) = xp2;
    pnew.pos(1) = yp2;
#if (AMREX_SPACEDIM > 2)
    pnew.pos(2) = zp2;
#endif
  }
  pnew.rdata(iup) = up1;
  pnew.rdata(ivp) = vp1;
  pnew.rdata(iwp) = wp1;
  pnew.rdata(iqp) = halfQ;

  const long gIdIdx = static_cast<long>(addBeg + outIdx);
  if (gIdIdx < wrapAt) {
    pnew.id() = static_cast<int>(startId + gIdIdx);
    pnew.idata(iSupID) = startSupId;
  } else {
    pnew.id() = static_cast<int>(1L + (gIdIdx - wrapAt));
    pnew.idata(iSupID) = startSupId + 1;
  }
  pnew.cpu() = myProc;

  const std::size_t dstSlot =
      oldN + (static_cast<std::size_t>(addBeg + outIdx) - boxAddBase);
  pData[dstSlot] = pnew;
}

template <class ParticleType, class TileType> struct ResampleLevelBatch {
  FleksResampleScratch<ParticleType>& sc;
  amrex::Vector<TileType*> tiles;
  int totalNP = 0;
  int totalBins = 0;
  int nBoxes = 0;

  explicit ResampleLevelBatch(FleksResampleScratch<ParticleType>& scratch)
      : sc(scratch) {}
};

template <class PC>
bool build_resample_level_histogram_gpu(
    PC& pc, int iLev, const amrex::GpuArray<amrex::Real, AMREX_SPACEDIM>& plo,
    const amrex::GpuArray<amrex::Real, AMREX_SPACEDIM>& invDx, int iqp,
    bool needMass, bool useAbsMass, bool needMaxQ, bool zeroAddCount,
    amrex::Real qomSign,
    ResampleLevelBatch<typename PC::ParticleType,
                       typename PC::ParticleTileType>& batch,
    const amrex::iMultiFab* tppcFab = nullptr,
    const amrex::iMultiFab* statusFab = nullptr) {
  using ParticleType = typename PC::ParticleType;
  using TileType = typename PC::ParticleTileType;
  using PIter = typename PC::PIter;

  auto& sc = batch.sc;
  batch.tiles.clear();
  sc.hBoxMeta.clear();
  sc.hPartPtrs.clear();
  if (tppcFab)
    sc.hTppcArrs.clear();
  if (statusFab)
    sc.hStatusArrs.clear();
  batch.totalNP = 0;
  batch.totalBins = 0;

  for (PIter pti(pc, iLev, stream_ordered_pti()); pti.isValid(); ++pti) {
    TileType& tile = pc.GetParticles(
        iLev)[std::make_pair(pti.index(), pti.LocalTileIndex())];
    const int np = static_cast<int>(tile.numParticles());
    const amrex::Box box = pti.validbox();
    const int nBins = static_cast<int>(box.numPts());
    if (np == 0 || nBins <= 0)
      continue;
    const amrex::Dim3 lo = amrex::lbound(box);
    const amrex::Dim3 len = amrex::length(box);
    batch.tiles.push_back(&tile);
    sc.hBoxMeta.push_back(ResampleBoxGpuMeta{
        pti.index(), np, batch.totalNP, batch.totalBins, nBins, lo, len });
    sc.hPartPtrs.push_back(
        reinterpret_cast<std::uintptr_t>(tile.GetArrayOfStructs()().data()));
    if (tppcFab)
      sc.hTppcArrs.push_back((*tppcFab)[pti.index()].const_array());
    if (statusFab)
      sc.hStatusArrs.push_back((*statusFab)[pti.index()].const_array());
    batch.totalNP += np;
    batch.totalBins += nBins;
  }

  batch.nBoxes = static_cast<int>(batch.tiles.size());
  if (batch.nBoxes == 0 || batch.totalNP == 0 || batch.totalBins == 0)
    return false;

  const int nBoxes = batch.nBoxes;
  const int totalNP = batch.totalNP;
  const int totalBins = batch.totalBins;

  // Persistent flat level-wide scratch buffers (zeroed in a single async
  // kernel instead of per-box allocations or sync calls).
  sc.dBoxMeta.resize(nBoxes);
  sc.dPartPtrs.resize(nBoxes);
  amrex::Gpu::copyAsync(amrex::Gpu::hostToDevice, sc.hBoxMeta.begin(),
                        sc.hBoxMeta.end(), sc.dBoxMeta.begin());
  amrex::Gpu::copyAsync(amrex::Gpu::hostToDevice, sc.hPartPtrs.begin(),
                        sc.hPartPtrs.end(), sc.dPartPtrs.begin());
  if (tppcFab) {
    sc.dTppcArrs.resize(nBoxes);
    amrex::Gpu::copyAsync(amrex::Gpu::hostToDevice, sc.hTppcArrs.begin(),
                          sc.hTppcArrs.end(), sc.dTppcArrs.begin());
  }
  if (statusFab) {
    sc.dStatusArrs.resize(nBoxes);
    amrex::Gpu::copyAsync(amrex::Gpu::hostToDevice, sc.hStatusArrs.begin(),
                          sc.hStatusArrs.end(), sc.dStatusArrs.begin());
  }

  sc.cellBin.resize(totalNP);
  sc.cellCount.resize(totalBins);
  if (needMass)
    sc.cellMass.resize(totalBins);
  if (needMaxQ)
    sc.cellMaxQ.resize(totalBins);
  if (zeroAddCount)
    sc.addCount.resize(totalBins);
  sc.selCount.resize(totalBins);
  sc.selOff.resize(totalBins);

  int* const binAll = sc.cellBin.data();
  int* const cntAll = sc.cellCount.data();
  amrex::Real* const massAll = needMass ? sc.cellMass.data() : nullptr;
  amrex::Real* const maxAll = needMaxQ ? sc.cellMaxQ.data() : nullptr;
  int* const addAll = zeroAddCount ? sc.addCount.data() : nullptr;
  const ResampleBoxGpuMeta* const boxMetaPtr = sc.dBoxMeta.data();
  const std::uintptr_t* const partPtrs = sc.dPartPtrs.data();

  amrex::ParallelFor(totalBins, [=] AMREX_GPU_DEVICE(int gb) noexcept {
    cntAll[gb] = 0;
    if (needMass)
      massAll[gb] = amrex::Real(0);
    if (needMaxQ)
      maxAll[gb] = amrex::Real(0);
    if (zeroAddCount)
      addAll[gb] = 0;
  });

  // Single level-wide Pass 1 histogram kernel (no per-box launch storm).
  amrex::ParallelFor(totalNP, [=] AMREX_GPU_DEVICE(int gip) noexcept {
    const int bi = find_resample_box(boxMetaPtr, nBoxes, gip, false);
    const ResampleBoxGpuMeta meta = boxMetaPtr[bi];
    const int ip = gip - meta.partOff;
    const ParticleType* const pData =
        reinterpret_cast<const ParticleType*>(partPtrs[bi]);
    const ParticleType& p = pData[ip];
    if (p.id() < 0) {
      binAll[gip] = -1;
      return;
    }
    const int ix =
        static_cast<int>(amrex::Math::floor((p.pos(0) - plo[0]) * invDx[0]));
    const int lx = amrex::min(amrex::max(ix - meta.lo.x, 0), meta.len.x - 1);
    const int iy =
        static_cast<int>(amrex::Math::floor((p.pos(1) - plo[1]) * invDx[1]));
    const int ly = amrex::min(amrex::max(iy - meta.lo.y, 0), meta.len.y - 1);
#if (AMREX_SPACEDIM > 2)
    const int iz =
        static_cast<int>(amrex::Math::floor((p.pos(2) - plo[2]) * invDx[2]));
    const int lz = amrex::min(amrex::max(iz - meta.lo.z, 0), meta.len.z - 1);
#else
    constexpr int lz = 0;
#endif
    const int lb = lx + meta.len.x * (ly + meta.len.y * lz);
    const int gb = meta.binOff + lb;
    binAll[gip] = lb;
    amrex::Gpu::Atomic::AddNoRet(&cntAll[gb], 1);
    if (needMass || needMaxQ) {
      const amrex::Real q = p.rdata(iqp);
      if (needMass) {
        const amrex::Real m = useAbsMass ? amrex::Math::abs(q) : (qomSign * q);
        amrex::Gpu::Atomic::AddNoRet(&massAll[gb], m);
      }
      if (needMaxQ) {
        amrex::Gpu::Atomic::Max(&maxAll[gb], amrex::Math::abs(q));
      }
    }
  });
  return true;
}

template <class ParticleType, class TileType>
bool finalize_resample_level_gpu(
    ResampleLevelBatch<ParticleType, TileType>& batch) {
  auto& sc = batch.sc;
  const int nBoxes = batch.nBoxes;
  const int totalNP = batch.totalNP;
  const int totalBins = batch.totalBins;

  // Single level-wide exclusive scan (1 sync per level).
  const int totalSelected = amrex::Scan::ExclusiveSum(
      totalBins, sc.selCount.data(), sc.selOff.data());
  if (totalSelected == 0) {
    return false;
  }

  // Persistent cursor + gather buffers across all boxes in one launch.
  sc.curPos.resize(totalBins);
  int* const curAll = sc.curPos.data();
  amrex::ParallelFor(totalBins,
                     [=] AMREX_GPU_DEVICE(int gb) noexcept { curAll[gb] = 0; });

  sc.idx.resize(totalSelected);
  sc.devBuf.resize(totalSelected);
  sc.hostIdx.resize(totalSelected);
  sc.hostBuf.resize(totalSelected);
  sc.hostSelCount.resize(totalBins);

  const int* const binAll = sc.cellBin.data();
  const int* const selCntAll = sc.selCount.data();
  const int* const offAll = sc.selOff.data();
  int* const idxPtr = sc.idx.data();
  ParticleType* const bufPtr = sc.devBuf.data();
  const ResampleBoxGpuMeta* const boxMetaPtr = sc.dBoxMeta.data();
  const std::uintptr_t* const partPtrs = sc.dPartPtrs.data();

  amrex::ParallelFor(totalNP, [=] AMREX_GPU_DEVICE(int gip) noexcept {
    const int lb = binAll[gip];
    if (lb < 0)
      return;
    const int bi = find_resample_box(boxMetaPtr, nBoxes, gip, false);
    const ResampleBoxGpuMeta meta = boxMetaPtr[bi];
    const int gb = meta.binOff + lb;
    if (selCntAll[gb] > 0) {
      const ParticleType* const pData =
          reinterpret_cast<const ParticleType*>(partPtrs[bi]);
      const int ip = gip - meta.partOff;
      const int pos = offAll[gb] + amrex::Gpu::Atomic::Add(&curAll[gb], 1);
      idxPtr[pos] = ip;
      bufPtr[pos] = pData[ip];
    }
  });

  amrex::Gpu::copyAsync(amrex::Gpu::deviceToHost, sc.selCount.begin(),
                        sc.selCount.end(), sc.hostSelCount.begin());
  amrex::Gpu::copyAsync(amrex::Gpu::deviceToHost, sc.idx.begin(), sc.idx.end(),
                        sc.hostIdx.begin());
  amrex::Gpu::copyAsync(amrex::Gpu::deviceToHost, sc.devBuf.begin(),
                        sc.devBuf.end(), sc.hostBuf.begin());
  amrex::Gpu::streamSynchronize();

  sc.cells.clear();
  sc.nPart.clear();
  sc.boxCellOff.assign(nBoxes, 0);
  sc.boxCellCnt.assign(nBoxes, 0);
  sc.boxSelOff.assign(nBoxes, 0);
  sc.boxSelCnt.assign(nBoxes, 0);

  std::vector<int> order;
  std::vector<int> tmpIdx;
  std::vector<ParticleType> tmpBuf;
  int offset = 0;
  for (int bi = 0; bi < nBoxes; ++bi) {
    const auto& meta = sc.hBoxMeta[bi];
    const amrex::Dim3 lo = meta.lo;
    const amrex::Dim3 len = meta.len;
    sc.boxCellOff[bi] = static_cast<int>(sc.cells.size());
    sc.boxSelOff[bi] = offset;
    int boxCells = 0;
    int boxSel = 0;
    for (int b = 0; b < meta.nBins; ++b) {
      const int nCellPart = sc.hostSelCount[meta.binOff + b];
      if (nCellPart <= 0)
        continue;
      if (nCellPart > 1) {
        // Restore source tile index order within each cell so sort ties do not
        // depend on GPU atomic arrival order.
        order.resize(nCellPart);
        std::iota(order.begin(), order.end(), 0);
        const int* const cellIdxPtr = sc.hostIdx.data() + offset;
        std::sort(order.begin(), order.end(), [cellIdxPtr](int a, int bIdx) {
          return cellIdxPtr[a] < cellIdxPtr[bIdx];
        });
        tmpIdx.resize(nCellPart);
        tmpBuf.resize(nCellPart);
        ParticleType* const cellBufPtr = sc.hostBuf.data() + offset;
        for (int i = 0; i < nCellPart; ++i) {
          tmpIdx[i] = cellIdxPtr[order[i]];
          tmpBuf[i] = cellBufPtr[order[i]];
        }
        std::copy(tmpIdx.begin(), tmpIdx.end(), sc.hostIdx.data() + offset);
        std::copy(tmpBuf.begin(), tmpBuf.end(), cellBufPtr);
      }
      const amrex::IntVect cell(AMREX_D_DECL(lo.x + b % len.x,
                                             lo.y + (b / len.x) % len.y,
                                             lo.z + b / (len.x * len.y)));
      sc.cells.push_back(cell);
      sc.nPart.push_back(nCellPart);
      ++boxCells;
      boxSel += nCellPart;
      offset += nCellPart;
    }
    sc.boxCellCnt[bi] = boxCells;
    sc.boxSelCnt[bi] = boxSel;
  }
  return !sc.cells.empty();
}

template <class ParticleType, class TileType>
void scatter_resample_level_gpu(
    ResampleLevelBatch<ParticleType, TileType>& batch,
    const amrex::Gpu::PinnedVector<ParticleType>& hostNewBuf,
    const amrex::Vector<int>& boxNewOff, const amrex::Vector<int>& boxNewCnt) {
  auto& sc = batch.sc;
  const int nBoxes = batch.nBoxes;
  const int totalSel = static_cast<int>(sc.idx.size());
  bool didWork = false;

  if (totalSel > 0) {
    amrex::Gpu::copyAsync(amrex::Gpu::hostToDevice, sc.hostIdx.begin(),
                          sc.hostIdx.end(), sc.idx.begin());
    amrex::Gpu::copyAsync(amrex::Gpu::hostToDevice, sc.hostBuf.begin(),
                          sc.hostBuf.end(), sc.devBuf.begin());
    const int* const idxAll = sc.idx.data();
    const ParticleType* const bufAll = sc.devBuf.data();
    for (int bi = 0; bi < nBoxes; ++bi) {
      const int nSel = sc.boxSelCnt[bi];
      if (nSel <= 0)
        continue;
      const int off = sc.boxSelOff[bi];
      ParticleType* const pData = batch.tiles[bi]->GetArrayOfStructs()().data();
      const int* const idxPtr = idxAll + off;
      const ParticleType* const bufPtr = bufAll + off;
      amrex::ParallelFor(nSel, [=] AMREX_GPU_DEVICE(int i)
                                   noexcept { pData[idxPtr[i]] = bufPtr[i]; });
      didWork = true;
    }
  }

  for (int bi = 0; bi < nBoxes; ++bi) {
    const int nAdd = boxNewCnt[bi];
    if (nAdd <= 0)
      continue;
    TileType& tile = *batch.tiles[bi];
    const std::size_t oldN = tile.numParticles();
    tile.resize(oldN + nAdd);
    amrex::Gpu::copyAsync(amrex::Gpu::hostToDevice,
                          hostNewBuf.begin() + boxNewOff[bi],
                          hostNewBuf.begin() + boxNewOff[bi] + nAdd,
                          tile.GetArrayOfStructs().begin() + oldN);
    didWork = true;
  }

  if (didWork) {
    amrex::Gpu::streamSynchronize();
  }
}

// On-device finish for split() and limit_weight() when !seperateVelocity &&
// !isNeutral: sorts selected cells in-place on device, reserves IDs in one
// host batch, resizes only tiles with additions, and applies parent updates +
// child appends in a single level-wide GPU kernel (zero particle D2H/H2D).
template <class PC>
void apply_binary_split_level_gpu(
    PC& pc,
    ResampleLevelBatch<typename PC::ParticleType,
                       typename PC::ParticleTileType>& batch,
    const amrex::GpuArray<amrex::Real, AMREX_SPACEDIM>& plo,
    const amrex::GpuArray<amrex::Real, AMREX_SPACEDIM>& cellSize, int iup,
    int ivp, int iwp, int iqp, int iSupID, bool isLimitWeight,
    bool sortByWeight, bool useTppcFab, bool useStatusFab, bool usePreSplitting,
    bool isPPVconstant, bool isFake2D, int nInitial, Real nominalTarget,
    int nActiveDim, int iCycle, int refMax, Real maxRatio, Real baseDl,
    Real maxNPPC, bool hasCellMass, Real qomSign,
    const amrex::Array4<int const>* tppcArrs,
    const amrex::Array4<int const>* statusArrs) {
  using ParticleType = typename PC::ParticleType;

  auto& sc = batch.sc;
  const int nBoxes = batch.nBoxes;
  const int totalNP = batch.totalNP;
  const int totalBins = batch.totalBins;

  // 1. Scan addCount -> addOff (returns totalAdd in 1 sync; exits immediately
  //    if no cell needs splitting on this level).
  sc.addOff.resize(totalBins);
  const int totalAdd = amrex::Scan::ExclusiveSum(totalBins, sc.addCount.data(),
                                                 sc.addOff.data());
  if (totalAdd == 0)
    return;

  // 2. Scan selCount -> selOff and cellFlag -> selCellOff.
  sc.selCellOff.resize(totalBins);
  const int totalSel = amrex::Scan::ExclusiveSum(totalBins, sc.selCount.data(),
                                                 sc.selOff.data());
  const int totalSelCells = amrex::Scan::ExclusiveSum(
      totalBins, sc.cellFlag.data(), sc.selCellOff.data());
  if (totalSel <= 0 || totalSelCells <= 0)
    return;

  // 3. Gather selected particle indices and active cell indices; compute
  //    per-box addition counts and copy only nBoxes ints D2H.
  sc.curPos.resize(totalBins);
  sc.selKeys.resize(totalSel);
  sc.selCellList.resize(totalSelCells);
  sc.dBoxAddCnt.resize(nBoxes);
  sc.dBoxNewOff.resize(nBoxes);
  sc.dBoxOldN.resize(nBoxes);
  sc.hBoxAddCnt.resize(nBoxes);
  sc.hBoxNewOff.resize(nBoxes);
  sc.hBoxOldN.resize(nBoxes);

  int* const curAll = sc.curPos.data();
  ResampleSortKey* const selKeysPtr = sc.selKeys.data();
  int* const selCellListPtr = sc.selCellList.data();
  int* const dBoxAddPtr = sc.dBoxAddCnt.data();
  const int* const binAll = sc.cellBin.data();
  const int* const selCntAll = sc.selCount.data();
  const int* const selOffAll = sc.selOff.data();
  const int* const addCntAll = sc.addCount.data();
  const int* const addOffAll = sc.addOff.data();
  const int* const flagAll = sc.cellFlag.data();
  const int* const selCellOffAll = sc.selCellOff.data();
  const Real* const massAll = hasCellMass ? sc.cellMass.data() : nullptr;
  const ResampleBoxGpuMeta* const boxMetaPtr = sc.dBoxMeta.data();
  const std::uintptr_t* const prePartPtrs = sc.dPartPtrs.data();

  amrex::ParallelFor(totalBins, [=] AMREX_GPU_DEVICE(int gb) noexcept {
    curAll[gb] = 0;
    if (flagAll[gb] > 0)
      selCellListPtr[selCellOffAll[gb]] = gb;
  });

  amrex::ParallelFor(totalNP, [=] AMREX_GPU_DEVICE(int gip) noexcept {
    const int lb = binAll[gip];
    if (lb < 0)
      return;
    const int bi = find_resample_box(boxMetaPtr, nBoxes, gip, false);
    const ResampleBoxGpuMeta meta = boxMetaPtr[bi];
    const int gb = meta.binOff + lb;
    if (selCntAll[gb] > 0) {
      const int ip = gip - meta.partOff;
      const ParticleType& p =
          reinterpret_cast<const ParticleType*>(prePartPtrs[bi])[ip];
      const int pos = selOffAll[gb] + amrex::Gpu::Atomic::Add(&curAll[gb], 1);
      selKeysPtr[pos] = ResampleSortKey{ amrex::Math::abs(p.rdata(iqp)),
                                         p.pos(0), p.rdata(iup), ip };
    }
  });

  amrex::ParallelFor(nBoxes, [=] AMREX_GPU_DEVICE(int bi) noexcept {
    const ResampleBoxGpuMeta meta = boxMetaPtr[bi];
    const int last = meta.binOff + meta.nBins - 1;
    dBoxAddPtr[bi] =
        (addOffAll[last] + addCntAll[last]) - addOffAll[meta.binOff];
  });

  amrex::Gpu::copyAsync(amrex::Gpu::deviceToHost, sc.dBoxAddCnt.begin(),
                        sc.dBoxAddCnt.end(), sc.hBoxAddCnt.begin());
  amrex::Gpu::streamSynchronize();

  // 4. Resize only tiles that receive split children and refresh device AoS
  //    pointers (Pass 1..3 have already completed above).
  int runningAdd = 0;
  for (int bi = 0; bi < nBoxes; ++bi) {
    auto& tile = *batch.tiles[bi];
    const std::size_t oldN = tile.numParticles();
    const int nAdd = sc.hBoxAddCnt[bi];
    sc.hBoxOldN[bi] = oldN;
    sc.hBoxNewOff[bi] = static_cast<std::size_t>(runningAdd);
    if (nAdd > 0) {
      tile.resize(oldN + static_cast<std::size_t>(nAdd));
      runningAdd += nAdd;
    }
    sc.hPartPtrs[bi] =
        reinterpret_cast<std::uintptr_t>(tile.GetArrayOfStructs()().data());
  }

  amrex::Gpu::copyAsync(amrex::Gpu::hostToDevice, sc.hPartPtrs.begin(),
                        sc.hPartPtrs.end(), sc.dPartPtrs.begin());
  amrex::Gpu::copyAsync(amrex::Gpu::hostToDevice, sc.hBoxOldN.begin(),
                        sc.hBoxOldN.end(), sc.dBoxOldN.begin());
  amrex::Gpu::copyAsync(amrex::Gpu::hostToDevice, sc.hBoxNewOff.begin(),
                        sc.hBoxNewOff.end(), sc.dBoxNewOff.begin());

  // 5. Reserve consecutive IDs once on host matching get_next_ids().
  long startId = 1;
  int startSupId = 1;
  long wrapAt = 1;
  pc.reserve_id_block(totalAdd, startId, startSupId, wrapAt);
  const int myProc = amrex::ParallelDescriptor::MyProc();

  const std::uintptr_t* const partPtrs = sc.dPartPtrs.data();
  const std::size_t* const boxOldNPtr = sc.dBoxOldN.data();
  const std::size_t* const boxNewOffPtr = sc.dBoxNewOff.data();
  const Real cellDx = cellSize[0];
  const Real cellDy = cellSize[1];
#if (AMREX_SPACEDIM > 2)
  const Real cellDz = cellSize[2];
#else
  const Real cellDz = Real(0);
#endif
  const Real ploX = plo[0];
  const Real ploY = plo[1];
#if (AMREX_SPACEDIM > 2)
  const Real ploZ = plo[2];
#else
  const Real ploZ = Real(0);
#endif

  // 6. Block-cooperative Pass 4 (1 block per selected cell): sort cached
  //    ResampleSortKeys in shared memory (bitonic sort for cnt <= 256, Shell
  //    sort fallback otherwise), then split parents in parallel into resized
  //    AoS tiles.
  constexpr int nThreads = 64;
  constexpr int maxSharedCnt = 256;
  constexpr std::size_t smemBytes =
      static_cast<std::size_t>(maxSharedCnt) * sizeof(ResampleSortKey) +
      sizeof(Real);

  launch_tiled_smem_gpu<nThreads>(
      totalSelCells, smemBytes, [=] AMREX_GPU_DEVICE() noexcept {
        const int cid = gpu_block_idx_x();
        const int tid = gpu_thread_idx_x();
        const int gb = selCellListPtr[cid];
        const int bi = find_resample_box(boxMetaPtr, nBoxes, gb, true);
        const ResampleBoxGpuMeta meta = boxMetaPtr[bi];
        const int lb = gb - meta.binOff;
        const int lx = lb % meta.len.x;
        const int ly = (lb / meta.len.x) % meta.len.y;
#if (AMREX_SPACEDIM > 2)
        const int lz = lb / (meta.len.x * meta.len.y);
#else
        constexpr int lz = 0;
#endif
        const int ci = meta.lo.x + lx;
        const int cj = meta.lo.y + ly;
#if (AMREX_SPACEDIM > 2)
        const int ck = meta.lo.z + lz;
#else
        constexpr int ck = 0;
#endif
        const int cnt = selCntAll[gb];
        const int beg = selOffAll[gb];
        const int nAddExpected = addCntAll[gb];
        const int addBeg = addOffAll[gb];
        if (cnt <= 0 || nAddExpected <= 0)
          return;

        ParticleType* const pData =
            reinterpret_cast<ParticleType*>(partPtrs[bi]);
        ResampleSortKey* const cellKeys = selKeysPtr + beg;
        ResampleSortKey* const sKeys =
            reinterpret_cast<ResampleSortKey*>(gpu_shared_mem<Real>());
        Real* const sMass = reinterpret_cast<Real*>(sKeys + maxSharedCnt);

        const Real xMin =
            ploX + static_cast<Real>(ci) * cellDx + cellDx * Real(1e-10);
        const Real xMax =
            ploX + static_cast<Real>(ci + 1) * cellDx - cellDx * Real(1e-10);
        const Real yMin =
            ploY + static_cast<Real>(cj) * cellDy + cellDy * Real(1e-10);
        const Real yMax =
            ploY + static_cast<Real>(cj + 1) * cellDy - cellDy * Real(1e-10);
#if (AMREX_SPACEDIM > 2)
        const Real zMin =
            ploZ + static_cast<Real>(ck) * cellDz + cellDz * Real(1e-10);
        const Real zMax =
            ploZ + static_cast<Real>(ck + 1) * cellDz - cellDz * Real(1e-10);
#else
        const Real zMin = Real(0);
        const Real zMax = Real(0);
#endif

        Real totalMass =
            (hasCellMass && massAll != nullptr) ? massAll[gb] : Real(0);
        int target = nInitial;
        if (useTppcFab && tppcArrs != nullptr) {
#if (AMREX_SPACEDIM > 2)
          target = tppcArrs[bi](ci, cj, ck);
#else
          target = tppcArrs[bi](ci, cj, 0);
#endif
        }

        bool isPreSplitCell = false;
        Real refWeight = Real(0);
        Real maxWeight = Real(0);
        Real dl = baseDl;
        if (isLimitWeight) {
          if (useTppcFab) {
            if (target <= 0)
              return;
            refWeight = totalMass / static_cast<Real>(target);
            isPreSplitCell =
                !(isPPVconstant && !isFake2D) && (target > nInitial);
            dl = (isPPVconstant && !isFake2D)
                     ? (Real(0.1) * cellDx /
                        amrex::max(Real(1.0), cbrt(static_cast<Real>(target))))
                     : (Real(4.0) * cellDx / sqrt(static_cast<Real>(target)));
          } else {
            const Real nRef = amrex::min(static_cast<Real>(cnt), nominalTarget);
            refWeight = totalMass / nRef;
            dl = Real(0.1) * cellDx / maxNPPC;
          }
          maxWeight =
              refWeight * effective_limit_weight_ratio(maxRatio, isPreSplitCell,
                                                       /*isNeutral=*/false);
        } else {
          int nGoal = nInitial;
          if (useTppcFab) {
            nGoal = target;
            if (usePreSplitting) {
              if (target > nInitial) {
                isPreSplitCell = true;
                dl = dl / static_cast<Real>(refMax);
              }
            } else {
              dl = Real(0.1) * cellDx /
                   amrex::max(Real(1.0), cbrt(static_cast<Real>(target)));
            }
          } else if (usePreSplitting && useStatusFab && statusArrs != nullptr) {
#if (AMREX_SPACEDIM > 2)
            const int st = statusArrs[bi](ci, cj, ck);
#else
            const int st = statusArrs[bi](ci, cj, 0);
#endif
            if (bit::is_refined_neighbour(st)) {
              isPreSplitCell = true;
              const Real refFactor = pow(static_cast<Real>(refMax), nDim);
              nGoal = static_cast<int>(nGoal * refFactor);
              dl = dl / static_cast<Real>(refMax);
            }
          }
          if (isPreSplitCell && !(hasCellMass && massAll != nullptr)) {
            if (tid == 0) {
              Real m = Real(0);
              for (int k = 0; k < cnt; ++k) {
                m += qomSign * pData[cellKeys[k].ip].rdata(iqp);
              }
              *sMass = m;
            }
            gpu_block_sync();
            totalMass = *sMass;
          }
          refWeight = (nGoal > 0 && totalMass > Real(0.0))
                          ? (totalMass / static_cast<Real>(nGoal))
                          : Real(0.0);
        }

        const bool useShared = (cnt <= maxSharedCnt);
        if (useShared) {
          int nPow2 = 1;
          while (nPow2 < cnt)
            nPow2 <<= 1;
          for (int i = tid; i < nPow2; i += nThreads) {
            sKeys[i] = (i < cnt)
                           ? cellKeys[i]
                           : ResampleSortKey{ Real(0), Real(0), Real(0), -1 };
          }
          gpu_block_sync();
          for (int k = 2; k <= nPow2; k <<= 1) {
            for (int j = k >> 1; j > 0; j >>= 1) {
              for (int i = tid; i < nPow2; i += nThreads) {
                const int ixj = i ^ j;
                if (ixj > i) {
                  const bool asc = ((i & k) == 0);
                  const bool lt =
                      split_key_less(sKeys[i], sKeys[ixj], sortByWeight);
                  if (asc ? !lt : lt) {
                    const ResampleSortKey tmp = sKeys[i];
                    sKeys[i] = sKeys[ixj];
                    sKeys[ixj] = tmp;
                  }
                }
              }
              gpu_block_sync();
            }
          }
        } else {
          if (tid == 0) {
            shell_sort_keys(cellKeys, cnt, sortByWeight);
          }
          gpu_block_sync();
        }

        const ResampleSortKey* const sortedKeys = useShared ? sKeys : cellKeys;
        const std::size_t boxAddBase = boxNewOffPtr[bi];
        const std::size_t oldN = boxOldNPtr[bi];

        if (!isLimitWeight) {
          for (int ip = tid; ip < nAddExpected; ip += nThreads) {
            split_one_particle_device(
                pData, sortedKeys[ip].ip, ip, ip, addBeg, oldN, boxAddBase, iup,
                ivp, iwp, iqp, iSupID, isPreSplitCell, refWeight, nActiveDim,
                iCycle, dl, xMin, xMax, yMin, yMax, zMin, zMax, startId,
                startSupId, wrapAt, myProc);
          }
        } else if (tid == 0) {
          int outIdx = 0;
          for (int ip = 0; ip < cnt; ++ip) {
            const ResampleSortKey key = sortedKeys[ip];
            if (key.qAbs < maxWeight)
              continue;
            if (outIdx >= nAddExpected)
              break;
            split_one_particle_device(
                pData, key.ip, ip, outIdx, addBeg, oldN, boxAddBase, iup, ivp,
                iwp, iqp, iSupID, isPreSplitCell, refWeight, nActiveDim, iCycle,
                dl, xMin, xMax, yMin, yMax, zMin, zMax, startId, startSupId,
                wrapAt, myProc);
            ++outIdx;
          }
        }
      });

  // Pass 4 reads persistent scratch buffers (and copyAsync reads sc.h*) that
  // the next AMR level or resampling stage immediately overwrites.
  amrex::Gpu::streamSynchronize();
}

AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE long calc_random_seed_dev(
    int speciesID, int iLev, int iCycle, int nxcg, int nycg, int nzcg, int ci,
    int cj, int ck, long prodNPPC) noexcept {
  const long nCellTotal = static_cast<long>(nxcg) * nycg * nzcg;
  if (iCycle > 0 && nCellTotal >= (1L << 20)) {
    return RandNumHD::mix_seed(speciesID, iLev, iCycle, ci, cj, ck, prodNPPC);
  }
  const long nCellOffset = nCellTotal * iCycle +
                           static_cast<long>(nycg) * nzcg * ci +
                           static_cast<long>(nzcg) * cj + ck;
  return static_cast<long>(speciesID + 3) * 7L * prodNPPC * nCellOffset;
}

AMREX_GPU_DEVICE AMREX_FORCE_INLINE bool merge_part_less(
    const MergeParticle& a, const MergeParticle& b) noexcept {
  if (b.ip < 0)
    return a.ip >= 0;
  if (a.ip < 0)
    return false;
  if (amrex::Math::abs(a.x - b.x) >
      Real(1e-9) * (amrex::Math::abs(a.x) + amrex::Math::abs(b.x)))
    return a.x > b.x;
  if (amrex::Math::abs(a.u - b.u) >
      Real(1e-9) * (amrex::Math::abs(a.u) + amrex::Math::abs(b.u)))
    return a.u > b.u;
  return a.ip < b.ip;
}

AMREX_GPU_DEVICE AMREX_FORCE_INLINE int find_parity_bin(Real v, Real vMin,
                                                        Real dv, Real invDv,
                                                        Real buf, int nCell,
                                                        int parity) noexcept {
  const int ic =
      amrex::min(nCell - 1, amrex::max(0, fastfloor((v - vMin) * invDv)));
  if ((ic & 1) == parity)
    return ic;
  if (ic > 0) {
    const Real bMaxL = vMin + (static_cast<Real>(ic) + buf) * dv;
    if (v <= bMaxL)
      return ic - 1;
  }
  if (ic + 1 < nCell) {
    const Real bMinR = vMin + (static_cast<Real>(ic + 1) - buf) * dv;
    if (v >= bMinR)
      return ic + 1;
  }
  return -1;
}

AMREX_GPU_DEVICE AMREX_FORCE_INLINE bool gauss_elimination_5x6_dev(
    Real* a, Real* x, const Real* ref) noexcept {
  constexpr int m = 5;
  constexpr int n = 6;
  for (int i = 0; i < m - 1; ++i) {
    for (int k = i + 1; k < m; ++k) {
      if (amrex::Math::abs(a[i * n + i]) < amrex::Math::abs(a[k * n + i])) {
        for (int j = 0; j < n; ++j) {
          const Real tmp = a[i * n + j];
          a[i * n + j] = a[k * n + j];
          a[k * n + j] = tmp;
        }
      }
    }
    for (int k = i + 1; k < m; ++k) {
      const Real piv = a[i * n + i];
      if (!(amrex::Math::abs(piv) > ref[i]))
        return false;
      const Real term = a[k * n + i] / piv;
      for (int j = 0; j < n; ++j) {
        a[k * n + j] -= term * a[i * n + j];
      }
    }
  }
  for (int i = m - 1; i >= 0; --i) {
    Real sum = a[i * n + (n - 1)];
    for (int j = i + 1; j < n - 1; ++j) {
      sum -= a[i * n + j] * x[j];
    }
    const Real piv = a[i * n + i];
    if (!(amrex::Math::abs(piv) > ref[i]))
      return false;
    x[i] = sum / piv;
  }
  for (int i = 0; i < m; ++i) {
    if (amrex::isnan(x[i]) || amrex::isinf(x[i]))
      return false;
  }
  return true;
}

AMREX_GPU_DEVICE AMREX_FORCE_INLINE bool validate_merged_weights_dev(
    const MergeParticle* sP, const int* idx_I, const Real* x, int nPartCombine,
    int nPartNew, Real mergeRatioMax) noexcept {
  const Real c0 = static_cast<Real>(nPartCombine) /
                  static_cast<Real>(nPartNew) * mergeRatioMax;
  for (int ip = 0; ip < nPartNew; ++ip) {
    const Real pold = sP[idx_I[ip]].q;
    const Real pnew = x[ip];
    const bool sameSign = (pold > Real(0.0) && pnew > Real(0.0)) ||
                          (pold < Real(0.0) && pnew < Real(0.0));
    if (amrex::isnan(pnew) || amrex::isinf(pnew) || !sameSign)
      return false;
    const Real apold = amrex::Math::abs(pold);
    const Real apnew = amrex::Math::abs(pnew);
    if (apnew > c0 * apold || apold > c0 * apnew)
      return false;
  }
  return true;
}

template <bool FastMerge, class ParticleType, class TileType>
void apply_merge_level_gpu(
    ResampleLevelBatch<ParticleType, TileType>& batch,
    const amrex::GpuArray<amrex::Real, AMREX_SPACEDIM>& invDx, int iup, int ivp,
    int iwp, int iqp, int speciesID, int iLev, int iCycle, int nxcg, int nycg,
    int nzcg, long prod777, int nPartCombine, int nPartNew, int nMergeTry,
    Real mergeThresholdDistance, Real velBinBufferSize, Real mergeRatioMax,
    Real mergePartRatioMax, bool mergeLight, int totalSel, int maxSelCnt,
    int maxNCell) {
  auto& sc = batch.sc;
  const int nBoxes = batch.nBoxes;
  const int totalNP = batch.totalNP;
  const int totalBins = batch.totalBins;

  sc.selCellOff.resize(totalBins);
  const int totalSelCells = amrex::Scan::ExclusiveSum(
      totalBins, sc.cellFlag.data(), sc.selCellOff.data());
  if (totalSelCells <= 0)
    return;

  sc.curPos.resize(totalBins);
  sc.mergeParts.resize(totalSel);
  sc.selCellList.resize(totalSelCells);

  int* const curAll = sc.curPos.data();
  MergeParticle* const mpPtr = sc.mergeParts.data();
  int* const selCellListPtr = sc.selCellList.data();
  const int* const binAll = sc.cellBin.data();
  const int* const selCntAll = sc.selCount.data();
  const int* const selOffAll = sc.selOff.data();
  const int* const flagAll = sc.cellFlag.data();
  const int* const selCellOffAll = sc.selCellOff.data();
  const ResampleBoxGpuMeta* const boxMetaPtr = sc.dBoxMeta.data();
  const std::uintptr_t* const partPtrs = sc.dPartPtrs.data();

  amrex::ParallelFor(totalBins, [=] AMREX_GPU_DEVICE(int gb) noexcept {
    curAll[gb] = 0;
    if (flagAll[gb] > 0)
      selCellListPtr[selCellOffAll[gb]] = gb;
  });

  amrex::ParallelFor(totalNP, [=] AMREX_GPU_DEVICE(int gip) noexcept {
    const int lb = binAll[gip];
    if (lb < 0)
      return;
    const int bi = find_resample_box(boxMetaPtr, nBoxes, gip, false);
    const ResampleBoxGpuMeta meta = boxMetaPtr[bi];
    const int gb = meta.binOff + lb;
    if (selCntAll[gb] > 0) {
      const int ip = gip - meta.partOff;
      const ParticleType& p =
          reinterpret_cast<const ParticleType*>(partPtrs[bi])[ip];
      const int pos = selOffAll[gb] + amrex::Gpu::Atomic::Add(&curAll[gb], 1);
      MergeParticle mp;
      mp.x = p.pos(0);
      mp.y = p.pos(1);
#if (AMREX_SPACEDIM > 2)
      mp.z = p.pos(2);
#endif
      mp.u = p.rdata(iup);
      mp.v = p.rdata(ivp);
      mp.w = p.rdata(iwp);
      mp.q = p.rdata(iqp);
      mp.ip = ip;
      mpPtr[pos] = mp;
    }
  });

  const Real invDx0 = invDx[0];
  const Real invDx1 = invDx[1];
#if (AMREX_SPACEDIM > 2)
  const Real invDx2 = invDx[2];
#else
  const Real invDx2 = Real(0);
#endif

  // Tight dynamic shared-memory capacities (8-byte aligned sections first).
  const int capCnt = (maxSelCnt <= 64) ? 64 : ((maxSelCnt <= 128) ? 128 : 256);
  const int capNCell = amrex::max(3, maxNCell);
  const int capHalf = (capNCell + 1) / 2;
  const int capColorBins = capHalf * capHalf * capHalf;
  constexpr int nThreads = 32;
  constexpr int maxSolvers = 8;
  const int dist2Elems = FastMerge ? 0 : capCnt;
  const int xElems = FastMerge ? (maxSolvers * 16) : 0;
  const std::size_t realBytes =
      static_cast<std::size_t>(capCnt) * sizeof(MergeParticle) +
      static_cast<std::size_t>(nThreads * 3 + dist2Elems + maxSolvers * 30 +
                               maxSolvers * 5 + maxSolvers * 5 + xElems) *
          sizeof(Real);
  const std::size_t intBytes =
      static_cast<std::size_t>(2 * capCnt + 4 * capColorBins + 1) * sizeof(int);
  const std::size_t byteBytes =
      static_cast<std::size_t>(3 * capCnt) * sizeof(std::uint8_t);
  const std::size_t smemBytes = realBytes + intBytes + byteBytes;

  launch_tiled_smem_gpu<
      nThreads>(totalSelCells, smemBytes, [=] AMREX_GPU_DEVICE() noexcept {
    const int cid = gpu_block_idx_x();
    const int tid = gpu_thread_idx_x();
    const int gb = selCellListPtr[cid];
    const int bi = find_resample_box(boxMetaPtr, nBoxes, gb, true);
    const ResampleBoxGpuMeta meta = boxMetaPtr[bi];
    const int lb = gb - meta.binOff;
    const int lx = lb % meta.len.x;
    const int ly = (lb / meta.len.x) % meta.len.y;
#if (AMREX_SPACEDIM > 2)
    const int lz = lb / (meta.len.x * meta.len.y);
#else
        constexpr int lz = 0;
#endif
    const int ci = meta.lo.x + lx;
    const int cj = meta.lo.y + ly;
#if (AMREX_SPACEDIM > 2)
    const int ck = meta.lo.z + lz;
#else
        constexpr int ck = 0;
#endif
    const int cnt = selCntAll[gb];
    const int beg = selOffAll[gb];
    if (cnt <= 0)
      return;

    // Shared-memory layout: 8-byte aligned first, then int, then uint8_t.
    MergeParticle* const sP =
        reinterpret_cast<MergeParticle*>(gpu_shared_mem<Real>());
    Real* const sRed = reinterpret_cast<Real*>(sP + capCnt);
    Real* const sDist2 = sRed + nThreads * 3;
    Real* const sMat = sDist2 + dist2Elems;
    Real* const sMu = sMat + maxSolvers * 30;
    Real* const sRef = sMu + maxSolvers * 5;
    Real* const sX = sRef + maxSolvers * 5;
    int* const sPartIdx = reinterpret_cast<int*>(sX + xElems);
    int* const sIdxI = sPartIdx + capCnt;
    int* const sColorCnt = sIdxI + capCnt;
    int* const sColorOff = sColorCnt + capColorBins;
    int* const sColorCur = sColorOff + capColorBins;
    int* const sActiveSlots = sColorCur + capColorBins;
    int* const sMeta = sActiveSlots + capColorBins;
    std::uint8_t* const sMerged = reinterpret_cast<std::uint8_t*>(sMeta + 1);
    std::uint8_t* const sDeleted = sMerged + capCnt;
    std::uint8_t* const sOutside = sDeleted + capCnt;

    constexpr Real r0 = FastMerge ? Real(2.0) : Real(1.0);
    const int nCell = static_cast<int>(
        r0 * ceil((FastMerge ? Real(0.5) : Real(0.8)) *
                  pow(static_cast<Real>(cnt), Real(1.0 / 3.0))));
    if (nCell < 3 || nCell > capNCell)
      return;

    int nPow2 = 1;
    while (nPow2 < cnt)
      nPow2 <<= 1;

    for (int i = tid; i < nPow2; i += nThreads) {
      if (i < cnt) {
        sP[i] = mpPtr[beg + i];
      } else {
        MergeParticle pad{};
        pad.ip = -1;
        sP[i] = pad;
      }
    }
    for (int i = tid; i < cnt; i += nThreads) {
      sMerged[i] = 0;
      sDeleted[i] = 0;
      sOutside[i] = 0;
    }
    gpu_block_sync();

    // Parallel bitonic sort matching compare_two_parts (tie-break: ip).
    for (int k = 2; k <= nPow2; k <<= 1) {
      for (int j = k >> 1; j > 0; j >>= 1) {
        for (int i = tid; i < nPow2; i += nThreads) {
          const int ixj = i ^ j;
          if (ixj > i) {
            const bool asc = ((i & k) == 0);
            const bool lt = merge_part_less(sP[i], sP[ixj]);
            if (asc ? !lt : lt) {
              const MergeParticle tmp = sP[i];
              sP[i] = sP[ixj];
              sP[ixj] = tmp;
            }
          }
        }
        gpu_block_sync();
      }
    }

    // Parallel bulk velocity reduction.
    Real su = Real(0), sv = Real(0), sw = Real(0);
    for (int i = tid; i < cnt; i += nThreads) {
      su += sP[i].u;
      sv += sP[i].v;
      sw += sP[i].w;
    }
    sRed[tid] = su;
    sRed[nThreads + tid] = sv;
    sRed[2 * nThreads + tid] = sw;
    gpu_block_sync();
    for (int off = nThreads >> 1; off > 0; off >>= 1) {
      if (tid < off) {
        sRed[tid] += sRed[tid + off];
        sRed[nThreads + tid] += sRed[nThreads + tid + off];
        sRed[2 * nThreads + tid] += sRed[2 * nThreads + tid + off];
      }
      gpu_block_sync();
    }
    const Real invCnt = Real(1.0) / static_cast<Real>(cnt);
    const Real uBulk0 = sRed[0] * invCnt;
    const Real uBulk1 = sRed[nThreads] * invCnt;
    const Real uBulk2 = sRed[2 * nThreads] * invCnt;
    gpu_block_sync();

    // Parallel thermal speed reduction.
    Real sth2 = Real(0);
    for (int i = tid; i < cnt; i += nThreads) {
      const Real du = sP[i].u - uBulk0;
      const Real dv = sP[i].v - uBulk1;
      const Real dw = sP[i].w - uBulk2;
      sth2 += du * du + dv * dv + dw * dw;
    }
    sRed[tid] = sth2;
    gpu_block_sync();
    for (int off = nThreads >> 1; off > 0; off >>= 1) {
      if (tid < off) {
        sRed[tid] += sRed[tid + off];
      }
      gpu_block_sync();
    }

    const long seed = calc_random_seed_dev(speciesID, iLev, iCycle, nxcg, nycg,
                                           nzcg, ci, cj, ck, prod777);
    if (tid == 0) {
      const Real thVel = sqrt(sRed[0] * invCnt);
      const Real velNorm =
          (thVel < Real(1e-13)) ? Real(0.0) : Real(1.0) / (Real(0.5) * thVel);
      const Real dv = (Real(2.0) * r0 * thVel) / static_cast<Real>(nCell);
      const Real invDv = (dv < Real(1e-13)) ? Real(0.0) : Real(1.0) / dv;
      RandNumHD localRng(seed);
      const Real s0 = (localRng() - Real(0.5)) * dv;
      const Real s1 = (localRng() - Real(0.5)) * dv;
      const Real s2 = (localRng() - Real(0.5)) * dv;
      sRed[0] = -r0 * thVel + uBulk0 + s0;
      sRed[1] = -r0 * thVel + uBulk1 + s1;
      sRed[2] = -r0 * thVel + uBulk2 + s2;
      sRed[3] = r0 * thVel + uBulk0 + s0;
      sRed[4] = r0 * thVel + uBulk1 + s1;
      sRed[5] = r0 * thVel + uBulk2 + s2;
      sRed[6] = dv;
      sRed[7] = invDv;
      sRed[8] = velNorm;
    }
    gpu_block_sync();

    const Real vMin0 = sRed[0], vMin1 = sRed[1], vMin2 = sRed[2];
    const Real vMax0 = sRed[3], vMax1 = sRed[4], vMax2 = sRed[5];
    const Real dv = sRed[6];
    const Real invDv = sRed[7];
    const Real velNorm = sRed[8];

    // Mark particles outside the velocity box once.
    for (int pid = tid; pid < cnt; pid += nThreads) {
      const Real u = sP[pid].u;
      const Real v = sP[pid].v;
      const Real w = sP[pid].w;
      if (u < vMin0 || u > vMax0 || v < vMin1 || v > vMax1 || w < vMin2 ||
          w > vMax2) {
        sOutside[pid] = 1;
      }
    }
    gpu_block_sync();

    // Hoist captures outside if constexpr for CUDA 12.6 extended lambdas.
    const int nCombCfg = nPartCombine;
    const int nNewCfg = nPartNew;
    const int nTryCfg = nMergeTry;
    const Real threshDist = mergeThresholdDistance;
    const Real ratioMaxCfg = mergeRatioMax;
    const Real partRatioMaxCfg = mergePartRatioMax;
    const bool mergeLightCfg = mergeLight;
    const Real threshDist2 = threshDist * threshDist;
    const Real bufCfg = velBinBufferSize;
    const long seedCfg = seed;
    (void)invDx0;
    (void)invDx1;
    (void)invDx2;
    (void)threshDist2;
    (void)nTryCfg;
    (void)ratioMaxCfg;
    (void)partRatioMaxCfg;
    (void)mergeLightCfg;
    (void)seedCfg;

    // 8-color 3D checkerboard: within each color, bins are strictly
    // particle-disjoint when velBinBufferSize < 0.5, so up to maxSolvers
    // bins solve in parallel with disjoint shared-memory slices.
    for (int color = 0; color < 8; ++color) {
      const int cx = color & 1;
      const int cy = (color >> 1) & 1;
      const int cz = (color >> 2) & 1;
      const int nxC = (nCell - cx + 1) >> 1;
      const int nyC = (nCell - cy + 1) >> 1;
      const int nzC = (nCell - cz + 1) >> 1;
      const int nColorBins = nxC * nyC * nzC;
      if (nColorBins <= 0)
        continue;

      for (int s = tid; s < nColorBins; s += nThreads) {
        sColorCnt[s] = 0;
      }
      gpu_block_sync();

      for (int pid = tid; pid < cnt; pid += nThreads) {
        if (sOutside[pid] || sMerged[pid])
          continue;
        const int xc =
            find_parity_bin(sP[pid].u, vMin0, dv, invDv, bufCfg, nCell, cx);
        if (xc < 0)
          continue;
        const int yc =
            find_parity_bin(sP[pid].v, vMin1, dv, invDv, bufCfg, nCell, cy);
        if (yc < 0)
          continue;
        const int zc =
            find_parity_bin(sP[pid].w, vMin2, dv, invDv, bufCfg, nCell, cz);
        if (zc < 0)
          continue;
        const int slot = ((xc >> 1) * nyC + (yc >> 1)) * nzC + (zc >> 1);
        amrex::Gpu::Atomic::AddNoRet(&sColorCnt[slot], 1);
      }
      gpu_block_sync();

      if (tid == 0) {
        int off = 0;
        int nAct = 0;
        for (int s = 0; s < nColorBins; ++s) {
          sColorOff[s] = off;
          sColorCur[s] = 0;
          const int c = sColorCnt[s];
          if (c >= nNewCfg + 1) {
            sActiveSlots[nAct++] = s;
            off += c;
          }
        }
        sMeta[0] = nAct;
      }
      gpu_block_sync();

      const int nActive = sMeta[0];
      if (nActive == 0)
        continue;

      for (int pid = tid; pid < cnt; pid += nThreads) {
        if (sOutside[pid] || sMerged[pid])
          continue;
        const int xc =
            find_parity_bin(sP[pid].u, vMin0, dv, invDv, bufCfg, nCell, cx);
        if (xc < 0)
          continue;
        const int yc =
            find_parity_bin(sP[pid].v, vMin1, dv, invDv, bufCfg, nCell, cy);
        if (yc < 0)
          continue;
        const int zc =
            find_parity_bin(sP[pid].w, vMin2, dv, invDv, bufCfg, nCell, cz);
        if (zc < 0)
          continue;
        const int slot = ((xc >> 1) * nyC + (yc >> 1)) * nzC + (zc >> 1);
        if (sColorCnt[slot] >= nNewCfg + 1) {
          const int pos =
              sColorOff[slot] + amrex::Gpu::Atomic::Add(&sColorCur[slot], 1);
          sPartIdx[pos] = pid;
        }
      }
      gpu_block_sync();

      for (int wBase = 0; wBase < nActive; wBase += maxSolvers) {
        if (tid < maxSolvers && wBase + tid < nActive) {
          const int slot = sActiveSlots[wBase + tid];
          const int m = sColorCnt[slot];
          const int sBeg = sColorOff[slot];
          int* const pIdx = sPartIdx + sBeg;
          int* const idxI = sIdxI + sBeg;
          Real* const mat = sMat + tid * 30;
          Real* const mu = sMu + tid * 5;
          Real* const ref = sRef + tid * 5;

          if constexpr (!FastMerge) {
            if (m >= nCombCfg) {
              Real* const d2Arr = sDist2 + sBeg;
              // Sort bin indices ascending before accumulating the centroid so
              // floating-point summation is independent of atomic scatter order
              // (matches CPU pid push_back order for run-to-run
              // reproducibility).
              for (int i = 1; i < m; ++i) {
                const int key = pIdx[i];
                int j = i;
                while (j > 0 && pIdx[j - 1] > key) {
                  pIdx[j] = pIdx[j - 1];
                  --j;
                }
                pIdx[j] = key;
              }
              // Accurate 6 -> 5 merge.
              Real midX = Real(0), midY = Real(0), midZ = Real(0);
              Real midU = Real(0), midV = Real(0), midW = Real(0);
              for (int i = 0; i < m; ++i) {
                const MergeParticle& p = sP[pIdx[i]];
                midX += p.x;
                midY += p.y;
#if (AMREX_SPACEDIM > 2)
                midZ += p.z;
#endif
                midU += p.u;
                midV += p.v;
                midW += p.w;
              }
              const Real invM = Real(1.0) / static_cast<Real>(m);
              midX *= invM;
              midY *= invM;
              midZ *= invM;
              midU *= invM;
              midV *= invM;
              midW *= invM;

              // Distance^2 to center + insertion sort ascending
              // (tie-break by idx so result is independent of scatter
              // order).
              for (int i = 0; i < m; ++i) {
                const int idx = pIdx[i];
                const MergeParticle& p = sP[idx];
                const Real dxp = (p.x - midX) * invDx0;
                const Real dyp = (p.y - midY) * invDx1;
#if (AMREX_SPACEDIM > 2)
                const Real dzp = (p.z - midZ) * invDx2;
                const Real dl2 = dxp * dxp + dyp * dyp + dzp * dzp;
#else
                    const Real dl2 = dxp * dxp + dyp * dyp;
#endif
                const Real dup = (p.u - midU) * velNorm;
                const Real dvp = (p.v - midV) * velNorm;
                const Real dwp = (p.w - midW) * velNorm;
                const Real d2 = dl2 + dup * dup + dvp * dvp + dwp * dwp;
                int j = i;
                while (j > 0) {
                  const Real prev = d2Arr[j - 1];
                  const int prevIdx = pIdx[j - 1];
                  const bool diff =
                      amrex::Math::abs(d2 - prev) > Real(1e-9) * (d2 + prev);
                  if (diff ? (d2 < prev) : (idx < prevIdx)) {
                    d2Arr[j] = prev;
                    pIdx[j] = prevIdx;
                    --j;
                  } else {
                    break;
                  }
                }
                d2Arr[j] = d2;
                pIdx[j] = idx;
              }

              midX = Real(0);
              midY = Real(0);
              midZ = Real(0);
              midU = Real(0);
              midV = Real(0);
              midW = Real(0);
              for (int ip = 0; ip < nCombCfg; ++ip) {
                const int idx = pIdx[ip];
                idxI[ip] = idx;
                const MergeParticle& p = sP[idx];
                midX += p.x;
                midY += p.y;
#if (AMREX_SPACEDIM > 2)
                midZ += p.z;
#endif
                midU += p.u;
                midV += p.v;
                midW += p.w;
              }
              const Real invC = Real(1.0) / static_cast<Real>(nCombCfg);
              midX *= invC;
              midY *= invC;
              midZ *= invC;
              midU *= invC;
              midV *= invC;
              midW *= invC;

              bool doCombine = true;
              for (int ip = 0; ip < nCombCfg; ++ip) {
                const MergeParticle& p = sP[idxI[ip]];
                const Real dxp = (p.x - midX) * invDx0;
                const Real dyp = (p.y - midY) * invDx1;
#if (AMREX_SPACEDIM > 2)
                const Real dzp = (p.z - midZ) * invDx2;
                const Real dl2 = dxp * dxp + dyp * dyp + dzp * dzp;
#else
                    const Real dl2 = dxp * dxp + dyp * dyp;
#endif
                const Real dup = (p.u - midU) * velNorm;
                const Real dvp = (p.v - midV) * velNorm;
                const Real dwp = (p.w - midW) * velNorm;
                if (dl2 + dup * dup + dvp * dvp + dwp * dwp > threshDist2) {
                  doCombine = false;
                  break;
                }
              }

              if (doCombine) {
                int pair1 = 0, pair2 = 0;
                Real dis2Min = Real(1e30);
                for (int ip1 = 0; ip1 < nCombCfg - 1; ++ip1) {
                  const MergeParticle& p1 = sP[idxI[ip1]];
                  for (int ip2 = ip1 + 1; ip2 < nCombCfg; ++ip2) {
                    const MergeParticle& p2 = sP[idxI[ip2]];
                    const Real dxp = (p1.x - p2.x) * invDx0;
                    const Real dyp = (p1.y - p2.y) * invDx1;
#if (AMREX_SPACEDIM > 2)
                    const Real dzp = (p1.z - p2.z) * invDx2;
                    const Real dl2 = dxp * dxp + dyp * dyp + dzp * dzp;
#else
                        const Real dl2 = dxp * dxp + dyp * dyp;
#endif
                    const Real dup = (p1.u - p2.u) * velNorm;
                    const Real dvp = (p1.v - p2.v) * velNorm;
                    const Real dwp = (p1.w - p2.w) * velNorm;
                    const Real dis2 = dl2 + dup * dup + dvp * dvp + dwp * dwp;
                    if (dis2 < dis2Min) {
                      dis2Min = dis2;
                      pair1 = ip1;
                      pair2 = ip2;
                    }
                  }
                }
                int iPartDel = pair1;
                if (amrex::Math::abs(sP[idxI[pair1]].q) >
                    Real(1.0 + 1e-9) * amrex::Math::abs(sP[idxI[pair2]].q)) {
                  iPartDel = pair2;
                }
                const int tmpIdx = idxI[iPartDel];
                idxI[iPartDel] = idxI[nCombCfg - 1];
                idxI[nCombCfg - 1] = tmpIdx;

                for (int t = 0; t < 30; ++t)
                  mat[t] = Real(0.0);
                for (int ip = 0; ip < nCombCfg; ++ip) {
                  const MergeParticle& p = sP[idxI[ip]];
                  const Real v2 = p.u * p.u + p.v * p.v + p.w * p.w;
                  if (ip < 5) {
                    mat[0 * 6 + ip] = Real(1.0);
                    mat[1 * 6 + ip] = p.u;
                    mat[2 * 6 + ip] = p.v;
                    mat[3 * 6 + ip] = p.w;
                    mat[4 * 6 + ip] = v2;
                  }
                  mat[0 * 6 + 5] += p.q;
                  mat[1 * 6 + 5] += p.q * p.u;
                  mat[2 * 6 + 5] += p.q * p.v;
                  mat[3 * 6 + 5] += p.q * p.w;
                  mat[4 * 6 + 5] += p.q * v2;
                }
                constexpr Real csmall = Real(1e-9);
                const Real tmpR =
                    csmall * amrex::Math::abs(Real(1.0) / mat[0 * 6 + 5]);
                for (int i = 0; i < 5; ++i) {
                  ref[i] = amrex::max(amrex::Math::abs(mat[i * 6 + 5] * tmpR),
                                      csmall * tmpR);
                }
                if (gauss_elimination_5x6_dev(mat, mu, ref) &&
                    validate_merged_weights_dev(sP, idxI, mu, nCombCfg, nNewCfg,
                                                Real(2000.0))) {
                  for (int ip = 0; ip < nNewCfg; ++ip) {
                    const int idx = idxI[ip];
                    sP[idx].q = mu[ip];
                    sMerged[idx] = 1;
                  }
                  for (int ip = nNewCfg; ip < nCombCfg; ++ip) {
                    const int idx = idxI[ip];
                    sDeleted[idx] = 1;
                    sMerged[idx] = 1;
                  }
                }
              }
            }
          } else {
            // Fast merge via exact 5x5 Schur complement:
            //   x_p = q_p * (1 + c_p^T * mu)
            //   (sum_{p<nNew} q_p c_p c_p^T) * mu = sum_{p>=nNew} q_p c_p
            Real* const xOut = sX + tid * 16;
            const int nOld = (nCombCfg > m) ? m : nCombCfg;
            const int sIx = slot / (nyC * nzC);
            const int sRem = slot - sIx * nyC * nzC;
            const int sIy = sRem / nzC;
            const int sIz = sRem - sIy * nzC;
            const int iu = (sIx << 1) | cx;
            const int iv = (sIy << 1) | cy;
            const int iw = (sIz << 1) | cz;

            // Insertion sort ascending by (|q|, x, idx) for determinism.
            for (int i = 1; i < m; ++i) {
              const int keyIdx = pIdx[i];
              const MergeParticle keyP = sP[keyIdx];
              int j = i;
              while (j > 0) {
                const int prevIdx = pIdx[j - 1];
                const MergeParticle prevP = sP[prevIdx];
                const Real ql = amrex::Math::abs(keyP.q);
                const Real qr = amrex::Math::abs(prevP.q);
                bool before = false;
                if (amrex::Math::abs(ql - qr) > Real(1e-9) * (ql + qr)) {
                  before = (ql < qr);
                } else if (amrex::Math::abs(keyP.x - prevP.x) >
                           Real(1e-9) * (amrex::Math::abs(keyP.x) +
                                         amrex::Math::abs(prevP.x))) {
                  before = (keyP.x < prevP.x);
                } else {
                  before = (keyIdx < prevIdx);
                }
                if (before) {
                  pIdx[j] = prevIdx;
                  --j;
                } else {
                  break;
                }
              }
              pIdx[j] = keyIdx;
            }

            for (int iTry = 0; iTry < nTryCfg; ++iTry) {
              const long sd = seedCfg + iu * 777 + iv * 77 + iw + iTry;
              RandNumHD tryRng(sd);
              if (mergeLightCfg) {
                Real plight = Real(1e99);
                Real pheavy = Real(0.0);
                for (int ip = 0; ip < nOld; ++ip) {
                  const int idx = pIdx[ip];
                  idxI[ip] = idx;
                  const Real wAbs = amrex::Math::abs(sP[idx].q);
                  if (wAbs < plight)
                    plight = wAbs;
                  if (wAbs > pheavy)
                    pheavy = wAbs;
                }
                if (pheavy / plight > partRatioMaxCfg)
                  break;
                for (int i = nOld - 1; i > 0; --i) {
                  const int j =
                      static_cast<int>(floor(tryRng() * static_cast<Real>(i)));
                  if (i != j) {
                    const int t = idxI[i];
                    idxI[i] = idxI[j];
                    idxI[j] = t;
                  }
                }
              } else {
                for (int ip = 0; ip < m; ++ip) {
                  idxI[ip] = pIdx[ip];
                }
                for (int i = m - 1; i > 0; --i) {
                  const int j =
                      static_cast<int>(floor(tryRng() * static_cast<Real>(i)));
                  if (i != j) {
                    const int t = idxI[i];
                    idxI[i] = idxI[j];
                    idxI[j] = t;
                  }
                }
              }

              // Center and isotropically scale candidate velocities so the
              // 5x5 Schur matrix stays well-conditioned in cold, drifting cells
              // while spanning the exact same {1, u, v, w, |v|^2} conservation
              // subspace.
              Real uRef = Real(0.0), vRef = Real(0.0), wRef = Real(0.0);
              for (int ip = 0; ip < nNewCfg; ++ip) {
                const MergeParticle& p = sP[idxI[ip]];
                uRef += p.u;
                vRef += p.v;
                wRef += p.w;
              }
              const Real invNNew = Real(1.0) / static_cast<Real>(nNewCfg);
              uRef *= invNNew;
              vRef *= invNNew;
              wRef *= invNNew;

              Real v2Max = Real(0.0);
              for (int ip = 0; ip < nNewCfg; ++ip) {
                const MergeParticle& p = sP[idxI[ip]];
                const Real du = p.u - uRef;
                const Real dvp = p.v - vRef;
                const Real dw = p.w - wRef;
                const Real d2 = du * du + dvp * dvp + dw * dw;
                if (d2 > v2Max)
                  v2Max = d2;
              }
              const Real uRef2 = uRef * uRef + vRef * vRef + wRef * wRef;
              if (!(v2Max > Real(1e-24) * uRef2) || !(v2Max > Real(1e-60)))
                continue;
              const Real invS = Real(1.0) / sqrt(v2Max);

              for (int t = 0; t < 30; ++t)
                mat[t] = Real(0.0);
              for (int ip = 0; ip < nNewCfg; ++ip) {
                const MergeParticle& p = sP[idxI[ip]];
                const Real q = p.q;
                const Real uh = (p.u - uRef) * invS;
                const Real vh = (p.v - vRef) * invS;
                const Real wh = (p.w - wRef) * invS;
                const Real eh = Real(0.5) * (uh * uh + vh * vh + wh * wh);
                const Real c[5] = { Real(1.0), uh, vh, wh, eh };
                for (int a = 0; a < 5; ++a) {
                  const Real qa = q * c[a];
                  for (int b = a; b < 5; ++b) {
                    mat[a * 6 + b] += qa * c[b];
                  }
                }
              }
              for (int a = 1; a < 5; ++a) {
                for (int b = 0; b < a; ++b) {
                  mat[a * 6 + b] = mat[b * 6 + a];
                }
              }
              for (int ip = nNewCfg; ip < nOld; ++ip) {
                const MergeParticle& p = sP[idxI[ip]];
                const Real q = p.q;
                const Real uh = (p.u - uRef) * invS;
                const Real vh = (p.v - vRef) * invS;
                const Real wh = (p.w - wRef) * invS;
                const Real eh = Real(0.5) * (uh * uh + vh * vh + wh * wh);
                mat[0 * 6 + 5] += q;
                mat[1 * 6 + 5] += q * uh;
                mat[2 * 6 + 5] += q * vh;
                mat[3 * 6 + 5] += q * wh;
                mat[4 * 6 + 5] += q * eh;
              }
              constexpr Real csmall = Real(1e-9);
              const Real s00 = amrex::Math::abs(mat[0]);
              for (int a = 0; a < 5; ++a) {
                ref[a] = amrex::max(csmall * amrex::Math::abs(mat[a * 6 + a]),
                                    csmall * csmall * s00);
              }
              if (gauss_elimination_5x6_dev(mat, mu, ref)) {
                for (int ip = 0; ip < nNewCfg; ++ip) {
                  const MergeParticle& p = sP[idxI[ip]];
                  const Real uh = (p.u - uRef) * invS;
                  const Real vh = (p.v - vRef) * invS;
                  const Real wh = (p.w - wRef) * invS;
                  const Real eh = Real(0.5) * (uh * uh + vh * vh + wh * wh);
                  xOut[ip] = p.q * (Real(1.0) + mu[0] + uh * mu[1] +
                                    vh * mu[2] + wh * mu[3] + eh * mu[4]);
                }
                if (validate_merged_weights_dev(sP, idxI, xOut, nOld, nNewCfg,
                                                ratioMaxCfg)) {
                  for (int ip = 0; ip < nNewCfg; ++ip) {
                    const int idx = idxI[ip];
                    sP[idx].q = xOut[ip];
                    sMerged[idx] = 1;
                  }
                  for (int ip = nNewCfg; ip < nOld; ++ip) {
                    const int idx = idxI[ip];
                    sDeleted[idx] = 1;
                    sMerged[idx] = 1;
                  }
                  break;
                }
              }
            }
          }
        }
        gpu_block_sync();
      }
    }

    // Parallel write-back of modified/deleted particles only.
    ParticleType* const pData = reinterpret_cast<ParticleType*>(partPtrs[bi]);
    for (int i = tid; i < cnt; i += nThreads) {
      if (!sMerged[i])
        continue;
      ParticleType& dst = pData[sP[i].ip];
      if (sDeleted[i]) {
        dst.id() = -1;
        dst.rdata(iqp) = Real(0.0);
      } else {
        dst.rdata(iqp) = sP[i].q;
      }
    }
  });

  amrex::Gpu::streamSynchronize();
}

} // namespace fleks_resample_detail

template <int NStructReal, int NStructInt>
void Particles<NStructReal, NStructInt>::limit_weight(Real maxRatio,
                                                      bool seperateVelocity,
                                                      bool useTargetPPC) {
  timing_func("Pts::limit_weight");

  if (maxRatio <= 1)
    return;

  IntVect iv = { AMREX_D_DECL(1, 1, 1) };
  if (useCellTiles && !(do_tiling && tile_size == iv))
    return;

  const int nInitial = product(nPartPerCell);
  const int nActiveDim = (nDim > 2 && isFake2D) ? 2 : nDim;
  const int iCycle = (tc != nullptr) ? tc->get_cycle() : 0;

  for (int iLev = 0; iLev < n_lev(); iLev++) {
    const amrex::Real vacuumMass = vacuum * dx[iLev].product();
    const bool isNeutral = is_neutral();
    const Real nominalTarget =
        std::max<Real>(1.0, product(nPartPerCell) * std::pow(pLevRatio, iLev));
    const auto tppcFab = useTargetPPC ? &target_PPC(iLev) : nullptr;
    const Real cellDx = Geom(iLev).CellSize()[ix_];
    const Real cellDy = Geom(iLev).CellSize()[iy_];
    const Real cellDz = nDim > 2 ? Geom(iLev).CellSize()[iz_] : 0.0;
    const Real maxNPPC = static_cast<Real>(std::max(1, nPartPerCell.max()));

    auto processCell = [&](const IntVect& cell, ParticleType* particles,
                           int nPart, const Array4<int const>& tppc,
                           Vector<ParticleType>& newparticles) {
      if (nPart == 0)
        return;

      Real totalMass = 0;
      for (int ip = 0; ip < nPart; ++ip) {
        totalMass += fabs(particles[ip].rdata(iqp_));
      }
      if (!isNeutral && vacuumMass > 0.0 && totalMass < vacuumMass)
        return;

      Real avg = 0;
      Real dl = 0;
      bool isPreSplitCell = false;
      if (useTargetPPC) {
        const int target = tppc(cell);
        if (target <= 0)
          return;
        avg = totalMass / target;
        isPreSplitCell = !(isPPVconstant && !isFake2D) && (target > nInitial);
        // Pre-splitting spreads the fragments over the cell; with #CONSTANTPPV
        // they stay close (a large shift can leave the domain).
        dl = (isPPVconstant && !isFake2D)
                 ? 0.1 * cellDx /
                       std::max(1.0, std::cbrt(static_cast<Real>(target)))
                 : 4.0 * cellDx / sqrt(static_cast<Real>(target));
      } else {
        if (isNeutral) {
          // Neutral populations (OH-PT) manage light source weights via
          // #ADAPTIVESOURCEPPC / #MERGELIGHT and reference the actual cell
          // average across the full resampling band.
          avg = totalMass / nPart;
        } else {
          // For charged species without #CONSTANTPPV or #PRESPLITTING, cap
          // the reference count at the level's nominal target PPC so light
          // source/emission particles accumulating above the nominal count
          // cannot drag down the reference weight and trigger a splitting
          // cascade on ordinary particles. When nPart <= nominalTarget, this
          // reduces to the cell average so underpopulated cells are not
          // spuriously split.
          const Real nRef = std::min(static_cast<Real>(nPart), nominalTarget);
          avg = totalMass / nRef;
        }
        dl = 0.1 * cellDx / maxNPPC;
      }

      const Real maxWeight =
          avg * fleks_resample_detail::effective_limit_weight_ratio(
                    maxRatio, isPreSplitCell, isNeutral);

      // Sort the particles first to make sure the results
      // are the same for different number of processors
      std::sort(particles, particles + nPart, compare_two_parts);

      const Real xMin = Geom(iLev).LoEdge(cell[ix_], ix_) + cellDx * 1e-10,
                 xMax = Geom(iLev).HiEdge(cell[ix_], ix_) - cellDx * 1e-10;

      const Real yMin = Geom(iLev).LoEdge(cell[iy_], iy_) + cellDy * 1e-10,
                 yMax = Geom(iLev).HiEdge(cell[iy_], iy_) - cellDy * 1e-10;

      const Real zMin = nDim > 2
                            ? Geom(iLev).LoEdge(cell[iz_], iz_) + cellDz * 1e-10
                            : 0.0,
                 zMax = nDim > 2
                            ? Geom(iLev).HiEdge(cell[iz_], iz_) - cellDz * 1e-10
                            : 0.0;

      const Real cellMin[3] = { xMin, yMin, zMin };
      const Real cellMax[3] = { xMax, yMax, zMax };

      if (seperateVelocity) {
        RandNum localRng;
        localRng.set_seed(calc_random_seed(iLev, cell, IntVect(444)));
        Vector<ParticleType*> pold;
        for (int ip = 0; ip < nPart; ip++) {
          Real qp1 = particles[ip].rdata(iqp_);
          if (fabs(qp1) < maxWeight)
            continue;
          pold.push_back(&(particles[ip]));
        }
        const Long prevNew = newparticles.size();
        Vector<ParticleType*> splitParents;
        split_particles_by_velocity(
            pold, newparticles, &localRng, false,
            (isPreSplitCell && !isNeutral) ? &splitParents : nullptr);
        if (isPreSplitCell && !isNeutral) {
          for (Long k = prevNew; k < newparticles.size(); ++k) {
            int ax = 0;
            int nSub = 1;
            bool useUniformWrap = true;
            fleks_resample_detail::presplit_split_axis_and_bins(
                Real(2.0) * std::abs(newparticles[k].rdata(iqp_)), avg,
                newparticles[k].rdata(iup_), newparticles[k].rdata(ivp_),
                newparticles[k].rdata(iwp_), nActiveDim, iCycle,
                static_cast<int>(k - prevNew), ax, nSub, useUniformWrap);
            fleks_resample_detail::shift_presplit_uniform(
                splitParents[k - prevNew]->pos(ax), newparticles[k].pos(ax),
                cellMin[ax], cellMax[ax], nSub, useUniformWrap);
          }
        }
      } else {
        RandNum localRng;
        if (isNeutral) {
          localRng.set_seed(calc_random_seed(iLev, cell, IntVect(999)));
        }

        for (int ip = 0; ip < nPart; ++ip) {
          auto& p = particles[ip];
          Real qp1 = p.rdata(iqp_);
          if (fabs(qp1) < maxWeight)
            continue;

          Real up1 = p.rdata(iup_);
          Real vp1 = p.rdata(ivp_);
          Real wp1 = p.rdata(iwp_);

          Real xp1 = p.pos(ix_);
          Real yp1 = p.pos(iy_);
          Real zp1 = nDim > 2 ? p.pos(iz_) : 0.0;

          int nNew = isNeutral ? 7 : 1;
          p.rdata(iqp_) = qp1 / (nNew + 1.0);

          if (!isNeutral) {
            // NOTE: Initializing via make_particle() matches legacy behavior.
            // Copying parent particle metadata (pnew = p) preserves PT
            // attributes, but diverges from legacy test references (e.g. SWMF
            // test22).
            auto pnew = make_particle();
            if (isPreSplitCell) {
              pnew.pos(ix_) = xp1;
              pnew.pos(iy_) = yp1;
              if (nDim > 2)
                pnew.pos(iz_) = zp1;
              int ax = 0;
              int nSub = 1;
              bool useUniformWrap = true;
              fleks_resample_detail::presplit_split_axis_and_bins(
                  std::abs(qp1), avg, up1, vp1, wp1, nActiveDim, iCycle, ip, ax,
                  nSub, useUniformWrap);
              fleks_resample_detail::shift_presplit_uniform(
                  p.pos(ax), pnew.pos(ax), cellMin[ax], cellMax[ax], nSub,
                  useUniformWrap);
            } else {
              const Real u2 = up1 * up1 + vp1 * vp1 + wp1 * wp1;
              Real coef = (u2 < 1e-13) ? 0.0 : dl / sqrt(u2);
              const Real dpx = coef * up1;
              const Real dpy = coef * vp1;
              const Real dpz = coef * wp1;

              Real xp2 = std::clamp(xp1 + dpx, xMin, xMax);
              Real yp2 = std::clamp(yp1 + dpy, yMin, yMax);
              Real zp2 = std::clamp(zp1 + dpz, zMin, zMax);

              xp1 = std::clamp(xp1 - dpx, xMin, xMax);
              yp1 = std::clamp(yp1 - dpy, yMin, yMax);
              zp1 = std::clamp(zp1 - dpz, zMin, zMax);

              p.pos(ix_) = xp1;
              p.pos(iy_) = yp1;
              if (nDim > 2)
                p.pos(iz_) = zp1;

              pnew.pos(ix_) = xp2;
              pnew.pos(iy_) = yp2;
              if (nDim > 2)
                pnew.pos(iz_) = zp2;
            }
            pnew.rdata(iup_) = up1;
            pnew.rdata(ivp_) = vp1;
            pnew.rdata(iwp_) = wp1;

            pnew.rdata(iqp_) = qp1 / 2.0;
            newparticles.push_back(pnew);
          } else {
            for (int iNew = 0; iNew < nNew; iNew++) {
              // NOTE: Initializing via make_particle() matches legacy behavior.
              // Copying parent particle metadata (pnew = p) preserves PT
              // attributes, but diverges from legacy test references (e.g. SWMF
              // test22).
              auto pnew = make_particle();
              pnew.rdata(iup_) = up1;
              pnew.rdata(ivp_) = vp1;
              pnew.rdata(iwp_) = wp1;

              Real xp2 = xp1 + (xMax - xMin) * (localRng() - 0.5);
              Real yp2 = yp1 + (yMax - yMin) * (localRng() - 0.5);
              Real zp2 = zp1 + (zMax - zMin) * (localRng() - 0.5);

              pnew.pos(ix_) = std::clamp(xp2, xMin, xMax);
              pnew.pos(iy_) = std::clamp(yp2, yMin, yMax);
              if (nDim > 2)
                pnew.pos(iz_) = std::clamp(zp2, zMin, zMax);

              pnew.rdata(iqp_) = qp1 / (nNew + 1.0);
              newparticles.push_back(pnew);
            }
          }
        }
      }
    };

    if constexpr (useCellTiles) {
      const auto items = collect_cell_tiles(*this, iLev);
      const int nTiles = static_cast<int>(items.size());
      if (nTiles == 0)
        continue;

      Vector<Vector<ParticleType> > tileNewParticles(nTiles);
      parallel_for_cell_tiles(items, [&](const auto& item, int ord) {
        AoS& particles = item.ptile->GetArrayOfStructs();
        if (particles.empty())
          return;
        const Array4<int const> tppc = useTargetPPC
                                           ? (*tppcFab)[item.grid].const_array()
                                           : Array4<int const>();
        processCell(item.cell, particles().data(),
                    static_cast<int>(particles.size()), tppc,
                    tileNewParticles[ord]);
      });

      for (int ord = 0; ord < nTiles; ++ord) {
        if (tileNewParticles[ord].empty())
          continue;
        auto& pTile = *items[ord].ptile;
        for (auto& p : tileNewParticles[ord]) {
          set_ids(p);
          pTile.push_back(p);
        }
      }
    } else {
      const auto plo = Geom(iLev).ProbLoArray();
      const auto invDx = Geom(iLev).InvCellSizeArray();
      const auto cellSize = Geom(iLev).CellSizeArray();
      const bool onDeviceFast = (!seperateVelocity && !isNeutral);
      fleks_resample_detail::ResampleLevelBatch<ParticleType, ParticleTileType>
          batch(resampleScratch);
      if (!fleks_resample_detail::build_resample_level_histogram_gpu(
              *this, iLev, plo, invDx, iqp_, /*needMass=*/true,
              /*useAbsMass=*/true, /*needMaxQ=*/true,
              /*zeroAddCount=*/onDeviceFast, qomSign, batch,
              useTargetPPC ? tppcFab : nullptr, nullptr))
        continue;

      auto& sc = batch.sc;
      const int nBoxes = batch.nBoxes;
      const int totalBins = batch.totalBins;
      const int* const cntAll = sc.cellCount.data();
      const Real* const massAll = sc.cellMass.data();
      const Real* const maxAll = sc.cellMaxQ.data();
      int* const selCntAll = sc.selCount.data();
      const ResampleBoxGpuMeta* const boxMetaPtr = sc.dBoxMeta.data();
      const Array4<int const>* const tppcArrs =
          useTargetPPC ? sc.dTppcArrs.data() : nullptr;

      if (onDeviceFast) {
        const bool isPreSplitEnabled = !(isPPVconstant && !isFake2D);
        sc.cellFlag.resize(totalBins);
        int* const flagAll = sc.cellFlag.data();
        int* const addAll = sc.addCount.data();
        amrex::ParallelFor(totalBins, [=] AMREX_GPU_DEVICE(int gb) noexcept {
          const int cnt = cntAll[gb];
          if (cnt <= 0) {
            selCntAll[gb] = 0;
            flagAll[gb] = 0;
            return;
          }
          const Real totalMass = massAll[gb];
          const Real maxQ = maxAll[gb];
          if (vacuumMass > 0.0 && totalMass < vacuumMass) {
            selCntAll[gb] = 0;
            flagAll[gb] = 0;
            return;
          }
          Real nRef = static_cast<Real>(cnt);
          bool isPreSplitCell = false;
          if (useTargetPPC) {
            const int bi = fleks_resample_detail::find_resample_box(
                boxMetaPtr, nBoxes, gb, true);
            const ResampleBoxGpuMeta meta = boxMetaPtr[bi];
            const int lb = gb - meta.binOff;
            const int ci = meta.lo.x + (lb % meta.len.x);
            const int cj = meta.lo.y + ((lb / meta.len.x) % meta.len.y);
#if (AMREX_SPACEDIM > 2)
            const int ck = meta.lo.z + (lb / (meta.len.x * meta.len.y));
            const int target = tppcArrs[bi](ci, cj, ck);
#else
            const int target = tppcArrs[bi](ci, cj, 0);
#endif
            if (target <= 0) {
              selCntAll[gb] = 0;
              flagAll[gb] = 0;
              return;
            }
            nRef = static_cast<Real>(target);
            isPreSplitCell = isPreSplitEnabled && (target > nInitial);
          } else {
            nRef = amrex::min(nRef, nominalTarget);
          }
          const Real effMaxRatio =
              fleks_resample_detail::effective_limit_weight_ratio(
                  maxRatio, isPreSplitCell, /*isNeutral=*/false);
          const bool sel = (maxQ >= (totalMass / nRef) * effMaxRatio);
          selCntAll[gb] = sel ? cnt : 0;
          flagAll[gb] = 0;
        });

        const int totalNP = batch.totalNP;
        const int* const binAll = sc.cellBin.data();
        const std::uintptr_t* const partPtrs = sc.dPartPtrs.data();
        const int iqp = iqp_;
        amrex::ParallelFor(totalNP, [=] AMREX_GPU_DEVICE(int gip) noexcept {
          const int lb = binAll[gip];
          if (lb < 0)
            return;
          const int bi = fleks_resample_detail::find_resample_box(
              boxMetaPtr, nBoxes, gip, false);
          const ResampleBoxGpuMeta meta = boxMetaPtr[bi];
          const int gb = meta.binOff + lb;
          const int cnt = selCntAll[gb];
          if (cnt <= 0)
            return;
          Real nRef = amrex::min(static_cast<Real>(cnt), nominalTarget);
          bool isPreSplitCell = false;
          if (useTargetPPC) {
            const int ci = meta.lo.x + (lb % meta.len.x);
            const int cj = meta.lo.y + ((lb / meta.len.x) % meta.len.y);
#if (AMREX_SPACEDIM > 2)
            const int ck = meta.lo.z + (lb / (meta.len.x * meta.len.y));
            const int target = tppcArrs[bi](ci, cj, ck);
#else
            const int target = tppcArrs[bi](ci, cj, 0);
#endif
            nRef = static_cast<Real>(target);
            isPreSplitCell = isPreSplitEnabled && (target > nInitial);
          }
          const Real effMaxRatio =
              fleks_resample_detail::effective_limit_weight_ratio(
                  maxRatio, isPreSplitCell, /*isNeutral=*/false);
          const Real maxWeight = (massAll[gb] / nRef) * effMaxRatio;
          const ParticleType* const pData =
              reinterpret_cast<const ParticleType*>(partPtrs[bi]);
          if (amrex::Math::abs(pData[gip - meta.partOff].rdata(iqp)) >=
              maxWeight) {
            amrex::Gpu::Atomic::AddNoRet(&addAll[gb], 1);
          }
        });

        amrex::ParallelFor(totalBins, [=] AMREX_GPU_DEVICE(int gb) noexcept {
          if (addAll[gb] > 0) {
            flagAll[gb] = 1;
          } else {
            selCntAll[gb] = 0;
            flagAll[gb] = 0;
          }
        });

        fleks_resample_detail::apply_binary_split_level_gpu(
            *this, batch, plo, cellSize, iup_, ivp_, iwp_, iqp_, iSupID_,
            /*isLimitWeight=*/true, /*sortByWeight=*/false, useTargetPPC,
            /*useStatusFab=*/false, /*usePreSplitting=*/false, isPPVconstant,
            isFake2D, nInitial, nominalTarget, nActiveDim, iCycle, 1, maxRatio,
            Real(0), maxNPPC, /*hasCellMass=*/true, qomSign, tppcArrs, nullptr);
        continue;
      }

      const bool isPreSplitEnabled = !(isPPVconstant && !isFake2D);
      amrex::ParallelFor(totalBins, [=] AMREX_GPU_DEVICE(int gb) noexcept {
        const int cnt = cntAll[gb];
        if (cnt <= 0) {
          selCntAll[gb] = 0;
          return;
        }
        const Real totalMass = massAll[gb];
        const Real maxQ = maxAll[gb];
        if (!isNeutral && vacuumMass > 0.0 &&
            totalMass * Real(1.0 + 1e-9) < vacuumMass) {
          selCntAll[gb] = 0;
          return;
        }
        Real nRef = static_cast<Real>(cnt);
        bool isPreSplitCell = false;
        if (useTargetPPC) {
          const int bi = fleks_resample_detail::find_resample_box(
              boxMetaPtr, nBoxes, gb, true);
          const ResampleBoxGpuMeta meta = boxMetaPtr[bi];
          const int lb = gb - meta.binOff;
          const int ci = meta.lo.x + (lb % meta.len.x);
          const int cj = meta.lo.y + ((lb / meta.len.x) % meta.len.y);
#if (AMREX_SPACEDIM > 2)
          const int ck = meta.lo.z + (lb / (meta.len.x * meta.len.y));
          const int target = tppcArrs[bi](ci, cj, ck);
#else
          const int target = tppcArrs[bi](ci, cj, 0);
#endif
          if (target <= 0) {
            selCntAll[gb] = 0;
            return;
          }
          nRef = static_cast<Real>(target);
          isPreSplitCell = isPreSplitEnabled && (target > nInitial);
        } else if (!isNeutral) {
          nRef = amrex::min(nRef, nominalTarget);
        }
        const Real effMaxRatio =
            fleks_resample_detail::effective_limit_weight_ratio(
                maxRatio, isPreSplitCell, isNeutral);
        selCntAll[gb] =
            (maxQ * nRef * Real(1.0 + 1e-9) >= totalMass * effMaxRatio) ? cnt
                                                                        : 0;
      });

      if (!fleks_resample_detail::finalize_resample_level_gpu(batch))
        continue;

      HostFabCache tppcCache;
      sc.hostNewBuf.clear();
      Vector<int> boxNewOff(nBoxes, 0);
      Vector<int> boxNewCnt(nBoxes, 0);
      Vector<ParticleType> boxNew;
      for (int bi = 0; bi < nBoxes; ++bi) {
        if (sc.boxCellCnt[bi] <= 0)
          continue;
        const int gridIdx = sc.hBoxMeta[bi].gridIdx;
        const Array4<int const> tppcHost =
            useTargetPPC ? tppcCache.array(*tppcFab, gridIdx)
                         : Array4<int const>();
        boxNew.clear();
        int start = sc.boxSelOff[bi];
        const int cBeg = sc.boxCellOff[bi];
        const int cEnd = cBeg + sc.boxCellCnt[bi];
        for (int ci = cBeg; ci < cEnd; ++ci) {
          processCell(sc.cells[ci], sc.hostBuf.data() + start, sc.nPart[ci],
                      tppcHost, boxNew);
          start += sc.nPart[ci];
        }
        for (auto& p : boxNew) {
          set_ids(p);
        }
        boxNewOff[bi] = static_cast<int>(sc.hostNewBuf.size());
        boxNewCnt[bi] = static_cast<int>(boxNew.size());
        if (!boxNew.empty())
          sc.hostNewBuf.insert(sc.hostNewBuf.end(), boxNew.data(),
                               boxNew.data() + boxNew.size());
      }
      fleks_resample_detail::scatter_resample_level_gpu(batch, sc.hostNewBuf,
                                                        boxNewOff, boxNewCnt);
    }
  }
}

template <int NStructReal, int NStructInt>
void Particles<NStructReal, NStructInt>::split_particles_by_velocity(
    Vector<ParticleType*>& plist, Vector<ParticleType>& newparticles,
    RandNum* rng, bool assignIds, Vector<ParticleType*>* splitParents) {

  if (plist.size() < 2)
    return;

  const int nCell = 8;

  // Velocity domain range.
  Real velMin_D[nDim3] = { 1e30, 1e30, 1e30 },
       velMax_D[nDim3] = { -1e30, -1e30, -1e30 };

  for (int pid = 0; pid < plist.size(); pid++) {
    auto& pcl = *plist[pid];
    for (int iDir = 0; iDir < nDim3; iDir++) {
      if (pcl.rdata(iup_ + iDir) > velMax_D[iDir])
        velMax_D[iDir] = pcl.rdata(iup_ + iDir);
      if (pcl.rdata(iup_ + iDir) < velMin_D[iDir])
        velMin_D[iDir] = pcl.rdata(iup_ + iDir);
    }
  }

  Real dvMax = 0;
  for (int iDir = 0; iDir < nDim3; iDir++) {
    Real dv = velMax_D[iDir] - velMin_D[iDir];
    const Real vref = 0.5 * (fabs(velMax_D[iDir]) + fabs(velMin_D[iDir]));
    if (dv < 1e-6 * vref)
      dv = 1e-6 * vref;
    velMax_D[iDir] += 1e-3 * dv;
    velMin_D[iDir] -= 1e-3 * dv;
    dv = velMax_D[iDir] - velMin_D[iDir];

    if (dv > dvMax)
      dvMax = dv;
  }

  Real dvCell = dvMax == 0 ? 1e-9 : dvMax / nCell;
  Real invDv = 1 / dvCell;

  struct ParticleMorton {
    uint_fast32_t key;
    ParticleType* ptr;
  };

  Vector<ParticleMorton> p_morton;
  p_morton.reserve(plist.size());

  for (int pid = 0; pid < plist.size(); pid++) {
    auto& pcl = *plist[pid];
    int iu =
        std::clamp(fastfloor((pcl.rdata(iup_ + ix_) - velMin_D[ix_]) * invDv),
                   0, nCell - 1);
    int iv =
        std::clamp(fastfloor((pcl.rdata(iup_ + iy_) - velMin_D[iy_]) * invDv),
                   0, nCell - 1);
    int iw =
        std::clamp(fastfloor((pcl.rdata(iup_ + iz_) - velMin_D[iz_]) * invDv),
                   0, nCell - 1);
    p_morton.push_back({ encode_morton_3d(iu, iv, iw), plist[pid] });
  }

  // NOTE: std::stable_sort is required to preserve the original pid insertion
  // order among particles with identical Morton keys (same velocity cell),
  // ensuring bitwise regression compatibility with existing SWMF tests (e.g.
  // test22).
  std::stable_sort(p_morton.begin(), p_morton.end(),
                   [](const ParticleMorton& a, const ParticleMorton& b) {
                     return a.key < b.key;
                   });

  int nPair = p_morton.size() / 2;
  for (int ip = 0; ip < nPair * 2; ip += 2) {
    ParticleType& p1 = *p_morton[ip].ptr;
    ParticleType& p2 = *p_morton[ip + 1].ptr;
    auto p3 = make_particle();
    auto p4 = make_particle();

    Real du = p1.rdata(iup_) - p2.rdata(iup_);
    Real dv = p1.rdata(ivp_) - p2.rdata(ivp_);
    Real dw = p1.rdata(iwp_) - p2.rdata(iwp_);
    Real dspeed = sqrt(du * du + dv * dv + dw * dw);

    if (dspeed / dvCell > 2)
      continue;

    bool doSucceed = split_by_seperate_velocity(p1, p2, p3, p4, rng, assignIds);
    if (doSucceed) {
      newparticles.push_back(p3);
      newparticles.push_back(p4);
      if (splitParents != nullptr) {
        splitParents->push_back(&p1);
        splitParents->push_back(&p2);
      }
    }
  }
}

template <int NStructReal, int NStructInt>
bool Particles<NStructReal, NStructInt>::split_by_seperate_velocity(
    ParticleType& p1, ParticleType& p2, ParticleType& p3, ParticleType& p4,
    RandNum* rng, bool assignIds) {

  Real mt = p1.rdata(iqp_) + p2.rdata(iqp_);
  Real wavg = mt / 4.0;

  // Calculate the average velocity and total energy.
  Real et = 0, uavg2 = 0;
  Real u[nDim3], du1[nDim3], du2[nDim3];
  for (int i = 0; i < nDim3; ++i) {
    u[i] = (p1.rdata(iqp_) * p1.rdata(iup_ + i) +
            p2.rdata(iqp_) * p2.rdata(iup_ + i)) /
           mt;

    const Real u1 = p1.rdata(iup_ + i);
    const Real u2 = p2.rdata(iup_ + i);
    et += 0.5 * p1.rdata(iqp_) * u1 * u1;
    et += 0.5 * p2.rdata(iqp_) * u2 * u2;

    uavg2 += u[i] * u[i];

    // Get the direction of du1.
    du1[i] = p1.rdata(iup_ + i) - p2.rdata(iup_ + i);
  }

  Real du1Amp = l2_norm(du1, nDim3);
  if (du1Amp < 1e-16) {
    // If p1 and p2 have essentially the same velocity, do not split them.
    return false;
  }

  // The amplitude of du1 and du2.
  Real duAmp2 = et / (2 * wavg) - uavg2;
  if (duAmp2 < 0) {
    return false;
  }
  Real duAmp = sqrt(duAmp2);

  // Scale the amplitude of du1
  Real scale = duAmp / du1Amp;
  for (int i = 0; i < nDim3; ++i) {
    du1[i] *= scale;
  }

  {
    // Get the direction of du2
    Real utmp[nDim3];
    RandNum& activeRng = (rng != nullptr) ? *rng : randNum;
    const Real r1 = activeRng();
    const Real r2 = activeRng();
    random_vector(r1, r2, utmp);

    // Correct the amplitude of du2
    for (int i = 0; i < nDim3; ++i) {
      du2[i] = utmp[i] * duAmp;
    }
  }

  // NOTE: Initializing via make_particle() (passed in by caller) matches legacy
  // behavior. Copying parent particle metadata (p3 = p1; p4 = p2;) preserves
  // secondary/PT attributes, but diverges from legacy SWMF regression
  // references (e.g. test22). Preserved legacy make_particle() initialization
  // for regression parity.
  if (assignIds) {
    set_ids(p3);
    set_ids(p4);
  }

  p1.rdata(iqp_) = wavg;
  p2.rdata(iqp_) = wavg;
  p3.rdata(iqp_) = wavg;
  p4.rdata(iqp_) = wavg;

  for (int i = 0; i < nDim3; ++i) {
    p1.rdata(iup_ + i) = u[i] + du1[i];
    p2.rdata(iup_ + i) = u[i] - du1[i];

    p3.rdata(iup_ + i) = u[i] + du2[i];
    p4.rdata(iup_ + i) = u[i] - du2[i];
  }

  for (int i = 0; i < nDim; ++i) {
    p3.pos(i) = p1.pos(i);
    p4.pos(i) = p2.pos(i);
  }

  // Real enew = p_energy(p1) + p_energy(p2) + p_energy(p3) + p_energy(p4);
  // Real mnew[3];
  // for (int i = 0; i < nDim3; ++i) {
  //   mnew[i] = p1.rdata(iqp_) * p1.rdata(iup_ + i) +
  //             p2.rdata(iqp_) * p2.rdata(iup_ + i) +
  //             p3.rdata(iqp_) * p3.rdata(iup_ + i) +
  //             p4.rdata(iqp_) * p4.rdata(iup_ + i);
  // }

  // AllPrint() << "eold = " << eold << " enew = " << enew
  //            << " eold - enew = " << eold - enew << " mold - mnew "
  //            << mold[0] - mnew[0] << " " << mold[1] - mnew[1] << " "
  //            << mold[2] - mnew[2] << std::endl;

  // AllPrint() << "New: p1 = " << p1 << std::endl;
  // AllPrint() << "New: p2 = " << p2 << std::endl;
  // AllPrint() << "New: p3 = " << p3 << std::endl;
  // AllPrint() << "New: p4 = " << p4 << std::endl;

  return true;
}
//==========================================================

template <int NStructReal, int NStructInt>
void Particles<NStructReal, NStructInt>::split(Real limit,
                                               bool seperateVelocity,
                                               bool usePreSplitting) {
  timing_func("Pts::split");

  const int nInitial = product(nPartPerCell);
  const int nActiveDim = (nDim > 2 && isFake2D) ? 2 : nDim;
  const int iCycle = (tc != nullptr) ? tc->get_cycle() : 0;

  IntVect iv = { AMREX_D_DECL(1, 1, 1) };
  if (useCellTiles && !(do_tiling && tile_size == iv))
    return;

  for (int iLev = 0; iLev < n_lev(); iLev++) {
    const Real vol = dx[iLev].product();
    const Real vacuumMass = vacuum * vol;
    const bool useTargetForPreSplit =
        usePreSplitting && doPreSplitting && isTargetPPCDefined && !isFake2D;
    const auto* statusFab =
        (usePreSplitting && doPreSplitting && !useTargetForPreSplit)
            ? &cell_status(iLev)
            : nullptr;
    const auto* tppcFab =
        (useTargetForPreSplit ||
         (!usePreSplitting && isPPVconstant && isTargetPPCDefined && !isFake2D))
            ? &target_PPC(iLev)
            : nullptr;
    const bool useTppcFab = (tppcFab != nullptr);
    const bool useStatusFab = (statusFab != nullptr);
    const int refMax = useStatusFab ? get_ref_ratio(iLev).max() : 1;
    const Real refFactor = useStatusFab ? std::pow(refMax, nDim) : 1.0;
    const Real levFactor = std::pow(pLevRatio, iLev);
    const bool isNeutral = is_neutral();
    const Real cellDx = Geom(iLev).CellSize()[ix_];
    const Real cellDy = Geom(iLev).CellSize()[iy_];
    const Real cellDz = nDim > 2 ? Geom(iLev).CellSize()[iz_] : 0.0;
    const Real maxNPPC = static_cast<Real>(std::max(1, nPartPerCell.max()));
    const Real baseDl = 0.1 * cellDx / maxNPPC;

    auto processCell = [&](const IntVect& cell, ParticleType* particles,
                           int nPart, const Array4<int const>& tppc,
                           const Array4<int const>& status,
                           Vector<ParticleType>& newparticles) {
      Real dl = baseDl;
      int nLowerLimit = 0;
      int nGoal = 0;
      bool isPreSplitCell = false;

      if (useTppcFab) {
        // Both #PRESPLITTING (2-cell collar via target_PPC) and #CONSTANTPPV
        // use the per-cell target count from target_PPC(iLev).
        const int target = tppc(cell);
        nLowerLimit = target * limit;
        nGoal = target;
        if (useTargetForPreSplit) {
          if (target > nInitial) {
            isPreSplitCell = true;
            dl = dl / get_ref_ratio(iLev).max();
          }
        } else {
          dl = 0.1 * cellDx /
               std::max(1.0, std::cbrt(static_cast<Real>(target)));
        }
      } else if (usePreSplitting) {
        nLowerLimit = nInitial * limit;
        nGoal = nInitial;
        if (useStatusFab && bit::is_refined_neighbour(status(cell))) {
          isPreSplitCell = true;
          nLowerLimit = nLowerLimit * refFactor;
          nGoal = nGoal * refFactor;
          dl = dl / refMax;
        }
      } else {
        nLowerLimit = nInitial * limit * levFactor;
        nGoal = nLowerLimit > nInitial ? nLowerLimit : nInitial;
      }

      const int nPartOrig = nPart;
      if (nPartOrig > nLowerLimit || nPartOrig == 0)
        return;

      const int nSplit =
          nGoal - nPartOrig > nPartOrig ? nPartOrig : nGoal - nPartOrig;
      if (nSplit <= 0)
        return;

      Real totalMass = 0;
      for (int ip = 0; ip < nPartOrig; ++ip) {
        // Both totalMass and vacuumMass represent normalized species number
        // times cell volume (n * vol).
        totalMass += qomSign * particles[ip].rdata(iqp_);
      }
      if (vacuumMass > 0.0 && totalMass < vacuumMass)
        return;

      const Real targetWeight = (nGoal > 0 && totalMass > Real(0.0))
                                    ? (totalMass / static_cast<Real>(nGoal))
                                    : Real(0.0);

      // Sort the particles by the location first to make sure the results
      // are the same for different number of processors
      std::sort(particles, particles + nPartOrig, compare_two_parts);

      // Sort the particles by the weight in descending order.
      std::sort(particles, particles + nPartOrig,
                [](const ParticleType& pl, const ParticleType& pr) {
                  const Real ql = fabs(pl.rdata(iqp_));
                  const Real qr = fabs(pr.rdata(iqp_));
                  if (fabs(ql - qr) > 1e-9 * (ql + qr)) {
                    return ql > qr;
                  }

                  if (fabs(pl.pos(ix_) - pr.pos(ix_)) >
                      1e-9 * (fabs(pl.pos(ix_)) + fabs(pr.pos(ix_)))) {
                    return pl.pos(ix_) > pr.pos(ix_);
                  }
                  return false;
                });

      const Real xMin = Geom(iLev).LoEdge(cell[ix_], ix_) + cellDx * 1e-10,
                 xMax = Geom(iLev).HiEdge(cell[ix_], ix_) - cellDx * 1e-10;

      const Real yMin = Geom(iLev).LoEdge(cell[iy_], iy_) + cellDy * 1e-10,
                 yMax = Geom(iLev).HiEdge(cell[iy_], iy_) - cellDy * 1e-10;

      const Real zMin = nDim > 2
                            ? Geom(iLev).LoEdge(cell[iz_], iz_) + cellDz * 1e-10
                            : 0.0,
                 zMax = nDim > 2
                            ? Geom(iLev).HiEdge(cell[iz_], iz_) - cellDz * 1e-10
                            : 0.0;

      const Real cellMin[3] = { xMin, yMin, zMin };
      const Real cellMax[3] = { xMax, yMax, zMax };

      RandNum localRng;
      if (isNeutral || seperateVelocity) {
        localRng.set_seed(calc_random_seed(iLev, cell, IntVect(888)));
      }

      if (seperateVelocity) {
        Vector<ParticleType*> pold;
        pold.reserve(nSplit);
        for (int ip = 0; ip < nSplit; ip++) {
          pold.push_back(&(particles[ip]));
        }
        const Long prevNew = newparticles.size();
        Vector<ParticleType*> splitParents;
        split_particles_by_velocity(
            pold, newparticles, &localRng, false,
            (isPreSplitCell && !isNeutral) ? &splitParents : nullptr);
        if (isPreSplitCell && !isNeutral) {
          for (Long k = prevNew; k < newparticles.size(); ++k) {
            int ax = 0;
            int nSub = 1;
            bool useUniformWrap = true;
            fleks_resample_detail::presplit_split_axis_and_bins(
                Real(2.0) * std::abs(newparticles[k].rdata(iqp_)), targetWeight,
                newparticles[k].rdata(iup_), newparticles[k].rdata(ivp_),
                newparticles[k].rdata(iwp_), nActiveDim, iCycle,
                static_cast<int>(k - prevNew), ax, nSub, useUniformWrap);
            fleks_resample_detail::shift_presplit_uniform(
                splitParents[k - prevNew]->pos(ax), newparticles[k].pos(ax),
                cellMin[ax], cellMax[ax], nSub, useUniformWrap);
          }
        }
      } else {
        for (int ip = 0; ip < nSplit; ip++) {
          auto& p = particles[ip];
          Real qp1 = p.rdata(iqp_);
          Real xp1 = p.pos(ix_);
          Real yp1 = p.pos(iy_);
          Real zp1 = nDim > 2 ? p.pos(iz_) : 0.0;
          Real up1 = p.rdata(iup_);
          Real vp1 = p.rdata(ivp_);
          Real wp1 = p.rdata(iwp_);

          int nNew = isNeutral ? 7 : 1;
          p.rdata(iqp_) = qp1 / (nNew + 1.0);

          if (!isNeutral && isPreSplitCell) {
            auto pnew = make_particle();
            pnew.pos(ix_) = xp1;
            pnew.pos(iy_) = yp1;
            if (nDim > 2)
              pnew.pos(iz_) = zp1;
            int ax = 0;
            int nSub = 1;
            bool useUniformWrap = true;
            fleks_resample_detail::presplit_split_axis_and_bins(
                std::abs(qp1), targetWeight, up1, vp1, wp1, nActiveDim, iCycle,
                ip, ax, nSub, useUniformWrap);
            fleks_resample_detail::shift_presplit_uniform(
                p.pos(ax), pnew.pos(ax), cellMin[ax], cellMax[ax], nSub,
                useUniformWrap);
            pnew.rdata(iup_) = up1;
            pnew.rdata(ivp_) = vp1;
            pnew.rdata(iwp_) = wp1;
            pnew.rdata(iqp_) = qp1 / 2.0;
            newparticles.push_back(pnew);
            continue;
          }

          const Real u2 = up1 * up1 + vp1 * vp1 + wp1 * wp1;

          Real coef = (u2 < 1e-13) ? 0.0 : dl / sqrt(u2);
          const Real dpx = coef * up1;
          const Real dpy = coef * vp1;
          const Real dpz = coef * wp1;

          Real xp2 = xp1 + dpx;
          Real yp2 = yp1 + dpy;
          Real zp2 = zp1 + dpz;

          for (int iNew = 0; iNew < nNew; iNew++) {
            if (isNeutral) {
              xp2 = xp1 + (xMax - xMin) * (localRng() - 0.5);
              yp2 = yp1 + (yMax - yMin) * (localRng() - 0.5);
              zp2 = zp1 + (zMax - zMin) * (localRng() - 0.5);
            } else {
              xp1 -= dpx;
              yp1 -= dpy;
              zp1 -= dpz;

              xp1 = std::clamp(xp1, xMin, xMax);
              yp1 = std::clamp(yp1, yMin, yMax);
              zp1 = std::clamp(zp1, zMin, zMax);
              p.pos(ix_) = xp1;
              p.pos(iy_) = yp1;

              if (nDim > 2)
                p.pos(iz_) = zp1;
            }

            xp2 = std::clamp(xp2, xMin, xMax);
            yp2 = std::clamp(yp2, yMin, yMax);
            zp2 = std::clamp(zp2, zMin, zMax);

            // NOTE: Initializing via make_particle() matches legacy behavior.
            // Copying parent particle metadata (pnew = p) preserves PT
            // attributes, but diverges from legacy test references (e.g. SWMF
            // test22).
            auto pnew = make_particle();

            pnew.pos(ix_) = xp2;
            pnew.pos(iy_) = yp2;
            if (nDim > 2)
              pnew.pos(iz_) = zp2;
            pnew.rdata(iup_) = up1;
            pnew.rdata(ivp_) = vp1;
            pnew.rdata(iwp_) = wp1;
            pnew.rdata(iqp_) = qp1 / (nNew + 1.0);
            newparticles.push_back(pnew);
          }
        }
      }
    };

    if constexpr (useCellTiles) {
      const auto items = collect_cell_tiles(*this, iLev);
      const int nTiles = static_cast<int>(items.size());
      if (nTiles == 0)
        continue;

      Vector<Vector<ParticleType> > tileNewParticles(nTiles);
      parallel_for_cell_tiles(items, [&](const auto& item, int ord) {
        AoS& particles = item.ptile->GetArrayOfStructs();
        const Array4<int const> tppc = useTppcFab
                                           ? (*tppcFab)[item.grid].const_array()
                                           : Array4<int const>();
        const Array4<int const> status =
            useStatusFab ? (*statusFab)[item.grid].const_array()
                         : Array4<int const>();
        processCell(item.cell, particles().data(),
                    static_cast<int>(particles.size()), tppc, status,
                    tileNewParticles[ord]);
      });

      for (int ord = 0; ord < nTiles; ++ord) {
        if (tileNewParticles[ord].empty())
          continue;
        auto& pTile = *items[ord].ptile;
        for (auto& p : tileNewParticles[ord]) {
          set_ids(p);
          pTile.push_back(p);
        }
      }
    } else {
      const auto plo = Geom(iLev).ProbLoArray();
      const auto invDx = Geom(iLev).InvCellSizeArray();
      const auto cellSize = Geom(iLev).CellSizeArray();
      const bool needMass = (vacuumMass > 0.0);
      const bool onDeviceFast = (!seperateVelocity && !isNeutral);
      fleks_resample_detail::ResampleLevelBatch<ParticleType, ParticleTileType>
          batch(resampleScratch);
      if (!fleks_resample_detail::build_resample_level_histogram_gpu(
              *this, iLev, plo, invDx, iqp_, needMass,
              /*useAbsMass=*/false, /*needMaxQ=*/false,
              /*zeroAddCount=*/onDeviceFast, qomSign, batch,
              useTppcFab ? tppcFab : nullptr,
              useStatusFab ? statusFab : nullptr))
        continue;

      auto& sc = batch.sc;
      const int nBoxes = batch.nBoxes;
      const int totalBins = batch.totalBins;
      const int* const cntAll = sc.cellCount.data();
      const Real* const massAll = needMass ? sc.cellMass.data() : nullptr;
      int* const selCntAll = sc.selCount.data();
      const ResampleBoxGpuMeta* const boxMetaPtr = sc.dBoxMeta.data();
      const Array4<int const>* const tppcArrs =
          useTppcFab ? sc.dTppcArrs.data() : nullptr;
      const Array4<int const>* const statusArrs =
          useStatusFab ? sc.dStatusArrs.data() : nullptr;

      if (onDeviceFast) {
        sc.cellFlag.resize(totalBins);
        int* const addAll = sc.addCount.data();
        int* const flagAll = sc.cellFlag.data();
        amrex::ParallelFor(totalBins, [=] AMREX_GPU_DEVICE(int gb) noexcept {
          const int cnt = cntAll[gb];
          if (cnt <= 0) {
            selCntAll[gb] = 0;
            addAll[gb] = 0;
            flagAll[gb] = 0;
            return;
          }
          int nLow = 0;
          int nGoal = 0;
          if (useTppcFab || (usePreSplitting && useStatusFab)) {
            const int bi = fleks_resample_detail::find_resample_box(
                boxMetaPtr, nBoxes, gb, true);
            const ResampleBoxGpuMeta meta = boxMetaPtr[bi];
            const int lb = gb - meta.binOff;
            const int ci = meta.lo.x + (lb % meta.len.x);
            const int cj = meta.lo.y + ((lb / meta.len.x) % meta.len.y);
#if (AMREX_SPACEDIM > 2)
            const int ck = meta.lo.z + (lb / (meta.len.x * meta.len.y));
#else
            constexpr int ck = 0;
#endif
            if (useTppcFab) {
              const int target = tppcArrs[bi](ci, cj, ck);
              nLow = static_cast<int>(target * limit);
              nGoal = target;
            } else {
              nLow = static_cast<int>(nInitial * limit);
              nGoal = nInitial;
              if (bit::is_refined_neighbour(statusArrs[bi](ci, cj, ck))) {
                nLow = static_cast<int>(nLow * refFactor);
                nGoal = static_cast<int>(nGoal * refFactor);
              }
            }
          } else if (usePreSplitting) {
            nLow = static_cast<int>(nInitial * limit);
            nGoal = nInitial;
          } else {
            nLow = static_cast<int>(nInitial * limit * levFactor);
            nGoal = nLow > nInitial ? nLow : nInitial;
          }
          const int nSplit = amrex::min(nGoal - cnt, cnt);
          if (cnt > nLow || nSplit <= 0 ||
              (needMass && massAll[gb] < vacuumMass)) {
            selCntAll[gb] = 0;
            addAll[gb] = 0;
            flagAll[gb] = 0;
            return;
          }
          selCntAll[gb] = cnt;
          addAll[gb] = nSplit;
          flagAll[gb] = 1;
        });

        fleks_resample_detail::apply_binary_split_level_gpu(
            *this, batch, plo, cellSize, iup_, ivp_, iwp_, iqp_, iSupID_,
            /*isLimitWeight=*/false, /*sortByWeight=*/true, useTppcFab,
            useStatusFab, usePreSplitting, isPPVconstant, isFake2D, nInitial,
            static_cast<Real>(nInitial), nActiveDim, iCycle, refMax, Real(0),
            baseDl, maxNPPC, needMass, qomSign, tppcArrs, statusArrs);
        continue;
      }

      amrex::ParallelFor(totalBins, [=] AMREX_GPU_DEVICE(int gb) noexcept {
        const int cnt = cntAll[gb];
        if (cnt <= 0) {
          selCntAll[gb] = 0;
          return;
        }
        int nLow = 0;
        int nGoal = 0;
        if (useTppcFab || (usePreSplitting && useStatusFab)) {
          const int bi = fleks_resample_detail::find_resample_box(
              boxMetaPtr, nBoxes, gb, true);
          const ResampleBoxGpuMeta meta = boxMetaPtr[bi];
          const int lb = gb - meta.binOff;
          const int ci = meta.lo.x + (lb % meta.len.x);
          const int cj = meta.lo.y + ((lb / meta.len.x) % meta.len.y);
#if (AMREX_SPACEDIM > 2)
          const int ck = meta.lo.z + (lb / (meta.len.x * meta.len.y));
#else
          constexpr int ck = 0;
#endif
          if (useTppcFab) {
            const int target = tppcArrs[bi](ci, cj, ck);
            nLow = static_cast<int>(target * limit);
            nGoal = target;
          } else {
            nLow = static_cast<int>(nInitial * limit);
            nGoal = nInitial;
            if (bit::is_refined_neighbour(statusArrs[bi](ci, cj, ck))) {
              nLow = static_cast<int>(nLow * refFactor);
              nGoal = static_cast<int>(nGoal * refFactor);
            }
          }
        } else if (usePreSplitting) {
          nLow = static_cast<int>(nInitial * limit);
          nGoal = nInitial;
        } else {
          nLow = static_cast<int>(nInitial * limit * levFactor);
          nGoal = nLow > nInitial ? nLow : nInitial;
        }
        if (cnt > nLow || cnt >= nGoal ||
            (needMass && massAll[gb] * Real(1.0 + 1e-9) < vacuumMass)) {
          selCntAll[gb] = 0;
          return;
        }
        selCntAll[gb] = cnt;
      });

      if (!fleks_resample_detail::finalize_resample_level_gpu(batch))
        continue;

      HostFabCache fabCache;
      sc.hostNewBuf.clear();
      Vector<int> boxNewOff(nBoxes, 0);
      Vector<int> boxNewCnt(nBoxes, 0);
      Vector<ParticleType> boxNew;
      for (int bi = 0; bi < nBoxes; ++bi) {
        if (sc.boxCellCnt[bi] <= 0)
          continue;
        const int gridIdx = sc.hBoxMeta[bi].gridIdx;
        const Array4<int const> tppcHost =
            useTppcFab ? fabCache.array(*tppcFab, gridIdx)
                       : Array4<int const>();
        const Array4<int const> statusHost =
            useStatusFab ? fabCache.array(*statusFab, gridIdx)
                         : Array4<int const>();
        boxNew.clear();
        int start = sc.boxSelOff[bi];
        const int cBeg = sc.boxCellOff[bi];
        const int cEnd = cBeg + sc.boxCellCnt[bi];
        for (int ci = cBeg; ci < cEnd; ++ci) {
          processCell(sc.cells[ci], sc.hostBuf.data() + start, sc.nPart[ci],
                      tppcHost, statusHost, boxNew);
          start += sc.nPart[ci];
        }
        for (auto& p : boxNew) {
          set_ids(p);
        }
        boxNewOff[bi] = static_cast<int>(sc.hostNewBuf.size());
        boxNewCnt[bi] = static_cast<int>(boxNew.size());
        if (!boxNew.empty())
          sc.hostNewBuf.insert(sc.hostNewBuf.end(), boxNew.data(),
                               boxNew.data() + boxNew.size());
      }
      fleks_resample_detail::scatter_resample_level_gpu(batch, sc.hostNewBuf,
                                                        boxNewOff, boxNewCnt);
    }
  }
}

//==========================================================

template <int NStructReal, int NStructInt>
bool Particles<NStructReal, NStructInt>::merge_particles_accurate(
    int iLev, ParticleType* particles, Vector<int>& partIdx, Vector<int>& idx_I,
    int nPartCombine, int nPartNew, Vector<Real>& x, Real velNorm) {
  timing_func("Pts::merge_particles_accurate");

  constexpr int nVar = 5;
  constexpr int iq_ = 0, iu_ = 1, iv_ = 2, iw_ = 3, ie_ = 4;
  const Real coefVel = 1, coefPos = 1;

  Vector<Real> ref(nVar, 0);
  Array2D<Real, 0, nVar - 1, 0, nVar> a;
  for (int i = 0; i < nVar; ++i)
    for (int j = 0; j < nVar + 1; ++j) {
      a(i, j) = 0;
    }

  // Find the center of the particles, and sort the particles based
  // on its distance to the 6-D center.
  //----------------------------------------------------------
  Vector<Real> middle(nDim + nDim3, 0);
  for (int pID : partIdx) {
    for (int iDir = 0; iDir < nDim; iDir++)
      middle[iDir] += particles[pID].pos(iDir);
    for (int iDir = 0; iDir < nDim3; iDir++)
      middle[nDim + iDir] += particles[pID].rdata(iup_ + iDir);
  }

  for (int i = 0; i < middle.size(); ++i) {
    middle[i] /= partIdx.size();
  }

  auto calc_distance2_to_center = [&, this](int pID) {
    Real dl2 = 0, dvel2 = 0;
    for (int iDir = 0; iDir < nDim; iDir++) {
      Real pos = particles[pID].pos(iDir);
      const Real distance = (pos - middle[iDir]) * invDx[iLev][iDir];
      dl2 += distance * distance;
    }
    for (int iDir = 0; iDir < nDim3; iDir++) {
      Real v = particles[pID].rdata(iup_ + iDir);
      const Real velocity = (v - middle[nDim + iDir]) * velNorm;
      dvel2 += velocity * velocity;
    }
    return coefPos * dl2 + coefVel * dvel2;
  };

  std::sort(partIdx.begin(), partIdx.end(),
            [calc_distance2_to_center](const int& idl, const int& idr) {
              Real dll = calc_distance2_to_center(idl);
              Real dlr = calc_distance2_to_center(idr);

              if (fabs(dll - dlr) > 1e-9 * (dll + dlr)) {
                return dll < dlr;
              }
              return false;
            });

  /*
      Delete 1 particle out of 6 particles:
      1) Choose two particles that are closest to each other.
      2) Delete the lighter one.
      3) Distribute its weights to another 5 particles to conserve
         mass, momentum and energy.
   */

  idx_I.resize(nPartCombine, 0);
  for (int ip = 0; ip < nPartCombine; ip++) {
    idx_I[ip] = partIdx[ip];
  }

  // Calculate the center of the particles for combination
  for (int i = 0; i < middle.size(); ++i) {
    middle[i] = 0;
  }
  for (int pID : idx_I) {
    for (int iDir = 0; iDir < nDim; iDir++)
      middle[iDir] += particles[pID].pos(iDir);
    for (int iDir = 0; iDir < nDim3; iDir++)
      middle[nDim + iDir] += particles[pID].rdata(iup_ + iDir);
  }
  for (int i = 0; i < middle.size(); ++i) {
    middle[i] /= nPartCombine;
  }

  bool doCombine = true;
  for (int pID : idx_I) {
    Real distance = sqrt(calc_distance2_to_center(pID));
    if (distance > mergeThresholdDistance) {
      doCombine = false;
    }
  }

  if (!doCombine)
    return false;

  // Find the pair that is closest to each other in phase space
  int pair1 = 0, pair2 = 0;
  Real dis2Min = 1e30;
  for (int ip1 = 0; ip1 < nPartCombine - 1; ip1++)
    for (int ip2 = ip1 + 1; ip2 < nPartCombine; ip2++) {

      // Distance between two particles in phase space.
      Real dl2 = 0, dv2 = 0;
      for (int iDir = 0; iDir < nDim; iDir++) {
        Real dx = invDx[iLev][iDir] * (particles[idx_I[ip1]].pos(iDir) -
                                       particles[idx_I[ip2]].pos(iDir));
        dl2 += dx * dx;
      }
      for (int iDir = 0; iDir < nDim3; iDir++) {
        Real dv = velNorm * (particles[idx_I[ip1]].rdata(iup_ + iDir) -
                             particles[idx_I[ip2]].rdata(iup_ + iDir));
        dv2 += dv * dv;
      }

      const Real dis2 = dv2 * coefVel + dl2 * coefPos;

      if (dis2 < dis2Min) {
        dis2Min = dis2;
        pair1 = ip1;
        pair2 = ip2;
      }
    }
  //-------------------------------

  // Delete the lighter one.
  int iPartDel = pair1;
  // Q: Why is it 'l>(1+1e-9)*r' instead of 'l>r'?
  // A: The particle weights can be the same for some cases. 'l>r'
  // may return random results due to the truncation error.
  if (fabs(particles[idx_I[pair1]].rdata(iqp_)) >
      (1 + 1e-9) * fabs(particles[idx_I[pair2]].rdata(iqp_))) {
    iPartDel = pair2;
  }

  std::swap(idx_I[iPartDel], idx_I[nPartCombine - 1]);

  //-----------Solve the new particle weights-------
  for (int ip = 0; ip < nPartCombine; ip++) {
    const Real qp = particles[idx_I[ip]].rdata(iqp_);
    const Real up = particles[idx_I[ip]].rdata(iup_);
    const Real vp = particles[idx_I[ip]].rdata(ivp_);
    const Real wp = particles[idx_I[ip]].rdata(iwp_);
    const Real v2 = up * up + vp * vp + wp * wp;

    if (ip < nVar) {
      a(iq_, ip) = 1;
      a(iu_, ip) = up;
      a(iv_, ip) = vp;
      a(iw_, ip) = wp;
      a(ie_, ip) = v2;
    }

    a(iq_, nVar) += qp;
    a(iu_, nVar) += qp * up;
    a(iv_, nVar) += qp * vp;
    a(iw_, nVar) += qp * wp;
    a(ie_, nVar) += qp * v2;
  }

  const Real csmall = 1e-9;
  const Real tmp = csmall * fabs(1. / a(iq_, nVar));
  for (int i = iq_; i <= ie_; ++i) {
    // Ensure a strictly positive threshold so constraint rows with zero RHS and
    // zero coefficients (e.g., vz = 0 in 1D/2D) are flagged as singular,
    // preventing near-zero pivots or 0/0 NaNs in the weights.
    ref[i] = std::max(fabs(a(i, nVar) * tmp), csmall * tmp);
  }

  x.resize(nVar, 0);
  bool isSolved = linear_solver_Gauss_Elimination<Real, nVar, nVar + 1>(
      nVar, nVar + 1, a, x, ref);

  if (isSolved) {
    // Reject non-finite weights, sign flips, or severe weight ratios so
    // accurate merges cannot create near-zero-weight "dust" particles, while
    // allowing the broader weight spread intrinsic to a determined 5x5 solve.
    constexpr Real accurateMergeRatioMax = 2000.0;
    isSolved = validate_merged_weights(particles, idx_I, x, nPartCombine,
                                       nPartNew, accurateMergeRatioMax);
  }

  return isSolved;
}

//==========================================================

template <int NStructReal, int NStructInt>
bool Particles<NStructReal, NStructInt>::merge_particles_fast(
    int iLev, ParticleType* particles, Vector<int>& partIdx, Vector<int>& idx_I,
    int nPartCombine, int nPartNew, Vector<Real>& x, long seed) {
  timing_func("Pts::merge_particles_fast");

  constexpr int iq_ = 0, iu_ = 1, iv_ = 2, iw_ = 3, ie_ = 4;
  constexpr int nPartNewMax = 16;
  constexpr int nVarMax = nPartNewMax + 5;

  int nVar = nPartNew + 5;

  Vector<Real> ref(nVar, 0);
  Array2D<Real, 0, nVarMax - 1, 0, nVarMax> a;
  for (int i = 0; i < nVar; ++i)
    for (int j = 0; j < nVar + 1; ++j) {
      a(i, j) = 0;
    }

  // Q: Sort the particles by weights in ascending order.
  // But, why is it required here?
  // A: Eliminate randomness.
  std::sort(partIdx.begin(), partIdx.end(),
            [&particles](int idLeft, int idRight) {
              const Real ql = fabs(particles[idLeft].rdata(iqp_));
              const Real qr = fabs(particles[idRight].rdata(iqp_));
              if (fabs(ql - qr) > 1e-9 * (ql + qr)) {
                return ql < qr;
              }

              Real xl = particles[idLeft].pos(ix_);
              Real xr = particles[idRight].pos(ix_);
              if (fabs(xl - xr) > 1e-9 * (fabs(xl) + fabs(xr))) {
                return xl < xr;
              }
              return false;
            });

  if (mergeLight) {
    idx_I.resize(nPartCombine, 0);
    for (int ip = 0; ip < nPartCombine; ip++) {
      idx_I[ip] = partIdx[ip];
    }

    Real plight = 1e99, pheavy = 0;
    for (int ip = 0; ip < nPartCombine; ip++) {
      auto& p = particles[idx_I[ip]];
      Real w = fabs(p.rdata(iqp_));
      if (w < plight)
        plight = w;
      if (w > pheavy)
        pheavy = w;
    }

    if (pheavy / plight > mergePartRatioMax)
      return false;

    RandNum localRng;
    localRng.set_seed(seed);
    shuffle_fish_yates(idx_I, localRng);

  } else {
    RandNum localRng;
    localRng.set_seed(seed);
    shuffle_fish_yates(partIdx, localRng);

    idx_I.resize(nPartCombine, 0);
    for (int ip = 0; ip < nPartCombine; ip++) {
      idx_I[ip] = partIdx[ip];
    }
  }

  // Sum the moments of all the old particles.
  for (int ip = 0; ip < nPartCombine; ip++) {
    const Real qp = particles[idx_I[ip]].rdata(iqp_);
    const Real up = particles[idx_I[ip]].rdata(iup_);
    const Real vp = particles[idx_I[ip]].rdata(ivp_);
    const Real wp = particles[idx_I[ip]].rdata(iwp_);
    const Real v2 = 0.5 * (up * up + vp * vp + wp * wp);
    a(nPartNew + iq_, nVar) += qp;
    a(nPartNew + iu_, nVar) += qp * up;
    a(nPartNew + iv_, nVar) += qp * vp;
    a(nPartNew + iw_, nVar) += qp * wp;
    a(nPartNew + ie_, nVar) += qp * v2;
  }

  const Real invAvg = 2 * nPartNew / a(nPartNew + iq_, nVar);
  for (int ip = 0; ip < nPartNew; ip++) {
    const Real qp = particles[idx_I[ip]].rdata(iqp_);
    const Real up = particles[idx_I[ip]].rdata(iup_);
    const Real vp = particles[idx_I[ip]].rdata(ivp_);
    const Real wp = particles[idx_I[ip]].rdata(iwp_);
    const Real v2 = 0.5 * (up * up + vp * vp + wp * wp);

    a(ip, nVar) = 2;

    a(ip, ip) = 2. / qp;
    a(ip, nPartNew + iq_) = 1;
    a(ip, nPartNew + iu_) = up;
    a(ip, nPartNew + iv_) = vp;
    a(ip, nPartNew + iw_) = wp;
    a(ip, nPartNew + ie_) = v2;

    a(nPartNew + iq_, ip) = 1;
    a(nPartNew + iu_, ip) = up;
    a(nPartNew + iv_, ip) = vp;
    a(nPartNew + iw_, ip) = wp;
    a(nPartNew + ie_, ip) = v2;
  }

  const Real csmall = 1e-9;
  const Real tmp = csmall * invAvg;
  for (int i = 0; i < nVar; ++i) {
    if (i < nPartNew) {
      ref[i] = tmp;
    } else {
      // Floor at strictly positive: zero-RHS constraint rows (e.g. vz = 0 in
      // 1D/2D) must be flagged as singular rather than accepting near-zero
      // pivots.
      ref[i] = std::max(fabs(a(i, nVar) * tmp * csmall), csmall * tmp);
    }
  }

  x.resize(nVar, 0);
  bool isSolved = linear_solver_Gauss_Elimination<Real, nVarMax, nVarMax + 1>(
      nVar, nVar + 1, a, x, ref);

  if (isSolved) {
    isSolved = validate_merged_weights(particles, idx_I, x, nPartCombine,
                                       nPartNew, mergeRatioMax);
  }

  return isSolved;
}

//==========================================================

template <int NStructReal, int NStructInt>
void Particles<NStructReal, NStructInt>::merge(Real limit, bool useTargetPPC) {
  timing_func("Pts::merge");
  IntVect iv = { AMREX_D_DECL(1, 1, 1) };
  if (useCellTiles && !(do_tiling && tile_size == iv))
    return;

  for (int iLev = 0; iLev < n_lev(); iLev++) {
    const auto* tppcFab = useTargetPPC ? &target_PPC(iLev) : nullptr;
    const int nPartGoalLev =
        static_cast<int>(product(nPartPerCell) * limit * pow(pLevRatio, iLev));

    auto processCell = [&](const IntVect& cell, ParticleType* particles,
                           int nPart, const Array4<int const>& tppc) {
      int nPartGoal = 0;
      if (useTargetPPC) {
        int target = tppc(cell);
        nPartGoal = target * limit;
      } else {
        nPartGoal = nPartGoalLev;
      }

      // It is assumed the tile size is 1x1x1.
      long seed = calc_random_seed(iLev, cell, IntVect(777));
      RandNum localRng;
      localRng.set_seed(seed);

      const int nPartOrig = nPart;

      if (nPartOrig <= nPartGoal || nPartOrig == 0)
        return;

      // The range of the velocity domain:
      // [-r0,r0]*thermal_velocity+bulk_velocity
      const Real r0 = fastMerge ? 2.0 : 1.0;

      // Phase space cell number in one direction.
      int nCell = 0;
      if (fastMerge) {
        nCell = r0 * ceil(0.5 * pow(nPartOrig, 1. / nDim3));
      } else {
        nCell = r0 * ceil(0.8 * pow(nPartOrig, 1. / nDim3));
      }

      if (nCell < 3)
        return;

      // Sort the particles by the location first to make sure the results
      // are the same for different number of processors
      std::sort(particles, particles + nPartOrig, compare_two_parts);

      // One particle may belong to more than one velocity bins, but it can be
      // only merged at most once.
      std::vector<bool> merged(nPartOrig, false);

      // Estimate the bulk velocity and thermal velocity.
      Real uBulk[nDim3] = { 0, 0, 0 };
      for (int pid = 0; pid < nPartOrig; pid++) {
        auto& pcl = particles[pid];
        for (int iDir = 0; iDir < nDim3; iDir++) {
          uBulk[iDir] += pcl.rdata(iup_ + iDir);
        }
      }

      for (int iDir = 0; iDir < nDim3; iDir++) {
        uBulk[iDir] /= nPartOrig;
      }

      Real thVel2 = 0;
      for (int pid = 0; pid < nPartOrig; pid++) {
        auto& pcl = particles[pid];
        for (int iDir = 0; iDir < nDim3; iDir++) {
          Real dv = pcl.rdata(iup_ + iDir) - uBulk[iDir];
          thVel2 += dv * dv;
        }
      }

      thVel2 /= nPartOrig;
      Real thVel = sqrt(thVel2);

      const Real velNorm = (thVel < 1e-13) ? 0.0 : 1.0 / (0.5 * thVel);

      // Assign the particle IDs to the corresponding velocity space cells.
      Vector<Vector<int> > phasePartIdx_I(nCell * nCell * nCell);
      const auto bin_index = [nCell](int i, int j, int k) {
        return (i * nCell + j) * nCell + k;
      };

      Real dv = (2.0 * r0 * thVel) / nCell;
      Real invDv = (dv < 1e-13) ? 0.0 : 1.0 / dv;

      // Velocity domain range.
      Real velMin_D[nDim3], velMax_D[nDim3];
      for (int iDir = 0; iDir < nDim3; iDir++) {
        Real dvshift = (localRng() - 0.5) * dv;
        velMin_D[iDir] = -r0 * thVel + uBulk[iDir] + dvshift;
        velMax_D[iDir] = r0 * thVel + uBulk[iDir] + dvshift;
      }

      int iCell_D[nDim3];
      for (int pid = 0; pid < nPartOrig; pid++) {
        auto& pcl = particles[pid];

        bool isOutside = false;
        for (int iDim = 0; iDim < nDim3; iDim++) {
          Real v = pcl.rdata(iup_ + iDim);
          if (v < velMin_D[iDim] || v > velMax_D[iDim])
            isOutside = true;
        }
        if (isOutside)
          continue;

        for (int iDim = 0; iDim < nDim3; iDim++) {
          iCell_D[iDim] = std::clamp(
              fastfloor((pcl.rdata(iup_ + iDim) - velMin_D[iDim]) * invDv), 0,
              nCell - 1);
        }

        // One particle may belong to multiple bins when each bin has a buffer
        // region.
        for (int xCell = iCell_D[ix_] - 1; xCell <= iCell_D[ix_] + 1; xCell++)
          for (int yCell = iCell_D[iy_] - 1; yCell <= iCell_D[iy_] + 1; yCell++)
            for (int zCell = iCell_D[iz_] - 1; zCell <= iCell_D[iz_] + 1;
                 zCell++) {

              if (xCell < 0 || xCell >= nCell || yCell < 0 || yCell >= nCell ||
                  zCell < 0 || zCell >= nCell)
                continue;

              Vector<int> cellIdx = { xCell, yCell, zCell };

              Real binMin_D[nDim3], binMax_D[nDim3];

              for (int iDim = 0; iDim < nDim3; iDim++) {
                binMin_D[iDim] =
                    velMin_D[iDim] + (cellIdx[iDim] - velBinBufferSize) * dv;
                binMax_D[iDim] = velMin_D[iDim] +
                                 (cellIdx[iDim] + 1 + velBinBufferSize) * dv;
              }

              bool isInside = true;
              for (int iDim = 0; iDim < nDim3; iDim++) {
                Real v = pcl.rdata(iup_ + iDim);
                if (v < binMin_D[iDim] || v > binMax_D[iDim])
                  isInside = false;
              }

              if (isInside) {
                phasePartIdx_I[bin_index(cellIdx[ix_], cellIdx[iy_],
                                         cellIdx[iz_])]
                    .push_back(pid);
              }
            }
      }

      for (int iu = 0; iu < nCell; iu++)
        for (int iv = 0; iv < nCell; iv++)
          for (int iw = 0; iw < nCell; iw++) {
            Vector<int> partIdx;
            auto& pIdx = phasePartIdx_I[bin_index(iu, iv, iw)];
            for (int i = 0; i < pIdx.size(); ++i) {
              int pid = pIdx[i];
              if (!merged[pid]) {
                partIdx.push_back(pid);
              }
            }

            if (partIdx.size() < nPartNew + 1)
              continue;

            Vector<Real> x;
            Vector<int> idx_I;

            int nOld = nPartCombine;
            bool isSolved = false;
            if (fastMerge) {
              if (nOld > partIdx.size())
                nOld = partIdx.size();

              for (int iTry = 0; iTry < nMergeTry; iTry++) {
                long sd = seed + iu * 777 + iv * 77 + iw + iTry;
                isSolved = merge_particles_fast(iLev, particles, partIdx, idx_I,
                                                nOld, nPartNew, x, sd);
                if (isSolved)
                  break;
              }
            } else {
              isSolved = merge_particles_accurate(
                  iLev, particles, partIdx, idx_I, nOld, nPartNew, x, velNorm);
            }
            if (!isSolved)
              continue;

            // Reject merge if any solved weight is non-finite (NaN / Inf).
            bool xIsFinite = true;
            for (int ip = 0; ip < nPartNew; ++ip) {
              if (!std::isfinite(x[ip])) {
                xIsFinite = false;
                break;
              }
            }
            if (!xIsFinite)
              continue;

            // Adjust weight.
            for (int ip = 0; ip < nPartNew; ip++) {
              auto& p = particles[idx_I[ip]];
              p.rdata(iqp_) = x[ip];
              merged[idx_I[ip]] = true;
            }
            // Mark for deletion
            for (int ip = nPartNew; ip < nOld; ip++) {
              particles[idx_I[ip]].id() = -1;
              particles[idx_I[ip]].rdata(iqp_) = 0;
              merged[idx_I[ip]] = true;
            }
          }
    };

    if constexpr (useCellTiles) {
      parallel_for_cell_tiles(*this, iLev, [&](const auto& item, int) {
        AoS& particles = item.ptile->GetArrayOfStructs();
        const Array4<int const> tppc = useTargetPPC
                                           ? (*tppcFab)[item.grid].const_array()
                                           : Array4<int const>();
        processCell(item.cell, particles().data(),
                    static_cast<int>(particles.size()), tppc);
      });
    } else {
      const auto plo = Geom(iLev).ProbLoArray();
      const auto invDx = Geom(iLev).InvCellSizeArray();
      fleks_resample_detail::ResampleLevelBatch<ParticleType, ParticleTileType>
          batch(resampleScratch);
      if (!fleks_resample_detail::build_resample_level_histogram_gpu(
              *this, iLev, plo, invDx, iqp_, /*needMass=*/false,
              /*useAbsMass=*/false, /*needMaxQ=*/false, /*zeroAddCount=*/true,
              qomSign, batch, useTargetPPC ? tppcFab : nullptr, nullptr))
        continue;

      auto& sc = batch.sc;
      const int nBoxes = batch.nBoxes;
      const int totalBins = batch.totalBins;
      const int* const cntAll = sc.cellCount.data();
      int* const selCntAll = sc.selCount.data();
      int* const overflowCntAll = sc.addCount.data();
      sc.cellFlag.resize(totalBins);
      sc.dMergeMeta.resize(3);
      sc.hMergeMeta.resize(3);
      int* const flagAll = sc.cellFlag.data();
      int* const mergeMetaPtr = sc.dMergeMeta.data();
      const ResampleBoxGpuMeta* const boxMetaPtr = sc.dBoxMeta.data();
      const Array4<int const>* const tppcArrs =
          useTargetPPC ? sc.dTppcArrs.data() : nullptr;

      const bool isFastMerge = fastMerge;
      if (isFastMerge && nPartNew < 5)
        continue;
      const bool canUseDeviceMode =
          velBinBufferSize < Real(0.5) &&
          (isFastMerge
               ? (nPartNew >= 5 && nPartNew <= 16 && nPartCombine > nPartNew &&
                  nPartCombine <= 256)
               : (nPartNew == 5 && nPartCombine >= 5 && nPartCombine <= 256));
      constexpr int maxDeviceCnt = 256;
      constexpr int maxDeviceNCell = 8;

      amrex::ParallelFor(3, [=] AMREX_GPU_DEVICE(int i)
                                noexcept { mergeMetaPtr[i] = 0; });

      amrex::ParallelFor(totalBins, [=] AMREX_GPU_DEVICE(int gb) noexcept {
        const int cnt = cntAll[gb];
        if (cnt <= 0) {
          selCntAll[gb] = 0;
          overflowCntAll[gb] = 0;
          flagAll[gb] = 0;
          return;
        }
        int nGoal = nPartGoalLev;
        if (useTargetPPC) {
          const int bi = fleks_resample_detail::find_resample_box(
              boxMetaPtr, nBoxes, gb, true);
          const ResampleBoxGpuMeta meta = boxMetaPtr[bi];
          const int lb = gb - meta.binOff;
          const int ci = meta.lo.x + (lb % meta.len.x);
          const int cj = meta.lo.y + ((lb / meta.len.x) % meta.len.y);
#if (AMREX_SPACEDIM > 2)
          const int ck = meta.lo.z + (lb / (meta.len.x * meta.len.y));
          nGoal = static_cast<int>(tppcArrs[bi](ci, cj, ck) * limit);
#else
          nGoal = static_cast<int>(tppcArrs[bi](ci, cj, 0) * limit);
#endif
        }
        if (cnt <= nGoal) {
          selCntAll[gb] = 0;
          overflowCntAll[gb] = 0;
          flagAll[gb] = 0;
          return;
        }
        const Real r0Loc = isFastMerge ? Real(2.0) : Real(1.0);
        const int nCellLoc = static_cast<int>(
            r0Loc * ceil((isFastMerge ? Real(0.5) : Real(0.8)) *
                         pow(static_cast<Real>(cnt), Real(1.0 / 3.0))));
        if (nCellLoc < 3) {
          selCntAll[gb] = 0;
          overflowCntAll[gb] = 0;
          flagAll[gb] = 0;
          return;
        }
        if (canUseDeviceMode && cnt <= maxDeviceCnt &&
            nCellLoc <= maxDeviceNCell) {
          selCntAll[gb] = cnt;
          overflowCntAll[gb] = 0;
          flagAll[gb] = 1;
          amrex::Gpu::Atomic::Max(&mergeMetaPtr[0], cnt);
          amrex::Gpu::Atomic::Max(&mergeMetaPtr[2], nCellLoc);
        } else {
          selCntAll[gb] = 0;
          overflowCntAll[gb] = cnt;
          flagAll[gb] = 0;
          amrex::Gpu::Atomic::AddNoRet(&mergeMetaPtr[1], 1);
        }
      });

      amrex::Gpu::copyAsync(amrex::Gpu::deviceToHost, sc.dMergeMeta.begin(),
                            sc.dMergeMeta.end(), sc.hMergeMeta.begin());
      const int totalSel = amrex::Scan::ExclusiveSum(
          totalBins, sc.selCount.data(), sc.selOff.data());
      const int maxSelCnt = sc.hMergeMeta[0];
      const int overflowCells = sc.hMergeMeta[1];
      const int maxNCell = sc.hMergeMeta[2];

      if (totalSel > 0) {
        const IntVect domSz = Geom(iLev).Domain().size();
        const int nxcg = domSz[ix_];
        const int nycg = domSz[iy_];
        const int nzcg = (nDim > 2) ? domSz[iz_] : 1;
        const int iCycle = tc->get_cycle();
        const long prod777 = static_cast<long>(product(IntVect(777)));
        if (isFastMerge) {
          fleks_resample_detail::apply_merge_level_gpu<true>(
              batch, invDx, iup_, ivp_, iwp_, iqp_, speciesID, iLev, iCycle,
              nxcg, nycg, nzcg, prod777, nPartCombine, nPartNew, nMergeTry,
              mergeThresholdDistance, velBinBufferSize, mergeRatioMax,
              mergePartRatioMax, mergeLight, totalSel, maxSelCnt, maxNCell);
        } else {
          fleks_resample_detail::apply_merge_level_gpu<false>(
              batch, invDx, iup_, ivp_, iwp_, iqp_, speciesID, iLev, iCycle,
              nxcg, nycg, nzcg, prod777, nPartCombine, nPartNew, nMergeTry,
              mergeThresholdDistance, velBinBufferSize, mergeRatioMax,
              mergePartRatioMax, mergeLight, totalSel, maxSelCnt, maxNCell);
        }
      }

      if (overflowCells > 0) {
        sc.selCount.swap(sc.addCount);
        if (!fleks_resample_detail::finalize_resample_level_gpu(batch))
          continue;

        HostFabCache tppcCache;
        for (int bi = 0; bi < nBoxes; ++bi) {
          if (sc.boxCellCnt[bi] <= 0)
            continue;
          const int gridIdx = sc.hBoxMeta[bi].gridIdx;
          const Array4<int const> tppcHost =
              useTargetPPC ? tppcCache.array(*tppcFab, gridIdx)
                           : Array4<int const>();
          int start = sc.boxSelOff[bi];
          const int cBeg = sc.boxCellOff[bi];
          const int cEnd = cBeg + sc.boxCellCnt[bi];
          for (int ci = cBeg; ci < cEnd; ++ci) {
            processCell(sc.cells[ci], sc.hostBuf.data() + start, sc.nPart[ci],
                        tppcHost);
            start += sc.nPart[ci];
          }
        }
        sc.hostNewBuf.clear();
        Vector<int> zeroOff(nBoxes, 0);
        Vector<int> zeroCnt(nBoxes, 0);
        fleks_resample_detail::scatter_resample_level_gpu(batch, sc.hostNewBuf,
                                                          zeroOff, zeroCnt);
      }
    }
  }
}

// Since Particles is a template, it is necessary to explicitly instantiate
// with template arguments for the supported particle container layouts.

#define INSTANTIATE_PARTICLES_RESAMPLE(T)                                      \
  template void T::limit_weight(Real, bool, bool);                             \
  template void T::split(Real, bool, bool);                                    \
  template void T::merge(Real, bool);                                          \
  template void T::split_particles_by_velocity(                                \
      Vector<T::ParticleType*>&, Vector<T::ParticleType>&, RandNum*, bool,     \
      Vector<T::ParticleType*>*);                                              \
  template bool T::split_by_seperate_velocity(                                 \
      T::ParticleType&, T::ParticleType&, T::ParticleType&, T::ParticleType&,  \
      RandNum*, bool);                                                         \
  template bool T::merge_particles_accurate(int, T::ParticleType*,             \
                                            Vector<int>&, Vector<int>&, int,   \
                                            int, Vector<Real>&, Real);         \
  template bool T::merge_particles_fast(int, T::ParticleType*, Vector<int>&,   \
                                        Vector<int>&, int, int, Vector<Real>&, \
                                        long);

INSTANTIATE_PARTICLES_RESAMPLE(PicParticles)
#undef INSTANTIATE_PARTICLES_RESAMPLE
