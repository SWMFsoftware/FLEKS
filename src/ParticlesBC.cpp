#include <cstdlib>
#include <optional>

#include <AMReX_ParReduce.H>

#include "DiscontinuityBC.h"
#include "GpuBackend.h"
#include "InitialCondition.h"
#include "Morton.h"
#include "Particles.h"
#include "SWMFInterface.h"
#include "Timer.h"
#include "Utility.h"

using namespace amrex;

//==========================================================
template <int NStructReal, int NStructInt>
void Particles<NStructReal, NStructInt>::outflow_bc(const MFIter& mfi,
                                                    const IntVect ijkGst,
                                                    const IntVect ijkPhy) {
  const int iLev = 0;

  ParticleTileType& pGst = get_particle_tile(iLev, mfi, ijkGst);

  ParticleTileType& pPhy = get_particle_tile(iLev, mfi, ijkPhy);

  AoS& phyParts = pPhy.GetArrayOfStructs();

  RealVect dxshift;
  for (int i = 0; i < nDim; ++i) {
    dxshift[i] = Geom(iLev).CellSize(i) * (ijkGst[i] - ijkPhy[i]);
  }

  Vector<ParticleType> pList;
  for (const auto& p : phyParts) {
    IntVect iv = Index(p, iLev);
    // Q: Why do we need to check if the physical domain contains the particle?
    // A: Even if tiling with tile_size=1 is used, it seems the ghost cells
    // still share the the same tile with a physical cell. Therefore, we need to
    // make sure a particle in a "physical tile" is actually inside the physical
    // domain.
    if (mfi.validbox().contains(IntVect(iv))) {
      ParticleType pNew = p;
      set_ids(pNew);
      for (int i = 0; i < nDim; ++i) {
        pNew.pos(i) = p.pos(i) + dxshift[i];
      }

      pList.push_back(pNew);
    }
  }

  // Q: Why do not push the new particles into pGst inside previous loop?
  // A: Sometimes, if not always, pPhy and pGst share the same tile. Previous
  // for-loop loops through al particles in pPhy. If we push the new particles
  // into pGst, which is the same as pPhy sometimes, the loop behavior is not
  // well defined.
  for (auto& p : pList) {
    pGst.push_back(p);
  }
}

//==========================================================
static bool particle_bc_no_injection(const ParticleBC::Type type) {
  switch (type) {
    case ParticleBC::inflow:
    case ParticleBC::outflow:
    case ParticleBC::open:
    case ParticleBC::vacuum:
    case ParticleBC::reflect:
    case ParticleBC::absorb:
      return true;
    case ParticleBC::coupled:
    case ParticleBC::periodic:
      return false;
    default:
      return true;
  }
}

namespace {
inline bool box_touches_face_bc(const Box& bx, const Box& domain,
                                const BoxBC<ParticleBC::Type>& bc,
                                ParticleBC::Type targetType) {
  for (int iDim = 0; iDim < nDim; ++iDim) {
    if (bc.lo[iDim] == targetType && bx.smallEnd(iDim) == domain.smallEnd(iDim))
      return true;
    if (bc.hi[iDim] == targetType && bx.bigEnd(iDim) == domain.bigEnd(iDim))
      return true;
  }
  return false;
}

template <class TileT, class ParticleT>
inline void flush_pinned_particles(TileT& tile,
                                   amrex::Gpu::PinnedVector<ParticleT>& buf) {
  if (buf.empty())
    return;
  const std::size_t oldN = tile.numParticles();
  tile.resize(oldN + buf.size());
  amrex::Gpu::copyAsync(amrex::Gpu::hostToDevice, buf.begin(), buf.end(),
                        tile.GetArrayOfStructs().begin() + oldN);
  amrex::Gpu::streamSynchronize();
  buf.clear();
}
} // namespace

//==========================================================

template <int NStructReal, int NStructInt>
void Particles<NStructReal, NStructInt>::inject_particles_at_boundary() {
  timing_func("Pts::inject_particles_at_boundary");

  // Only inject nGstInject layers.
  const int nGstInject = 1;

  // Only launch particles to the base grid boundary cells. The particle moments
  // of the domain edge nodes can be corrected by calling
  // interp_from_coarse_to_fine_for_domain_edge() in order from coarest level to
  // finest level.
  int iLev = 0;
  if (Geom(iLev).isAllPeriodic() &&
      this->ParticleBoxArray(iLev).numPts() == Geom(iLev).Domain().numPts())
    return;

  // Pass 1: collect boundary cells needing injection before constructing any
  // HostStaging guards, avoiding nested MFIter assertions on GPU and skipping
  // host staging entirely when no box has active ghost cells.
  Vector<Vector<IntVect> > boxActiveCells;
  bool anyActive = false;

  for (MFIter mfi = MakeMFIter(iLev, false); mfi.isValid(); ++mfi) {
    HostFabCache statusCache;
    const auto status = statusCache.array(cell_status(iLev), mfi);
    const Box& bx = mfi.validbox();
    const IntVect bxLo = bx.smallEnd();
    const IntVect bxHi = bx.bigEnd();

    Box bxGst = bx;
    for (int iDim = 0; iDim < fi->get_fluid_dimension(); iDim++) {
      bxGst.grow(iDim, nGstInject);
    }

    const auto lo = lbound(bxGst);
    const auto hi = ubound(bxGst);
    Vector<IntVect> activeCells;
    for (int k = lo.z; k <= hi.z; ++k)
      for (int j = lo.y; j <= hi.y; ++j)
        for (int i = lo.x; i <= hi.x; ++i) {
          IntVect ijk = { AMREX_D_DECL(i, j, k) };
          IntVect ijksrc;
          if (!do_inject_particles_for_this_cell(bx, status, ijk, ijksrc))
            continue;
          // A ghost cell can lie beyond more than one face (a corner); it is
          // skipped when ANY of those faces must not carry a ghost-cell
          // population -- see particle_bc_no_injection() above.
          bool skip = false;
          for (int d = 0; d < nDim && !skip; ++d) {
            if (ijk[d] < bxLo[d])
              skip = particle_bc_no_injection(
                  static_cast<ParticleBC::Type>(bc.face(d, 0)));
            else if (ijk[d] > bxHi[d])
              skip = particle_bc_no_injection(
                  static_cast<ParticleBC::Type>(bc.face(d, 1)));
          }
          if (!skip)
            activeCells.push_back(ijk);
        }

    if (!activeCells.empty())
      anyActive = true;
    boxActiveCells.push_back(std::move(activeCells));
  }

  if (!anyActive)
    return;

  // Stage host-read MultiFabs outside any active MFIter.
  std::optional<HostStaging<FArrayBox> > nodeFluidHost;
  if (fi && fi->has_node_fluid(iLev))
    nodeFluidHost.emplace(fi->get_node_fluid(iLev), false);

  std::optional<HostStaging<IArrayBox> > targetPPCHost;
  if (isTargetPPCDefined && !isFake2D && !target_PPC(iLev).empty())
    targetPPCHost.emplace(const_cast<amrex::iMultiFab&>(target_PPC(iLev)),
                          false);

  // Seed ghost cell from prescribed #INFLOW state if defined, else fall
  // back to the fluid interface.
  Vel inflowVel;
  if (fi->get_inflow_defined()) {
    const auto* iv = fi->get_inflow_vel(speciesID);
    if (iv) {
      inflowVel.tag = speciesID; // enable the userState override path
      inflowVel.nDens = iv->nDens;
      inflowVel.vth = iv->vth;
      inflowVel.vx = iv->ux;
      inflowVel.vy = iv->uy;
      inflowVel.vz = iv->uz;
    }
  }

  // Pass 2: generate and upload particles for boxes with active ghost cells.
  int iBox = 0;
  for (MFIter mfi = MakeMFIter(iLev, false); mfi.isValid(); ++mfi, ++iBox) {
    const auto& activeCells = boxActiveCells[iBox];
    const int nActive = static_cast<int>(activeCells.size());
    if (nActive == 0)
      continue;

    Vector<Vector<ParticleType> > cellParticles(nActive);
    parallel_for_host_items(
        nActive,
        [&](int idx) {
          add_particles_cell(iLev, mfi, activeCells[idx], fi, true, IntVect(),
                             inflowVel, -1, 1.0, &cellParticles[idx]);
        },
        true);

    if constexpr (fleksUseGpu) {
      amrex::Gpu::PinnedVector<ParticleType> boxBuf;
      std::size_t totalNew = 0;
      for (int idx = 0; idx < nActive; ++idx)
        totalNew += cellParticles[idx].size();
      if (totalNew > 0) {
        boxBuf.reserve(totalNew);
        for (int idx = 0; idx < nActive; ++idx) {
          for (auto& p : cellParticles[idx]) {
            set_ids(p);
            boxBuf.push_back(p);
          }
        }
        auto& tile = get_particle_tile(iLev, mfi);
        const std::size_t oldN = tile.numParticles();
        tile.resize(oldN + totalNew);
        amrex::Gpu::copyAsync(amrex::Gpu::hostToDevice, boxBuf.begin(),
                              boxBuf.end(),
                              tile.GetArrayOfStructs().begin() + oldN);
        amrex::Gpu::streamSynchronize();
      }
      continue;
    }

    for (int idx = 0; idx < nActive; ++idx) {
      if (cellParticles[idx].empty())
        continue;
      auto& tile = get_particle_tile(iLev, mfi, activeCells[idx]);
      for (auto& p : cellParticles[idx]) {
        set_ids(p);
        tile.push_back(p);
      }
    }
  }
}

//==========================================================

namespace {
constexpr Real injPI = 3.14159265358979323846264338328;
constexpr Real sqpi = 1.77245385090551602729816748334;

// Draw a standard normal variate from two uniforms (Box-Muller).
// Sequence the two draws explicitly so argument evaluation order does not
// differ across compilers (Clang left-to-right vs GCC right-to-left).
inline Real inj_gaussian(RandNum& rng) {
  const Real r1 = rng();
  const Real r2 = rng();
  const Real rr = std::sqrt(-2.0 * std::log(std::max(r1, 1e-300)));
  return rr * std::cos(2.0 * injPI * r2);
}

// Mean inward flux of a drifting Maxwellian through a boundary face, in
// units of n * vtherm (vtherm = sqrt(2) * sigma, sigma = 1-D thermal std):
//   g(vd) = [ exp(-vd^2)/sqrt(pi) + vd * erfc(-vd) ] / 2
// with vd = (inward drift speed) / vtherm. Using erfc(-vd) == 1 + erf(vd)
// avoids catastrophic cancellation for negative outward drift (vd < 0).
inline Real inj_mean_inward_flux(Real vd) {
  return 0.5 * (std::exp(-vd * vd) / sqpi + vd * std::erfc(-vd));
}

// Fast speed sampler for the flux-weighted half-space Maxwellian
//   f(w) \propto w * exp(-(w - vd)^2), w >= 0.
// Precomputes face-level constants and a 64-point LUT once per face to
// eliminate costly 60-step bisections per particle, converging in 2-3
// Newton-Raphson steps.
struct InflowSpeedSampler {
  Real vd{ 0.0 };
  Real e0{ 1.0 };
  Real erfc_mvd{ 1.0 };
  Real twoZ{ 1.0 };
  Real wHi{ 8.0 };

  static constexpr int LUT_SIZE = 64;
  Real lut[LUT_SIZE + 1];

  void init(Real vd_in) {
    vd = vd_in;
    e0 = std::exp(-vd * vd);
    erfc_mvd = std::erfc(-vd);
    twoZ = e0 + vd * sqpi * erfc_mvd;
    wHi = std::max(vd, 0.0) + 8.0;

    lut[0] = 0.0;
    Real wLo = 0.0;
    for (int k = 1; k < LUT_SIZE; ++k) {
      const Real rTarget = static_cast<Real>(k) / LUT_SIZE;
      const Real target = 0.5 * rTarget * twoZ;
      Real lo = wLo;
      Real hi = wHi;
      for (int it = 0; it < 30; ++it) {
        Real mid = 0.5 * (lo + hi);
        Real Fmid = 0.5 * ((e0 - std::exp(-(mid - vd) * (mid - vd))) +
                           vd * sqpi * (erfc_mvd - std::erfc(mid - vd)));
        if (Fmid < target)
          lo = mid;
        else
          hi = mid;
      }
      lut[k] = 0.5 * (lo + hi);
      wLo = lut[k];
    }
    lut[LUT_SIZE] = wHi;
  }

  inline Real draw(Real r) const {
    const Real target = 0.5 * r * twoZ;
    const Real rIdx = r * LUT_SIZE;
    const int idx = std::min(std::max(static_cast<int>(rIdx), 0), LUT_SIZE - 1);
    const Real frac = rIdx - idx;
    // The root lies in [lut[idx], lut[idx+1]] (F is monotone). Newton,
    // safeguarded by bisection inside that bracket: in the last bin, which
    // reaches up to wHi, an unguarded step from the far end (where dF ~
    // exp(-wHi^2)) stays there and over-samples the tail.
    Real lo = lut[idx], hi = lut[idx + 1];
    Real w = (idx == LUT_SIZE - 1) ? lo : lo + frac * (hi - lo);
    for (int it = 0; it < 40; ++it) {
      const Real diff = w - vd;
      const Real exp_term = std::exp(-diff * diff);
      const Real Fw =
          0.5 * ((e0 - exp_term) + vd * sqpi * (erfc_mvd - std::erfc(diff)));
      if (Fw < target)
        lo = w;
      else
        hi = w;
      const Real dF = w * exp_term;
      Real wNew = (dF > 0) ? w - (Fw - target) / dF : 0.5 * (lo + hi);
      if (!(wNew > lo && wNew < hi))
        wNew = 0.5 * (lo + hi);
      if (std::abs(wNew - w) < 1e-13 * (1.0 + w))
        return wNew;
      w = wNew;
    }
    return w;
  }
};

// Flux-weighted speed samplers by drift quantized to 0.05 vtherm; the
// rate uses the exact drift. The sampler depends on vd only, so the cache
// is shared by all species.
inline const InflowSpeedSampler& get_inflow_speed_sampler(Real vd) {
  static std::map<int, InflowSpeedSampler> samplers;
  const int key = static_cast<int>(std::lround(vd * 20));
  auto it = samplers.find(key);
  if (it == samplers.end()) {
    InflowSpeedSampler smp;
    smp.init(key / 20.0);
    it = samplers.emplace(key, smp).first;
  }
  return it->second;
}

inline IntVect boundary_face_cell(const int iDim, const int domEdge,
                                  const int t1, const int c1, const int t2,
                                  const int c2) {
  IntVect ijk;
  ijk[iDim] = domEdge;
  ijk[t1] = c1;
  if (nDim > 2)
    ijk[t2] = c2;
  return ijk;
}

inline int cell_target_ppc(const bool useTargetPPC,
                           const Array4<int const>& tppcArr, const IntVect& ijk,
                           const int fallbackNppc) {
  return useTargetPPC ? std::max(1, tppcArr(ijk)) : fallbackNppc;
}

} // namespace

//==========================================================
template <int NStructReal, int NStructInt>
void Particles<NStructReal, NStructInt>::inject_flux_at_inflow_faces(Real dt) {
  timing_func("Pts::inject_flux_at_inflow_faces");

  if (dt <= 0)
    return;

  // Any inflow face for this species?
  bool hasInflow = false;
  for (int iDim = 0; iDim < nDim && !hasInflow; ++iDim)
    hasInflow = (bc.lo[iDim] == ParticleBC::inflow) ||
                (bc.hi[iDim] == ParticleBC::inflow);
  if (!hasInflow)
    return;

  const int iLev = 0;
  const int iCycle = tc ? tc->get_cycle() : 0;
  const bool useTargetPPC =
      isTargetPPCDefined && !isFake2D && !target_PPC(iLev).empty();

  // Spatio-temporal planar discontinuity injection (#DISCONTINUITY):
  // Evaluates local density, bulk velocity, and thermal velocity cell-by-cell
  // along each inflow face at the step midpoint time and injects from the
  // half-space drifting Maxwellian.
  if (discontinuityBC != nullptr && discontinuityBC->active) {
    const int nppc = product(nPartPerCell);
    const auto& geom = Geom(iLev);
    const Box& domain = geom.Domain();
    const Real* probLo = geom.ProbLo();
    const Real* probHi = geom.ProbHi();
    const Real* cellSize = geom.CellSize();
    const Real vol = dx[iLev].product();
    const Real m = get_mass();
    const Real tNow = tc ? tc->get_time() : 0.0;
    const Real tMid = std::max(0.0, tNow - 0.5 * dt);

    for (MFIter mfi = MakeMFIter(iLev, false); mfi.isValid(); ++mfi) {
      const Box& bx = mfi.validbox();
      if (!box_touches_face_bc(bx, domain, bc, ParticleBC::inflow))
        continue;
      ParticleTileType& particles = get_particle_tile(iLev, mfi);
      HostFabCache faceCache;
      const Array4<int const> tppcArr =
          useTargetPPC ? faceCache.array(target_PPC(iLev), mfi)
                       : Array4<int const>{};
      amrex::Gpu::PinnedVector<ParticleType> boxBuf;

      for (int iDim = 0; iDim < nDim; ++iDim) {
        const int t1 = (iDim + 1) % nDim;
        const int t2 = (nDim > 2) ? (iDim + 2) % nDim : 0;
        const int trans1 = (iDim + 1) % 3;
        const int trans2 = (iDim + 2) % 3;

        for (int side = 0; side < 2; ++side) {
          const bool isHi = (side == 1);
          const int faceBc = isHi ? bc.hi[iDim] : bc.lo[iDim];
          if (faceBc != ParticleBC::inflow)
            continue;

          const int domEdge =
              isHi ? domain.bigEnd(iDim) : domain.smallEnd(iDim);
          const int tileEdge = isHi ? bx.bigEnd(iDim) : bx.smallEnd(iDim);
          if (tileEdge != domEdge)
            continue;

          const Real dxn = cellSize[iDim];
          const Real inward = isHi ? -1.0 : 1.0;
          const Real xFace = isHi ? probHi[iDim] : probLo[iDim];

          const int lo1 = bx.smallEnd(t1), hi1 = bx.bigEnd(t1);
          const int lo2 = (nDim > 2) ? bx.smallEnd(t2) : 0;
          const int hi2 = (nDim > 2) ? bx.bigEnd(t2) : 0;

          for (int c2 = lo2; c2 <= hi2; ++c2) {
            const Real base2 =
                (nDim > 2)
                    ? probLo[t2] + (c2 - domain.smallEnd(t2)) * cellSize[t2]
                    : 0.0;
            for (int c1 = lo1; c1 <= hi1; ++c1) {
              const Real base1 =
                  probLo[t1] + (c1 - domain.smallEnd(t1)) * cellSize[t1];

              Real facePos[3] = { 0.0, 0.0, 0.0 };
              facePos[iDim] = xFace;
              facePos[t1] = base1 + 0.5 * cellSize[t1];
              if (nDim > 2)
                facePos[t2] = base2 + 0.5 * cellSize[t2];

              Real nLocal = 0.0;
              Real uLocal[3] = { 0.0, 0.0, 0.0 };
              Real sigmaLocal = 0.0;
              discontinuityBC->eval_species(speciesID, facePos, tMid, nLocal,
                                            uLocal, sigmaLocal);
              if (nLocal <= 0.0)
                continue;

              const Real uInNorm = uLocal[iDim] * inward;
              const Real vtherm = std::sqrt(2.0) * sigmaLocal;
              Real vd = 0.0;
              Real vFlux = 0.0;
              if (sigmaLocal > 0.0) {
                vd = uInNorm / vtherm;
                vFlux = vtherm * inj_mean_inward_flux(vd);
              } else {
                vFlux = std::max(0.0, uInNorm);
              }

              const IntVect faceCell =
                  boundary_face_cell(iDim, domEdge, t1, c1, t2, c2);
              const int cellNppc =
                  cell_target_ppc(useTargetPPC, tppcArr, faceCell, nppc);
              const Real expected = cellNppc * vFlux * dt / dxn;
              if (expected <= 0.0)
                continue;

              RandNum posRng, velRng;
              const long tag = 0x1F00L + iDim * 2 + side;
              posRng.set_seed(RandNumHD::mix_seed(
                  /*speciesID=*/-3, iLev, iCycle, faceCell[ix_], faceCell[iy_],
                  nDim > 2 ? faceCell[iz_] : 0, tag));
              velRng.set_seed(RandNumHD::mix_seed(
                  speciesID, iLev, iCycle, faceCell[ix_], faceCell[iy_],
                  nDim > 2 ? faceCell[iz_] : 0, tag));

              const int64_t cellKey =
                  (static_cast<int64_t>(1) << 62) |
                  (static_cast<int64_t>(iDim * 2 + side) << 48) |
                  (static_cast<int64_t>(c1 - domain.smallEnd(t1)) << 24) |
                  static_cast<int64_t>(nDim > 2 ? (c2 - domain.smallEnd(t2))
                                                : 0);
              auto [itAcc, inserted] =
                  injectFluxAcc.try_emplace(cellKey, posRng());
              Real& acc = itAcc->second;
              acc += expected;
              const int nInject = static_cast<int>(acc);
              if (nInject <= 0)
                continue;
              acc -= nInject;

              const Real qCell = qomSign * vol * nLocal / cellNppc;

              for (int ip = 0; ip < nInject; ++ip) {
                Real wIn = 0.0;
                Real vel[3] = { 0.0, 0.0, 0.0 };
                if (sigmaLocal > 0.0) {
                  const auto& smp = get_inflow_speed_sampler(vd);
                  wIn = vtherm * smp.draw(velRng());
                  vel[trans1] =
                      uLocal[trans1] + sigmaLocal * inj_gaussian(velRng);
                  vel[trans2] =
                      uLocal[trans2] + sigmaLocal * inj_gaussian(velRng);
                } else {
                  wIn = std::max(0.0, uInNorm);
                  vel[trans1] = uLocal[trans1];
                  vel[trans2] = uLocal[trans2];
                }
                vel[iDim] = inward * wIn;

                const Real pDist =
                    (wIn > 0.0) ? std::min(1.0e-3 * dxn + wIn * dt * posRng(),
                                           0.999 * dxn)
                                : 1.0e-3 * dxn;

                RealVect pos;
                pos[iDim] = xFace + inward * pDist;
                pos[t1] = base1 + posRng() * cellSize[t1];
                if (nDim > 2)
                  pos[t2] = base2 + posRng() * cellSize[t2];

                auto pt = make_particle();
                set_ids(pt);
                for (int d = 0; d < nDim; ++d)
                  pt.pos(d) = pos[d];
                pt.rdata(iup_) = vel[ix_];
                pt.rdata(ivp_) = vel[iy_];
                pt.rdata(iwp_) = vel[iz_];
                pt.rdata(iqp_) = qCell;
                if constexpr (fleksUseGpu) {
                  boxBuf.push_back(pt);
                } else {
                  particles.push_back(pt);
                }
                faceInMass[2 * iDim + side] += qomSign * qCell * m;
              }
            }
          }
        }
      }
      if constexpr (fleksUseGpu) {
        flush_pinned_particles(particles, boxBuf);
      }
    }
    return;
  }

  // Prescribed upstream state (#INFLOW, code units).  vth is the 1-D
  // thermal std sigma = sqrt(kT/m); the Maxwellian is written with
  // vtherm = sqrt(2)*sigma.
  const auto* inv =
      fi->get_inflow_defined() ? fi->get_inflow_vel(speciesID) : nullptr;
  if (inv == nullptr || inv->nDens <= 0)
    return;

  const Real nDens = inv->nDens;
  const Real sigma = inv->vth;
  const Real vtherm = std::sqrt(2.0) * sigma;
  const Real uIn[3] = { inv->ux, inv->uy, inv->uz };
  const bool isHybrid = (fi != nullptr && fi->get_useHybridPIC());
  const Real tWave = tc ? std::max(0.0, tc->get_time() - 0.5 * dt) : 0.0;

  const int nppc = product(nPartPerCell);

  // Inject on every level, into the face cells that are not covered by a
  // finer level, with the weight of that level. Particles of the base level
  // injected into a refined cell would be 8 times heavier than its
  // population: limit_weight() then splits them along the velocity, which
  // is normal to the face, and moves half of the mass to the far side of
  // the cell.
  for (int lev = 0; lev < n_lev(); ++lev) {
    const bool useTargetPPCLev =
        isTargetPPCDefined && !isFake2D && !target_PPC(lev).empty();
    // Macroparticle weight identical to the interior cell particles
    // (add_particles_cell convention): qp = qomSign * n * V / nppc.
    const Real q = qomSign * dx[lev].product() * nDens / nppc;
    const auto& geom = Geom(lev);
    const Box& domain = geom.Domain();
    const Real* probLo = geom.ProbLo();
    const Real* probHi = geom.ProbHi();
    const Real* cellSize = geom.CellSize();
    const Real vol = dx[lev].product();

    for (MFIter mfi = MakeMFIter(lev, false); mfi.isValid(); ++mfi) {
      const Box& bx = mfi.validbox();
      if (!box_touches_face_bc(bx, domain, bc, ParticleBC::inflow))
        continue;
      ParticleTileType& particles = get_particle_tile(lev, mfi);
      HostFabCache faceCache;
      const Array4<int const> tppcArr =
          useTargetPPCLev ? faceCache.array(target_PPC(lev), mfi)
                          : Array4<int const>{};
      const Array4<int const> status = faceCache.array(cell_status(lev), mfi);
      amrex::Gpu::PinnedVector<ParticleType> boxBuf;

      for (int iDim = 0; iDim < nDim; ++iDim) {
        const int t1 = (iDim + 1) % nDim; // first transverse grid direction
        const int t2 = (nDim > 2) ? (iDim + 2) % nDim
                                  : 0; // second transverse grid direction
        const int trans1 =
            (iDim + 1) % 3; // first transverse velocity direction
        const int trans2 =
            (iDim + 2) % 3; // second transverse velocity direction

        for (int side = 0; side < 2; ++side) {
          const bool isHi = (side == 1);
          const int faceBc = isHi ? bc.hi[iDim] : bc.lo[iDim];
          if (faceBc != ParticleBC::inflow)
            continue;

          // This tile must touch the global domain edge on this face.
          const int domEdge =
              isHi ? domain.bigEnd(iDim) : domain.smallEnd(iDim);
          const int tileEdge = isHi ? bx.bigEnd(iDim) : bx.smallEnd(iDim);
          if (tileEdge != domEdge)
            continue;

          const Real dxn = cellSize[iDim];
          // Inward-pointing direction in the outward-normal coordinate:
          // hi face -> -1 (inward is -d), lo face -> +1.
          const Real inward = isHi ? -1.0 : 1.0;

          // Inward drift speed = bulk velocity dotted with the inward unit
          // normal (uOut * inward; > 0 when plasma flows into the domain).
          const Real uOut = uIn[iDim];
          const Real uInNorm = uOut * inward;

          // Mean influx per boundary-transverse cell per step, in
          // macroparticles:
          // - Hybrid-PIC has only ions and uses the exact kinetic half-space
          //   drifting-Maxwellian flux vtherm * g(vd), matching #DISCONTINUITY
          //   and 'open' faces.
          // - Full-PIC uses the convective bulk flux
          //   nppc * (uOut * inward) * dt / dx
          //   to prevent light-electron charge imbalance across the face.
          Real fluxRate = 0.0;
          if (isHybrid) {
            const Real vFlux =
                (sigma > 0.0)
                    ? (vtherm * inj_mean_inward_flux(uInNorm / vtherm))
                    : std::max(0.0, uInNorm);
            fluxRate = nppc * vFlux * dt / dxn;
          } else {
            fluxRate = nppc * uInNorm * dt / dxn;
          }
          if (fluxRate <= 0.0)
            continue;

          // Transverse cell range for this tile's face
          const int lo1 = bx.smallEnd(t1), hi1 = bx.bigEnd(t1);
          const int lo2 = (nDim > 2) ? bx.smallEnd(t2) : 0;
          const int hi2 = (nDim > 2) ? bx.bigEnd(t2) : 0;
          const Real xFace = isHi ? probHi[iDim] : probLo[iDim];
          const bool hasWaveKick = static_cast<bool>(waveVelocityKick) &&
                                   isWaveFace[2 * iDim + side];
          const int faceBit = 1 << (2 * iDim + side);

          auto inject_one_particle = [&](const Real facePos[3], Real particleQ,
                                         RandNum& posRng, RandNum& velRng) {
            Real uLocal[3] = { uIn[0], uIn[1], uIn[2] };
            if (hasWaveKick) {
              Real dvx = 0.0, dvy = 0.0, dvz = 0.0;
              waveVelocityKick(facePos, tWave, dvx, dvy, dvz, faceBit,
                               speciesID, charge);
              uLocal[0] += dvx;
              uLocal[1] += dvy;
              uLocal[2] += dvz;
            }

            Real wIn = uLocal[iDim] * inward;
            Real vel[3] = { 0.0, 0.0, 0.0 };
            if (isHybrid) {
              if (sigma > 0.0) {
                const Real vdLocal = (uLocal[iDim] * inward) / vtherm;
                wIn = vtherm * get_inflow_speed_sampler(vdLocal).draw(velRng());
                vel[trans1] = uLocal[trans1] + sigma * inj_gaussian(velRng);
                vel[trans2] = uLocal[trans2] + sigma * inj_gaussian(velRng);
              } else {
                wIn = std::max(0.0, wIn);
                vel[trans1] = uLocal[trans1];
                vel[trans2] = uLocal[trans2];
              }
            } else {
              if (sigma > 0.0) {
                const Real r1 = velRng();
                const Real r2 = velRng();
                const Real R1 =
                    std::sqrt(-2.0 * std::log(std::max(r1, 1e-300)));
                const Real phi1 = 2.0 * injPI * r2;

                const Real r3 = velRng();
                const Real r4 = velRng();
                const Real R2 =
                    std::sqrt(-2.0 * std::log(std::max(r3, 1e-300)));
                const Real phi2 = 2.0 * injPI * r4;

                // Inward normal velocity with thermal spread
                wIn += sigma * (R1 * std::cos(phi1));
                // Inward-directed speed into the domain (reflected if moving
                // outward)
                wIn = std::abs(wIn);

                vel[trans1] = uLocal[trans1] + sigma * (R1 * std::sin(phi1));
                vel[trans2] = uLocal[trans2] + sigma * (R2 * std::cos(phi2));
              } else {
                vel[trans1] = uLocal[trans1];
                vel[trans2] = uLocal[trans2];
              }
            }
            vel[iDim] = inward * wIn;

            // Fractional ingress advancement: particles crossed the face at
            // random times t' in [0, dt], so at dt they have penetrated
            // distance wIn * dt * posRng(). Bound strictly inside the cell.
            const Real pDist =
                (wIn > 0)
                    ? std::min(1.0e-3 * dxn + wIn * dt * posRng(), 0.999 * dxn)
                    : 1.0e-3 * dxn;

            // Position: on the boundary face, nudged into the cell according to
            // sub-step ingress distance; uniform in the transverse directions.
            RealVect pos;
            for (int d = 0; d < nDim; ++d)
              pos[d] = facePos[d];
            pos[iDim] = xFace + inward * pDist;

            auto p = make_particle();
            set_ids(p);
            for (int d = 0; d < nDim; ++d)
              p.pos(d) = pos[d];
            p.rdata(iup_) = vel[ix_];
            p.rdata(ivp_) = vel[iy_];
            p.rdata(iwp_) = vel[iz_];
            p.rdata(iqp_) = particleQ;

            if constexpr (fleksUseGpu) {
              boxBuf.push_back(p);
            } else {
              particles.push_back(p);
            }
            faceInMass[2 * iDim + side] += qomSign * particleQ * get_mass();
          };

          // Face cells covered by a finer level are left to that level.
          auto is_covered = [&](int c1, int c2) {
            return bit::is_refined(
                status(boundary_face_cell(iDim, domEdge, t1, c1, t2, c2)));
          };
          int nOpenCells = 0;
          for (int c2 = lo2; c2 <= hi2; ++c2)
            for (int c1 = lo1; c1 <= hi1; ++c1)
              if (!is_covered(c1, c2))
                nOpenCells++;
          if (nOpenCells == 0)
            continue;
          const bool hasCovered =
              nOpenCells < (hi1 - lo1 + 1) * (hi2 - lo2 + 1);

          bool hasCustomTargetPPC = false;
          if (useTargetPPCLev) {
            for (int c2 = lo2; c2 <= hi2 && !hasCustomTargetPPC; ++c2) {
              for (int c1 = lo1; c1 <= hi1; ++c1) {
                if (tppcArr(boundary_face_cell(iDim, domEdge, t1, c1, t2,
                                               c2)) != nppc) {
                  hasCustomTargetPPC = true;
                  break;
                }
              }
            }
          }

          if (hasCustomTargetPPC) {
            for (int c2 = lo2; c2 <= hi2; ++c2) {
              const Real cellBase2 =
                  (nDim > 2)
                      ? probLo[t2] + (c2 - domain.smallEnd(t2)) * cellSize[t2]
                      : 0.0;
              for (int c1 = lo1; c1 <= hi1; ++c1) {
                if (is_covered(c1, c2))
                  continue;
                const IntVect faceCell =
                    boundary_face_cell(iDim, domEdge, t1, c1, t2, c2);
                const int cellNppc =
                    cell_target_ppc(true, tppcArr, faceCell, nppc);
                const Real expected = fluxRate * (static_cast<Real>(cellNppc) /
                                                  static_cast<Real>(nppc));
                if (expected <= 0.0)
                  continue;

                RandNum posRng, velRng;
                const long tag = 0x2F00L + iDim * 2 + side;
                posRng.set_seed(RandNumHD::mix_seed(
                    /*speciesID=*/-3, lev, iCycle, faceCell[ix_], faceCell[iy_],
                    nDim > 2 ? faceCell[iz_] : 0, tag));
                velRng.set_seed(RandNumHD::mix_seed(
                    speciesID, lev, iCycle, faceCell[ix_], faceCell[iy_],
                    nDim > 2 ? faceCell[iz_] : 0, tag));

                const int64_t cellKey =
                    (static_cast<int64_t>(1) << 61) |
                    (static_cast<int64_t>(lev) << 52) |
                    (static_cast<int64_t>(iDim * 2 + side) << 48) |
                    (static_cast<int64_t>(c1 - domain.smallEnd(t1)) << 24) |
                    static_cast<int64_t>(nDim > 2 ? (c2 - domain.smallEnd(t2))
                                                  : 0);
                auto [itAcc, inserted] =
                    injectFluxAcc.try_emplace(cellKey, posRng());
                Real& acc = itAcc->second;
                acc += expected;
                const int nInject = static_cast<int>(acc);
                if (nInject <= 0) {
                  if (acc < 0)
                    acc = 0;
                  continue;
                }
                acc -= nInject;

                const Real cellBase1 =
                    probLo[t1] + (c1 - domain.smallEnd(t1)) * cellSize[t1];
                const Real qCell = qomSign * vol * nDens / cellNppc;
                for (int np = 0; np < nInject; ++np) {
                  Real facePos[3] = { 0.0, 0.0, 0.0 };
                  facePos[iDim] = xFace;
                  facePos[t1] = cellBase1 + posRng() * cellSize[t1];
                  if (nDim > 2) {
                    facePos[t2] = cellBase2 + posRng() * cellSize[t2];
                  }
                  inject_one_particle(facePos, qCell, posRng, velRng);
                }
              }
            }
            continue;
          }

          const int numCells = nOpenCells;

          // Tile-face accumulator: packs (iLev, iDim, side, tileLocalIndex).
          // Accumulating over the tile face eliminates the artificial coherent
          // "pulsing sheets" and replaces 10^4 map lookups per step with 1
          // scalar.
          const int64_t tileKey =
              ((((int64_t)lev * 3 + iDim) * 2 + side) << 40) |
              (((int64_t)mfi.index()) << 16) |
              (int64_t)(mfi.LocalTileIndex() & 0xFFFF);
          Real& acc = injectFluxAcc[tileKey];
          acc += numCells * fluxRate;
          int nInject = static_cast<int>(acc);
          if (nInject <= 0) {
            if (acc < 0)
              acc = 0;
            continue;
          }
          acc -= nInject;

          const Real span1 = (hi1 - lo1 + 1) * cellSize[t1];
          const Real base1 =
              probLo[t1] + (lo1 - domain.smallEnd(t1)) * cellSize[t1];
          const Real span2 = (nDim > 2) ? (hi2 - lo2 + 1) * cellSize[t2] : 0.0;
          const Real base2 =
              (nDim > 2)
                  ? probLo[t2] + (lo2 - domain.smallEnd(t2)) * cellSize[t2]
                  : 0.0;

          const IntVect tileLo = bx.smallEnd();
          RandNum posRng, velRng;
          const long tag = 0x3F00L + iDim * 2 + side;
          posRng.set_seed(RandNumHD::mix_seed(
              /*speciesID=*/-3, lev, iCycle, tileLo[ix_], tileLo[iy_],
              nDim > 2 ? tileLo[iz_] : 0, tag));
          velRng.set_seed(RandNumHD::mix_seed(speciesID, lev, iCycle,
                                              tileLo[ix_], tileLo[iy_],
                                              nDim > 2 ? tileLo[iz_] : 0, tag));

          for (int np = 0; np < nInject; ++np) {
            // Sample transverse face position first so spatially varying
            // #WAVEBC velocity kicks are evaluated at the particle's entry
            // point.
            Real facePos[3] = { 0.0, 0.0, 0.0 };
            facePos[iDim] = xFace;
            // Uniform over the cells of the tile face that are not covered.
            for (int iTry = 0; iTry < 1000; ++iTry) {
              facePos[t1] = base1 + posRng() * span1;
              if (nDim > 2) {
                facePos[t2] = base2 + posRng() * span2;
              }
              if (!hasCovered)
                break;
              const int c1 =
                  std::min(hi1, lo1 + static_cast<int>((facePos[t1] - base1) /
                                                       cellSize[t1]));
              const int c2 =
                  (nDim > 2)
                      ? std::min(hi2,
                                 lo2 + static_cast<int>((facePos[t2] - base2) /
                                                        cellSize[t2]))
                      : 0;
              if (!is_covered(c1, c2))
                break;
            }
            inject_one_particle(facePos, q, posRng, velRng);
          }
        }
      }
      if constexpr (fleksUseGpu) {
        flush_pinned_particles(particles, boxBuf);
      }
    }
  } // lev
}

//==========================================================
template <int NStructReal, int NStructInt>
void Particles<NStructReal, NStructInt>::inject_flux_at_open_faces(
    Real dt, const MultiFab& nodeMom) {
  timing_func("Pts::inject_flux_at_open_faces");

  if (dt <= 0)
    return;

  bool hasOpen = false;
  for (int iDim = 0; iDim < nDim && !hasOpen; ++iDim)
    hasOpen =
        (bc.lo[iDim] == ParticleBC::open) || (bc.hi[iDim] == ParticleBC::open);
  if (!hasOpen)
    return;

  const int nppc = product(nPartPerCell);
  const Real m = get_mass();
  const int iLev = 0;
  const int iCycle = tc ? tc->get_cycle() : 0;
  const bool useTargetPPC =
      isTargetPPCDefined && !isFake2D && !target_PPC(iLev).empty();
  const auto& geom = Geom(iLev);
  const Box& domain = geom.Domain();
  const Real* probLo = geom.ProbLo();
  const Real* probHi = geom.ProbHi();
  const Real* cellSize = geom.CellSize();
  const Real vol = dx[iLev].product();
  constexpr Real c1over3 = 1. / 3;

  // The same holds across the face: at an edge of the box the transverse
  // nodes lie on the neighbouring face, so they are moved one layer inside
  // too.
  auto interior_node = [&](int d, int iv) {
    if (geom.isPeriodic(d))
      return iv;
    return std::min(std::max(iv, domain.smallEnd(d) + 1), domain.bigEnd(d));
  };

  for (MFIter mfi = MakeMFIter(iLev, false); mfi.isValid(); ++mfi) {
    const Box& bx = mfi.validbox();
    if (!box_touches_face_bc(bx, domain, bc, ParticleBC::open))
      continue;
    ParticleTileType& particles = get_particle_tile(iLev, mfi);
    HostFabCache faceCache;
    const auto mom = faceCache.array(nodeMom, mfi);
    const Array4<int const> tppcArr =
        useTargetPPC ? faceCache.array(target_PPC(iLev), mfi)
                     : Array4<int const>{};
    amrex::Gpu::PinnedVector<ParticleType> boxBuf;

    for (int iDim = 0; iDim < nDim; ++iDim) {
      const int t1 = (iDim + 1) % nDim;
      const int t2 = (nDim > 2) ? (iDim + 2) % nDim : 0;
      const int trans1 = (iDim + 1) % 3;
      const int trans2 = (iDim + 2) % 3;

      for (int side = 0; side < 2; ++side) {
        const bool isHi = (side == 1);
        if ((isHi ? bc.hi[iDim] : bc.lo[iDim]) != ParticleBC::open)
          continue;
        const int domEdge = isHi ? domain.bigEnd(iDim) : domain.smallEnd(iDim);
        if ((isHi ? bx.bigEnd(iDim) : bx.smallEnd(iDim)) != domEdge)
          continue;

        const Real dxn = cellSize[iDim];
        const Real inward = isHi ? -1.0 : 1.0;
        const Real xFace = isHi ? probHi[iDim] : probLo[iDim];
        // State of the first node layer inside the face (zero-gradient
        // extrapolation). The face nodes themselves are folded (doubled) and
        // collect nearly all the weight of the freshly injected particles,
        // which sit within w dt of the face: their density would overestimate
        // the re-entry and run away.
        const int iNode = isHi ? domEdge : domEdge + 1;

        const int lo2 = (nDim > 2) ? bx.smallEnd(t2) : 0;
        const int hi2 = (nDim > 2) ? bx.bigEnd(t2) : 0;
        for (int c2 = lo2; c2 <= hi2; ++c2)
          for (int c1 = bx.smallEnd(t1); c1 <= bx.bigEnd(t1); ++c1) {
            // Species state averaged over the nodes of the cell face one
            // node layer inside.
            Real rho = 0, mv[3] = { 0, 0, 0 }, p = 0;
            int nNode = 0;
            for (int d2 = 0; d2 <= (nDim > 2 ? 1 : 0); ++d2)
              for (int d1 = 0; d1 <= 1; ++d1) {
                IntVect iv;
                iv[iDim] = iNode;
                iv[t1] = interior_node(t1, c1 + d1);
                if (nDim > 2)
                  iv[t2] = interior_node(t2, c2 + d2);
                rho += mom(iv, iRho_);
                mv[0] += mom(iv, iUx_);
                mv[1] += mom(iv, iUy_);
                mv[2] += mom(iv, iUz_);
                p += (mom(iv, iPxx_) + mom(iv, iPyy_) + mom(iv, iPzz_)) *
                     c1over3;
                nNode++;
              }
            if (rho <= 0 || p <= 0)
              continue;
            const Real nDens = rho / nNode / m;
            if (vacuum > 0.0 && nDens < vacuum)
              continue;
            const Real u[3] = { mv[0] / rho, mv[1] / rho, mv[2] / rho };
            const Real sigma = std::sqrt(p / rho);
            const Real vtherm = std::sqrt(2.0) * sigma;
            // Normal drift, averaged in time per face cell (about 10 steps):
            // a single-step estimate is noisy (~0.1 vtherm), and the clamp
            // below would turn zero-mean noise into a deficit of re-entry.
            const int64_t key =
                ((((int64_t)iDim * 2 + side) << 40) |
                 ((int64_t)(c1 - domain.smallEnd(t1)) << 20) |
                 (int64_t)(nDim > 2 ? c2 - domain.smallEnd(t2) : 0));
            const Real vdNow = u[iDim] * inward / vtherm;
            auto it = openFaceDrift.find(key);
            if (it == openFaceDrift.end())
              it = openFaceDrift.emplace(key, vdNow).first;
            else
              it->second += 0.1 * (vdNow - it->second);
            // Only the outward part of the normal drift, beyond a deadband of
            // 0.05 vtherm: the re-entered particles all move inward, so they
            // bias the measured drift inward, which would raise the re-entry
            // and bias it further (unstable). Inflow belongs to inflow faces
            // (#INFLOW).
            constexpr Real deadband = 0.05;
            const Real vd = std::min(it->second + deadband, 0.0);

            // Expected macroparticles: n vtherm g(vd) dt dA / (n vol/cellNppc).
            const IntVect faceCell =
                boundary_face_cell(iDim, domEdge, t1, c1, t2, c2);
            const int cellNppc =
                cell_target_ppc(useTargetPPC, tppcArr, faceCell, nppc);
            const Real expected =
                cellNppc * vtherm * inj_mean_inward_flux(vd) * dt / dxn;
            RandNum posRng, velRng;
            const long tag = 0x4F00L + iDim * 2 + side;
            posRng.set_seed(RandNumHD::mix_seed(
                /*speciesID=*/-3, iLev, iCycle, faceCell[ix_], faceCell[iy_],
                nDim > 2 ? faceCell[iz_] : 0, tag));
            velRng.set_seed(RandNumHD::mix_seed(
                speciesID, iLev, iCycle, faceCell[ix_], faceCell[iy_],
                nDim > 2 ? faceCell[iz_] : 0, tag));
            const int nInject = static_cast<int>(expected + posRng());
            if (nInject <= 0)
              continue;

            const Real q = qomSign * vol * nDens / cellNppc;
            const auto& smp = get_inflow_speed_sampler(vd);
            const Real base1 =
                probLo[t1] + (c1 - domain.smallEnd(t1)) * cellSize[t1];
            const Real base2 =
                (nDim > 2)
                    ? probLo[t2] + (c2 - domain.smallEnd(t2)) * cellSize[t2]
                    : 0.0;

            for (int ip = 0; ip < nInject; ++ip) {
              const Real wIn = vtherm * smp.draw(velRng());
              Real vel[3];
              vel[iDim] = inward * wIn;
              const Real g1 = inj_gaussian(velRng);
              const Real g2 = inj_gaussian(velRng);
              vel[trans1] = u[trans1] + sigma * g1;
              vel[trans2] = u[trans2] + sigma * g2;

              const Real pDist =
                  std::min(1.0e-3 * dxn + wIn * dt * posRng(), 0.999 * dxn);
              RealVect pos;
              pos[iDim] = xFace + inward * pDist;
              pos[t1] = base1 + posRng() * cellSize[t1];
              if (nDim > 2)
                pos[t2] = base2 + posRng() * cellSize[t2];

              auto pt = make_particle();
              set_ids(pt);
              for (int d = 0; d < nDim; ++d)
                pt.pos(d) = pos[d];
              pt.rdata(iup_) = vel[ix_];
              pt.rdata(ivp_) = vel[iy_];
              pt.rdata(iwp_) = vel[iz_];
              pt.rdata(iqp_) = q;
              if constexpr (fleksUseGpu) {
                boxBuf.push_back(pt);
              } else {
                particles.push_back(pt);
              }
              faceInMass[2 * iDim + side] += qomSign * q * m;
            }
          }
      }
    }
    if constexpr (fleksUseGpu) {
      flush_pinned_particles(particles, boxBuf);
    }
  }
}

template <int NStructReal, int NStructInt>
bool Particles<NStructReal, NStructInt>::do_inject_particles_for_this_cell(
    const Box& bx, const Array4<const int>& status, const IntVect ijk,
    IntVect& ijksrc) {

  // This cell should be a boundary cell at least.
  if (!bit::is_lev_boundary(status(ijk)))
    return false;

  for (int iloop = 1; iloop <= 3; iloop++) {
    // iloop==1: loop through faces;
    // iloop==2: loop through edges;
    // iloop==3: loop through corners;
    for (int di = -1; di <= 1; di++)
      for (int dj = -1; dj <= 1; dj++)
        for (int dk = -1; dk <= 1; dk++) {
          const int sum = std::abs(di) + std::abs(dj) + std::abs(dk);
          if (iloop != sum)
            continue;

          IntVect ijk1 = ijk + IntVect{ AMREX_D_DECL(di, dj, dk) };
          if (!bit::is_lev_boundary(status(ijk1))) {
            // The first neighbor cell that is NOT a boundary cell.
            if (bx.contains(ijk1)) {
              ijksrc = ijk1;
              return true;
            } else {
              return false;
            }
          }
        }
  }
  Abort("do_inject_particles_for_this_cell:something is wrong!");
  return false; // to suppress compilation warning.
}

#define INSTANTIATE_PARTICLES_BC(T)                                            \
  template void T::inject_particles_at_boundary();                             \
  template void T::inject_flux_at_inflow_faces(Real);                          \
  template void T::outflow_bc(const MFIter&, const IntVect, const IntVect);    \
  template void T::inject_flux_at_open_faces(Real, const MultiFab&);           \
  template bool T::do_inject_particles_for_this_cell(                          \
      const Box&, const Array4<const int>&, const IntVect, IntVect&);

INSTANTIATE_PARTICLES_BC(PicParticles)
#undef INSTANTIATE_PARTICLES_BC
