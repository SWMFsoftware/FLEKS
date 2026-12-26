#include <algorithm>
#include <array>
#include <cmath>
#include <cstdlib>

#include <AMReX_ParReduce.H>

#include "GpuBackend.h"
#include "InitialCondition.h"
#include "Morton.h"
#include "Particles.h"
#include "SWMFInterface.h"
#include "Timer.h"
#include "Utility.h"

using namespace amrex;

//==========================================================
/**
 * @brief Adds particles to a specific cell in the grid.
 *
 * This function adds particles to a specific cell in the grid at a given level
 * (`iLev`). It initializes the particles based on the provided fluid interface,
 * user-defined velocities, and other parameters.
 *
 * @tparam NStructReal Number of real components in the particle structure.
 * @tparam NStructInt Number of integer components in the particle structure.
 * @param iLev The level at which to add the particles.
 * @param mfi The MultiFab iterator for the current tile.
 * @param ijk The cell index where particles are to be added.
 * @param interface Pointer to the fluid interface used for initializing
 * particles.
 * @param doVacuumLimit Flag indicating whether to apply vacuum limit.
 * @param ppc Particles per cell.
 * @param tpVel User-defined velocity for initializing test particles.
 * @param dt Time step for density change rate.
 */
template <int NStructReal, int NStructInt>
int Particles<NStructReal, NStructInt>::add_particles_cell(
    const int iLev, const MFIter& mfi, IntVect ijk,
    const FluidInterface* interface, bool doVacuumLimit, IntVect ppc,
    const Vel& tpVel, Real dt, Real weightScale,
    Vector<ParticleType>* outParticles) {

  // If true, initialize the test particles with user defined velocities instead
  // of from fluid.
  bool userState = (tpVel.tag == speciesID);

  // If dt>0, it suggests the 'density' obtained from interface is actually the
  // density changing rate.
  if (dt <= 0)
    dt = 1;

  IntVect nPPC = nPartPerCell;
  if (!(ppc == 0)) {
    nPPC = ppc;
  }

  if (product(nPPC) <= 0)
    return 0;

  // No particle is created inside the absorbing inner body (see #BODY). The
  // test uses the cell center, i.e., the same cell-based staircase as the
  // particle absorption and the field mask. This covers the initial fill, the
  // source particles and the boundary (ghost) injection, which all funnel
  // through this function.
  if (grid != nullptr && grid->use_body()) {
    Real cellCenter[nDim];
    for (int iDim = 0; iDim < nDim; iDim++)
      cellCenter[iDim] = (ijk[iDim] + 0.5) * dx[iLev][iDim] + plo[iLev][iDim];

    if (grid->is_inside_body(cellCenter))
      return 0;
  }

  // The level target (#CONSTANTPPV, pre-splitting) applies only when the
  // caller does not ask for an explicit count (the source particles do).
  if (ppc == 0 && isTargetPPCDefined && !isFake2D) {
    const auto tppc = target_PPC(iLev)[mfi].array();
    for (int i = 0; i < nDim; ++i) {
      if (nDim > 2) {
        nPPC[i] = cbrt(tppc(ijk));
      } else {
        nPPC[i] = sqrt(tppc(ijk));
      }
    }
  }
  RandNum localRng;
  if (outParticles != nullptr) {
    localRng.set_seed(calc_random_seed(iLev, ijk, nPPC));
  } else {
    set_random_seed(iLev, ijk, nPPC);
  }
  RandNum& rng = (outParticles != nullptr) ? localRng : randNum;

  const Real vol = dx[iLev].product();
  const int npcel = product(nPPC);
  if (npcel <= 0)
    return 0;

  const Real vol2Npcel = qomSign * vol / npcel;

  ParticleTileType* particlesPtr =
      (outParticles == nullptr) ? &get_particle_tile(iLev, mfi, ijk) : nullptr;

  // Hoist wave boundary face-mask and time checks outside the per-particle
  // loop so interior cells do zero extra work while boundary ghost cells
  // still evaluate spatially varying wave kicks at each particle's position.
  int waveFaceMask = 0;
  Real tWave = 0.0;
  if (waveVelocityKick) {
    const Box& domBox = Geom(iLev).Domain();
    const int loX = domBox.smallEnd(ix_);
    const int hiX = domBox.bigEnd(ix_);
    const int loY = domBox.smallEnd(iy_);
    const int hiY = domBox.bigEnd(iy_);
    const int loZ = (nDim > 2) ? domBox.smallEnd(iz_) : 0;
    const int hiZ = (nDim > 2) ? domBox.bigEnd(iz_) : 0;
    if (isWaveFace[0] && ijk[ix_] < loX)
      waveFaceMask |= (1 << 0);
    if (isWaveFace[1] && ijk[ix_] > hiX)
      waveFaceMask |= (1 << 1);
    if (isWaveFace[2] && ijk[iy_] < loY)
      waveFaceMask |= (1 << 2);
    if (isWaveFace[3] && ijk[iy_] > hiY)
      waveFaceMask |= (1 << 3);
    if (nDim > 2 && isWaveFace[4] && ijk[iz_] < loZ)
      waveFaceMask |= (1 << 4);
    if (nDim > 2 && isWaveFace[5] && ijk[iz_] > hiZ)
      waveFaceMask |= (1 << 5);
    if (waveFaceMask != 0)
      tWave = tc ? tc->get_time() : 0.0;
  }

  int icount = 0;
  // Loop over particles inside grid cell i, j, k

  const int kmax = nDim > 2 ? nPPC[iz_] : 1;

  for (int ii = 0; ii < nPPC[ix_]; ++ii)
    for (int jj = 0; jj < nPPC[iy_]; ++jj)
      for (int kk = 0; kk < kmax; ++kk) {
        RealVect xyz, xyz0;

        IntVect ijk0 = { AMREX_D_DECL(ii, jj, kk) };

        for (int iDim = 0; iDim < nDim; iDim++) {
          xyz[iDim] = (ijk0[iDim] + rng()) * (dx[iLev][iDim] / nPPC[iDim]) +
                      ijk[iDim] * dx[iLev][iDim] + plo[iLev][iDim];

          // If the particle weight is sampled in a random location, the sum of
          // particle mass is NOT the same as the integral of the grid density.
          // It is more convenient for debugging if mass is exactly conserved.
          // For a production run, it makes little difference.
          xyz0[iDim] = (ijk0[iDim] + 0.5) * (dx[iLev][iDim] / nPPC[iDim]) +
                       ijk[iDim] * dx[iLev][iDim] + plo[iLev][iDim];
        }

        if (nDim == 2) {
          // For comparison with the 3D case only.
          rng();
        }

        if (!isParticleLocationRandom) {
          xyz = xyz0;
        }

        const Real zp = (nDim > 2) ? xyz[2] : 0.0;

        const Real nDens =
            (userState && tpVel.nDens >= 0.0)
                ? tpVel.nDens
                : interface->get_number_density(mfi, xyz0, speciesID, iLev);

        if (doVacuumLimit && nDens * dt < vacuum)
          continue;

        Real q = vol2Npcel * nDens;

        // Per-particle weight modification (e.g. ion-acoustic-wave density
        // perturbation). Routed through the InitialCondition plugin; runs
        // before the q != 0 guard so an IC can suppress a particle.
        if (ic_ && ic_->modifies_weights()) {
          ParticleICState pics;
          pics.iLev = iLev;
          pics.iSpec = speciesID;
          pics.iCount = icount;
          pics.nPerCell = npcel;
          pics.x = xyz[0];
          pics.y = xyz[1];
          pics.z = zp;
          pics.q = q;
          ic_->modify_particle_weight(pics);
          q = pics.q;
        }

        if (q != 0) {
          Real u, v, w;
          Real rand1 = rng();
          Real rand2 = rng();
          Real rand3 = rng();
          Real rand4 = rng();

          Real uth = (userState ? tpVel.vth : -1);

          if (!is_neutral() && interface->get_UseAnisoP() &&
              (speciesID > 0 || interface->get_useElectronFluid())) {
            interface->set_particle_uth_aniso(iLev, mfi, xyz, &u, &v, &w, rand1,
                                              rand2, rand3, rand4, speciesID,
                                              uth, uth);
          } else {
            interface->set_particle_uth_iso(iLev, mfi, xyz, &u, &v, &w, rand1,
                                            rand2, rand3, rand4, speciesID,
                                            uth);
          }

          // Per-particle THERMAL-velocity override (e.g. a bi-Maxwellian with
          // distinct T_perp / T_par for the proton-cyclotron anisotropy
          // instability). Routed through the InitialCondition plugin; runs
          // AFTER the isotropic thermal velocity is sampled and BEFORE the bulk
          // velocity is added, so the IC may fully replace the sampled thermal
          // velocity with its own anisotropic draw.
          if (ic_ && ic_->modifies_thermal_velocity()) {
            ParticleICState pics;
            pics.iLev = iLev;
            pics.iSpec = speciesID;
            pics.iCount = icount;
            pics.nPerCell = npcel;
            pics.x = xyz[0];
            pics.y = xyz[1];
            pics.z = zp;
            pics.uThermal = u;
            pics.vThermal = v;
            pics.wThermal = w;
            pics.rand[0] = rand1;
            pics.rand[1] = rand2;
            pics.rand[2] = rand3;
            pics.rand[3] = rand4;
            ic_->modify_particle_thermal_velocity(pics);
            u = pics.uThermal;
            v = pics.vThermal;
            w = pics.wThermal;
          }

          Real uBulk = userState ? tpVel.vx
                                 : interface->get_ux(mfi, xyz, speciesID, iLev);
          Real vBulk = userState ? tpVel.vy
                                 : interface->get_uy(mfi, xyz, speciesID, iLev);
          Real wBulk = userState ? tpVel.vz
                                 : interface->get_uz(mfi, xyz, speciesID, iLev);

          // Per-particle velocity / weight modification (e.g. beam bulk
          // override, or the hybrid-wave Alfven velocity kick). Routed through
          // the InitialCondition plugin; runs after the bulk velocity is
          // computed and before it is added to the thermal velocity.
          if (ic_ && ic_->modifies_velocities()) {
            ParticleICState pics;
            pics.iLev = iLev;
            pics.iSpec = speciesID;
            pics.iCount = icount;
            pics.nPerCell = npcel;
            pics.x = xyz[0];
            pics.y = xyz[1];
            pics.z = zp;
            pics.uBulk = uBulk;
            pics.vBulk = vBulk;
            pics.wBulk = wBulk;
            pics.qScale = 1.0;
            pics.charge = charge;
            pics.temperature =
                interface->get_uth_iso(mfi, xyz, speciesID, iLev);
            pics.temperature *= pics.temperature * mass;
            ic_->modify_particle_velocity(pics);
            uBulk = pics.uBulk;
            vBulk = pics.vBulk;
            wBulk = pics.wBulk;
            q *= pics.qScale;
          }
          // Wave boundary: evaluate and add the velocity kick at each
          // particle's position when inside a wave ghost cell.
          if (waveFaceMask != 0) {
            const Real pos[3] = { xyz[0], xyz[1], zp };
            Real dvWaveX = 0.0, dvWaveY = 0.0, dvWaveZ = 0.0;
            waveVelocityKick(pos, tWave, dvWaveX, dvWaveY, dvWaveZ,
                             waveFaceMask, speciesID, charge);
            uBulk += dvWaveX;
            vBulk += dvWaveY;
            wBulk += dvWaveZ;
          }
          u += uBulk;
          v += vBulk;
          w += wBulk;

          auto p = make_particle();
          for (int iDim = 0; iDim < nDim; iDim++) {
            p.pos(iDim) = xyz[iDim];
          }
          p.rdata(iup_) = u;
          p.rdata(ivp_) = v;
          p.rdata(iwp_) = w;
          // Convert 'density changing rate' to 'density' if necessary.
          p.rdata(iqp_) = q * dt * weightScale;

          if (outParticles != nullptr) {
            outParticles->push_back(p);
          } else {
            set_ids(p);
            particlesPtr->push_back(p);
          }

          icount++;
        }
      }
  return icount;
}

//==========================================================
template <int NStructReal, int NStructInt>
void Particles<NStructReal, NStructInt>::add_particles_source(
    const FluidInterface* interface, const FluidInterface* const stateOH,
    Real dt, IntVect ppc, const bool doSelectRegion, const bool adaptivePPC,
    const Real minWeightRatio) {
  timing_func("Pts::add_particles_source");

  // Weight floor (#SOURCEPARTICLES): a source particle is not lighter than
  // minWeightRatio times the weight of a particle of the reference plasma
  // (all ions of fi, i.e. #UNIFORMSTATE stand-alone). A cell whose whole
  // source of the step is below the floor gets one particle of the floor
  // weight with the probability source/floor ("Russian roulette"): the mass
  // is conserved on average, and the weak sources that cover most of an
  // extended exosphere no longer create a particle in every cell and step.
  const bool useWeightFloor = minWeightRatio > 0.0;
  const Real initPPCFloor = product(nPartPerCell);

  for (int iLev = 0; iLev < n_lev(); iLev++) {
    for (MFIter mfi = MakeMFIter(iLev, false); mfi.isValid(); ++mfi) {
      const Box& tile_box = mfi.validbox();
      const auto lo = lbound(tile_box);
      const auto hi = ubound(tile_box);
      const auto& status = cell_status(iLev)[mfi].const_array();

      Vector<IntVect> activeCells;
      activeCells.reserve(tile_box.numPts());
      for (int k = lo.z; k <= hi.z; ++k)
        for (int j = lo.y; j <= hi.y; ++j)
          for (int i = lo.x; i <= hi.x; ++i) {
            if (!bit::is_refined(status(i, j, k)))
              activeCells.push_back(IntVect{ AMREX_D_DECL(i, j, k) });
          }

      const int nActive = static_cast<int>(activeCells.size());
      Vector<Vector<ParticleType> > cellParticles(nActive);

      parallel_for_host_items(
          nActive,
          [&](int idx) {
            const IntVect ijk = activeCells[idx];

            bool doAdd = true;
#ifdef _PT_COMPONENT_
            if (stateOH && doSelectRegion) {
              const int iRegion =
                  stateOH->get_neu_source_region(mfi, ijk, iLev);
              doAdd = (iRegion == speciesID);
            }
#endif
            if (!doAdd)
              return;

            IntVect ppcCell = ppc;
            if (adaptivePPC) {
              // Adjust ppc so that the weight of the
              // source particles is not too small.
              const int initPPC = product(nPartPerCell);
              const int sourcePPC = product(ppc);

              Real rho = fi->get_number_density(mfi, ijk, speciesID, iLev);
              Real rhoSource =
                  interface->get_number_density(mfi, ijk, speciesID, iLev);
              if (dt > 0)
                rhoSource *= dt;

              Real avgInitW = rho / initPPC;
              Real avgSourceW = rhoSource / sourcePPC;

              Real targetSourceW = avgInitW * 0.1;

              if (avgSourceW < targetSourceW) {
                Real ratio = pow(avgSourceW / targetSourceW, 1.0 / nDim);
                for (int iDim = 0; iDim < nDim; iDim++) {
                  ppcCell[iDim] = std::max(1, int(ppc[iDim] * ratio));
                }
              }
            }

            Real weightScale = 1.0;
            if (useWeightFloor) {
              RealVect xyzC;
              for (int iDim = 0; iDim < nDim; iDim++)
                xyzC[iDim] =
                    (ijk[iDim] + 0.5) * dx[iLev][iDim] + plo[iLev][iDim];

              // Number density of the step's source and of the reference
              // plasma, in code units.
              Real nSource =
                  interface->get_number_density(mfi, xyzC, speciesID, iLev);
              if (dt > 0)
                nSource *= dt;
              Real nRef = 0;
              for (int iS = 0; iS < fi->get_nS(); iS++)
                if (fi->get_species_charge(iS) > 0)
                  nRef += fi->get_number_density(mfi, xyzC, iS, iLev);
              // The reference particle of the cell: with #CONSTANTPPV a
              // refined cell has fewer particles per cell than the base.
              const Real ppcRef =
                  (isTargetPPCDefined && !isFake2D)
                      ? static_cast<Real>(target_PPC(iLev)[mfi].array()(ijk))
                      : initPPCFloor;
              const Real wMin = minWeightRatio * nRef / ppcRef;

              if (nSource <= 0.0)
                return;
              const Real ppcSource = (ppcCell == 0) ? ppcRef : product(ppcCell);
              if (nSource / ppcSource < wMin) {
                ppcCell = IntVect(1);
                if (nSource < wMin) {
                  RandNum rng919;
                  rng919.set_seed(calc_random_seed(iLev, ijk, IntVect(919)));
                  if (rng919() * wMin >= nSource)
                    return;
                  weightScale = wMin / nSource;
                }
              }
            }

            add_particles_cell(iLev, mfi, ijk, interface, false, ppcCell, Vel(),
                               dt, weightScale, &cellParticles[idx]);
          },
          true);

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
}

//==========================================================

template <int NStructReal, int NStructInt>
void Particles<NStructReal, NStructInt>::add_particles_domain(
    bool fillAll, const MultiFab* isFluid) {
  timing_func("Pts::add_particles_domain");
  // Full-domain seeding occurs on initial particle filling (fillAll=true, e.g.
  // cold start or first fill following a fluid-only restart).
  // Dynamic AMR regrids rely on AMReX Redistribute() to migrate existing
  // particles to newly refined levels; re-seeding iLev > 0 would duplicate
  // particles. After initial fill, only newly activated level-0 base domain
  // cells (if any) are seeded.
  const int nLev = fillAll ? n_lev() : 1;
  for (int iLev = 0; iLev < nLev; iLev++) {
    for (MFIter mfi = MakeMFIter(iLev, false); mfi.isValid(); ++mfi) {
      const Box& vbx = mfi.validbox();
      const auto lo = lbound(vbx);
      const auto hi = ubound(vbx);
      const auto& status = cell_status(iLev)[mfi].const_array();
      const Array4<Real const> fluid =
          isFluid ? (*isFluid)[mfi].const_array() : Array4<Real const>();

      Vector<IntVect> activeCells;
      activeCells.reserve(vbx.numPts());
      for (int k = lo.z; k <= hi.z; ++k)
        for (int j = lo.y; j <= hi.y; ++j)
          for (int i = lo.x; i <= hi.x; ++i) {
            IntVect ijk = { AMREX_D_DECL(i, j, k) };
            if (fluid && fluid(ijk) != 0.0)
              continue;
            // A fluid-only restart can retain mesh cells without restoring any
            // particles. The first particle fill must seed every leaf cell.
            if ((fillAll || bit::is_new(status(ijk))) &&
                !bit::is_refined(status(ijk))) {
              activeCells.push_back(ijk);
            }
          }

      const int nActive = static_cast<int>(activeCells.size());
      Vector<Vector<ParticleType> > cellParticles(nActive);

      parallel_for_host_items(
          nActive,
          [&](int idx) {
            add_particles_cell(iLev, mfi, activeCells[idx], fi, true, IntVect(),
                               Vel(), -1, 1.0, &cellParticles[idx]);
          },
          true);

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
}

//==========================================================
// Return true if ghost-cell particle injection should be skipped for this BC.
// - outflow: Ghost particles would be folded into edge cells in
//   sum_moments(), causing double counting.
// - inflow: Flux is injected at the physical face by
//   inject_flux_at_inflow_faces().

template <int NStructReal, int NStructInt>
void Particles<NStructReal, NStructInt>::add_source_particles(
    std::unique_ptr<PicParticles>& sourcePart, IntVect ppc,
    const bool adaptivePPC) {
  for (int iLev = 0; iLev < n_lev(); iLev++) {
    for (PicParticles::PIter pti(*sourcePart, iLev); pti.isValid(); ++pti) {
      // It is assumed the tile size is 1x1x1.
      Box bx = pti.tilebox();
      auto cellIdx = bx.smallEnd();

      ParticleTileType& pTile = get_particle_tile(iLev, pti, cellIdx);
      auto& sps = pti.GetArrayOfStructs();

      if (sps.size() == 0)
        continue;

      Real rhoSource = 0;
      for (auto& p : sps) {
        rhoSource += p.rdata(iqp_);
      }

      set_random_seed(iLev, cellIdx, IntVect(787));

      IntVect ppcCell = ppc;
      if (adaptivePPC) {
        // Adjust ppc so that the weight of the
        // source particles is not too small.

        Real rho = 0;
        for (auto& p : pTile.GetArrayOfStructs()) {
          rho += p.rdata(iqp_);
        }

        Real avgInitW = rho / product(nPartPerCell);
        Real avgSourceW = rhoSource / product(ppc);

        Real targetSourceW = avgInitW * 0.1;

        if (avgSourceW < targetSourceW) {
          Real ratio = pow(avgSourceW / targetSourceW, 1.0 / nDim);
          for (int iDim = 0; iDim < nDim; iDim++) {
            ppcCell[iDim] = std::max(1, int(ppc[iDim] * ratio));
          }
        }
      }

      Vector<Real> weights;
      weights.resize(sps.size());
      for (size_t i = 0; i < sps.size(); ++i) {
        weights[i] = sps[i].rdata(iqp_);
      }

      std::vector<int> idx =
          random_select_weighted_n(weights, product(ppcCell), randNum);

      Real wTmp = 0;
      for (int i : idx) {
        wTmp += sps[i].rdata(iqp_);
      }
      Real scale = rhoSource / wTmp;

      for (int i : idx) {
        auto newp = make_particle();
        set_ids(newp);

        newp.rdata(iqp_) = sps[i].rdata(iqp_) * scale;
        for (int iDim = 0; iDim < nDim; iDim++) {
          newp.rdata(iup_ + iDim) = sps[i].rdata(iup_ + iDim);
          newp.pos(ix_ + iDim) = sps[i].pos(ix_ + iDim);
        }
        pTile.push_back(newp);
      }
    }
  }
}

//==========================================================
template <int NStructReal, int NStructInt>
void Particles<NStructReal, NStructInt>::inject_emission_shell(
    const Vector<MultiFab>& nAdd, Real vth, int nPPC, const Real* center,
    const std::vector<Particles<NStructReal, NStructInt>*>& electrons,
    const std::vector<Real>& elecVth, const std::vector<Real>& elecFrac) {
  timing_func("Pts::inject_emission_shell");

  if (nPPC <= 0)
    return;

  const bool hasElectrons = !electrons.empty();

  for (int iLev = 0; iLev < n_lev(); iLev++) {
    const Real vol = dx[iLev].product();
    for (MFIter mfi = MakeMFIter(iLev, false); mfi.isValid(); ++mfi) {
      const auto add = nAdd[iLev][mfi].const_array();
      const Box& box = mfi.validbox();
      const auto lo = lbound(box);
      const auto hi = ubound(box);
      for (int k = lo.z; k <= hi.z; ++k)
        for (int j = lo.y; j <= hi.y; ++j)
          for (int i = lo.x; i <= hi.x; ++i) {
            const Real n = add(i, j, k);
            if (n <= 0)
              continue;
            IntVect ijk = { AMREX_D_DECL(i, j, k) };
            set_random_seed(iLev, ijk, IntVect(271));
            ParticleTileType& tile = get_particle_tile(iLev, mfi, ijk);
            const Real q = qomSign * n * vol / nPPC * charge;

            std::vector<ParticleTileType*> eleTiles;
            if (hasElectrons) {
              eleTiles.resize(electrons.size());
              for (size_t ie = 0; ie < electrons.size(); ++ie) {
                eleTiles[ie] =
                    &electrons[ie]->get_particle_tile(iLev, mfi, ijk);
                electrons[ie]->set_random_seed(iLev, ijk, IntVect(271));
              }
            }

            for (int ip = 0; ip < nPPC; ip++) {
              auto p = make_particle();
              set_ids(p);
              Real r[3] = { 0, 0, 0 };
              for (int iDim = 0; iDim < nDim; iDim++) {
                p.pos(iDim) =
                    (ijk[iDim] + randNum()) * dx[iLev][iDim] + plo[iLev][iDim];
                r[iDim] = p.pos(iDim) - center[iDim];
              }
              Real v[3];
              for (int iDir = 0; iDir < 3; iDir += 2) {
                const Real prob =
                    std::sqrt(-2.0 * std::log(1.0 - .999999999 * randNum()));
                const Real theta = 2.0 * M_PI * randNum();
                v[iDir] = vth * prob * std::cos(theta);
                if (iDir == 0)
                  v[1] = vth * prob * std::sin(theta);
              }
              // Outward half-Maxwellian: the emitted ions move away from the
              // planet (rhybrid IonosphereInjector).
              if (v[0] * r[0] + v[1] * r[1] + v[2] * r[2] < 0)
                for (auto& vi : v)
                  vi = -vi;
              p.rdata(iup_) = v[0];
              p.rdata(ivp_) = v[1];
              p.rdata(iwp_) = v[2];
              p.rdata(iqp_) = q;
              tile.push_back(p);

              // Co-located electron creation: identical position and exact
              // opposite charge fraction to preserve local Gauss's law (rho =
              // 0).
              if (hasElectrons) {
                for (size_t ie = 0; ie < electrons.size(); ++ie) {
                  auto* ele = electrons[ie];
                  auto pe = ele->make_particle();
                  ele->set_ids(pe);
                  for (int iDim = 0; iDim < nDim; iDim++)
                    pe.pos(iDim) = p.pos(iDim);
                  Real ve[3];
                  for (int iDir = 0; iDir < 3; iDir += 2) {
                    const Real prob = std::sqrt(
                        -2.0 * std::log(1.0 - .999999999 * ele->randNum()));
                    const Real theta = 2.0 * M_PI * ele->randNum();
                    ve[iDir] = elecVth[ie] * prob * std::cos(theta);
                    if (iDir == 0)
                      ve[1] = elecVth[ie] * prob * std::sin(theta);
                  }
                  if (ve[0] * r[0] + ve[1] * r[1] + ve[2] * r[2] < 0)
                    for (auto& vi : ve)
                      vi = -vi;
                  pe.rdata(iup_) = ve[0];
                  pe.rdata(ivp_) = ve[1];
                  pe.rdata(iwp_) = ve[2];
                  pe.rdata(iqp_) = -elecFrac[ie] * q;
                  eleTiles[ie]->push_back(pe);

                  ele->bodyInjectCount += 1;
                  ele->bodyInjectMass +=
                      (elecFrac[ie] * charge / std::abs(ele->get_charge())) *
                      (n * vol / nPPC) * ele->get_mass();
                }
              }
            }
            bodyInjectCount += nPPC;
            bodyInjectMass += n * vol * mass;
          }
    }
  }
}

//==========================================================
namespace {
void sample_maxwellian_velocity(RandNum& rng, Real vth, bool outward,
                                const Real rVec[3], Real v[3]) {
  for (int iDir = 0; iDir < 3; iDir += 2) {
    const Real prob = std::sqrt(-2.0 * std::log(1.0 - .999999999 * rng()));
    const Real theta = 2.0 * M_PI * rng();
    v[iDir] = vth * prob * std::cos(theta);
    if (iDir == 0)
      v[1] = vth * prob * std::sin(theta);
  }
  if (outward && v[0] * rVec[0] + v[1] * rVec[1] + v[2] * rVec[2] < 0.0) {
    for (int d = 0; d < 3; ++d)
      v[d] = -v[d];
  }
}
} // namespace

//==========================================================
template <int NStructReal, int NStructInt>
void Particles<NStructReal, NStructInt>::inject_reservoir_shell(
    const Vector<MultiFab>& fracMF, Real nTarget, Real vth, Real relax,
    int targetPPC, const Real* center, Real rMin, Real rMax, bool outwardVel,
    Real ionChargeFrac,
    const std::vector<Particles<NStructReal, NStructInt>*>& electrons,
    const std::vector<Real>& elecVth, const std::vector<Real>& elecFrac) {
  timing_func("Pts::inject_reservoir_shell");

  if (nTarget <= 0.0 || relax <= 0.0)
    return;

  const IntVect one(AMREX_D_DECL(1, 1, 1));
  if (!(do_tiling && tile_size == one)) {
    Abort("inject_reservoir_shell requires cell-sized particle tiles.");
  }

  const bool hasElectrons = !electrons.empty();
  const Real invAbsCharge =
      (std::abs(charge) > 0.0) ? (1.0 / std::abs(charge)) : 1.0;
  const int basePPC =
      (targetPPC > 0) ? targetPPC
                      : std::max(1, static_cast<int>(product(nPartPerCell)));

  for (int iLev = 0; iLev < n_lev(); iLev++) {
    const Real vol = dx[iLev].product();
    const Real nLevelTarget = nTarget * vol;
    const Real wNom = nLevelTarget / basePPC;
    if (wNom <= 0.0)
      continue;

    const int nSub = (nDim > 2) ? 8 : 16;
    const int nkSub = (nDim > 2) ? nSub : 1;

    for (MFIter mfi = MakeMFIter(iLev, false); mfi.isValid(); ++mfi) {
      const auto frac = fracMF[iLev][mfi].const_array();
      const Box& box = mfi.validbox();
      const auto lo = lbound(box);
      const auto hi = ubound(box);
      for (int k = lo.z; k <= hi.z; ++k)
        for (int j = lo.y; j <= hi.y; ++j)
          for (int i = lo.x; i <= hi.x; ++i) {
            const Real fBuf = frac(i, j, k);
            if (fBuf <= 0.0)
              continue;

            const IntVect ijk = { AMREX_D_DECL(i, j, k) };
            ParticleTileType& tile = get_particle_tile(iLev, mfi, ijk);

            Real sumAbsQ = 0.0;
            for (const auto& p : tile.GetArrayOfStructs()) {
              if (p.id() >= 0)
                sumAbsQ += std::abs(p.rdata(iqp_));
            }
            const Real nCurr = sumAbsQ * invAbsCharge;

            const Real nTargetCell = fBuf * nLevelTarget;

            Real nEff = nCurr;
            std::vector<ParticleTileType*> eleTiles;
            if (hasElectrons) {
              eleTiles.resize(electrons.size());
              Real sumAbsQe = 0.0;
              for (size_t ie = 0; ie < electrons.size(); ++ie) {
                eleTiles[ie] =
                    &electrons[ie]->get_particle_tile(iLev, mfi, ijk);
                for (const auto& pe : eleTiles[ie]->GetArrayOfStructs()) {
                  if (pe.id() >= 0)
                    sumAbsQe += std::abs(pe.rdata(iqp_));
                }
              }
              const Real nElecShare = (sumAbsQe * invAbsCharge) * ionChargeFrac;
              // Average ion and electron occupancy under normal Poisson noise
              // so random fluctuations do not bias nEff downward and ratchet
              // density above nFloor; fall back to min() when electrons drop
              // below half the cell target (genuine electron depletion).
              nEff = (nElecShare < Real(0.5) * nTargetCell)
                         ? std::min(nCurr, nElecShare)
                         : Real(0.5) * (nCurr + nElecShare);
            }

            const Real dN = (nTargetCell - nEff) * relax;
            if (dN <= 0.0)
              continue;

            const Real wRef = std::max(fBuf, Real(0.1)) * wNom;
            int nInj = static_cast<int>(std::floor(dN / wRef));
            if (nInj < 1)
              continue;
            nInj = std::min(nInj, basePPC);

            set_random_seed(iLev, ijk, IntVect(277));
            if (hasElectrons) {
              for (size_t ie = 0; ie < electrons.size(); ++ie) {
                electrons[ie]->set_random_seed(iLev, ijk, IntVect(277));
              }
            }

            const Real nPerPart = dN / nInj;
            const Real q = qomSign * nPerPart * charge;

            for (int ip = 0; ip < nInj; ip++) {
              auto p = make_particle();
              set_ids(p);

              const bool checkArbitraryBody =
                  (grid != nullptr && grid->use_body() &&
                   !grid->is_body_sphere());
              Real rVec[3] = { 0.0, 0.0, 0.0 };
              bool placed = false;
              const int maxTries = (fBuf < 1.0) ? 32 : 1;
              for (int attempt = 0; attempt < maxTries; ++attempt) {
                Real r2 = 0.0;
                Real candPos[3] = { 0.0, 0.0, 0.0 };
                for (int iDim = 0; iDim < nDim; iDim++) {
                  const Real posD = (ijk[iDim] + randNum()) * dx[iLev][iDim] +
                                    plo[iLev][iDim];
                  p.pos(iDim) = posD;
                  candPos[iDim] = posD;
                  rVec[iDim] = posD - center[iDim];
                  r2 += rVec[iDim] * rVec[iDim];
                }
                const bool outsideBody =
                    !checkArbitraryBody || !grid->is_inside_body(candPos);
                if (fBuf >= 1.0 && outsideBody) {
                  placed = true;
                  break;
                }
                const Real r = std::sqrt(r2);
                if (r >= rMin && r <= rMax && outsideBody) {
                  placed = true;
                  break;
                }
              }

              if (!placed) {
                // Deterministic scan over the stratified cell subgrid so
                // cut-cell corner slivers always place particles inside [rMin,
                // rMax].
                for (int kk = 0; kk < nkSub && !placed; ++kk)
                  for (int jj = 0; jj < nSub && !placed; ++jj)
                    for (int ii = 0; ii < nSub; ++ii) {
                      const int sub[3] = { ii, jj, kk };
                      Real r2 = 0.0;
                      Real tmpR[3] = { 0.0, 0.0, 0.0 };
                      Real tmpPos[3] = { 0.0, 0.0, 0.0 };
                      for (int iDim = 0; iDim < nDim; iDim++) {
                        tmpPos[iDim] = (ijk[iDim] + (sub[iDim] + 0.5) / nSub) *
                                           dx[iLev][iDim] +
                                       plo[iLev][iDim];
                        tmpR[iDim] = tmpPos[iDim] - center[iDim];
                        r2 += tmpR[iDim] * tmpR[iDim];
                      }
                      const Real r = std::sqrt(r2);
                      if (r >= rMin && r <= rMax &&
                          (!checkArbitraryBody ||
                           !grid->is_inside_body(tmpPos))) {
                        for (int iDim = 0; iDim < nDim; iDim++) {
                          p.pos(iDim) = tmpPos[iDim];
                          rVec[iDim] = tmpR[iDim];
                        }
                        placed = true;
                        break;
                      }
                    }
              }

              Real v[3];
              sample_maxwellian_velocity(randNum, vth, outwardVel, rVec, v);
              p.rdata(iup_) = v[0];
              p.rdata(ivp_) = v[1];
              p.rdata(iwp_) = v[2];
              p.rdata(iqp_) = q;
              tile.push_back(p);

              if (hasElectrons) {
                for (size_t ie = 0; ie < electrons.size(); ++ie) {
                  auto* ele = electrons[ie];
                  auto pe = ele->make_particle();
                  ele->set_ids(pe);
                  for (int iDim = 0; iDim < nDim; iDim++)
                    pe.pos(iDim) = p.pos(iDim);
                  Real ve[3];
                  sample_maxwellian_velocity(ele->randNum, elecVth[ie],
                                             outwardVel, rVec, ve);
                  pe.rdata(iup_) = ve[0];
                  pe.rdata(ivp_) = ve[1];
                  pe.rdata(iwp_) = ve[2];
                  pe.rdata(iqp_) = -elecFrac[ie] * q;
                  eleTiles[ie]->push_back(pe);

                  ele->bodyInjectCount += 1;
                  ele->bodyInjectMass +=
                      (elecFrac[ie] * charge / std::abs(ele->get_charge())) *
                      nPerPart * ele->get_mass();
                }
              }
            }
            bodyInjectCount += nInj;
            bodyInjectMass += dN * mass;
          }
    }
  }
}

//==========================================================
template <int NStructReal, int NStructInt>
void Particles<NStructReal, NStructInt>::add_center_moments(MultiFab& stateMF,
                                                            Real shift,
                                                            int iLev) {
  timing_func("Pts::add_center_moments");
  AMREX_ALWAYS_ASSERT(stateMF.nGrow() >= 2);
  const Real coefMass = qomSign * mass * invVol[iLev];
  Real maxShift = 0.0;
  for (PIter pti(*this, iLev); pti.isValid(); ++pti) {
    const Array4<Real> arr = stateMF[pti].array();
    for (const auto& p : pti.GetArrayOfStructs()) {
      if (p.id() < 0)
        continue;
      const Real vel[3] = { p.rdata(iup_), p.rdata(ivp_), p.rdata(iwp_) };
      RealVect xyz = p.pos();
      for (int d = 0; d < nDim; ++d) {
        xyz[d] += shift * vel[d];
        maxShift =
            std::max(maxShift, std::abs(shift * vel[d]) * invDx[iLev][d]);
      }
      if (maxShift > 1.0)
        break;

      IntVect lo;
      RealVect w;
      find_cell_index(xyz, plo[iLev].begin(), invDx[iLev].begin(), lo, w);
      const Real m = coefMass * p.rdata(iqp_);
      const Real values[nFluidState] = { m,
                                         m * vel[0],
                                         m * vel[1],
                                         m * vel[2],
                                         m * vel[0] * vel[0],
                                         m * vel[1] * vel[1],
                                         m * vel[2] * vel[2],
                                         m * vel[0] * vel[1],
                                         m * vel[0] * vel[2],
                                         m * vel[1] * vel[2] };
      for (int n = 0; n < (1 << nDim); ++n) {
        IntVect cell = lo;
        Real weight = 1.0;
        for (int d = 0; d < nDim; ++d) {
          const int up = (n >> d) & 1;
          cell[d] += up;
          weight *= up ? w[d] : 1.0 - w[d];
        }
        for (int c = 0; c < nFluidState; ++c)
          arr(cell, c) += weight * values[c];
      }
    }
  }
  ParallelDescriptor::ReduceRealMax(maxShift);
  if (maxShift > 1.0)
    Abort("A particle moves by more than two cells per step. Reduce the time "
          "step before the change to a moment fluid.");
}

//==========================================================
namespace {

// Lower triangular L with L L^T = a for a symmetric matrix (xx, yy, zz, xy, xz,
// yz). A direction without spread gives a zero column.
void cholesky(const Real a[6], Real l[3][3]) {
  const Real tiny = 1e-14 * std::max({ a[0], a[1], a[2], Real(0.0) });
  auto root = [tiny](Real x) { return x > tiny ? std::sqrt(x) : 0.0; };
  auto divide = [](Real x, Real y) { return y > 0.0 ? x / y : 0.0; };
  l[0][1] = l[0][2] = l[1][2] = 0.0;
  l[0][0] = root(a[0]);
  l[1][0] = divide(a[3], l[0][0]);
  l[2][0] = divide(a[4], l[0][0]);
  l[1][1] = root(a[1] - l[1][0] * l[1][0]);
  l[2][1] = divide(a[5] - l[2][0] * l[1][0], l[1][1]);
  l[2][2] = root(a[2] - l[2][0] * l[2][0] - l[2][1] * l[2][1]);
}

} // namespace

//==========================================================
template <int NStructReal, int NStructInt>
void Particles<NStructReal, NStructInt>::sample_fluid_state(
    const MultiFab& stateMF, int iLev) {
  this->clearParticles();
  iMultiFab all(stateMF.boxArray(), stateMF.DistributionMap(), 1, 0);
  all.setVal(1);
  sample_fluid_cells(stateMF, all, iLev);
  redistribute_particles();
}

//==========================================================
template <int NStructReal, int NStructInt>
void Particles<NStructReal, NStructInt>::sample_fluid_cells(
    const MultiFab& stateMF, const iMultiFab& select, int iLev) {
  timing_func("Pts::sample_fluid_cells");
  const int np = product(nPartPerCell);
  // Half of the particles mirror the velocities of the other half. Three pairs
  // are the least that can have any covariance matrix.
  const int nPair = np / 2;
  if (np % 2 != 0 || nPair < 3)
    Abort("The change from a moment fluid to particles needs an even number of "
          "at least 6 particles per cell in #PARTICLES.");

  const Real volume = dx[iLev].product();
  const int nz = nDim > 2 ? nPartPerCell[nDim - 1] : 1;
  HostFabCache hostState;
  Vector<std::array<Real, 3> > xi(np);

  for (MFIter mfi = MakeMFIter(iLev, false); mfi.isValid(); ++mfi) {
    const Array4<Real const> state = hostState.array(stateMF, mfi);
    const Array4<int const> isSelected = select[mfi].const_array();
    const Box& box = mfi.validbox();
    for (BoxIterator bit(box); bit.ok(); ++bit) {
      const IntVect ijk = bit();
      if (isSelected(ijk) <= 0)
        continue;
      const Real rho = state(ijk, 0);

      // The positions do not depend on the species, so that a neutral plasma
      // stays neutral. The division removes the factor speciesID + 3 of
      // calc_random_seed() exactly.
      RandNum rngPos, rngVel;
      const long seed = calc_random_seed(iLev, ijk, nPartPerCell);
      rngPos.set_seed(seed / (speciesID + 3) + 1);
      rngVel.set_seed(seed + 1 + 104729L * (speciesID + 1));

      // Normal deviates in pairs +xi, -xi: no mean velocity and no heat flux.
      // Then scale them to a covariance of exactly one. Few pairs can lie in a
      // plane by chance: draw them again.
      Real s[3][3], t[3][3], pressure[6];
      do {
        Real cov[6] = { 0.0, 0.0, 0.0, 0.0, 0.0, 0.0 };
        for (int n = 0; n < nPair; ++n) {
          Real g[4];
          for (int c = 0; c < 4; c += 2) {
            const Real r =
                std::sqrt(-2.0 * std::log(1.0 - .999999999 * rngVel()));
            const Real angle = 2.0 * M_PI * rngVel();
            g[c] = r * std::cos(angle);
            g[c + 1] = r * std::sin(angle);
          }
          xi[n] = { g[0], g[1], g[2] };
          cov[0] += g[0] * g[0] / nPair;
          cov[1] += g[1] * g[1] / nPair;
          cov[2] += g[2] * g[2] / nPair;
          cov[3] += g[0] * g[1] / nPair;
          cov[4] += g[0] * g[2] / nPair;
          cov[5] += g[1] * g[2] / nPair;
        }
        cholesky(cov, s);
      } while (s[0][0] == 0.0 || s[1][1] == 0.0 || s[2][2] == 0.0);
      for (int c = 0; c < 6; ++c)
        pressure[c] = state(ijk, 4 + c) / rho;
      cholesky(pressure, t);
      for (int n = 0; n < nPair; ++n) {
        auto& g = xi[n];
        g[0] /= s[0][0];
        g[1] = (g[1] - s[1][0] * g[0]) / s[1][1];
        g[2] = (g[2] - s[2][0] * g[0] - s[2][1] * g[1]) / s[2][2];
        g = { t[0][0] * g[0], t[1][0] * g[0] + t[1][1] * g[1],
              t[2][0] * g[0] + t[2][1] * g[1] + t[2][2] * g[2] };
        xi[nPair + n] = { -g[0], -g[1], -g[2] };
      }

      auto& tile = get_particle_tile(iLev, mfi, ijk);
      int n = 0;
      for (int ii = 0; ii < nPartPerCell[ix_]; ++ii)
        for (int jj = 0; jj < nPartPerCell[iy_]; ++jj)
          for (int kk = 0; kk < nz; ++kk, ++n) {
            const IntVect sub{ AMREX_D_DECL(ii, jj, kk) };
            auto p = make_particle();
            for (int d = 0; d < nDim; ++d)
              p.pos(d) = plo[iLev][d] +
                         dx[iLev][d] *
                             (ijk[d] + (sub[d] + rngPos()) / nPartPerCell[d]);
            p.rdata(iup_) = state(ijk, 1) + xi[n][0];
            p.rdata(ivp_) = state(ijk, 2) + xi[n][1];
            p.rdata(iwp_) = state(ijk, 3) + xi[n][2];
            p.rdata(iqp_) = qomSign * rho / mass * volume / np;
            set_ids(p);
            tile.push_back(p);
          }
    }
  }
}

//==========================================================
template <int NStructReal, int NStructInt>
void Particles<NStructReal, NStructInt>::drift(Real dt) {
  for (int iLev = 0; iLev < n_lev(); ++iLev)
    for (PIter pti(*this, iLev); pti.isValid(); ++pti)
      for (auto& p : pti.GetArrayOfStructs()) {
        const Real vel[3] = { p.rdata(iup_), p.rdata(ivp_), p.rdata(iwp_) };
        for (int d = 0; d < nDim; ++d)
          p.pos(d) += dt * vel[d];
      }
  redistribute_particles();
}

#define INSTANTIATE_PARTICLES_INIT(T)                                          \
  template void T::add_center_moments(MultiFab&, Real, int);                   \
  template void T::sample_fluid_state(const MultiFab&, int);                   \
  template void T::sample_fluid_cells(const MultiFab&, const iMultiFab&, int); \
  template void T::drift(Real);                                                \
  template void T::add_particles_domain(bool, const MultiFab*);                \
  template int T::add_particles_cell(                                          \
      const int, const MFIter&, const IntVect, const FluidInterface*, bool,    \
      IntVect, const Vel&, Real, Real, Vector<T::ParticleType>*);              \
  template void T::inject_emission_shell(                                      \
      const Vector<MultiFab>&, Real, int, const Real*, const std::vector<T*>&, \
      const std::vector<Real>&, const std::vector<Real>&);                     \
  template void T::inject_reservoir_shell(                                     \
      const Vector<MultiFab>&, Real, Real, Real, int, const Real*, Real, Real, \
      bool, Real, const std::vector<T*>&, const std::vector<Real>&,            \
      const std::vector<Real>&);                                               \
  template void T::add_particles_source(                                       \
      const FluidInterface*, const FluidInterface* const, Real, IntVect,       \
      const bool, const bool, const Real);                                     \
  template void T::add_source_particles(std::unique_ptr<PicParticles>&,        \
                                        IntVect, const bool);

INSTANTIATE_PARTICLES_INIT(PicParticles)
#undef INSTANTIATE_PARTICLES_INIT
