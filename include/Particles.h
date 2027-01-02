#ifndef _PARTICLES_H_
#define _PARTICLES_H_

#include <cmath>
#include <cstdint>
#include <functional>
#include <limits>
#include <map>
#include <memory>

#include <AMReX_AmrCore.H>
#include <AMReX_AmrParticles.H>
#include <AMReX_CoordSys.H>

#include "Array1D.h"
#include "BC.h"
#include "Bit.h"
#include "Constants.h"
#include "FluidInterface.h"
#include "GridUtility.h"
#include "ParticlePusher.h"
#include "RandNum.h"
#include "RandNumHD.h"
#include "SourceInterface.h"
#include "TimeCtr.h"

struct DepositBoxMeta {
  int gridIdx = 0;
  int np = 0;
  int partOff = 0;
  int binOff = 0;
  int nBins = 0;
  amrex::Dim3 binLo = { 0, 0, 0 };
  amrex::Dim3 binLen = { 1, 1, 1 };
};

struct DepositColorBoxMeta {
  int bi = 0;
  int iFirst = 0;
  int jFirst = 0;
  int kFirst = 0;
  int nxC = 0;
  int nyC = 0;
  int nzC = 0;
  int cellOff = 0;
};

// Persistent per-species GPU scratch for CUB cell-binned moment deposition.
struct FleksDepositScratch {
  amrex::Gpu::DeviceVector<std::uint32_t> keysIn;
  amrex::Gpu::DeviceVector<std::uint32_t> keysOut;
  amrex::Gpu::DeviceVector<int> valsIn;
  amrex::Gpu::DeviceVector<int> valsOut;
  amrex::Gpu::DeviceVector<int> cellStart;
  amrex::Gpu::DeviceVector<int> cellEnd;
  amrex::Gpu::DeviceVector<amrex::Real> cellEnergy;
  amrex::Gpu::DeviceVector<std::uint8_t> cubTemp;
  amrex::Gpu::DeviceVector<DepositBoxMeta> dBoxMeta;
  amrex::Gpu::DeviceVector<DepositColorBoxMeta> dColorMeta;
  amrex::Gpu::DeviceVector<std::uintptr_t> dPartPtrs;
  amrex::Gpu::DeviceVector<amrex::Array4<amrex::Real> > dMomArrs;
  amrex::Gpu::DeviceVector<amrex::Real> dFallbackEnergy;
  amrex::Gpu::PinnedVector<DepositBoxMeta> hBoxMeta;
  amrex::Gpu::PinnedVector<DepositColorBoxMeta> hColorMeta;
  amrex::Gpu::PinnedVector<std::uintptr_t> hPartPtrs;
  amrex::Gpu::PinnedVector<amrex::Array4<amrex::Real> > hMomArrs;
};

struct ResampleBoxGpuMeta {
  int gridIdx = 0;
  int np = 0;
  int partOff = 0;
  int binOff = 0;
  int nBins = 0;
  amrex::Dim3 lo = { 0, 0, 0 };
  amrex::Dim3 len = { 1, 1, 1 };
};

struct ResampleSortKey {
  amrex::Real qAbs;
  amrex::Real x;
  amrex::Real u;
  int ip;
};

struct MergeParticle {
  amrex::Real x;
  amrex::Real y;
#if (AMREX_SPACEDIM > 2)
  amrex::Real z;
#endif
  amrex::Real u;
  amrex::Real v;
  amrex::Real w;
  amrex::Real q;
  int ip;
};

// Persistent per-species GPU scratch for level-batched resampling.
template <class ParticleType> struct FleksResampleScratch {
  amrex::Gpu::DeviceVector<int> cellBin;
  amrex::Gpu::DeviceVector<int> cellCount;
  amrex::Gpu::DeviceVector<amrex::Real> cellMass;
  amrex::Gpu::DeviceVector<amrex::Real> cellMaxQ;
  amrex::Gpu::DeviceVector<int> selCount;
  amrex::Gpu::DeviceVector<int> selOff;
  amrex::Gpu::DeviceVector<int> addCount;
  amrex::Gpu::DeviceVector<int> addOff;
  amrex::Gpu::DeviceVector<int> cellFlag;
  amrex::Gpu::DeviceVector<int> selCellOff;
  amrex::Gpu::DeviceVector<int> curPos;
  amrex::Gpu::DeviceVector<ResampleSortKey> selKeys;
  amrex::Gpu::DeviceVector<MergeParticle> mergeParts;
  amrex::Gpu::DeviceVector<int> selCellList;
  amrex::Gpu::DeviceVector<int> dMergeMeta;
  amrex::Gpu::DeviceVector<int> dBoxAddCnt;
  amrex::Gpu::DeviceVector<std::size_t> dBoxNewOff;
  amrex::Gpu::DeviceVector<std::size_t> dBoxOldN;
  amrex::Gpu::DeviceVector<ResampleBoxGpuMeta> dBoxMeta;
  amrex::Gpu::DeviceVector<std::uintptr_t> dPartPtrs;
  amrex::Gpu::DeviceVector<amrex::Array4<int const> > dTppcArrs;
  amrex::Gpu::DeviceVector<amrex::Array4<int const> > dStatusArrs;
  amrex::Gpu::DeviceVector<int> idx;
  amrex::Gpu::DeviceVector<ParticleType> devBuf;

  amrex::Gpu::PinnedVector<ResampleBoxGpuMeta> hBoxMeta;
  amrex::Gpu::PinnedVector<std::uintptr_t> hPartPtrs;
  amrex::Gpu::PinnedVector<amrex::Array4<int const> > hTppcArrs;
  amrex::Gpu::PinnedVector<amrex::Array4<int const> > hStatusArrs;
  amrex::Gpu::PinnedVector<int> hBoxAddCnt;
  amrex::Gpu::PinnedVector<int> hMergeMeta;
  amrex::Gpu::PinnedVector<std::size_t> hBoxNewOff;
  amrex::Gpu::PinnedVector<std::size_t> hBoxOldN;
  amrex::Gpu::PinnedVector<int> hostSelCount;
  amrex::Gpu::PinnedVector<int> hostIdx;
  amrex::Gpu::PinnedVector<ParticleType> hostBuf;
  amrex::Gpu::PinnedVector<ParticleType> hostNewBuf;

  amrex::Vector<amrex::IntVect> cells;
  amrex::Vector<int> nPart;
  amrex::Vector<int> boxCellOff;
  amrex::Vector<int> boxCellCnt;
  amrex::Vector<int> boxSelOff;
  amrex::Vector<int> boxSelCnt;
};

class InitialCondition; // forward: Particles only stores a non-owning pointer
class DiscontinuityBoundaryManager;

enum class CrossSection { LS = 0, MT };

enum class PartMode { PIC = 0, Neutral, SEP };

struct PID {
  int cpu;
  int id;
  bool flag;

  // This function is used by c++ STL algorithms.
  bool operator<(const PID& t) const {
    bool lt = cpu < t.cpu;

    if (cpu == t.cpu)
      lt = id < t.id;

    return lt;
  }

  bool operator==(const PID& t) const { return cpu == t.cpu && id == t.id; }
};

struct Vel {
  amrex::Real vth = 0.0;
  amrex::Real vx = 0.0;
  amrex::Real vy = 0.0;
  amrex::Real vz = 0.0;
  amrex::Real nDens = -1.0; // >= 0 overrides fluid density
  int tag = -1;             // species ID (-1 = unset)

  Vel() = default;
};

struct OHIon {
  amrex::Real rAnalytic = 0;
  amrex::Real rCutoff = 0;
  amrex::Real swRho = 0;
  amrex::Real swT = 0;
  amrex::Real swU = 0;
  bool doGetFromOH = false;
};

struct IDs {
  int id;
  int supID;
};

class ParticlesInfo {
public:
  amrex::IntVect nPartPerCell = { AMREX_D_DECL(6, 6, 6) };

  bool isParticleLocationRandom = true;
  bool isPPVconstant = false;
  // #CONSTANTPPV: lower limit of the particles per cell and dimension on the
  // refined levels (1 = the plain constant particles per volume).
  int minPPCPerDim = 1;
  bool doPreSplitting = false;

  bool fastMerge = false;
  bool mergeLight = false;

  int nPartCombine = 6;
  int nPartNew = 5;
  int nMergeTry = 3;

  amrex::Real mergeThresholdDistance = 0.6;
  amrex::Real velBinBufferSize = 0.125;

  amrex::Real mergeRatioMax = 1.5;
  amrex::Real pLevRatio = 1.2;

  amrex::Real mergePartRatioMax = 10;

  // [amu/cc]
  amrex::Real vacuumIO = 0;

  PusherType pusherType = PusherType::Boris;
  bool isRelativistic = false;

  OHIon ionOH;

  // Particle boundary conditions, one entry per species.
  amrex::Vector<BoxBC<ParticleBC::Type> > pBCs;

  // Parallel to pBCs: 1 when the species had its own #PARTICLEBOXBOUNDARY
  // block, 0 when the entry is just the default.  Lets the periodic auto-fill
  // tell "the user asked for X" apart from "nothing was specified".
  amrex::Vector<char> pBCsSet;

  amrex::Vector<int> supIDs;

  int initial_sup_id(const int speciesID) const {
    if (speciesID >= 0 && speciesID < static_cast<int>(supIDs.size()))
      return supIDs[speciesID];
    return 1;
  }

  // pBCs is sized from nSpecies in Pic::post_process_param(), but Particles
  // objects can be constructed before that: TestParticles is built with a
  // throwaway default ParticlesInfo (see src/TestParticles.cpp), so its pBCs
  // is always empty.  Return the default (all-`coupled`) entry instead of
  // reading out of bounds.
  const BoxBC<ParticleBC::Type>& particle_bc(const int speciesID) const {
    static const BoxBC<ParticleBC::Type> bcDefault;
    if (speciesID < 0 || speciesID >= static_cast<int>(pBCs.size()))
      return bcDefault;
    return pBCs[speciesID];
  }
};

//===========================================================================
/// Parameter container for the test-particle (ParticleTracker) component.
///
/// Holds all test particle settings parsed by Domain during read_param();
/// ParticleTracker reads its configuration back from this object.
/// Species-dependent quantities are resolved in post_process_param().
//===========================================================================
class ParticleTrackerInfo {
public:
  amrex::IntVect nTPPerCell = { AMREX_D_DECL(1, 1, 1) };
  amrex::IntVect nTPIntervalCell = { AMREX_D_DECL(1, 1, 1) };

  std::string sIOUnit = "planet";
  bool isRelativistic = false;
  PusherType pusherType = PusherType::Boris;
  std::string sOutputVars = "";
  int nRecordFlush = nPTRecord;

  amrex::Vector<std::string> listFiles;
  bool doInitFromPIC = false;

  // Test-particle velocity states.  Optionally given in SI units and
  // converted to normalized units during read_param() via fi->get_Si2NoV().
  amrex::Vector<Vel> tpStates;

  std::string sRegion = "";

  // Sized to the number of species in post_process_param(); filled by #TPSAVE.
  amrex::Vector<int> dnSave;
  amrex::Vector<amrex::Real> dtSave;
  amrex::Vector<amrex::Real> launchThreshold;

  // Per-species particle counts used by restart (#TESTPARTICLENUMBER).
  amrex::Vector<unsigned long int> initPartNumber;

  void set_fluid_interface(FluidInterface* in) { fi = in; }

  void read_param(const std::string& command, ReadParam& param) {
    if (command == "#TPPARTICLES") {
      param.read_var("npcelx", nTPPerCell[ix_]);
      param.read_var("npcely", nTPPerCell[iy_]);
      if (nDim == 3)
        param.read_var("npcelz", nTPPerCell[iz_]);
    } else if (command == "#TPCELLINTERVAL") {
      param.read_var("nIntervalX", nTPIntervalCell[ix_]);
      param.read_var("nIntervalY", nTPIntervalCell[iy_]);
      if (nDim == 3)
        param.read_var("nIntervalZ", nTPIntervalCell[iz_]);
    } else if (command == "#TPREGION") {
      param.read_var("region", sRegion);
    } else if (command == "#TPSAVE") {
      int iSpecies;
      param.read_var("iSpecies", iSpecies);
      if (iSpecies < 0)
        amrex::Abort(
            "Error [ParticleTrackerInfo]: iSpecies must be >= 0 in #TPSAVE.");
      // Defer the final bounds check against nSpecies to post_process_param();
      // grow the vectors here so #TPSAVE may appear before #PLASMA.
      if (iSpecies >= (int)dnSave.size())
        dnSave.resize(iSpecies + 1, 10);
      if (iSpecies >= (int)launchThreshold.size())
        launchThreshold.resize(iSpecies + 1, 0.5);
      param.read_var("IOUnit", sIOUnit);
      param.read_var("dnSave", dnSave[iSpecies]);
      param.read_var("launchThreshold", launchThreshold[iSpecies]);
    } else if (command == "#TPSAVEAT") {
      int iSpecies;
      param.read_var("iSpecies", iSpecies);
      if (iSpecies < 0)
        amrex::Abort(
            "Error [ParticleTrackerInfo]: iSpecies must be >= 0 in #TPSAVEAT.");
      if (iSpecies >= (int)dtSave.size())
        dtSave.resize(iSpecies + 1, -1.0);
      param.read_var("dtSave", dtSave[iSpecies]);
    } else if (command == "#TPRELATIVISTIC") {
      param.read_var("isRelativistic", isRelativistic);
    } else if (command == "#TPPUSHER") {
      std::string sPusher;
      param.read_var("pusherType", sPusher);
      pusherType = parse_pusher_type(sPusher);
    } else if (command == "#TPOUTPUT") {
      param.read_var("outputVars", sOutputVars);
      param.read_var("nRecordFlush", nRecordFlush);
      if (nRecordFlush <= 0)
        amrex::Abort("Error [ParticleTrackerInfo]: nRecordFlush must be > 0 "
                     "in #TPOUTPUT.");
    } else if (command == "#TPSTATESI") {
      if (!fi)
        amrex::Abort("Error [ParticleTrackerInfo]: #TPSTATESI requires a "
                     "FluidInterface to be set.");
      amrex::Real si2noV = fi->get_Si2NoV();
      int nState;
      param.read_var("nState", nState);
      tpStates.clear();
      tpStates.reserve(nState);
      for (int i = 0; i < nState; ++i) {
        Vel state;
        param.read_var("iSpecies", state.tag);
        param.read_var("vth", state.vth);
        param.read_var("vx", state.vx);
        param.read_var("vy", state.vy);
        param.read_var("vz", state.vz);
        state.vth *= si2noV;
        state.vx *= si2noV;
        state.vy *= si2noV;
        state.vz *= si2noV;
        tpStates.push_back(state);
      }
    } else if (command == "#TPINITFROMPIC") {
      param.read_var("doInitFromPIC", doInitFromPIC);
      if (doInitFromPIC) {
        int nList;
        param.read_var("nList", nList);
        listFiles.clear();
        listFiles.reserve(nList);
        for (int i = 0; i < nList; ++i) {
          std::string s;
          param.read_var("list", s);
          listFiles.push_back(s);
        }
      }
    } else if (command == "#TESTPARTICLENUMBER") {
      initPartNumber.clear();
      int nS = fi ? fi->get_nS() : 0;
      for (int iPart = 0; iPart < nS; iPart++) {
        unsigned long int num;
        param.read_var("Number", num);
        initPartNumber.push_back(num);
      }
    }
  }

  // Resolve species-dependent quantities.  MUST be called after fi has been
  // fully processed (fi->post_process_param) so fi->get_nS() is final.
  void post_process_param() {
    if (!fi)
      amrex::Abort("Error [ParticleTrackerInfo]: post_process_param called "
                   "before the FluidInterface was set.");
    const int nS = fi->get_nS();

    if (dnSave.empty()) {
      dnSave.assign(nS, 10);
    } else if ((int)dnSave.size() < nS) {
      dnSave.resize(nS, 10);
    } else if ((int)dnSave.size() > nS) {
      amrex::Abort("Error [ParticleTrackerInfo]: #TPSAVE iSpecies exceeds the "
                   "number of species.");
    }

    if (dtSave.empty()) {
      dtSave.assign(nS, -1.0);
    } else if ((int)dtSave.size() < nS) {
      dtSave.resize(nS, -1.0);
    } else if ((int)dtSave.size() > nS) {
      amrex::Abort(
          "Error [ParticleTrackerInfo]: #TPSAVEAT iSpecies exceeds the "
          "number of species.");
    }

    if (launchThreshold.empty()) {
      launchThreshold.assign(nS, 0.5);
    } else if ((int)launchThreshold.size() < nS) {
      launchThreshold.resize(nS, 0.5);
    } else if ((int)launchThreshold.size() > nS) {
      amrex::Abort("Error [ParticleTrackerInfo]: #TPSAVE iSpecies exceeds the "
                   "number of species.");
    }
  }

private:
  FluidInterface* fi = nullptr;
};

template <int NStructReal, int NStructInt>
class ParticlesIter : public amrex::ParIter<NStructReal, NStructInt> {
public:
  using amrex::ParIter<NStructReal, NStructInt>::ParIter;
};

// The Grid (an amrex::AmrCore) handed to the constructor is forwarded to
// AmrParticleContainer, which keeps it as its AmrParGDB. Geometries,
// DistributionMaps and BoxArrays are therefore read through that pointer: when
// the PIC or ParticleTracker grids change, the container sees the new grids
// without being told to refresh. The container must not cache them itself.

// Forward declaration.
template <int NStructReal, int NStructInt> class Particles;

using PicParticles = Particles<nPicPartReal, nPicPartInt>;
using PTParticles = PicParticles;

template <int NStructReal, int NStructInt>
class Particles : public amrex::AmrParticleContainer<NStructReal, NStructInt> {
public:
  // Since this is a template, the compiler will not search names in the base
  // class by default, and the following 'using ' statements are required.
  using ParticleType = amrex::Particle<NStructReal, NStructInt>;
  using ParticleTileType = amrex::ParticleTile<ParticleType, 0, 0>;
  using amrex::AmrParticleContainer<NStructReal, NStructInt>::Geom;
  using amrex::AmrParticleContainer<NStructReal, NStructInt>::do_tiling;
  using amrex::AmrParticleContainer<NStructReal, NStructInt>::tile_size;
  using amrex::AmrParticleContainer<NStructReal, NStructInt>::SetUseUnlink;
  using amrex::AmrParticleContainer<NStructReal, NStructInt>::GetParticles;
  using amrex::AmrParticleContainer<NStructReal, NStructInt>::MakeMFIter;
  using amrex::AmrParticleContainer<NStructReal, NStructInt>::Redistribute;
  using amrex::AmrParticleContainer<NStructReal,
                                    NStructInt>::NumberOfParticlesAtLevel;
  using amrex::AmrParticleContainer<NStructReal, NStructInt>::Checkpoint;
  using amrex::AmrParticleContainer<NStructReal, NStructInt>::Index;
  using amrex::AmrParticleContainer<NStructReal, NStructInt>::maxLevel;
  using amrex::AmrParticleContainer<NStructReal, NStructInt>::GetParGDB;

  using AoS = amrex::ArrayOfStructs<ParticleType>;

  using PIter = ParticlesIter<NStructReal, NStructInt>;

protected:
  Grid* grid = nullptr;

  FluidInterface* fi = nullptr;
  TimeCtr* tc = nullptr;

  PartMode pMode = PartMode::PIC;

  int speciesID;
  RandNum randNum;
  amrex::Real charge;
  amrex::Real mass;

  amrex::Real qom;
  int qomSign;

  amrex::IntVect nPartPerCell;

  // Fractional-particle accumulators for the inflow flux injector (see
  // inject_flux_at_inflow_faces). Key packs (iLev, iDim, side, j, k) of the
  // boundary-transverse cell; the value is the not-yet-injected fractional
  // macroparticle count carried between steps.
  std::map<int64_t, amrex::Real> injectFluxAcc;
  // Time average of the normal drift (in units of vtherm) of each
  // open face cell, keyed by (iDim, side, global transverse index).
  std::map<int64_t, amrex::Real> openFaceDrift;

  amrex::Vector<amrex::RealVect> plo, phi, dx, invDx;
  amrex::Vector<amrex::Real> invVol;

  // ------- Particle resampling begin -------
  amrex::Real mergeThresholdDistance = 0.6;
  amrex::Real velBinBufferSize = 0.125;

  // If fastMerge == false: find the particle pair that is closest to each other
  // in the phase space and try to delete the lighter one.
  // If fastMerge == true: merge nPartCombineMax particles into nPartNew with
  // Lagrange multiplier method.
  bool fastMerge = false;
  int nPartCombine = 6;
  int nPartNew = 5;
  int nMergeTry = 3;
  amrex::Real mergeRatioMax = 1.5;

  bool mergeLight = false;
  amrex::Real mergePartRatioMax = 10;

  // See set_dive_skip_near_refinement().
  bool diveSkipNearRefinement = true;
  // ------- Particle resampling end -------

  amrex::Real pLevRatio = 1.2;

  amrex::Real vacuum = 0;

  PusherType pusherType = PusherType::Boris;
  bool isRelativistic = false;

  bool isParticleLocationRandom = true;

  bool isPPVconstant = false;

  bool doPreSplitting = false;

  bool isTargetPPCDefined = false;

  BoxBC<ParticleBC::Type> bc; // particle boundary condition

  // Faces carrying a FieldBC::wave *field* boundary, indexed 2*d + {0=lo,1=hi}.
  // Set by Pic so the wave velocity kick is driven by the field boundary
  // instead of a particle-side spelling -- the particle domain has no `wave`
  // type of its own.
  bool isWaveFace[6] = { false, false, false, false, false, false };

  // Absorbing-BC tallies per face (2*d + {0=lo,1=hi}).
  amrex::Real absorbTallyCount[6] = { 0, 0, 0, 0, 0, 0 };
  // Cumulative mass (positive, as total_moments) injected through and removed
  // across each domain face (2*d + {0=lo,1=hi}), for the particle budget.
  amrex::Real faceInMass[6] = { 0, 0, 0, 0, 0, 0 };
  amrex::Real faceOutMass[6] = { 0, 0, 0, 0, 0, 0 };
  amrex::Real absorbTallyCharge[6] = { 0, 0, 0, 0, 0, 0 };
  amrex::Real absorbTallyMass[6] = { 0, 0, 0, 0, 0, 0 };

  // Tallies for the particles absorbed by the inner body (see #BODY). They
  // are kept separate from the face tallies above, which are indexed by the
  // domain face the particle left through.
  amrex::Real bodyAbsorbCount = 0;
  amrex::Real bodyAbsorbCharge = 0;
  amrex::Real bodyAbsorbMass = 0;
  // Cumulative number / mass of the particles injected at the body
  // (#IONOSPHEREEMISSION).
  amrex::Real bodyInjectCount = 0;
  amrex::Real bodyInjectMass = 0;

  // The cumulative tallies and boundary histories above, saved with the
  // particles by backup_particle_state() and rolled back if the trial push of
  // a predictor-corrector step is discarded by restore_particle_state().
  struct TallyState {
    amrex::Real absorbCount[6], absorbCharge[6], absorbMass[6];
    amrex::Real faceIn[6], faceOut[6];
    amrex::Real bodyAbsorb[3], bodyInject[2];
    std::map<int64_t, amrex::Real> fluxAcc, openDrift;
  } tallyBackup;

  void save_tallies(TallyState& t) const {
    for (int f = 0; f < 6; ++f) {
      t.absorbCount[f] = absorbTallyCount[f];
      t.absorbCharge[f] = absorbTallyCharge[f];
      t.absorbMass[f] = absorbTallyMass[f];
      t.faceIn[f] = faceInMass[f];
      t.faceOut[f] = faceOutMass[f];
    }
    t.bodyAbsorb[0] = bodyAbsorbCount;
    t.bodyAbsorb[1] = bodyAbsorbCharge;
    t.bodyAbsorb[2] = bodyAbsorbMass;
    t.bodyInject[0] = bodyInjectCount;
    t.bodyInject[1] = bodyInjectMass;
    t.fluxAcc = injectFluxAcc;
    t.openDrift = openFaceDrift;
  }

  void load_tallies(const TallyState& t) {
    for (int f = 0; f < 6; ++f) {
      absorbTallyCount[f] = t.absorbCount[f];
      absorbTallyCharge[f] = t.absorbCharge[f];
      absorbTallyMass[f] = t.absorbMass[f];
      faceInMass[f] = t.faceIn[f];
      faceOutMass[f] = t.faceOut[f];
    }
    bodyAbsorbCount = t.bodyAbsorb[0];
    bodyAbsorbCharge = t.bodyAbsorb[1];
    bodyAbsorbMass = t.bodyAbsorb[2];
    bodyInjectCount = t.bodyInject[0];
    bodyInjectMass = t.bodyInject[1];
    injectFluxAcc = t.fluxAcc;
    openFaceDrift = t.openDrift;
  }

  // AMREX uses 40 bits(it is 40! Not a typo. See AMReX_Particle.H) to store
  // p.id(), but it is converted to a 32-bit integer when saving to disk. To
  // avoid the mismatch, FLEKS set the maximum value of p.id() to 2^31-1, and
  // introduce a new integer 'supID' to avoid the overflow of p.id(). See
  // set_ids() below. In short, a FLEKS particle is identified by p.cpu(),
  // p.id() and p.idata(iSupID_).
  int supID = 1;

  OHIon ionOH;

  bool isFake2D;

public:
  AMREX_GPU_HOST_DEVICE int get_dim() const {
    return (isFake2D || nDim == 2) ? 2 : nDim;
  }

  static constexpr int iup_ = 0;
  static constexpr int ivp_ = 1;
  static constexpr int iwp_ = 2;
  static constexpr int iqp_ = 3;

  // mu = cos(theta), theta is the pitch angle.
  static constexpr int imu_ = 4;

  // Non-owning pointer to the active initial condition (owned by Pic).
  const InitialCondition* ic_ = nullptr;

  // Wave bulk-velocity kick (pos, t -> dvx,dvy,dvz), set by Pic; null = off.
  std::function<void(const amrex::Real*, amrex::Real, amrex::Real&,
                     amrex::Real&, amrex::Real&, int, int, amrex::Real)>
      waveVelocityKick = nullptr;

  // Non-owning pointer to the active planar discontinuity BC manager (owned by
  // Pic).
  const DiscontinuityBoundaryManager* discontinuityBC = nullptr;

  Particles(Grid* gridIn, FluidInterface* fluidIn, TimeCtr* tcIn,
            const int speciesIDIn, const amrex::Real chargeIn,
            const amrex::Real massIn, const ParticlesInfo& pInfo,
            const PartMode pModeIn, const InitialCondition* icIn = nullptr);

  int n_lev() const { return GetParGDB()->finestLevel() + 1; }

  int n_lev_max() const { return maxLevel() + 1; }

  // isFluid: no particles where this array is not 0 (#PICREGION).
  void add_particles_domain(bool fillAll = false,
                            const amrex::MultiFab* isFluid = nullptr);
  // Returns the number of particles added.
  int add_particles_cell(const int iLev, const amrex::MFIter& mfi,
                         const amrex::IntVect ijk,
                         const FluidInterface* interface, bool doVacuumLimit,
                         amrex::IntVect ppc = amrex::IntVect(),
                         const Vel& tpVel = Vel(), amrex::Real dt = -1,
                         amrex::Real weightScale = 1.0,
                         amrex::Vector<ParticleType>* outParticles = nullptr);
  void inject_particles_at_boundary();

  // Inflow (ParticleBC::inflow) particle boundary
  // New macroparticles are created AT the physical boundary face, their
  // normal velocity is drawn from the flux-weighted (half-space) drifting
  // Maxwellian, the transverse velocities from the corresponding Gaussians,
  // and the number injected per step matches the analytic influx of the
  // prescribed #INFLOW state.
  void inject_flux_at_inflow_faces(amrex::Real dt);

  // Open (ParticleBC::open) particle boundary
  // At each physical boundary face cell of an open face, injects the inward
  // half-flux of the local drifting Maxwellian measured one node layer inside
  // the face (zero-gradient kinetic boundary). The normal drift is averaged
  // in time per face cell and clamped to its outward part to prevent runaway.
  void inject_flux_at_open_faces(amrex::Real dt,
                                 const amrex::MultiFab& nodeMom);

  // Ionospheric emission shell (#IONOSPHEREEMISSION): add nPPC particles of
  // this species to every cell where nAdd (cell-centered, code-unit number
  // density added this step) is positive, uniformly in the cell, with a
  // Maxwellian of thermal speed vth whose radial component (from `center`)
  // is flipped outward, as the IonosphereInjector of rhybrid does.
  // When kinetic electrons are provided, creates co-located, charge-balanced
  // electron particles at the exact same positions to preserve local Gauss's
  // law.
  void inject_emission_shell(
      const amrex::Vector<amrex::MultiFab>& nAdd, amrex::Real vth, int nPPC,
      const amrex::Real* center,
      const std::vector<Particles<NStructReal, NStructInt>*>& electrons = {},
      const std::vector<amrex::Real>& elecVth = {},
      const std::vector<amrex::Real>& elecFrac = {});

  // Inner-boundary volume plasma reservoir (#BODYRESERVOIR): top up any cell
  // with buffer volume fraction `fracMF` > 0 whose effective ion/electron
  // number falls below `fracMF * nTarget * vol`, injecting co-located
  // charge-balanced particles in [rMin, rMax] around `center` at nominal
  // macro-particle weight so resampling does not fragment them.
  void inject_reservoir_shell(
      const amrex::Vector<amrex::MultiFab>& fracMF, amrex::Real nTarget,
      amrex::Real vth, amrex::Real relax, int targetPPC,
      const amrex::Real* center, amrex::Real rMin, amrex::Real rMax,
      bool outwardVel, amrex::Real ionChargeFrac,
      const std::vector<Particles<NStructReal, NStructInt>*>& electrons = {},
      const std::vector<amrex::Real>& elecVth = {},
      const std::vector<amrex::Real>& elecFrac = {},
      amrex::Vector<amrex::MultiFab>* injectedPe = nullptr,
      amrex::Real pePerNumberDensity = 0.0);

  void add_particles_source(const FluidInterface* interface,
                            const FluidInterface* const stateOH = nullptr,
                            amrex::Real dt = -1,
                            amrex::IntVect ppc = amrex::IntVect(),
                            const bool doSelectRegion = false,
                            const bool adaptivePPC = false,
                            const amrex::Real minWeightRatio = 0.0);

  // Copy particles from (ip,jp,kp) to (ig, jg, kg) and shift boundary
  // particle's coordinates accordingly.
  void outflow_bc(const amrex::MFIter& mfi, const amrex::IntVect ijkGst,
                  const amrex::IntVect ijkPhy);

  // 1) Only inject particles ONCE for one ghost cells. This function decides
  // which block injects particles. 2) bx should be a valid box 3) The cell
  // (i,j,k) can NOT be the outmost ghost cell layer!!!!
  bool do_inject_particles_for_this_cell(const amrex::Box& bx,
                                         const amrex::Array4<const int>& status,
                                         const amrex::IntVect ijk,
                                         amrex::IntVect& ijksrc);

  amrex::Real sum_moments(amrex::Vector<amrex::MultiFab>& momentsMF,
                          amrex::Vector<amrex::MultiFab>& nodeBMF,
                          amrex::Real dt, bool traceOnly = false);

  // Fold the first ghost-node layer of a node-centered deposit back into the
  // edge node at non-periodic uncoupled walls (mirror condition). isVector:
  // mf holds a 3-component vector instead of the moment layout.
  void fold_wall_ghost_nodes(amrex::MultiFab& mf, int iLev, bool isVector);

  std::array<amrex::Real, 5> total_moments(bool localOnly = false);

  // nodeB0MF is the optional frozen intrinsic magnetic field; it may be
  // nullptr, in which case only the evolved field is used.
  void calc_mass_matrix(NodeMMFab& nodeMM, amrex::MultiFab& jHat,
                        amrex::MultiFab& nodeBMF,
                        const amrex::MultiFab* nodeB0MF, amrex::MultiFab& u0MF,
                        amrex::Real dt, int iLev, bool solveInCoMov);

  void calc_mass_matrix_amr(
      NodeMMFab& nodeMM, amrex::Vector<amrex::Vector<NodeMMFab> >& nmmc,
      amrex::Vector<NodeMMFab>& nmmf, amrex::MultiFab& jHat,
      amrex::Vector<amrex::Vector<amrex::MultiFab> >& jhc,
      amrex::Vector<amrex::MultiFab>& jhf, amrex::MultiFab& nodeBMF,
      const amrex::MultiFab* nodeB0MF, amrex::MultiFab& u0MF, amrex::Real dt,
      int iLev, bool solveInCoMov,
      const amrex::Vector<amrex::iMultiFab>& cellstatus);

  void calc_jhat(amrex::MultiFab& jHat, amrex::MultiFab& nodeBMF,
                 const amrex::MultiFab* nodeB0MF, amrex::Real dt);

  // Half-volume wall scaling for jHat and the implicit mass matrix rows at
  // reflect and inflow domain faces (preserves ECsim adjointness on E_n).
  void apply_jhat_mirror(amrex::MultiFab& jHat, int iLev = 0);

  void apply_mass_matrix_mirror(NodeMMFab& nodeMM, int iLev = 0);

  // It is real 'thermal velocity'. When isFluidMoments is false, computes
  // sqrt(sum(q*v2)/sum(q)) from raw velocity-squared moments. When
  // isFluidMoments is true, computes thermal speed (plus bulk speed if
  // includeBulk is true) from fluid moments, optionally masking to active CFL
  // nodes above nFloor with all-below-floor fallback.
  amrex::Real calc_max_thermal_velocity(
      const amrex::MultiFab& momentsMF, bool isFluidMoments = false,
      bool includeBulk = true, amrex::Real nFloor = 0.0,
      const amrex::iMultiFab* cellStat = nullptr,
      const amrex::iMultiFab* nodeStat = nullptr, bool hasBody = false,
      bool hasFiner = false, amrex::Real* uFallbackOut = nullptr,
      bool* hasAboveFloorOut = nullptr) const;

  void sum_to_center(amrex::MultiFab& netChargeMF, CenterMMFab& centerMM,
                     bool doNetChargeOnly, int iLev);

  void sum_to_center_amr(amrex::MultiFab& netChargeMF, amrex::MultiFab& jc,
                         amrex::MultiFab& jf, CenterMMFab& centerMM,
                         bool doNetChargeOnly, int iLev);

  void charge_exchange(
      amrex::Real dt, FluidInterface* stateOH, FluidInterface* sourcePT2OH,
      SourceInterface* source, bool kineticSource,
      amrex::Vector<std::unique_ptr<PicParticles> >& sourceParts,
      bool doSelectRegion, int nppc, amrex::Real& maxExchangeRatio);

  /// Apply chemical loss (recombination, etc.) by reducing particle
  /// weights proportionally.  Reads per-ion loss rates from
  /// source->nodeLossFluid and reduces each particle's weight by
  /// fraction = min(lossRate * dt / rhoExisting, 1).
  void apply_loss(const SourceInterface* source, amrex::Real dt,
                  amrex::Vector<amrex::MultiFab>* recombStats = nullptr);

  std::unique_ptr<amrex::ParticleContainer<NStructReal, NStructInt> >
      backupContainer_ = nullptr;

  void backup_particle_state() {
    if (!backupContainer_) {
      backupContainer_ =
          std::make_unique<amrex::ParticleContainer<NStructReal, NStructInt> >(
              this->GetParGDB());
    }
    backupContainer_->copyParticles(*this, true);
    save_tallies(tallyBackup);
  }

  void restore_particle_state() {
    if (backupContainer_) {
      this->copyParticles(*backupContainer_, true);
      load_tallies(tallyBackup);
    }
  }

  void release_particle_backup() { backupContainer_.reset(); }

  AMREX_FORCE_INLINE void accumulate_mass_matrix_contribution(
      int iLev, const amrex::IntVect& loIdx, const amrex::RealVect& dShift,
      amrex::Real qp, amrex::Array4<RealCMM> const& mmArr) {
    const amrex::Real dx0 = dx[iLev][ix_];
    const amrex::Real dx1 = dx[iLev][iy_];
    const amrex::Real invV = invVol[iLev];
    const amrex::Real xi0 = dShift[ix_] * dx0;
    const amrex::Real eta0 = dShift[iy_] * dx1;
    const amrex::Real xi1 = dx0 - xi0;
    const amrex::Real eta1 = dx1 - eta0;
    const amrex::Real coef = std::abs(qp) * invV;
    const int iMin = loIdx[ix_];
    const int jMin = loIdx[iy_];

#if (AMREX_SPACEDIM == 2)
    alignas(32) const amrex::Real wx[4] = { -eta1 * invV, -eta0 * invV,
                                            eta1 * invV, eta0 * invV };
    alignas(32) const amrex::Real wy[4] = { -xi1 * invV, xi1 * invV,
                                            -xi0 * invV, xi0 * invV };
    constexpr int off2D[4] = { 0, 1, 3, 4 };
    for (int n1 = 0; n1 < 4; ++n1) {
      const int di1 = n1 >> 1;
      const int dj1 = n1 & 1;
      const amrex::Real wx1 = coef * wx[n1];
      const amrex::Real wy1 = coef * wy[n1];
      alignas(32) amrex::Real dot[4];
#pragma omp simd
      for (int n2 = 0; n2 < 4; ++n2) {
        dot[n2] = wx1 * wx[n2] + wy1 * wy[n2];
      }
      amrex::Real* AMREX_RESTRICT d =
          mmArr(iMin + di1, jMin + dj1, 0).data + (4 - off2D[n1]);
      d[0] += dot[0];
      d[1] += dot[1];
      d[3] += dot[2];
      d[4] += dot[3];
    }
#else
    const amrex::Real dx2 = dx[iLev][iz_];
    const amrex::Real zeta0 = dShift[iz_] * dx2;
    const amrex::Real zeta1 = dx2 - zeta0;
    const amrex::Real zeta0V = zeta0 * invV;
    const amrex::Real zeta1V = zeta1 * invV;
    const amrex::Real eta0V = eta0 * invV;
    const amrex::Real eta1V = eta1 * invV;
    const int kMin = loIdx[iz_];

    alignas(32) const amrex::Real wx[8] = { -eta1 * zeta1V, -eta1 * zeta0V,
                                            -eta0 * zeta1V, -eta0 * zeta0V,
                                            eta1 * zeta1V,  eta1 * zeta0V,
                                            eta0 * zeta1V,  eta0 * zeta0V };
    alignas(32)
        const amrex::Real wy[8] = { -xi1 * zeta1V, -xi1 * zeta0V, xi1 * zeta1V,
                                    xi1 * zeta0V,  -xi0 * zeta1V, -xi0 * zeta0V,
                                    xi0 * zeta1V,  xi0 * zeta0V };
    alignas(32)
        const amrex::Real wz[8] = { -xi1 * eta1V, xi1 * eta1V,  -xi1 * eta0V,
                                    xi1 * eta0V,  -xi0 * eta1V, xi0 * eta1V,
                                    -xi0 * eta0V, xi0 * eta0V };
    constexpr int off3D[4] = { 0, 1, 3, 4 };
    for (int dk1 = 0; dk1 < 2; ++dk1) {
      for (int dj1 = 0; dj1 < 2; ++dj1) {
        const int n1_0 = (dj1 << 1) | dk1;
        const int n1_1 = n1_0 + 4;
        const amrex::Real wx1_0 = coef * wx[n1_0];
        const amrex::Real wy1_0 = coef * wy[n1_0];
        const amrex::Real wz1_0 = coef * wz[n1_0];
        const amrex::Real wx1_1 = -wx1_0;
        const amrex::Real wy1_1 = coef * wy[n1_1];
        const amrex::Real wz1_1 = coef * wz[n1_1];
        alignas(32) amrex::Real dot0[8];
        alignas(32) amrex::Real dot1[8];
#pragma omp simd
        for (int n2 = 0; n2 < 8; ++n2) {
          const amrex::Real wx2 = wx[n2];
          const amrex::Real wy2 = wy[n2];
          const amrex::Real wz2 = wz[n2];
          dot0[n2] = wx1_0 * wx2 + wy1_0 * wy2 + wz1_0 * wz2;
          dot1[n2] = wx1_1 * wx2 + wy1_1 * wy2 + wz1_1 * wz2;
        }
        amrex::Real* AMREX_RESTRICT basePtr =
            mmArr(iMin, jMin + dj1, kMin + dk1).data + (13 - off3D[n1_0]);
        basePtr[0] += dot0[0];
        basePtr[1] += dot0[1];
        basePtr[3] += dot0[2];
        basePtr[4] += dot0[3];
        basePtr[9] += dot0[4];
        basePtr[10] += dot0[5];
        basePtr[12] += dot0[6];
        basePtr[13] += dot0[7];

        // di1 = 1 is at mmArr(iMin + 1, ...), which is +27 doubles in memory,
        // and its stencil offset is (13 - (off3D[n1_0] + 9)) = (13 -
        // off3D[n1_0]) - 9, so relative to basePtr it is at basePtr + 27 - 9 =
        // basePtr + 18!
        amrex::Real* AMREX_RESTRICT d1 = basePtr + 18;
        d1[0] += dot1[0];
        d1[1] += dot1[1];
        d1[3] += dot1[2];
        d1[4] += dot1[3];
        d1[9] += dot1[4];
        d1[10] += dot1[5];
        d1[12] += dot1[6];
        d1[13] += dot1[7];
      }
    }
#endif
  }

  void get_ion_fluid(FluidInterface* stateOH, PIter& pti, const int iLev,
                     const int iFluid, const amrex::RealVect xyz,
                     amrex::Real& rhoIon, amrex::Real& cs2Ion,
                     amrex::Real (&uIon)[nDim3]);

  // Input:
  // xyz in NO units.
  // Output:
  // rhoIon: amu/m^3
  // cs2Ion: (m/s)^2
  // uIon: m/s
  void get_analytic_ion_fluid(const amrex::RealVect xyz, amrex::Real& rhoIon,
                              amrex::Real& cs2Ion, amrex::Real (&uIon)[nDim3]);

  void add_source_particles(std::unique_ptr<PicParticles>& sourcePart,
                            amrex::IntVect ppc, const bool adaptivePPC);

  // pushStage of mover(): kPushLeapfrog kicks the velocity and drifts the
  // position by the new velocity; kPushPredictor / kPushCorrector are the two
  // stages of the predictor-corrector scheme (drift by the average of the old
  // and new velocities).
  static constexpr int kPushLeapfrog = 0;
  static constexpr int kPushPredictor = 1;
  static constexpr int kPushCorrector = 2;

  // nodeB0 is the frozen intrinsic magnetic field (see #DIPOLE /
  // #CRUSTALFIELD). It is the static part of the total field the particles are
  // pushed with and may be empty when no intrinsic field is configured.
  //
  // currentMF (optional, 3 components on the nodes): overwritten with the
  // charge-conserving (Esirkepov) current of this species over the push,
  // J = sum q dx/dt, deposited as the particles move. It satisfies
  // rho^{new} - rho^{old} = -dt div_node_to_center(J) exactly, with rho the
  // node charge averaged to the cell centers (see sum_to_center). A particle
  // may not cross more than one cell per push.
  // trialOnly: deposit the current of the push without changing the
  // particles (the predictor of the explicit predictor-corrector scheme).
  void mover(const amrex::Vector<amrex::MultiFab>& nodeE,
             const amrex::Vector<amrex::MultiFab>& nodeB,
             const amrex::Vector<amrex::MultiFab>& nodeB0,
             const amrex::Vector<amrex::MultiFab>& eBg,
             const amrex::Vector<amrex::MultiFab>& uBg, amrex::Real dt,
             amrex::Real dtNext, int pushStage = 0,
             amrex::Vector<amrex::MultiFab>* currentMF = nullptr,
             bool trialOnly = false);

  void charged_particle_mover(
      const amrex::Vector<amrex::MultiFab>& nodeE,
      const amrex::Vector<amrex::MultiFab>& nodeB,
      const amrex::Vector<amrex::MultiFab>& nodeB0,
      const amrex::Vector<amrex::MultiFab>& eBg,
      const amrex::Vector<amrex::MultiFab>& uBg, amrex::Real dt,
      amrex::Real dtNext, int pushStage = 0,
      amrex::Vector<amrex::MultiFab>* currentMF = nullptr,
      bool trialOnly = false);

  // select particles based on input supid and id
  void select_particle(amrex::Vector<std::array<int, 3> >& selectParticleIn);

  // Both the input are in the SI unit: m/s
  amrex::Real charge_exchange_dis(amrex::Real* vp, amrex::Real* vh,
                                  amrex::Real* up, amrex::Real vth,
                                  CrossSection cs);

  void sample_charge_exchange(amrex::Real* vp, amrex::Real* vh, amrex::Real* up,
                              amrex::Real vth, CrossSection cs);

  void neutral_mover(amrex::Real dt);

  // Per-level geometry, hoisted so the particle loop does not go through the
  // plo/phi/invDx vectors or Geom() per particle per dimension.
  struct LevelGeomBox {
    amrex::Real plo[3];
    amrex::Real phi[3];
    amrex::Real invDx[3];
    amrex::Real dx[3];
    // Domain length along a periodic dimension, 0 otherwise.
    amrex::Real periodicL[3];
    bool periodic[3];
    int iLev;
  };

  // Per-tile context of the position tests below (tile_size == 1: one cell).
  struct ActiveRegionBox : LevelGeomBox {
    // Real-space box of the level box the tile lives in.  Every point in it
    // lies in a valid cell, and a valid cell never carries the domain_boundary
    // bit (Grid::update_cell_status only marks level-boundary cells outside
    // the active region), so such a point is inside the active region by
    // construction.  Shrunk by a few ULP so round-off cannot claim a point
    // that belongs to a ghost cell.
    amrex::Real lo[3];
    amrex::Real hi[3];
    // Index range of the status fab: the level box grown by its ghost cells.
    int loIdx[3];
    int hiIdx[3];
  };

  LevelGeomBox make_level_geom_box(int iLev) const {
    LevelGeomBox lb;
    lb.iLev = iLev;
    for (int d = 0; d < 3; ++d) {
      lb.plo[d] = 0.0;
      lb.phi[d] = 0.0;
      lb.invDx[d] = 0.0;
      lb.dx[d] = 0.0;
      lb.periodicL[d] = 0.0;
      lb.periodic[d] = false;
    }

    const amrex::Real* const ploLoc = plo[iLev].begin();
    const amrex::Real* const phiLoc = phi[iLev].begin();
    const amrex::Real* const invDxLoc = invDx[iLev].begin();
    const amrex::Real* const dxLoc = dx[iLev].begin();

    for (int d = 0; d < nDim; ++d) {
      lb.plo[d] = ploLoc[d];
      lb.phi[d] = phiLoc[d];
      lb.invDx[d] = invDxLoc[d];
      lb.dx[d] = dxLoc[d];
      lb.periodic[d] = Geom(iLev).isPeriodic(d);
      lb.periodicL[d] = lb.periodic[d] ? (phiLoc[d] - ploLoc[d]) : 0.0;
    }

    return lb;
  }

  // Built once per FAB, outside the particle loop.
  ActiveRegionBox make_active_region_box(const LevelGeomBox& lb,
                                         const amrex::Box& validBox,
                                         const amrex::Box& statusBox) const {
    constexpr amrex::Real eps = std::numeric_limits<amrex::Real>::epsilon();

    ActiveRegionBox ab;
    static_cast<LevelGeomBox&>(ab) = lb;
    for (int d = 0; d < 3; ++d) {
      // Empty by default: an inactive dimension never accepts anything.
      ab.lo[d] = 1.0;
      ab.hi[d] = -1.0;
      ab.loIdx[d] = 0;
      ab.hiIdx[d] = 0;
    }

    for (int d = 0; d < nDim; ++d) {
      ab.loIdx[d] = statusBox.smallEnd(d);
      ab.hiIdx[d] = statusBox.bigEnd(d);

      const amrex::Real xLo = lb.plo[d] + validBox.smallEnd(d) * lb.dx[d];
      const amrex::Real xHi = lb.plo[d] + (validBox.bigEnd(d) + 1) * lb.dx[d];
      const amrex::Real tol =
          16 * eps * (std::abs(xLo) + std::abs(xHi) + lb.dx[d]);
      ab.lo[d] = std::max(lb.plo[d], xLo + tol);
      ab.hi[d] = std::min(lb.phi[d], xHi - tol);
    }

    return ab;
  }

  ActiveRegionBox make_active_region_box(int iLev, const amrex::Box& validBox,
                                         const amrex::Box& statusBox) const {
    return make_active_region_box(make_level_geom_box(iLev), validBox,
                                  statusBox);
  }

  // Cheap accept: see ActiveRegionBox.lo/hi.  No arithmetic, no status lookup.
  inline bool is_inside_valid_box(const ParticleType& p,
                                  const ActiveRegionBox& ab) const {
    return AMREX_D_TERM(p.pos(0) >= ab.lo[0] && p.pos(0) < ab.hi[0],
                        &&p.pos(1) >= ab.lo[1] && p.pos(1) < ab.hi[1],
                        &&p.pos(2) >= ab.lo[2] && p.pos(2) < ab.hi[2]);
  }

  // Cell index of `p` plus its status bitmask.  `isInside` is false when the
  // index is outside the status fab; `mask` is then 0.
  inline void locate_particle_cell(const ParticleType& p,
                                   const ActiveRegionBox& ab,
                                   amrex::Array4<int const> const& status,
                                   bool& isInside, amrex::IntVect& idx,
                                   int& mask) const {
    for (int d = 0; d < nDim; ++d) {
      const amrex::Real dShift = (p.pos(d) - ab.plo[d]) * ab.invDx[d];
      idx[d] = fastfloor(dShift);
      if (idx[d] > ab.hiIdx[d] || idx[d] < ab.loIdx[d]) {
        isInside = false;
        mask = 0;
        return;
      }
    }

    isInside = true;
    mask = status(idx);
  }

  inline void locate_particle_cell(const ParticleType& p,
                                   const ActiveRegionBox& ab,
                                   amrex::Array4<int const> const& status,
                                   bool& isInside, int& mask) const {
    amrex::IntVect idx;
    locate_particle_cell(p, ab, status, isInside, idx, mask);
  }

  struct MoveTallyDelta {
    amrex::Real faceOutMass[6] = { 0, 0, 0, 0, 0, 0 };
    amrex::Real absorbCount[6] = { 0, 0, 0, 0, 0, 0 };
    amrex::Real absorbCharge[6] = { 0, 0, 0, 0, 0, 0 };
    amrex::Real absorbMass[6] = { 0, 0, 0, 0, 0, 0 };
    amrex::Real bodyCount = 0;
    amrex::Real bodyCharge = 0;
    amrex::Real bodyMass = 0;
    bool active = false;
  };

  inline void apply_move_tally_delta(const MoveTallyDelta& d) {
    if (!d.active)
      return;
    for (int f = 0; f < 6; ++f) {
      faceOutMass[f] += d.faceOutMass[f];
      absorbTallyCount[f] += d.absorbCount[f];
      absorbTallyCharge[f] += d.absorbCharge[f];
      absorbTallyMass[f] += d.absorbMass[f];
    }
    bodyAbsorbCount += d.bodyCount;
    bodyAbsorbCharge += d.bodyCharge;
    bodyAbsorbMass += d.bodyMass;
  }

  // Compact POD boundary context for device-side particle BCs and tallies.
  struct ParticleBoundaryView {
    BoxBC<ParticleBC::Type> bc;
    bool useBody = false;
    bool isBodySphere = false;
    ParticleBC::Type bodyParticleBC = ParticleBC::absorb;
    int activeDim = 3;
    amrex::Real bodyCenter[3] = { 0.0, 0.0, 0.0 };
    amrex::Real bodyRadius = 0.0;
    amrex::Real mass = 1.0;
    amrex::Real charge = 1.0;
    amrex::Real qomSign = 1.0;
    bool isPeriodic0[3] = { false, false, false };
    amrex::Real probLo0[3] = { 0.0, 0.0, 0.0 };
    amrex::Real probHi0[3] = { 0.0, 0.0, 0.0 };
  };

  static constexpr int kDeviceTallySize = 28; // 0..26 tallies, 27 superluminal

  ParticleBoundaryView make_boundary_view() const {
    ParticleBoundaryView bv;
    bv.bc = bc;
    bv.mass = mass;
    bv.charge = charge;
    bv.qomSign = qomSign;
    if (grid != nullptr && grid->use_body()) {
      bv.useBody = true;
      bv.isBodySphere = grid->is_body_sphere();
      bv.bodyParticleBC = grid->bodyParticleBC;
      bv.activeDim = grid->get_dim();
      if (bv.isBodySphere) {
        const amrex::Real* c = grid->get_body_center();
        for (int d = 0; d < bv.activeDim; ++d)
          bv.bodyCenter[d] = c[d];
        bv.bodyRadius = grid->get_body_radius();
      }
    }
    const amrex::Real* lo = Geom(0).ProbLo();
    const amrex::Real* hi = Geom(0).ProbHi();
    for (int d = 0; d < nDim; ++d) {
      bv.isPeriodic0[d] = Geom(0).isPeriodic(d);
      bv.probLo0[d] = lo[d];
      bv.probHi0[d] = hi[d];
    }
    return bv;
  }

  void apply_device_tally(const amrex::Real tallyHost[kDeviceTallySize]) {
    MoveTallyDelta d;
    for (int f = 0; f < 6; ++f) {
      d.faceOutMass[f] = tallyHost[f];
      d.absorbCount[f] = tallyHost[6 + f];
      d.absorbCharge[f] = tallyHost[12 + f];
      d.absorbMass[f] = tallyHost[18 + f];
      if (d.faceOutMass[f] != 0 || d.absorbCount[f] != 0 ||
          d.absorbCharge[f] != 0 || d.absorbMass[f] != 0)
        d.active = true;
    }
    d.bodyCount = tallyHost[24];
    d.bodyCharge = tallyHost[25];
    d.bodyMass = tallyHost[26];
    if (d.bodyCount != 0 || d.bodyCharge != 0 || d.bodyMass != 0)
      d.active = true;
    apply_move_tally_delta(d);
  }

  AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE static bool is_inside_valid_box_dev(
      const ParticleType& p, const ActiveRegionBox& ab) {
    return AMREX_D_TERM(p.pos(0) >= ab.lo[0] && p.pos(0) < ab.hi[0],
                        &&p.pos(1) >= ab.lo[1] && p.pos(1) < ab.hi[1],
                        &&p.pos(2) >= ab.lo[2] && p.pos(2) < ab.hi[2]);
  }

  AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE static void locate_particle_cell_dev(
      const ParticleType& p, const ActiveRegionBox& ab,
      amrex::Array4<int const> const& status, bool& isInside,
      amrex::IntVect& idx, int& mask) {
    for (int d = 0; d < nDim; ++d) {
      const amrex::Real dShift = (p.pos(d) - ab.plo[d]) * ab.invDx[d];
      idx[d] = fastfloor(dShift);
      if (idx[d] > ab.hiIdx[d] || idx[d] < ab.loIdx[d]) {
        isInside = false;
        mask = 0;
        return;
      }
    }
    isInside = true;
    mask = status(idx);
  }

  AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE static amrex::Real
  calc_particle_mu_dev(amrex::Real up, amrex::Real vp, amrex::Real wp,
                       const amrex::Real (&bIn)[nDim3]) {
    amrex::Real u[nDim3] = { up, vp, wp };
    amrex::Real b[nDim3] = { bIn[0], bIn[1], bIn[2] };
    amrex::Real mu = 0;
    for (int i = 0; i < nDim; ++i)
      mu += u[i] * b[i];
    const amrex::Real bNorm = l2_norm(b, nDim3);
    const amrex::Real uNorm = l2_norm(u, nDim3);
    const amrex::Real invB = bNorm > 1e-99 ? 1.0 / bNorm : 0.0;
    const amrex::Real invU = uNorm > 1e-99 ? 1.0 / uNorm : 0.0;
    return mu * invB * invU;
  }

  AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE static void reflect_sphere_body_dev(
      ParticleType& p, const ParticleBoundaryView& bv, int iup) {
    amrex::Real dr[3] = { 0.0, 0.0, 0.0 };
    amrex::Real r2 = 0.0;
    for (int d = 0; d < bv.activeDim; ++d) {
      dr[d] = p.pos(d) - bv.bodyCenter[d];
      r2 += dr[d] * dr[d];
    }
    const amrex::Real r = std::sqrt(r2);
    if (r <= 0.0)
      return;
    const amrex::Real invR = amrex::Real(1.0) / r;
    amrex::Real n[3] = { 0.0, 0.0, 0.0 };
    for (int d = 0; d < bv.activeDim; ++d)
      n[d] = dr[d] * invR;
    const amrex::Real rNew = amrex::Real(2.0) * bv.bodyRadius - r;
    for (int d = 0; d < bv.activeDim; ++d)
      p.pos(d) = bv.bodyCenter[d] + rNew * n[d];
    amrex::Real vn = 0.0;
    for (int d = 0; d < bv.activeDim; ++d)
      vn += p.rdata(iup + d) * n[d];
    if (vn < 0.0) {
      for (int d = 0; d < bv.activeDim; ++d)
        p.rdata(iup + d) -= amrex::Real(2.0) * vn * n[d];
    }
  }

  AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE static bool
  is_inside_sphere_body_dev(const ParticleType& p,
                            const ParticleBoundaryView& bv) {
    amrex::Real r2 = 0.0;
    for (int d = 0; d < bv.activeDim; ++d) {
      const amrex::Real dr = p.pos(d) - bv.bodyCenter[d];
      r2 += dr * dr;
    }
    return r2 <= bv.bodyRadius * bv.bodyRadius;
  }

  struct AmbipolarCond {
    amrex::Real qBase;
    amrex::Real threshold;
    bool isElectron;
    AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE bool operator()(
        amrex::Real newInc) const noexcept {
      return isElectron ? ((qBase + newInc) >= threshold)
                        : ((qBase + newInc) < threshold);
    }
  };

  AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE static bool
  reflect_or_delete_particle_device(
      ParticleType& p, amrex::Array4<int const> const& status,
      const ActiveRegionBox& ab, const ParticleBoundaryView& bv,
      amrex::Array4<amrex::Real const> const& bodyQNet,
      amrex::Array4<amrex::Real> const& bodyQNetInc, amrex::Real* tallyDev,
      int iup, int iqp) {
    if (!bv.useBody && is_inside_valid_box_dev(p, ab))
      return false;

    bool isInsideBox = false;
    int cellMask = 0;
    bool isLocateValid = false;

    if (bv.useBody) {
      if (bv.bodyParticleBC == ParticleBC::reflect) {
        if (bv.isBodySphere && is_inside_sphere_body_dev(p, bv))
          reflect_sphere_body_dev(p, bv, iup);
      } else if (bv.bodyParticleBC == ParticleBC::ambipolar) {
        if (bv.isBodySphere && is_inside_sphere_body_dev(p, bv)) {
          if (bv.charge == 0.0) {
            if (tallyDev) {
              deposit_add(&tallyDev[24], amrex::Real(1.0));
              deposit_add(&tallyDev[25], bv.qomSign * p.rdata(iqp) * bv.charge);
              deposit_add(&tallyDev[26], bv.qomSign * p.rdata(iqp) * bv.mass);
            }
            return true;
          }
          amrex::IntVect idx;
          locate_particle_cell_dev(p, ab, status, isInsideBox, idx, cellMask);
          isLocateValid = true;
          const amrex::Real absQ = std::abs(p.rdata(iqp) * bv.charge);
          const bool isElectron = (bv.charge < 0.0);
          bool doAbsorb = false;
          if (isInsideBox && bodyQNet && bodyQNetInc) {
            const amrex::Real qBase = bodyQNet(idx);
            const amrex::Real delta = isElectron ? -absQ : absQ;
            const amrex::Real threshold = isElectron
                                              ? (amrex::Real(-0.5) * absQ)
                                              : (amrex::Real(2.0) * absQ);
            doAbsorb = amrex::Gpu::Atomic::If(
                &bodyQNetInc(idx), delta, amrex::Plus<amrex::Real>(),
                AmbipolarCond{ qBase, threshold, isElectron });
          }
          if (doAbsorb) {
            if (tallyDev) {
              deposit_add(&tallyDev[24], amrex::Real(1.0));
              deposit_add(&tallyDev[25], bv.qomSign * p.rdata(iqp) * bv.charge);
              deposit_add(&tallyDev[26], bv.qomSign * p.rdata(iqp) * bv.mass);
            }
            return true;
          }
          reflect_sphere_body_dev(p, bv, iup);
          isLocateValid = false;
        }
      } else {
        amrex::IntVect idx;
        locate_particle_cell_dev(p, ab, status, isInsideBox, idx, cellMask);
        isLocateValid = true;
        if (isInsideBox && bit::is_body(cellMask)) {
          if (tallyDev) {
            deposit_add(&tallyDev[24], amrex::Real(1.0));
            deposit_add(&tallyDev[25], bv.qomSign * p.rdata(iqp) * bv.charge);
            deposit_add(&tallyDev[26], bv.qomSign * p.rdata(iqp) * bv.mass);
          }
          return true;
        }
      }
    }

    for (int d = 0; d < nDim; ++d) {
      const int bcLo = bv.bc.lo[d];
      const int bcHi = bv.bc.hi[d];
      if ((bcLo == ParticleBC::absorb || bcLo == ParticleBC::inflow) &&
          p.pos(d) < ab.plo[d]) {
        if (tallyDev) {
          const int f = 2 * d;
          const amrex::Real w = p.rdata(iqp);
          const amrex::Real dm = bv.qomSign * w * bv.mass;
          deposit_add(&tallyDev[f], dm);
          deposit_add(&tallyDev[6 + f], amrex::Real(1.0));
          deposit_add(&tallyDev[12 + f], bv.qomSign * w * bv.charge);
          deposit_add(&tallyDev[18 + f], dm);
        }
        return true;
      }
      if ((bcHi == ParticleBC::absorb || bcHi == ParticleBC::inflow) &&
          p.pos(d) > ab.phi[d]) {
        if (tallyDev) {
          const int f = 2 * d + 1;
          const amrex::Real w = p.rdata(iqp);
          const amrex::Real dm = bv.qomSign * w * bv.mass;
          deposit_add(&tallyDev[f], dm);
          deposit_add(&tallyDev[6 + f], amrex::Real(1.0));
          deposit_add(&tallyDev[12 + f], bv.qomSign * w * bv.charge);
          deposit_add(&tallyDev[18 + f], dm);
        }
        return true;
      }
      if (bcLo == ParticleBC::reflect && p.pos(d) < ab.plo[d]) {
        p.pos(d) = amrex::Real(2.0) * ab.plo[d] - p.pos(d);
        p.rdata(iup + d) = -p.rdata(iup + d);
        isLocateValid = false;
      } else if (bcHi == ParticleBC::reflect && p.pos(d) > ab.phi[d]) {
        p.pos(d) = amrex::Real(2.0) * ab.phi[d] - p.pos(d);
        p.rdata(iup + d) = -p.rdata(iup + d);
        isLocateValid = false;
      }
    }

    bool isOut = false;
    if (!isLocateValid) {
      amrex::IntVect idx;
      locate_particle_cell_dev(p, ab, status, isInsideBox, idx, cellMask);
    }
    if (isInsideBox) {
      isOut = bit::is_domain_boundary(cellMask);
    } else {
      for (int d = 0; d < nDim; ++d) {
        if (!bv.isPeriodic0[d] &&
            (p.pos(d) < bv.probLo0[d] || p.pos(d) > bv.probHi0[d])) {
          isOut = true;
          break;
        }
      }
    }
    if (isOut && tallyDev) {
      for (int d = 0; d < nDim; ++d) {
        if (bv.isPeriodic0[d])
          continue;
        if (p.pos(d) < bv.probLo0[d]) {
          deposit_add(&tallyDev[2 * d], bv.qomSign * p.rdata(iqp) * bv.mass);
          break;
        }
        if (p.pos(d) > bv.probHi0[d]) {
          deposit_add(&tallyDev[2 * d + 1],
                      bv.qomSign * p.rdata(iqp) * bv.mass);
          break;
        }
      }
    }
    return isOut;
  }

  // Returns true if a pushed particle should be deleted.  `absorb` removes and
  // tallies; `reflect` mirrors; `ambipolar` gates absorption by local cell
  // charge. Only acts at iLev == 0.
  AMREX_FORCE_INLINE bool reflect_or_delete_particle(
      ParticleType& p, amrex::Array4<int const> const& status,
      const ActiveRegionBox& ab,
      amrex::Array4<amrex::Real const> const& bodyQNet = {},
      amrex::Array4<amrex::Real> const& bodyQNetInc = {},
      MoveTallyDelta* tally = nullptr) {
    if ((grid == nullptr || !grid->use_body()) && is_inside_valid_box(p, ab))
      return false;
    return reflect_or_delete_particle_slow(p, status, ab, bodyQNet, bodyQNetInc,
                                           tally);
  }

  AMREX_NO_INLINE bool reflect_or_delete_particle_slow(
      ParticleType& p, amrex::Array4<int const> const& status,
      const ActiveRegionBox& ab,
      amrex::Array4<amrex::Real const> const& bodyQNet,
      amrex::Array4<amrex::Real> const& bodyQNetInc, MoveTallyDelta* tally) {
    // The cell location is computed at most once and shared by the #BODY test
    // and the active-region test; a reflection moves the particle and
    // invalidates it (see `isLocateValid`).
    const amrex::Real* const ploLoc = ab.plo;
    const amrex::Real* const phiLoc = ab.phi;
    bool isInsideBox = false;
    int cellMask = 0;
    bool isLocateValid = false;

    // Absorbing, reflecting, or ambipolar inner body (see #BODY).
    if (grid != nullptr && grid->use_body()) {
      if (grid->bodyParticleBC == ParticleBC::reflect) {
        // Specular reflection on the smooth sphere: the test uses the exact
        // radius, because reflecting does not remove charge and therefore the
        // cell-staircase argument of the absorbing case does not apply.
        amrex::Real xyz[3] = { 0.0, 0.0, 0.0 };
        for (int d = 0; d < nDim; ++d)
          xyz[d] = p.pos(d);

        // The reflection moves the particle, so nothing may be cached here.
        if (grid->is_inside_body(xyz))
          reflect_particle_at_body(p);
      } else if (grid->bodyParticleBC == ParticleBC::ambipolar) {
        amrex::Real xyz[3] = { 0.0, 0.0, 0.0 };
        for (int d = 0; d < nDim; ++d)
          xyz[d] = p.pos(d);

        if (grid->is_inside_body(xyz)) {
          // Neutrals carry no electric charge; absorb freely without altering
          // the charge budget.
          if (charge == 0.0) {
            body_absorb_tally(p.rdata(iqp_), tally);
            return true;
          }

          amrex::IntVect idx;
          locate_particle_cell(p, ab, status, isInsideBox, idx, cellMask);
          isLocateValid = true;

          const amrex::Real absQ = std::abs(p.rdata(iqp_) * charge);
          const bool isElectron = (charge < 0.0);

          bool doAbsorb = false;
          if (isInsideBox && bodyQNet && bodyQNetInc) {
            const amrex::Real netQ = bodyQNet(idx) + bodyQNetInc(idx);
            if (isElectron) {
              // Electron absorbs only to neutralize previously absorbed ions in
              // this cell
              if (netQ >= 0.5 * absQ) {
                bodyQNetInc(idx) -= absQ;
                doAbsorb = true;
              }
            } else {
              // Ion absorbs only if net unneutralized ion charge in this cell
              // has not exceeded the cap
              if (netQ < 1.0 * absQ) {
                bodyQNetInc(idx) += absQ;
                doAbsorb = true;
              }
            }
          }

          if (doAbsorb) {
            body_absorb_tally(p.rdata(iqp_), tally);
            return true;
          } else {
            // Reflect specularly off the cylinder/sphere surface
            reflect_particle_at_body(p);
            isLocateValid = false;
          }
        }
      } else {
        locate_particle_cell(p, ab, status, isInsideBox, cellMask);
        isLocateValid = true;

        if (isInsideBox && bit::is_body(cellMask)) {
          body_absorb_tally(p.rdata(iqp_), tally);
          return true;
        }
      }
    }

    for (int d = 0; d < nDim; ++d) {
      const int bcLo = bc.lo[d];
      const int bcHi = bc.hi[d];
      // Absorbing and inflow faces remove particles that cross outward,
      // tallying the lost charge/mass per face.
      if ((bcLo == ParticleBC::absorb || bcLo == ParticleBC::inflow) &&
          p.pos(d) < ploLoc[d]) {
        absorb_tally(2 * d, p.rdata(iqp_), tally);
        return true;
      }
      if ((bcHi == ParticleBC::absorb || bcHi == ParticleBC::inflow) &&
          p.pos(d) > phiLoc[d]) {
        absorb_tally(2 * d + 1, p.rdata(iqp_), tally);
        return true;
      }
      // Specular reflection: mirror position and normal velocity.
      if (bcLo == ParticleBC::reflect && p.pos(d) < ploLoc[d]) {
        p.pos(d) = 2.0 * ploLoc[d] - p.pos(d);
        p.rdata(iup_ + d) = -p.rdata(iup_ + d);
        isLocateValid = false;
      } else if (bcHi == ParticleBC::reflect && p.pos(d) > phiLoc[d]) {
        p.pos(d) = 2.0 * phiLoc[d] - p.pos(d);
        p.rdata(iup_ + d) = -p.rdata(iup_ + d);
        isLocateValid = false;
      }
    }

    const bool isOut = !isLocateValid
                           ? is_outside_active_region(p, status, ab)
                           : (isInsideBox ? bit::is_domain_boundary(cellMask)
                                          : is_outside_active_region(p, ab));
    if (isOut)
      face_exit_tally(p, tally);
    return isOut;
  }

  // Tally the mass of a particle deleted beyond a domain face. A periodic
  // direction is skipped: crossing it wraps, it is not a loss.
  inline void face_exit_tally(const ParticleType& p,
                              MoveTallyDelta* tally = nullptr) {
    const amrex::Real* lo = Geom(0).ProbLo();
    const amrex::Real* hi = Geom(0).ProbHi();
    for (int d = 0; d < nDim; ++d) {
      if (Geom(0).isPeriodic(d))
        continue;
      if (p.pos(d) < lo[d]) {
        const amrex::Real dm = qomSign * p.rdata(iqp_) * mass;
        if (tally) {
          tally->faceOutMass[2 * d] += dm;
          tally->active = true;
        } else {
          faceOutMass[2 * d] += dm;
        }
        return;
      }
      if (p.pos(d) > hi[d]) {
        const amrex::Real dm = qomSign * p.rdata(iqp_) * mass;
        if (tally) {
          tally->faceOutMass[2 * d + 1] += dm;
          tally->active = true;
        } else {
          faceOutMass[2 * d + 1] += dm;
        }
        return;
      }
    }
  }

  // Tally an absorbed particle per face (2*d + {0=lo,1=hi}).
  inline void absorb_tally(int face, amrex::Real weight,
                           MoveTallyDelta* tally = nullptr) {
    if (tally) {
      tally->faceOutMass[face] += qomSign * weight * mass;
      tally->absorbCount[face] += 1.0;
      tally->absorbCharge[face] += qomSign * weight * charge;
      tally->absorbMass[face] += qomSign * weight * mass;
      tally->active = true;
    } else {
      faceOutMass[face] += qomSign * weight * mass;
      absorbTallyCount[face] += 1.0;
      absorbTallyCharge[face] += qomSign * weight * charge;
      absorbTallyMass[face] += qomSign * weight * mass;
    }
  }

  // Specular reflection on the smooth body surface (#BODYBOUNDARY reflect);
  // unlike absorption it keeps the particle, so nothing is tallied.
  inline void reflect_particle_at_body(ParticleType& p) {
    if (grid == nullptr)
      return;

    const int activeDim = grid->get_dim();

    if (grid->is_body_sphere()) {
      const amrex::Real* c = grid->get_body_center();
      const amrex::Real radius = grid->get_body_radius();

      amrex::Real dr[3] = { 0.0, 0.0, 0.0 };
      for (int d = 0; d < activeDim; ++d)
        dr[d] = p.pos(d) - c[d];

      amrex::Real r2 = 0.0;
      for (int d = 0; d < activeDim; ++d)
        r2 += dr[d] * dr[d];

      const amrex::Real r = std::sqrt(r2);
      if (r <= 0.0)
        return; // Degenerate (particle at the center): leave it unchanged.

      const amrex::Real invR = 1.0 / r;
      amrex::Real n[3] = { 0.0, 0.0, 0.0 };
      for (int d = 0; d < activeDim; ++d)
        n[d] = dr[d] * invR;

      // Mirror the radial position about the surface.
      const amrex::Real rNew = 2.0 * radius - r;
      for (int d = 0; d < activeDim; ++d)
        p.pos(d) = c[d] + rNew * n[d];

      // Only an inward velocity is reversed; an outward one is kept.
      amrex::Real vn = 0.0;
      for (int d = 0; d < activeDim; ++d)
        vn += p.rdata(iup_ + d) * n[d];

      if (vn < 0.0) {
        for (int d = 0; d < activeDim; ++d)
          p.rdata(iup_ + d) -= 2.0 * vn * n[d];
      }
      return;
    }

    amrex::Real xyz[3] = { 0.0, 0.0, 0.0 };
    for (int d = 0; d < nDim; ++d)
      xyz[d] = p.pos(d);

    const BodyQuery q = grid->query_body(xyz);
    amrex::Real n2 = 0.0;
    for (int d = 0; d < activeDim; ++d)
      n2 += q.normal[d] * q.normal[d];
    if (n2 <= 0.0)
      return;

    // Mirror across the closest surface point: x' = 2 * closest - x.
    amrex::Real xNew[3] = { xyz[0], xyz[1], xyz[2] };
    for (int d = 0; d < activeDim; ++d)
      xNew[d] = 2.0 * q.closest[d] - xyz[d];

    // Concave-corner / composed-body guard: iterate projection until outside.
    amrex::Real nRefl[3] = { q.normal[0], q.normal[1], q.normal[2] };
    amrex::Real dxMin = grid->Geom(0).CellSize(0);
    for (int d = 1; d < activeDim; ++d)
      dxMin = std::min(dxMin, grid->Geom(0).CellSize(d));

    for (int iter = 0; iter < 8 && grid->is_inside_body(xNew); ++iter) {
      const BodyQuery qCur = (iter == 0) ? q : grid->query_body(xNew);
      amrex::Real nCur2 = 0.0;
      for (int d = 0; d < activeDim; ++d)
        nCur2 += qCur.normal[d] * qCur.normal[d];
      if (nCur2 <= 0.0)
        break;
      const amrex::Real eps = 1.0e-5 * dxMin * (iter + 1);
      for (int d = 0; d < activeDim; ++d) {
        xNew[d] = qCur.closest[d] + eps * qCur.normal[d];
        nRefl[d] = qCur.normal[d];
      }
    }

    for (int d = 0; d < activeDim; ++d)
      p.pos(d) = xNew[d];

    amrex::Real vn = 0.0;
    for (int d = 0; d < activeDim; ++d)
      vn += p.rdata(iup_ + d) * nRefl[d];

    if (vn < 0.0) {
      for (int d = 0; d < activeDim; ++d)
        p.rdata(iup_ + d) -= 2.0 * vn * nRefl[d];
    }
  }

  // Tally a particle absorbed by the inner body (see #BODY).
  inline void body_absorb_tally(amrex::Real weight,
                                MoveTallyDelta* tally = nullptr) {
    if (tally) {
      tally->bodyCount += 1.0;
      tally->bodyCharge += qomSign * weight * charge;
      tally->bodyMass += qomSign * weight * mass;
      tally->active = true;
    } else {
      bodyAbsorbCount += 1.0;
      bodyAbsorbCharge += qomSign * weight * charge;
      bodyAbsorbMass += qomSign * weight * mass;
    }
  }

  void update_position_to_half_stage(const amrex::MultiFab& nodeEMF,
                                     const amrex::MultiFab& nodeBMF,
                                     amrex::Real dt);

  void convert_to_fluid_moments(amrex::Vector<amrex::MultiFab>& momentsMF,
                                bool traceOnly = false);

  PartMode part_mode() const { return pMode; }

  static inline bool compare_two_parts(const ParticleType& pl,
                                       const ParticleType& pr) {
    // It is non-trivial to compare floating point numbers. If there is
    // significant difference between the two floating point numbers, the
    // comparison is based on the floating point numbers. Otherwise, the
    // comparison is based on the integer numbers (particle ids). However,
    // different number of processors may have different results for id
    // comparison.
    if (fabs(pl.pos(ix_) - pr.pos(ix_)) >
        1e-9 * (fabs(pl.pos(ix_)) + fabs(pr.pos(ix_)))) {
      return pl.pos(ix_) > pr.pos(ix_);
    }

    if (fabs(pl.rdata(iup_) - pr.rdata(iup_)) >
        1e-9 * (fabs(pl.rdata(iup_)) + fabs(pr.rdata(iup_)))) {
      return pl.rdata(iup_) > pr.rdata(iup_);
    }

    return false;
  }

  amrex::Real cosine(ParticleType& p, amrex::Real (&bIn)[nDim3]) {
    amrex::Real u[nDim3];
    amrex::Real b[nDim3];
    for (int i = 0; i < nDim3; ++i) {
      u[i] = p.rdata(iup_ + i);
      b[i] = bIn[i];
    }
    amrex::Real mu = 0;
    for (int i = 0; i < nDim; ++i)
      mu += u[i] * b[i];

    const amrex::Real bNorm = l2_norm(b, nDim3);
    const amrex::Real uNorm = l2_norm(u, nDim3);

    const amrex::Real invB = bNorm > 1e-99 ? 1.0 / bNorm : 0;
    const amrex::Real invU = uNorm > 1e-99 ? 1.0 / uNorm : 0;

    return mu * invB * invU;
  }

  IDs get_next_ids() {
    constexpr long idMax = 2147483647L;
    long id = ParticleType::NextID();
    if (id > idMax) {
      id = 1;
      ParticleType::NextID(id);
      supID++;
    }

    IDs ids = { static_cast<int>(id), supID };
    return ids;
  }

  /**
   * @brief Creates a particle with a fully initialized object representation.
   *
   * AMReX serializes the complete particle object during redistribution,
   * including any alignment padding. Value initialization prevents undefined
   * padding bytes from entering MPI send buffers.
   */
  [[nodiscard]] static ParticleType make_particle() noexcept {
    return ParticleType{};
  }

  /**
   * @brief Sets the IDs for a particle.
   *
   * This function sets the unique ID, supplementary ID, and CPU ID for the
   * given particle.
   *
   * @param p The particle for which the IDs are to be set.
   */
  void set_ids(ParticleType& p) {
    auto ids = get_next_ids();
    p.id() = ids.id;
    p.idata(iSupID_) = ids.supID;
    p.cpu() = amrex::ParallelDescriptor::MyProc();
  }

  void reserve_id_block(int count, long& startId, int& startSupId,
                        long& wrapAt) {
    constexpr long idMax = 2147483647L;
    if (count <= 0) {
      startId = 1;
      startSupId = supID;
      wrapAt = idMax;
      return;
    }
    long first = ParticleType::NextID();
    if (first > idMax) {
      first = 1;
      ParticleType::NextID(first);
      supID++;
    }
    startId = first;
    startSupId = supID;
    const long remaining = idMax - first + 1;
    if (count <= remaining) {
      wrapAt = count + 1;
      ParticleType::NextID(first + count);
    } else {
      wrapAt = remaining;
      const long afterWrap = count - remaining;
      supID++;
      ParticleType::NextID(afterWrap + 1);
    }
  }

  int sup_id() const { return supID; }

  // -------------- Moment fluids (src/ParticlesFluid.cpp) --------------
  // Conversion from and to a moment fluid (#MOMENTFLUID). The components of a
  // state are the mass density, the velocity and the six pressure components.
  static constexpr int nFluidState = 10;
  // Add the mass, momentum and momentum flux densities of the particles to the
  // cells that contain them. No ghost cells are needed.
  void add_cell_moments(amrex::MultiFab& momentMF, int iLev);
  // Multiply the weights of the particles in a cell by a factor. A factor of 0
  // deletes them.
  void scale_weights(const amrex::MultiFab& factorMF, int iLev);
  // Add the mass, momentum and momentum flux densities of the particles at the
  // position x + shift * v to the cells, with the weights of sum_to_center().
  // stateMF needs two ghost cells, and |shift * v| must stay below one cell.
  void add_center_moments(amrex::MultiFab& stateMF, amrex::Real shift,
                          int iLev);
  // Replace the particles by a sample of the Gaussian with the density,
  // velocity and pressure tensor of every cell. The sums over a cell are exact.
  void sample_fluid_state(const amrex::MultiFab& stateMF, int iLev);
  // Add this sample in the cells with select > 0 only, which must be empty.
  void sample_fluid_cells(const amrex::MultiFab& stateMF,
                          const amrex::iMultiFab& select, int iLev);
  // Move the particles by dt * v.
  void drift(amrex::Real dt);

  // ------------- PIC region (src/ParticlesInterface.cpp) -------------
  // Add the mass flux of the next push with E at the midpoint to the nodes at
  // the interface. Call SumBoundary() afterwards. With flowMF all particles
  // have the velocity of this flow instead of their own.
  void add_interface_flux(amrex::MultiFab& nodeFlux,
                          const amrex::MultiFab& isFluid,
                          const amrex::MultiFab& nodeEMF,
                          const amrex::MultiFab& nodeBMF, amrex::Real dt,
                          int iLev, const amrex::MultiFab* flowMF = nullptr);
  // Remove the particles in the fluid cells. dtMove is the time step of their
  // positions. lostMF: mass for every face (x-, x+, y-, ...) of the PIC cell
  // that they left. gainMF: their momentum and energy density in the fluid cell
  // at this face. Both need SumBoundary() afterwards.
  void absorb_at_interface(const amrex::MultiFab& isFluid, amrex::Real dtMove,
                           amrex::MultiFab& lostMF, amrex::MultiFab& gainMF,
                           int iLev);
  // Create the particles that enter the PIC cells from the fluid stateMF, see
  // MomentFluid::get_interface_state(). nodeFlux: total mass flux on the nodes.
  // memoryMF: see MomentFluid::exchange_memory(). chargeMF: old net charge.
  void inject_at_interface(const amrex::MultiFab& isFluid,
                           const amrex::MultiFab& nodeFlux,
                           const amrex::MultiFab& stateMF,
                           const amrex::MultiFab& lostMF, amrex::Real dt,
                           amrex::Real dtMove, amrex::MultiFab& memoryMF,
                           amrex::MultiFab& gainMF, amrex::MultiFab& chargeMF,
                           int iLev);

  amrex::IntVect get_ref_ratio(const int iLev) const {
    const amrex::ParGDBBase* gdb = GetParGDB();
    return gdb->refRatio(iLev);
  }

  // This function distributes particles to proper processors and apply
  // periodic boundary conditions if needed.
  void redistribute_particles() {
    const amrex::ParGDBBase* gdb = GetParGDB();

    if (!gdb->boxArray(0).empty()) {
      // It will crash if there is no active cells.
      // With several levels AMReX's threaded Redistribute orders the moved
      // particles by thread; run it single-threaded so the result does not
      // depend on OMP_NUM_THREADS (see run_single_threaded_if).
      run_single_threaded_if(gdb->finestLevel() > 0, [&]() { Redistribute(); });
    }
  }

  long calc_random_seed(const int iLev, const amrex::IntVect ijk,
                        const amrex::IntVect nPPC) {
    amrex::IntVect nCell = Geom(iLev).Domain().size();

    int nRandom = 7;

    int nxcg = nCell[ix_];
    int nycg = nCell[iy_];
    int nzcg = 1;
    if (nDim > 2)
      nzcg = nCell[iz_];

    int iCycle = tc->get_cycle();

    int i = ijk[0];
    int j = ijk[1];
    int k = nDim > 2 ? ijk[2] : 0;

    const long nCellTotal = static_cast<long>(nxcg) * nycg * nzcg;
    if (iCycle > 0 && nCellTotal >= (1L << 20)) {
      return RandNumHD::mix_seed(speciesID, iLev, iCycle, i, j, k,
                                 static_cast<long>(product(nPPC)));
    }

    const long nCellOffset = nCellTotal * iCycle +
                             static_cast<long>(nycg) * nzcg * i +
                             static_cast<long>(nzcg) * j + k;
    const long seed = static_cast<long>(speciesID + 3) * nRandom *
                      product(nPPC) * nCellOffset;
    return seed;
  }

  // Species-independent seed for paired position sampling (e.g., neutral
  // fluid-to-PIC conversion) so ions and electrons share identical positions
  // on both small legacy grids and large grids using SplitMix64 mixing.
  long calc_position_random_seed(const int iLev, const amrex::IntVect ijk,
                                 const amrex::IntVect nPPC) {
    amrex::IntVect nCell = Geom(iLev).Domain().size();

    constexpr int nRandom = 7;

    int nxcg = nCell[ix_];
    int nycg = nCell[iy_];
    int nzcg = 1;
    if (nDim > 2)
      nzcg = nCell[iz_];

    int iCycle = tc->get_cycle();

    int i = ijk[0];
    int j = ijk[1];
    int k = nDim > 2 ? ijk[2] : 0;

    const long nCellTotal = static_cast<long>(nxcg) * nycg * nzcg;
    if (iCycle > 0 && nCellTotal >= (1L << 20)) {
      return RandNumHD::mix_seed(/*speciesID=*/-3, iLev, iCycle, i, j, k,
                                 static_cast<long>(product(nPPC)));
    }

    const long nCellOffset = nCellTotal * iCycle +
                             static_cast<long>(nycg) * nzcg * i +
                             static_cast<long>(nzcg) * j + k;
    return static_cast<long>(nRandom) * product(nPPC) * nCellOffset;
  }

  long set_random_seed(const int iLev, const amrex::IntVect ijk,
                       const amrex::IntVect nPPC) {
    long seed = calc_random_seed(iLev, ijk, nPPC);
    randNum.set_seed(seed);
    return seed;
  }

  const amrex::iMultiFab& cell_status(int iLev) const {
    return grid->cell_status(iLev);
  }

  const amrex::iMultiFab& node_status(int iLev) const {
    return grid->node_status(iLev);
  }

  const amrex::Vector<amrex::iMultiFab>* targetPPCSource = nullptr;

  void set_target_ppc_source(const amrex::Vector<amrex::iMultiFab>& src) {
    targetPPCSource = &src;
  }

  const amrex::iMultiFab& target_PPC(int iLev) const {
    if (targetPPCSource != nullptr) {
      return (*targetPPCSource)[iLev];
    }
    static const amrex::iMultiFab emptyMF;
    return emptyMF;
  }

  ParticleTileType& get_particle_tile(int iLev, const amrex::MFIter& mfi,
                                      const amrex::IntVect& iv) {
    amrex::Box tileBox;
    const int tileIdx =
        getTileIndex(iv, mfi.validbox(), do_tiling, tile_size, tileBox);
    return GetParticles(iLev)[std::make_pair(mfi.index(), tileIdx)];
  }

  ParticleTileType& get_particle_tile(int iLev, const amrex::MFIter& mfi) {
    return GetParticles(
        iLev)[std::make_pair(mfi.index(), mfi.LocalTileIndex())];
  }

  void set_ppc(amrex::IntVect& in) { nPartPerCell = in; };

  // Mark face `side` (0 = lo, 1 = hi) of dimension `d` as carrying a
  // FieldBC::wave field boundary; drives the wave velocity kick.
  void set_wave_face(const int d, const int side, const bool on) {
    if (d >= 0 && d < 3 && side >= 0 && side < 2)
      isWaveFace[2 * d + side] = on;
  }

  void set_is_target_ppc_defined(bool in) { isTargetPPCDefined = in; }

  inline bool is_outside_active_region(const ParticleType& p,
                                       const LevelGeomBox& lb) const {
    amrex::RealVect loc;
    for (int iDim = 0; iDim < nDim; ++iDim) {
      loc[iDim] = p.pos(iDim);
      if (lb.periodic[iDim]) {
        // Divide/std::floor only when the point is more than one domain length
        // out, which a single push cannot produce.
        const amrex::Real L = lb.periodicL[iDim];
        if (loc[iDim] < lb.plo[iDim] || loc[iDim] >= lb.phi[iDim]) {
          if (loc[iDim] >= lb.plo[iDim] - L && loc[iDim] < lb.phi[iDim] + L) {
            loc[iDim] += (loc[iDim] < lb.plo[iDim]) ? L : -L;
          } else {
            loc[iDim] -= std::floor((loc[iDim] - lb.plo[iDim]) / L) * L;
          }
        }
        if (loc[iDim] >= lb.phi[iDim]) {
          loc[iDim] = lb.plo[iDim];
        }
      } else {
        // Fast bounding-box check: if outside global [plo, phi], cannot be
        // inside activeRegion.
        if (loc[iDim] < lb.plo[iDim] || loc[iDim] > lb.phi[iDim]) {
          return true;
        }
      }
    }

    return !grid->is_inside_domain(loc.begin());
  }

  // Tile-based variant used by the hot particle loops: particles still inside
  // the level box are accepted by position, those outside the status fab fall
  // back to the geometric test above.
  inline bool is_outside_active_region(const ParticleType& p,
                                       amrex::Array4<int const> const& status,
                                       const ActiveRegionBox& ab) const {
    if (is_inside_valid_box(p, ab))
      return false;

    bool isInside = false;
    int cellMask = 0;
    locate_particle_cell(p, ab, status, isInside, cellMask);

    return isInside ? bit::is_domain_boundary(cellMask)
                    : is_outside_active_region(p, ab);
  }

  // Adds the number of particles in every cell of level iLev to component 0
  // of cost (same box array and distribution as the particles), e.g. for the
  // particle-based load balance.
  void add_particle_count(amrex::MultiFab& cost, int iLev) {
    for (PIter pti(*this, iLev); pti.isValid(); ++pti) {
      const amrex::Array4<amrex::Real>& arr = cost[pti].array();
      const amrex::Box& bx = cost[pti].box();
      for (const auto& p : pti.GetArrayOfStructs()) {
        if (p.id() < 0)
          continue;
        const amrex::IntVect iv = this->Index(p, iLev);
        if (bx.contains(iv))
          arr(iv, 0) += 1;
      }
    }
  }

  inline void label_particles_outside_active_region() {
    for (int iLev = 0; iLev < n_lev(); iLev++)
      if (NumberOfParticlesAtLevel(iLev, true, true) > 0) {
        const LevelGeomBox lb = make_level_geom_box(iLev);
        const amrex::BoxArray& ba = this->ParticleBoxArray(iLev);
        const bool emptyStatus = cell_status(iLev).empty();

        if constexpr (fleksUseGpu) {
          const ParticleBoundaryView bv = make_boundary_view();
          for (PIter pti(*this, iLev, stream_ordered_pti()); pti.isValid();
               ++pti) {
            const int np = static_cast<int>(pti.numParticles());
            if (np == 0)
              continue;
            ParticleType* const pData = pti.GetArrayOfStructs()().data();
            if (emptyStatus) {
              amrex::ParallelFor(np, [=] AMREX_GPU_DEVICE(int ip)
                                         noexcept { pData[ip].id() = -1; });
            } else {
              const amrex::Box& bx = cell_status(iLev)[pti.index()].box();
              const ActiveRegionBox ab =
                  make_active_region_box(lb, ba[pti.index()], bx);
              const amrex::Array4<int const> status =
                  cell_status(iLev)[pti.index()].const_array();
              amrex::ParallelFor(np, [=] AMREX_GPU_DEVICE(int ip) noexcept {
                ParticleType& p = pData[ip];
                if (is_inside_valid_box_dev(p, ab))
                  return;
                bool isInside = false;
                amrex::IntVect idx;
                int mask = 0;
                locate_particle_cell_dev(p, ab, status, isInside, idx, mask);
                bool isOut = false;
                if (isInside) {
                  isOut = bit::is_domain_boundary(mask);
                } else {
                  for (int d = 0; d < nDim; ++d) {
                    if (!bv.isPeriodic0[d] && (p.pos(d) < bv.probLo0[d] ||
                                               p.pos(d) > bv.probHi0[d])) {
                      isOut = true;
                      break;
                    }
                  }
                }
                if (isOut)
                  p.id() = -1;
              });
            }
          }
          continue;
        }

        parallel_for_cell_tiles(*this, iLev, [&](const auto& item, int) {
          AoS& particles = item.ptile->GetArrayOfStructs();
          if (emptyStatus) {
            for (auto& p : particles) {
              p.id() = -1;
            }
          } else {
            const amrex::Box& bx = cell_status(iLev)[item.grid].box();
            const ActiveRegionBox ab =
                make_active_region_box(lb, ba[item.grid], bx);
            const amrex::Array4<int const>& status =
                cell_status(iLev)[item.grid].array();

            for (auto& p : particles) {
              if (is_outside_active_region(p, status, ab)) {
                p.id() = -1;
              }
            }
          }
        });
      }
  }

  inline void label_particles_outside_active_region_general() {
    for (int iLev = 0; iLev < n_lev_max(); iLev++)
      if (NumberOfParticlesAtLevel(iLev, true, true) > 0) {
        const LevelGeomBox lb = make_level_geom_box(iLev);
        std::vector<ParticleTileType*> tiles;
        auto& plev = this->GetParticles(iLev);
        tiles.reserve(plev.size());
        for (auto& kv : plev) {
          if (kv.second.numParticles() > 0)
            tiles.push_back(&kv.second);
        }
        parallel_for_host_items(
            static_cast<int>(tiles.size()),
            [&](int idx) {
              AoS& particles = tiles[idx]->GetArrayOfStructs();
              for (auto& p : particles) {
                if (p.id().is_valid() && is_outside_active_region(p, lb)) {
                  p.id() = -1;
                }
              }
            },
            true);
      }
  }

  void particlePostLocate(ParticleType& p, const amrex::ParticleLocData& pld,
                          const int /*lev*/) override {
    if (pld.m_lev < 0 || pld.m_grid < 0 ||
        !this->ParticleBoxArray(pld.m_lev)[pld.m_grid].contains(
            this->Index(p, pld.m_lev))) {
      p.id().make_invalid();
    }
  }

  // Particle resampling routines:
  void limit_weight(amrex::Real maxRatio, bool seperateVelocity = false,
                    bool useTargetPPC = false);

  void split(amrex::Real limit, bool seperateVelocity = false,
             bool useTargetPPC = false);

  void split_particles_by_velocity(
      amrex::Vector<ParticleType*>& plist,
      amrex::Vector<ParticleType>& newparticles, RandNum* rng = nullptr,
      bool assignIds = true,
      amrex::Vector<ParticleType*>* splitParents = nullptr);
  bool split_by_seperate_velocity(ParticleType& p1, ParticleType& p2,
                                  ParticleType& p3, ParticleType& p4,
                                  RandNum* rng = nullptr,
                                  bool assignIds = true);

  void merge(amrex::Real limit, bool useTargetPPC = false);

  // Generic tool: add a circularly-polarized velocity perturbation to every
  // particle already in the container:
  //   dv_y += ampY * cos(kx * x),   dv_z += ampZ * sin(kx * x).
  // Names no test case; an InitialCondition plug-in that needs to perturb an
  // existing particle population (rather than seed it at creation time via the
  // per-particle hooks) can call this.
  void add_velocity_perturbation(amrex::Real ampY, amrex::Real ampZ,
                                 amrex::Real kx);
  bool merge_particles_fast(int iLev, ParticleType* particles,
                            amrex::Vector<int>& partIdx,
                            amrex::Vector<int>& idx_I, int nPartCombine,
                            int nPartNew, amrex::Vector<amrex::Real>& x,
                            long seed);

  bool merge_particles_accurate(int iLev, ParticleType* particles,
                                amrex::Vector<int>& partIdx,
                                amrex::Vector<int>& idx_I, int nPartCombine,
                                int nPartNew, amrex::Vector<amrex::Real>& x,
                                amrex::Real velNorm);

  void divE_correct_position(const amrex::Vector<amrex::MultiFab>& phiMF,
                             int iLev, amrex::Long* nClampedOut = nullptr,
                             amrex::Long* nCheckedOut = nullptr,
                             const amrex::MultiFab* isFluid = nullptr);

  // False: the div(E) correction also moves the particles next to a
  // resolution change (single-solve correction, #DIVE useSingleSolve).
  void set_dive_skip_near_refinement(bool doSkip) {
    diveSkipNearRefinement = doSkip;
  }

  bool is_neutral() const { return charge == 0; };

  int get_speciesID() const { return speciesID; }
  amrex::Real get_charge() const { return charge; }
  amrex::Real get_mass() const { return mass; }
  amrex::Real get_vacuum() const { return vacuum; }
  const BoxBC<ParticleBC::Type>& get_bc() const { return bc; }

  // Particle budget per face (2*d + {0=lo,1=hi}).
  amrex::Real get_face_in_mass(int face) const { return faceInMass[face]; }
  amrex::Real get_face_out_mass(int face) const { return faceOutMass[face]; }

  // Tallies for the particles absorbed by the inner body (see #BODY).
  amrex::Real get_body_absorb_count() const { return bodyAbsorbCount; }
  amrex::Real get_body_absorb_charge() const { return bodyAbsorbCharge; }
  amrex::Real get_body_absorb_mass() const { return bodyAbsorbMass; }
  amrex::Real get_body_inject_count() const { return bodyInjectCount; }
  amrex::Real get_body_inject_mass() const { return bodyInjectMass; }

  static constexpr int kNumRestartTallies = 35;

  void get_restart_tallies(amrex::Real out[kNumRestartTallies]) const {
    int k = 0;
    out[k++] = bodyAbsorbCount;
    out[k++] = bodyAbsorbCharge;
    out[k++] = bodyAbsorbMass;
    out[k++] = bodyInjectCount;
    out[k++] = bodyInjectMass;
    for (int f = 0; f < 6; ++f)
      out[k++] = faceInMass[f];
    for (int f = 0; f < 6; ++f)
      out[k++] = faceOutMass[f];
    for (int f = 0; f < 6; ++f)
      out[k++] = absorbTallyCount[f];
    for (int f = 0; f < 6; ++f)
      out[k++] = absorbTallyCharge[f];
    for (int f = 0; f < 6; ++f)
      out[k++] = absorbTallyMass[f];
  }

  void set_restart_tallies(const amrex::Real in[kNumRestartTallies]) {
    if (in == nullptr) {
      bodyAbsorbCount = 0;
      bodyAbsorbCharge = 0;
      bodyAbsorbMass = 0;
      bodyInjectCount = 0;
      bodyInjectMass = 0;
      for (int f = 0; f < 6; ++f) {
        faceInMass[f] = 0;
        faceOutMass[f] = 0;
        absorbTallyCount[f] = 0;
        absorbTallyCharge[f] = 0;
        absorbTallyMass[f] = 0;
      }
      return;
    }
    int k = 0;
    bodyAbsorbCount = in[k++];
    bodyAbsorbCharge = in[k++];
    bodyAbsorbMass = in[k++];
    bodyInjectCount = in[k++];
    bodyInjectMass = in[k++];
    for (int f = 0; f < 6; ++f)
      faceInMass[f] = in[k++];
    for (int f = 0; f < 6; ++f)
      faceOutMass[f] = in[k++];
    for (int f = 0; f < 6; ++f)
      absorbTallyCount[f] = in[k++];
    for (int f = 0; f < 6; ++f)
      absorbTallyCharge[f] = in[k++];
    for (int f = 0; f < 6; ++f)
      absorbTallyMass[f] = in[k++];
  }

  void set_relativistic(const bool& in) { isRelativistic = in; }
  void set_pusher_type(PusherType in) { pusherType = in; }
  void set_particle_bc(const BoxBC<ParticleBC::Type>& bcIn) { bc = bcIn; }

  void Write_Paraview(std::string folder = "Particles",
                      std::string particletype = "1") {
    // redistribute_particles();
    std::string command = "python "
                          "../util/AMREX/Tools/Py_util/amrex_particles_to_vtp/"
                          "amrex_binary_particles_to_vtp.py";
    Checkpoint(folder, particletype);
    command = command + " " + folder + " " + particletype;
    if (amrex::ParallelDescriptor::IOProcessor()) {
      int result = std::system(command.c_str());
      if (result != 0) {
        std::cerr << "Error executing command: " << command << std::endl;
      }
    }
    command = "mv";
    command = command + " " + folder + ".vtp" + " " + folder + "_" +
              particletype + ".vtp";
    if (amrex::ParallelDescriptor::IOProcessor()) {
      int result = std::system(command.c_str());
      if (result != 0) {
        std::cerr << "Error executing command: " << command << std::endl;
      }
    }
    command = "rm -rf";
    command = command + " " + folder;
    if (amrex::ParallelDescriptor::IOProcessor()) {
      int result = std::system(command.c_str());
      if (result != 0) {
        std::cerr << "Error executing command: " << command << std::endl;
      }
    }
  }

  void calculate_particle_quality(amrex::Vector<amrex::MultiFab>& quality);

  FleksDepositScratch depositScratch;
  FleksResampleScratch<ParticleType> resampleScratch;
};

class IOParticles : public PicParticles {
public:
  IOParticles() = delete;

  IOParticles(PicParticles& other, Grid* gridIn, amrex::Real no2outL,
              amrex::Real no2outV, amrex::Real no2OutM, amrex::RealBox IORange);
  ~IOParticles() = default;
};
#endif
