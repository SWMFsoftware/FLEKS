#ifndef _PIC_H_
#define _PIC_H_

#include <fstream>
#include <iostream>
#include <set>
#include <string>

#include "AmrexLinearSolver.h"
#include "Array1D.h"
#include "Bit.h"
#include "Constants.h"
#include "DiscontinuityBC.h"
#include "FleksDistributionMap.h"
#include "FluidInterface.h"
#include "GridAccess.h"
#include "InitialCondition.h"
#include "IntrinsicBField.h"
#ifdef _MI_COUPLING_
#include "Ionosphere.h"
#endif
#include "LinearSolver.h"
#include "MeshChange.h"
#include "MomentFluid.h"
#include "OHInterface.h"
#include "Particles.h"
#include "ReadParam.h"
#include "Regions.h"
#include "Shape.h"
#include "SourceInterface.h"
#include "TimeCtr.h"
#include "WaveBC.h"

class ParticleTracker;
class Pic;

enum class PicSolverMode {
  Implicit, // Semi-implicit full PIC (default)
  Explicit, // Explicit full PIC
  Hybrid,   // Hybrid PIC (fluid electrons + kinetic ions)
  None      // No field solve (particle tracer / test particles)
};

class FieldSolver {
public:
  amrex::Real theta;
  amrex::Real coefDiff;
  bool useLaggedLimiter;
  FieldSolverMode mode;
  ESolverBackend solverBackend;
  EPrecondType precondType;
  ESolverBackend divESolverBackend;
  EPrecondType divEPrecondType;
  int gmresRestartLength;
  int precondIters;
  amrex::Real smootherWeight;
  FieldSolver() {
    theta = 0.51;
    coefDiff = 0.1;
    useLaggedLimiter = false;
    mode = FieldSolverMode::GMRES;
    solverBackend = ESolverBackend::LegacyGMRES;
    precondType = EPrecondType::Auto;
    divESolverBackend = ESolverBackend::LegacyGMRES;
    divEPrecondType = EPrecondType::Auto;
    gmresRestartLength = 30;
    precondIters = 2;
    smootherWeight = 2.0 / 3.0;
  }
};

typedef amrex::Real (Pic::*GETVALUE)(amrex::MFIter &mfi, amrex::IntVect ijk,
                                     int iVar, const int iLev);

typedef void (Pic::*PicWriteAmrex)(const std::string &filename,
                                   const std::string varName);

struct NodeMMCommData {
  struct LocTagEntry {
    int srcIndex;
    int dstIndex;
    amrex::Box sbox;
    amrex::Box dbox;
    std::size_t bufOffset;
  };

  struct RemoteTagEntry {
    int boxIndex;
    amrex::Box box;
    std::size_t bufOffset;
  };

  struct PeerComm {
    int rank;
    std::vector<RemoteTagEntry> tags;
    std::vector<RealMM> buf;
    std::size_t totalPts = 0;
  };

  bool is_initialized = false;
  amrex::FabArrayBase::BDKey bdkey;

  std::vector<LocTagEntry> loc_tags;
  std::vector<RealMM> local_buf;
  std::vector<std::vector<int> > box_to_loc_tags;

  std::vector<PeerComm> sends;
  std::vector<PeerComm> recvs;

#ifdef BL_USE_MPI
  std::vector<MPI_Request> recv_reqs;
  std::vector<MPI_Request> send_reqs;
#endif
};

// The grid is defined in Grid. This class contains the data on the grid.
class Pic : public GridAccess {
  friend PlotWriter;
  friend ParticleTracker;
  friend class amrex::AmrexLinearSolver;
  friend class amrex::AmrexCompositeSolver;
  friend class amrex::AmrexDivESolver;
  friend class amrex::AmrexCompositeDivESolver;
  // private variables
private:
  bool useHybridPIC = false;

  PicSolverMode fieldSolverMode = PicSolverMode::Implicit;
  bool usePIC = true;
  bool solveEM = true;
  bool initEM = true;

  // ---- Hybrid PIC (kinetic ions + fluid electrons) solver ----
  // Coarse-fine interface treatment of the hybrid Faraday update on AMR grids.
  // The update dB/dt = -curl_node_to_center(E) is a hidden face-staggered
  // constrained transport, so div_node_to_center(avg_center_to_node(B)) is
  // preserved when every cell of a level is advanced by one single nodal E:
  //   1) Nodal E is synchronized at the coarse-fine interfaces: the coarse
  //      interface nodes take the E of the coincident fine nodes, then the
  //      fine interface nodes are interpolated along the coarse edges.
  //   2) The in-plane B of the first fine ghost layer is advanced by Faraday's
  //      law with synchronized/interpolated nodal E.
  //   3) Covered coarse cells are advanced with the coarse E, and relaxed
  //      toward the fine average with divergence-free curl corrections
  //      (relax_covered_B_to_fine).
  // The identity div(avg(curl(E))) == 0 holds in both 2D and 3D, keeping
  // div(B) at round-off across all refinement levels.
  // Resistive term eta * J. SI input [m^2/s], converted to code units.
  amrex::Real etaResistivitySI = 0.0;
  amrex::Real etaResistivity = 0.0;
  // Electron pressure gradient. Input [eV], converted to code units.
  amrex::Real electronTemperatureEV = 0.0;
  amrex::Real electronTemperature = 0.0;
  // Polytropic index for the adiabatic electron pressure closure.
  amrex::Real electronGamma = 1.0;
  // Reference charge density. Input [amu/cc], converted to code units.
  amrex::Real electronDensity0In = 1.0;
  amrex::Real electronDensity0 = 0.0;
  // Unified subcycle count for active explicit/hybrid field solver within one
  // dt.
  int nSubcycle = 1;
  int nBSubcycle = 1;
  int nEMSubcycle = 1;
  // Adaptive subcycling control for hybrid field advance.
  bool isAutoSubcycle = false;
  int nBSubcycleMax = 40;
  int nBSubcycleMin = 1;
  int subcycleHoldCount = 0;
  std::string dtLimitingReason = "";
  // Hall term in the generalized Ohm's law.
  bool useHallTerm = true;

  // Hyper-resistivity (fourth-order) term in the Ohm's law:
  //   E -= eta_h * nabla^2 J = -(eta_h/4*pi) * nabla x (nabla^2 B).
  // etaHyperMode selects how etaHyperSI is interpreted:
  //   "si"   -> direct physical value [m^4/s], converted to code units;
  //   "grid" -> CFL-scaled eta_h = C_h * dx^4 / dt_sub (dimless C_h).
  // etaHyperLev[iLev] (code units, 0 disables) is the value actually applied.
  amrex::Real etaHyperSI = 0.0;
  std::string etaHyperMode = "si";
  amrex::Real etaHyperCh = 0.01;
  amrex::Vector<amrex::Real> etaHyperLev;

// GPU upwind face-jump precision: FP32 with FP64 first differences by default
// (matches FP64 physics tests while halving scratch memory and dropping
// register pressure). Compile with -DFLEKS_UPWIND_FP32=0 for FP64 GPU upwind.
// CPU builds always use amrex::Real.
#ifndef FLEKS_UPWIND_FP32
#define FLEKS_UPWIND_FP32 1
#endif

  // Upwind (Rusanov) dissipation of the nodal Ohm's-law E (#HYBRIDUPWIND):
  //   E += sum_d (a_d/2) e_d x (B^R_d - B^L_d),
  // with MUSCL-reconstructed B on the two sides of the node along d and the
  // signal speed a_d = |u_e,d| + c_fast + upwindCoefWhistler * c_w,d, where
  // c_w,d = |B| / (4 rho dx_d) is the whistler phase speed at k = pi/dx_d.
  // E stays nodal, so the discrete div(B) is preserved.
  // On by default for the hybrid solver (MC + sensor floor 0.1); a deck turns
  // it off with #HYBRIDUPWIND F.
  bool useHybridUpwind = true;
  std::string upwindLimiter = "mc";
  int upwindLimiterType = 3; // 0: upwind1, 1: minmod, 2: vanleer, 3: mc
  amrex::Real upwindCoefWhistler = 0.0;
  // > 0 replaces a_d by this constant (code units); for verification.
  amrex::Real upwindFixedSpeed = -1.0;
  // < 1 scales the jump by max(floor, min(1, s)), with the grid-scale sensor
  // s = |third difference of B| / sum|first differences| of the same 4 cells:
  // ~(k dx)^2 for smooth modes, O(1) for 2-3 cell noise and jumps. 1 = off
  // (plain limited upwind).
  amrex::Real upwindSensorFloor = 0.1;

  // Regional resistivity and hyper-resistivity
  struct RegionalResistivityConfig {
    std::string regionStr;
    amrex::Real etaSI = 0.0;
    amrex::Real etaCode = 0.0;
  };

  struct RegionalHyperResistivityConfig {
    std::string regionStr;
    amrex::Real etaSI = 0.0;
    std::string mode = "grid";
    amrex::Real ch = 0.0;
    amrex::Vector<amrex::Real> etaLev;
  };

  amrex::Vector<RegionalResistivityConfig> regionalResistivityConfigs;
  amrex::Vector<RegionalHyperResistivityConfig> regionalHyperResistivityConfigs;
  bool hasRegionalResistivity_ = false;
  bool hasRegionalHyper_ = false;
  amrex::Vector<std::shared_ptr<Shape> > regionShapes;
  amrex::Vector<amrex::MultiFab> nodeEtaRegional;
  amrex::Vector<amrex::MultiFab> nodeEtaHyperRegional;

  // Minimum charge density in the Hall and electron pressure gradient term.
  // <= 0 means auto: 1e-6 * electronDensity0.
  amrex::Real rhoMinOhm = 0.0;

  // ---- Evolved electron pressure (see #ELECTRONPRESSURE) ----
  bool useElectronPressureEq = false;
  // Spitzer kappa0 [W/(m K^(7/2))]; 9.2e-12 is for coulombLog = 20.
  amrex::Real heatCondKappa0SI = 9.2e-12;
  amrex::Real heatCondKappa0 = 0.0; // code units (convert_electron_heat_cond)
  amrex::Real coulombLog = 20.0;
  // kappa_hat = kappa [f b b + (1-f) I] with f = fieldAlignedFraction.
  bool fieldAlignedConduction = true;
  amrex::Real fieldAlignedFraction = 1.0;
  // |B| [T] under which the direction is treated as noise: use isotropic.
  amrex::Real fieldAlignedBMinSI = 1.0e-15;
  amrex::Real fieldAlignedBMin = 0.0;
  amrex::Real heatFluxLimiter = 0.0; // free-streaming limiter; 0 disables it
  amrex::Real peMin = 0.0;           // floor on the evolved Pe
  // Numerical scheme for Pe advection and compression (see #ELECTRONADVECTION)
  std::string peAdvectionLimiter = "vanleer";
  std::string peCompressionScheme = "exponential";
  int peLimiterType = 2; // 0: upwind1, 1: minmod, 2: vanleer, 3: mc
  bool peCompressionExp = true;
  // Solving strategy for Pe heat conduction (see #ELECTRONCONDUCTION)
  std::string heatCondMethod = "rkl2";
  int nCondSubcycleMax = 100;
  // Electron-ion collisional heat exchange (#ELECTRONCOLLISION)
  bool useHeatExchange = false;
  amrex::Real collisionFactor = 1.0;
  amrex::Real collisionCoefEi = 0.0; // code units
  // Electron-neutral collisional cooling (#ELECTRONNEUTRALCOOLING)
  static constexpr int kMaxCoolingSpecies = 16;
  enum class NeutralCoolingSpecies : int {
    None = 0,
    CO2 = 1,
    O = 2,
    H = 3,
    H2O = 4
  };
  bool useElectronNeutralCooling = false;
  bool hasElectronNeutralCooling_ = false;
  amrex::Real enCoolingFactor = 1.0;
  bool enCoolingIncludeInelastic = true;
  int nEnCoolingSpecies = 0;
  amrex::GpuArray<int, kMaxCoolingSpecies> enCoolingSpeciesTag_ = {};
  amrex::GpuArray<amrex::Real, kMaxCoolingSpecies> enCoolingTnK_ = {};
  amrex::GpuArray<amrex::Real, kMaxCoolingSpecies> enCoolingTnCode_ = {};
  bool hasActiveEnCoolingSpecies_ = false;
  // Resistive Ohmic heating (#ELECTRONHEATING)
  bool useOhmicHeating = true;
  // Inner-body electron pressure BC (#ELECTRONBODY)
  enum class ElectronBodyBC { Neumann, Cold };
  ElectronBodyBC bodyPeBC_ = ElectronBodyBC::Neumann;
  bool hasElectronBody_ = false;
  amrex::Real bodyElectronTempEV = 0.0; // [eV]
  amrex::Real bodyElectronTemp = 0.0;   // [code units]
  bool bodyPeApplyPhotochem = false;
  amrex::Real bodyPePhotochemRelaxSI = 0.0; // [s]; 0 = instant two-sided reset
  amrex::Real bodyPePhotochemRelax = 0.0;   // [code units]
  // ---- Anisotropic / gyrotropic electron pressure (#ELECTRONANISO) ----
  std::string electronAnisoModel = "none"; // "none", "cgl", "le2009"
  bool useAnisoPe = false;                 // true for "cgl" (Pe, PePar)
  bool useLe2009Pe = false;                // true for "le2009" algebraic EOS
  amrex::Real peAnisoRatio0 = 1.0;         // initial T_e,perp / T_e,par
  bool usePeInstabilityLimit = true;       // firehose + whistler clamping
  amrex::Real peFirehoseCoef = 2.0;        // beta_par - beta_perp <= C_fh
  amrex::Real peWhistlerCoef = 0.36;       // P_perp/P_par - 1 <= C_wh/beta^exp
  amrex::Real peWhistlerExp = 0.55;
  amrex::Real peAnisoRelaxTimeSI = 0.0; // 0 = hard clamp, >0 = soft tau [s]
  amrex::Real peAnisoRelaxTime = 0.0;   // code units
  amrex::Real peAnisoBaseRateSI = 0.0;  // baseline isotropization [1/s]
  amrex::Real peAnisoBaseRate = 0.0;    // code units
  amrex::Real le2009B0SI = 0.0;         // reference B0 [T] (<=0: auto mean)
  amrex::Real le2009B0 = 0.0;           // code units
  // Add the ambipolar E to the RK stages; needed once Pe is not polytropic.
  bool ambipolarInStages = true;
  // Deep-vacuum density threshold as a fraction of electronDensity0
  // (0 disables vacuum Pe regularization / Hall taper / compression gating).
  amrex::Real peVacDensityFrac = 0.02;
  int nPeComps_ = 1;                // 1 (scalar Pe) or 2 (Pe, PePar)
  bool peStateInitialized_ = false; // centerPeState holds a valid field
  amrex::Vector<amrex::Real> maxEvolvedTe_;

  bool useExplicitPIC = false;
  bool projectDownEmFields = true;
  bool skipMassMatrix = false;
  bool reportParticleQuality = false;

  // Command presence tracking flags for cross-solver validation.
  bool hasFieldIntegrator_ = false;
  bool hasFieldSubcycle_ = false;
  bool hasDiscretization_ = false;
  bool hasEFieldSolver_ = false;
  bool hasHallTerm_ = false;
  bool hasResistivity_ = false;
  bool hasHyperResistivity_ = false;
  bool hasHybridUpwind_ = false;
  bool hasElectronPressure_ = false;
  bool hasMinimumDensity_ = false;

  PartMode pMode = PartMode::PIC;

  FluidInterface *fi = nullptr;
  FluidInterface *stateOH = nullptr;
  FluidInterface *sourcePT2OH = nullptr;
  SourceInterface *source = nullptr;

  // Wave-injection boundary-condition manager (#WAVEBC).
  WaveBoundaryManager waveBC;
  // Planar solar wind discontinuity boundary-condition manager
  // (#DISCONTINUITY).
  DiscontinuityBoundaryManager discontinuityBC;
  TimeCtr *tc = nullptr;

  amrex::Vector<amrex::MultiFab> nodeE;
  amrex::Vector<amrex::MultiFab> nodeEth;
  amrex::Vector<amrex::MultiFab> nodeEmf;
  amrex::Vector<amrex::MultiFab> nodeB;
  // div(B) diagnostics, both cell-centred: divB is div of the nodal field,
  // the quantity the cleaning acts on, centerDivB is div of the cell-centred
  // field the B update advances. Allocated in distribute_arrays (full PIC)
  // or on demand by ensure_divB() / ensure_centerDivB() (hybrid PIC).
  amrex::Vector<amrex::MultiFab> divB;
  amrex::Vector<amrex::MultiFab> centerDivB;
  amrex::Vector<amrex::MultiFab> centerB;
  // Hybrid hyper-resistivity scratch fields.
  amrex::Vector<amrex::MultiFab> centerLapB; // nabla^2 B  (stage A)
  amrex::Vector<amrex::MultiFab> nodeHyperE; // nabla x (nabla^2 B) (stage B)
  // Hybrid RK method shared intermediate solver scratch.
  amrex::Vector<amrex::MultiFab> centerBstage;
  // kStage[iLev][0..3]: the stage curls curl(E_stage) for the level-iLev.
  amrex::Vector<amrex::Vector<amrex::MultiFab> > kStage;

  // RK persistent scratch.
  amrex::Vector<amrex::MultiFab> centerBstart;
  amrex::Vector<amrex::MultiFab> centerBstar; // time-centered state used by E

  // ---- Divergence-free relaxation of the covered coarse B ----
  // Persistent per-level workspace of relax_covered_B_to_fine, allocated in
  // distribute_arrays so a regrid rebuilds it with the new BoxArray.
  //   relaxTarget   : avg(B_fine) restricted onto the coarse level (cell)
  //   relaxResidual : r = target - B on the covered cells (cell, 1 ghost)
  //   relaxCurl     : q = curl(potential)              (cell)
  //   relaxCurlT    : s = transpose(curl) applied to r (nodal)
  //   relaxDir      : CGLS search direction             (nodal)
  amrex::Vector<amrex::MultiFab> relaxTarget;
  amrex::Vector<amrex::MultiFab> relaxResidual;
  amrex::Vector<amrex::MultiFab> relaxCurl;
  amrex::Vector<amrex::MultiFab> relaxCurlT;
  amrex::Vector<amrex::MultiFab> relaxDir;
  // Max |avg(B_fine) - B_coarse| over the covered cells of each level, measured
  // *before* relaxation updates them (via measure_covered_B_drift). Reported as
  // 'dCov'.
  amrex::Vector<amrex::Real> coveredBDrift;

  // ---- Divergence-free relaxation of the layer-1 fine ghost B ----
  // Lazily built per refined level on the disjoint layer-1 ghost shell around
  // boxArray(iLev) and cleared on regrid / load balance in distribute_arrays.
  struct GhostRelaxCache {
    amrex::BoxArray baShell;
    amrex::BoxArray baNodeShell;
    amrex::DistributionMapping dmShell;
    amrex::iMultiFab cellActive;
    amrex::iMultiFab nodeMask;
    amrex::MultiFab bShell;
    amrex::MultiFab tShell;
    amrex::MultiFab r;
    amrex::MultiFab q;
    amrex::MultiFab s;
    amrex::MultiFab p;
    std::unique_ptr<amrex::iMultiFab> owner;
    bool built = false;
    bool empty = true;
  };
  amrex::Vector<GhostRelaxCache> ghostRelaxCache_;

  // ---- Cached scratch and stencils for hybrid AMR EMF sync & ghost fill ----
  // Lazily built per refined level and cleared on regrid / load balance in
  // distribute_arrays.
  struct EmfSyncCache {
    amrex::MultiFab crseOfFine;
    amrex::MultiFab fromFine;
    amrex::MultiFab crseForGhost;
    amrex::iMultiFab syncStencil;
    amrex::iMultiFab crseIfaceMask;
    amrex::iMultiFab ghostSnapDir;
    int fineNGrow = 0;
    int cGrowDst = 0;
    bool built = false;
  };
  amrex::Vector<EmfSyncCache> emfSyncCache_;

  amrex::Vector<amrex::MultiFab> dBdt;
  amrex::Vector<amrex::MultiFab> particleQuality;

  // Hyperbolic cleaning
  bool useHyperbolicCleaning = false;
  amrex::Vector<amrex::MultiFab> hypPhi;
  amrex::Real hypDecay = 0.1;
  // Fill divB even when no cleaning is requested, so 'divB' can be plotted.
  bool alwaysComputeDivB = false;
  // With the cleaning on, div(B) comes for free as its by-product.
  bool need_divB() const { return alwaysComputeDivB || useHyperbolicCleaning; }

  // Background velocity and electric field.
  amrex::Vector<amrex::MultiFab> uBg;
  amrex::Vector<amrex::MultiFab> uUpwindE;
  amrex::Vector<amrex::MultiFab> aVacUpwindB;
  amrex::Vector<amrex::MultiFab> nodeChiP;
  amrex::Vector<amrex::MultiFab> eBg;

  // Mach number: u/v_th
  amrex::Vector<amrex::MultiFab> mMach;

  amrex::Vector<NodeMMFab> nodeMM;
  amrex::Vector<NodeMMCommData> nodeMM_comm_data;

  // ------divE correction--------------
  // Old @ t=t_{n-1/2}; N @ t=t_n; New @ t=t_{n+1/2}
  amrex::Vector<amrex::MultiFab> centerNetChargeOld, centerNetChargeN,
      centerNetChargeNew;
  amrex::Vector<amrex::MultiFab> centerDivE, centerPhi;
  amrex::Vector<amrex::MultiFab> divEInMF, divEOutMF;
  amrex::Vector<CenterMMFab> centerMM;
  const amrex::Real rhoTheta = 0.51;
  //--------------------------------------

  LinearSolver eSolver;
  LinearSolver divESolver;
  // #DIVE useSingleSolve: one div(E) solve for all AMR levels together
  // (src/PicDivESingleSolve.cpp) instead of one solve per level.
  bool useSingleSolveDivE = false;
  amrex::Vector<amrex::MultiFab> diveWork;
  amrex::Vector<amrex::MultiFab> diveDiag;
  amrex::Vector<amrex::iMultiFab> diveMask;
  amrex::Vector<amrex::MultiFab> diveExtendCrse;
  amrex::Vector<amrex::MultiFab> diveFoldGhostCrse;
  amrex::Vector<amrex::MultiFab> diveFoldAvgCrse;
  amrex::Vector<std::unique_ptr<amrex::AmrexLinearSolver> > amrexESolver;
  std::unique_ptr<amrex::AmrexCompositeSolver> amrexCompSolver;
  amrex::Vector<std::unique_ptr<amrex::AmrexDivESolver> > amrexDivESolver;
  std::unique_ptr<amrex::AmrexCompositeDivESolver> amrexCompDivESolver;

  // Composite-grid ECSIM field solve for AMR (#FIELDSOLVER implicit1), see
  // src/PicComposite.cpp.
  bool useCompositeSolver = false;
  // No #FIELDSOLVER command: single solve on a refined grid, level solver on
  // one level and on GPUs.
  bool isCompositeAuto = false;
  // For development: check the symmetry of the composite operator in the
  // first step and print the energy budget of the first steps.
  bool doTestComposite = false;
  bool isCompositeTested = false;
  // Level index passed to the GMRES solver and update_E_matvec to select
  // the composite matvec over all levels. Not an AMR level.
  static constexpr int iLevComposite_ = -1;
  int nLevComposite_ = 0;
  int nCompUnknown = 0; // unknown nodes on this processor
  // Non-periodic boundaries: rows of the base level fixed by the boundary
  // conditions (see composite_setup) and a copy of the input of the matvec.
  bool isCompositeBounded = false;
  amrex::Vector<amrex::iMultiFab> compFixed;
  amrex::Vector<amrex::MultiFab> compVolE; // node volumes inside the domain
  amrex::Vector<amrex::MultiFab> compJ;    // smoothed current of #SMOOTHJ
  amrex::Vector<amrex::MultiFab> compIn;
  // Boundary condition modes of composite_fill_ghost.
  static constexpr int bcNone_ = 0, bcFinal_ = 1, bcMatvec_ = 2,
                       bcHomogeneous_ = 3;
  amrex::Vector<amrex::MultiFab> compLeaf;     // 1 in leaf cells, else 0
  amrex::Vector<amrex::iMultiFab> compUnknown; // 1 on unknown nodes, else 0
  amrex::Vector<amrex::MultiFab> compVol;      // node volume V_g
  amrex::Vector<amrex::MultiFab> compX, compT, compM, compCurl; // scratch

  // Persistent scratch MultiFabs for implicit field solver (full-PIC)
  amrex::Vector<amrex::MultiFab> solverVecMF;
  amrex::Vector<amrex::MultiFab> solverMatvecMF;
  amrex::Vector<amrex::MultiFab> solverTempNode3;
  // Input vector of the E matvec before the conducting-wall BC zeroes the
  // tangential E on the wall nodes (the identity rows of those unknowns).
  amrex::Vector<amrex::MultiFab> solverWallInMF;
  amrex::Vector<amrex::MultiFab> solverCenterLapMF;
  amrex::Vector<amrex::MultiFab> solverTempCenter3;
  amrex::Vector<amrex::MultiFab> solverTempCenter1;
  amrex::Vector<amrex::MultiFab> solverRhsNode1;
  amrex::Vector<amrex::MultiFab> solverRhsNode2;
  amrex::Vector<amrex::MultiFab> centerDB;
  amrex::Vector<amrex::MultiFab> smoothScratchMF;
  amrex::Vector<amrex::MultiFab> projectScratchMF;

  int nSpecies;
  int iTot;

  // Hybrid species IDs
  // iElectron_ (-1 if none); kineticSpecies_ = non-electron species.
  int iElectron_ = -1;
  std::vector<int> kineticSpecies_;
  amrex::Vector<amrex::Vector<amrex::MultiFab> > nodePlasma;
  // Hybrid PIC nodal charge/current and total charged-ion mass density:
  // (iRhoQ_, iJix_, iJiy_, iJiz_, iRhoM_).
  amrex::Vector<amrex::MultiFab> nodeHybridMoments;
  amrex::Vector<amrex::MultiFab> nodeHybridMomentsPrev;
  // ---- Staggered hybrid solver fields ----
  amrex::Vector<amrex::MultiFab> nodeEstage; // E at a stage B (nodal)
  amrex::Vector<amrex::MultiFab> nodeJ;      // total current J = curl(B)/(4*pi)
                                             // (nodal)
  amrex::Vector<amrex::MultiFab> nodeCurlB;  // scratch for curl(B) in explicit
                                             // PIC
  // Explicit PIC: charge-conserving current of the particle push (nodal, 3
  // components), time-centered at t^{n+1/2}.
  amrex::Vector<amrex::MultiFab> nodeJexpl;
  amrex::Vector<amrex::MultiFab> nodeBstage; // B interpolated to nodes at RK
                                             // stages
  using UpwindJumpReal =
      std::conditional_t<(fleksUseGpu && (FLEKS_UPWIND_FP32 != 0)), float,
                         amrex::Real>;
  // Persistent per-level multi-box face-jump scratch (nComp = 4 in 2D, 6 in
  // 3D, nGrow = 1 on nodal Eout boxes). Safe inside PersistentNoSyncRegion.
  amrex::Vector<amrex::FabArray<amrex::BaseFab<UpwindJumpReal> > >
      nodeUpwindFaceJump;
  // Per-step scratch reused across stages: the advected Pe, then div(q), then
  // the scalar ion pressure. Also the Pe the Ohm's law differentiates when
  // #ELECTRONPRESSURE is off, so never read it as the electron pressure --
  // diagnostics must read centerPeState.
  amrex::Vector<amrex::MultiFab> centerPe;
  amrex::Vector<amrex::MultiFab> nodeEambi;   // ambipolar electric field
                                              // -grad(Pe)/(e*ne) at nodes
  amrex::Vector<amrex::MultiFab> nodeRhoTemp; // scratch for time-interpolated
                                              // density
  // ---- Evolved electron pressure (#ELECTRONPRESSURE) ----
  // centerPeState is the evolved field (written to / read from the restart
  // files and is copied on a regrid); everything else is per-step scratch.
  // All are allocated with the full nGst (= 2) ghost layers, which the
  // advection MUSCL stencil needs: it reads the state two cells away in every
  // direction.
  amrex::Vector<amrex::MultiFab> centerPeState;     // Pe (and PePar) at cell
                                                    // centers
  amrex::Vector<amrex::MultiFab> centerPeStateStar; // Predictor-corrector
                                                    // backup
  amrex::Vector<amrex::MultiFab> centerResDeltaPe;  // #BODYRESERVOIR dPe
                                                    // increment (scratch)
  amrex::Vector<amrex::MultiFab> centerRecombStats; // 2-comp pre-loss ion Q
                                                    // & recombined Q (scratch)
  amrex::Vector<amrex::MultiFab> centerNeutralDens; // neutral density [cm^-3]
                                                    // cached per level
  amrex::Vector<amrex::BoxArray> centerNeutralDensGrids;
  amrex::Vector<amrex::DistributionMapping> centerNeutralDensDMs;
  amrex::Vector<int> centerNeutralDensFromSource_;
  amrex::Vector<amrex::MultiFab> centerPeTensor; // 6-comp symmetric Pe
                                                 // tensor
  amrex::Vector<amrex::MultiFab> centerPeRho;    // smoothed n_e; ghosts filled
                                                 // when cold-body BC or heat
                                                 // conduction is active
  amrex::Vector<amrex::MultiFab> nodePeVec;      // u_e, then grad(Te), then q
  amrex::Vector<amrex::MultiFab> nodePeRho; // nodal ion charge density, then
                                            // the collision stage's Pi
  amrex::Vector<amrex::Real> plasmaEnergy;

  bool isMomentsUpdated = false;

  amrex::Vector<amrex::MultiFab> jHat;

  // Persistent AMR scratch buffers (rebuilt only on regrid) to avoid
  // per-timestep MultiFab/FabArray allocation in sum_to_center_amr and
  // calc_mass_matrix_amr.
  amrex::Vector<amrex::MultiFab> sumToCenterJc;
  amrex::Vector<amrex::MultiFab> sumToCenterJf;
  amrex::Vector<amrex::Vector<amrex::MultiFab> > amrJhc;
  amrex::Vector<amrex::MultiFab> amrJhf;
  amrex::Vector<amrex::Vector<NodeMMFab> > amrNmmc;
  amrex::Vector<NodeMMFab> amrNmmf;

  amrex::Vector<std::unique_ptr<PicParticles> > parts;
  amrex::Vector<std::unique_ptr<PicParticles> > sourceParts;

  amrex::Real qomEl = -100;

  // Particle Per Cell (PPC) of source particles.
  amrex::IntVect nSourcePPC = { AMREX_D_DECL(0, 0, 0) };
  bool adaptiveSourcePPC = false;
  // Lower limit of a source particle's weight relative to the reference plasma
  // (#SOURCEPARTICLES); 0 switches it off. Default is 1.0e-3.
  amrex::Real sourceMinWeightRatio = 1.0e-3;

  bool kineticSource = false;
  amrex::Real maxExchangeRatio = 0;
  amrex::Real maxExchangeRatioLimit = 1;

  FieldSolver fsolver;

  // Moment fluids that replace the particles of all species (#MOMENTFLUID).
  // The particle containers then stay empty.
  MomentFluidParam momentFluidParam;
  std::unique_ptr<MomentFluid> momentFluid;
  // #UPWINDE with fluids: the coefficients of curl(E) in the cells, and 1 on
  // the nodes that touch only PIC cells. See calc_fluid_upwind_E().
  amrex::MultiFab fluidUpwindE, picUpwindNode;
  // Changes of the dynamic PIC region since the last report.
  struct RegionReport {
    amrex::Long nEntered = 0, nLeft = 0;
    // Largest relative change that keeps Gauss's law in a leaving cell.
    amrex::Real electronChange = 0.0;
    // Largest difference between the charge of a part of the region and div(E),
    // relative to the charge of its particles without signs.
    amrex::Real chargeError = 0.0;
    // Blocks where a trigger fired at the last check, for each trigger.
    amrex::Long nFired[3] = { 0, 0, 0 };
    // How often a trigger fired in a block of the fluid.
    amrex::Long nLate = 0;
    // Largest distance in cells that the electrons of these blocks move between
    // two checks.
    amrex::Real nCellHot = 0.0;
  } regionReport_;
  // region_imbalance() after the last load balance, or 0 if it is not known.
  amrex::Real balancedLoad_ = 0.0;
  bool needsLoadBalance_ = false;
  // Fastest electrons of the blocks where a trigger fired at the last check, in
  // cells per unit of time.
  amrex::Real electronSpeed_ = 0.0;
  // Input that #MOMENTFLUID replaces, for a later session without fluids.
  amrex::Real thetaInput_ = 0.51, coefDiffInput_ = 0.1;
  // Moments of every species in the restart files, 0 for particles, and if
  // there was a PIC region. Empty if the files do not tell.
  std::vector<int> savedMoment_;
  bool savedRegion_ = false;
  // True if the run has or had a fluid. Its restart folder can hold old fluid
  // files after the fluids have become particles.
  bool hasUsedFluid_ = false;
  // Time by which the positions of the particles are ahead of their velocities,
  // half of the coming step. < 0 before the first push.
  amrex::Real positionLead_ = -1.0;

  bool doCorrectDivE = true;
  int nDivECorrection = 3;

  bool doReSampling = true;
  amrex::Real reSamplingLowLimit = 0.8;
  amrex::Real reSamplingHighLimit = 1.5;
  amrex::Real maxWeightRatio = 1.0;

  // #SPLITTING: F: default (neutrals in velocity, charged in space),
  // S: split in space, V: split in velocity
  char splitType = 'F';

  bool solveFieldInCoMov = false;
  int nSmoothBackGroundU = 0;

  bool useUpwindE = false;
  amrex::Real limiterThetaE = 0;
  amrex::Real cMaxE = -1;
  bool useUpwindB = false;
  bool useCurlUpwindB = false;
  amrex::Real limiterThetaB = 0;
  // Override upwind velocity in correct_B(). 0 = use plasma background
  // velocity.
  amrex::Real fixedUpwindVel = 0.0;

  // Override uMax for CFL estimate. < 0 = estimate from particle thermal
  // velocity.
  amrex::Real fixedUMax = -1.0;

  bool doSmoothJ = false;
  int nSmoothJ = 0;
  amrex::Real coefSmoothJ = 0.5;

  // Smoothing of ion moments before the generalized Ohm's law.
  bool doSmoothMoments = false;
  int nSmoothMoments = 0;
  amrex::Real coefSmoothMoments = 0.5;

  std::string fieldIntegrator = "ssprk3"; // B integrator
  bool useRK4 = false;
  bool usePredictorCorrector = false;

  // Guard: true on the first hybrid step before nodeHybridMomentsPrev is
  // seeded.
  bool isFirstHybridStep = true;
  // True when any kinetic ion species has q_s/m_s != 1, requiring a dedicated
  // charge/current + mass density MultiFab instead of aliasing
  // nodePlasma[nSpecies].
  bool useSeparateHybridMoments_ = false;
  // False when hybrid step deposited only 5 trace-pressure moments
  // (rho, mx, my, mz, Tr(P)) instead of all 11 components.
  bool hasFullMoments_ = true;
  // Previous macro dt in single-pass hybrid PIC so the Boris velocity kick
  // spans dt_v = 0.5 * (dtPrevHybrid + dt) (0.5 * dt on the first step).
  amrex::Real dtPrevHybrid = 0.0;

  bool doSmoothE = false;
  int nSmoothE = 0;

  // Plug-in initial condition via #TESTCASE registry.
  std::unique_ptr<InitialCondition> ic_;

  ParticlesInfo pInfo;

  BoxBC<FieldBC::Type> bcField;
  bool hasConductingBC_ = false;
  bool hasAbsorbBC_ = false;
  bool hasInflowBC_ = false;

  // Field condition on the surface of the inner body (#BODYBOUNDARY /
  // #INNERBOUNDARY); the particle condition lives in Grid.
  BodyFieldBC::Type bodyFieldBC = BodyFieldBC::linetied;
  bool bodyBoundarySet_ = false;

  // Photochemical equilibrium boundary (#INNERBOUNDARY photochemical) [m].
  amrex::Real photochemRadiusSI_ = 0.0;
  bool usePhotochemBoundary_ = false;

  // Weights of the plasma cells crossed by a sphere around the body center:
  // area of the sphere in the cell times a profile, normalized to 1 over all
  // levels and ranks. Cached per grid.
  struct ShellWeights {
    amrex::Vector<amrex::MultiFab> weight;
    amrex::Vector<amrex::BoxArray> grids;
    amrex::Vector<amrex::DistributionMapping> dms;
    ShellWeights() = default;
    ShellWeights(const ShellWeights &) = delete;
    ShellWeights &operator=(const ShellWeights &) = delete;
    ShellWeights(ShellWeights &&) = default;
    ShellWeights &operator=(ShellWeights &&) = default;

    void clear() {
      weight.clear();
      grids.clear();
      dms.clear();
    }
  };
  bool shell_weights_up_to_date(const ShellWeights &sw);
  void build_shell_weights(
      ShellWeights &sw, amrex::Real radiusSI,
      const std::function<amrex::Real(const amrex::Real *, amrex::Real)>
          &profile,
      const std::string &name);

  // Ionospheric emission shell (#IONOSPHEREEMISSION), after the
  // IonosphereInjector of the hybrid code rhybrid.
  struct IonosphereEmission {
    bool use = false;
    amrex::Real radiusSI = 0;
    amrex::Real solarDir[3] = { 1.0, 0.0, 0.0 };
    amrex::Real noon = 1.0, night = 0.1;
    int nPPC = 8;
    amrex::Vector<amrex::Real> rateSI, tempSI;
    // Code units / caches.
    amrex::Vector<amrex::Real> vth;
    ShellWeights shell; // area * profile
  } ionoEmission;

  void build_emission_weights();
  void inject_ionosphere_emission();

  // Inner-boundary volume plasma reservoir (#BODYRESERVOIR): maintains a
  // density floor in the spherical shell [rMin, rMax] around the body center
  // with charge-balanced, weight-matched particle injection.
  struct BodyReservoir {
    bool use = false;
    amrex::Real rMinSI = 0.0; // <= 0 defaults to #BODY radius
    amrex::Real rMaxSI = 0.0;
    amrex::Real tauSI = 0.0; // 0 = immediate top-up; > 0 = relaxation time [s]
    int targetPPC = 0;       // 0 = species product(nPartPerCell)
    bool outwardVel = false; // false = isotropic (default), true = outward
    amrex::Vector<amrex::Real> nFloorSI; // [/cc] per species (#PLASMA order)
    amrex::Vector<amrex::Real> tempSI;   // [K] per species
    // Code-unit caches.
    amrex::Vector<amrex::Real> nFloor;
    amrex::Vector<amrex::Real> vth;
    amrex::Real rMin = 0.0;
    amrex::Real rMax = 0.0;
    ShellWeights shell; // per-cell buffer volume fraction f_buf in [0, 1]
  } bodyReservoir;

  amrex::Real effective_reservoir_rmin() const {
    const bool useSmoothBodySphere =
        use_body() && (body_particle_bc() == ParticleBC::reflect ||
                       body_particle_bc() == ParticleBC::ambipolar);
    return useSmoothBodySphere ? std::max(bodyReservoir.rMin, get_body_radius())
                               : bodyReservoir.rMin;
  }
  void build_reservoir_weights();
  void inject_body_reservoir();

  bool is_body_linetied() const {
    return use_body() && bodyFieldBC == BodyFieldBC::linetied;
  }
  bool is_body_conducting() const {
    return use_body() && bodyFieldBC == BodyFieldBC::conducting;
  }
  bool is_body_insulating() const {
    return use_body() && bodyFieldBC == BodyFieldBC::insulating;
  }
  bool is_body_ionosphere() const {
    return use_body() && bodyFieldBC == BodyFieldBC::ionosphere;
  }
#ifdef _MI_COUPLING_
  struct FacSample {
    int ix, iy, iz;
    amrex::Real wx, wy, wz;
    int ionoIdx;
    amrex::Real b0x, b0y, b0z;
    amrex::Real bIonoR;
  };

  struct FacLevelCache {
    amrex::BoxArray ba;
    amrex::DistributionMapping dm;
    bool valid = false;
    amrex::Vector<amrex::Gpu::DeviceVector<FacSample> > boxSamples;
  };

  struct FacShellCache {
    int nTotal = 0;
    int nLocalActive = 0;
    amrex::Real lastFacRadius = -1.0;
    amrex::Gpu::DeviceVector<amrex::Real> jrDevBuf;
    std::vector<int> localIonoIdx;
    std::vector<amrex::Real> jrCompactHost;
    std::vector<amrex::Real> jrFullHost;
    std::vector<FacLevelCache> levels;
    bool initialized = false;

    void clear() {
      nTotal = 0;
      nLocalActive = 0;
      lastFacRadius = -1.0;
      jrDevBuf.clear();
      localIonoIdx.clear();
      jrCompactHost.clear();
      jrFullHost.clear();
      levels.clear();
      initialized = false;
    }
  };

  struct BodySurfaceNode {
    int i, j, k;
    int idx00, idx10, idx01, idx11;
    amrex::Real w00, w10, w01, w11;
    amrex::Real jTh0, jTh1, jTh2;
    amrex::Real jPh0, jPh1, jPh2;
    amrex::Real ex, ey, ez;
  };

  struct BodyBoxCache {
    int localIndex = -1;
    amrex::Box interiorSubBox;
    amrex::Gpu::DeviceVector<BodySurfaceNode> surfaceNodes;
  };

  struct BodyLevelCache {
    amrex::BoxArray ba;
    amrex::DistributionMapping dm;
    std::uint64_t cachedGeneration = 0;
    bool valid = false;
    std::vector<int> localToBodyIdx;
    amrex::Vector<BodyBoxCache> bodyBoxes;

    void clear() {
      ba = amrex::BoxArray();
      dm = amrex::DistributionMapping();
      cachedGeneration = 0;
      valid = false;
      localToBodyIdx.clear();
      bodyBoxes.clear();
    }
  };

  std::unique_ptr<Ionosphere> ionosphere_;
  IonosphereParams ionoParams_;
  bool ionoConfigured_ = false;
  amrex::Real lastIonoSolveTimeSI_ = -1.0;
  int lastIonoSolveCycle_ = -1;
  FacShellCache facShellCache_;
  std::vector<BodyLevelCache> bodyIonoCache_;
#endif
  // Static intrinsic field of the planet (#DIPOLE / #CRUSTALFIELD), on the
  // same grids as the evolved field. Filled at init and after every regrid,
  // never advanced by Faraday's law.
  amrex::Vector<amrex::MultiFab> nodeB0;
  amrex::Vector<amrex::MultiFab> centerB0;
  amrex::Vector<amrex::MultiFab> nodeE0;
  // Scratch for the cell-centered total field B1 + B0 used by the convective
  // and Hall terms of the hybrid Ohm's law. The current is computed from B1
  // alone: the intrinsic field is current-free, and the discrete curl of
  // B1 + B0 would feed its truncation error into J.
  amrex::Vector<amrex::MultiFab> centerBtotal;
  // Scratch for the node-centered total electric field E1 + E0 (when
  // time-dependent inductive coil waveforms contribute E0 = -dA0/dt).
  amrex::Vector<amrex::MultiFab> nodeEtotalScratch_;

  // The interior of the body (the body minus its one-cell-thick surface layer)
  // is a cavity: E = 0 and B frozen at its initial value. In full-PIC, an
  // 'insulating' body lets EM waves propagate inside via the wave equation;
  // in hybrid PIC, vacuum cavities have no wave propagation and stay frozen.
  bool is_body_interior_frozen() const {
    return use_body() &&
           (!useHybridPIC ? (bodyFieldBC != BodyFieldBC::insulating) : true);
  }

  void update_bc_flags() {
    hasConductingBC_ = bcField.has(FieldBC::conducting);
    hasAbsorbBC_ = bcField.has(FieldBC::absorb);
    hasInflowBC_ = bcField.has(FieldBC::inflow) ||
                   bcField.has(FieldBC::fixed) || bcField.has(FieldBC::wave);
  }

  // Is any particle box face of any species of the given type?
  bool has_particle_face(ParticleBC::Type type) const {
    for (int i = 0; i < nSpecies; ++i)
      for (int d = 0; d < nDim; ++d)
        if (pInfo.pBCs[i].lo[d] == type || pInfo.pBCs[i].hi[d] == type)
          return true;
    return false;
  }

  // Nothing creates or removes particles: no source, body or reaction and
  // only periodic or reflecting particle faces (this includes a run that
  // takes its initial condition from SWMF but is periodic). Then the mass of
  // every species has to stay constant, and without resampling the number of
  // macroparticles too. write_log checks this and stops the run otherwise.
  bool is_particle_system_closed() const {
    if (source != nullptr || stateOH != nullptr || use_body() ||
        ionoEmission.use || bodyReservoir.use || discontinuityBC.active)
      return false;
    for (int d = 0; d < nDim; ++d) {
      if (Geom(0).isPeriodic(d))
        continue;
      // Coupled, inflow, outflow, ... faces exchange particles.
      if (pInfo.pBCs.empty())
        return false;
      for (const auto &pBC : pInfo.pBCs)
        if (pBC.lo[d] != ParticleBC::reflect ||
            pBC.hi[d] != ParticleBC::reflect)
          return false;
    }
    return true;
  }
  // Mass and macroparticle count of each species at the first log line. The
  // count is negative if the next line has to set it again.
  amrex::Vector<amrex::Real> logMass0_, logCount0_;
  void check_particle_conservation(const amrex::Real *mass,
                                   const amrex::Real *count);

  // Standalone log diagnostics:
  // - mIn_/mOut_ per face: the particle budget of open faces.
  bool log_face_budget() const { return has_particle_face(ParticleBC::open); }

  // De-duplicated boundary-condition warnings
  std::set<std::string> bcWarnings_;

  // Record a boundary-condition warning; empty messages are ignored.
  void add_bc_warning(const std::string &msg) {
    if (!msg.empty())
      bcWarnings_.insert(msg);
  }

  bool fieldBCSet_ = false;

  // Characteristic speed for the absorbing BC; 0 = auto (light speed).
  amrex::Real absorbCharSpeed = 0.0;

  // The absorbing weights are only stable for charSpeed*dt/dx <= 1; the
  // semi-implicit solver warns once if a time step exceeds it.
  bool isAbsorbCflWarned_ = false;
  void warn_absorb_cfl();

  // Upstream state declared by #INFLOW, stored as read from PARAM.in
  // (rho [1/cc] i.e. the species number density, ux/uy/uz [km/s], T [K] --
  // note that these are NOT SI: km/s and 1/cc are not).  One block may be
  // given per species, in #PLASMA order; species
  // without a block of their own reuse the last declared block, so a single
  // block still describes a uniform quasi-neutral multi-species upstream
  // plasma.  rho <= 0 switches the injection off for that species.
  // convert_inflow_state() turns these into code units.
  bool inflowDefined_ = false;
  amrex::Vector<amrex::Real> inflowRho_I, inflowUx_I, inflowUy_I, inflowUz_I,
      inflowT_I;

  // Static intrinsic magnetic field B0 of the planet (#DIPOLE /
  // #CRUSTALFIELD). It never evolves: it is added to the evolved field B1
  // wherever a *total* magnetic field is needed.
  std::unique_ptr<IntrinsicBField> intrinsicB_;
  // True once either model is enabled and its coefficients are in code units.
  bool use_intrinsic_B() const {
    return intrinsicB_ != nullptr && intrinsicB_->is_active();
  }
  bool has_time_dep_B0() const {
    return use_intrinsic_B() && intrinsicB_->is_time_dependent();
  }
  bool has_inductive_E0() const { return has_time_dep_B0(); }
  bool has_active_inductive_E0() const {
    return has_inductive_E0() && intrinsicB_->has_nonzero_inductive_E();
  }

  // select particle params
  bool doSelectParticle = false;
  std::string selectParticleInputFile;

  bool doReport = false;
  // Report options from #MONITOR, set by Domain.
  bool doCompact = true;
  int dnReportLB = 100;
  // Stand-alone run (not coupled through the SWMF), set by Domain.
  bool isStandalone = false;
  amrex::Real maxCFL = 0.0;
  // Latest max(uth) per level and species, indexed as [iLev * nSpecies + iSp].
  amrex::Vector<amrex::Real> maxUthSpecies;
  // Per-step telemetry for physics-based full-PIC adaptive timestep control.
  int lastESolverMaxIter = 0;
  amrex::Real lastESolverMaxRelErr = 0.0;
  bool lastESolverFailed = false;
  amrex::Real lastDivEClampFrac = 0.0;
  amrex::Real lastFullPicStepDt = -1.0;
  bool wasStepDtTruncated = false;
  bool swmfDtClamped_ = false;
  int dnMemory = -1;

  std::string logFile;
  std::ofstream picLogStream;

protected:
  // The shared Grid reference and the mesh queries live in GridAccess.
  std::string tag = "pic";
  std::string gridName;
  std::string printPrefix;
  int gridID;

  amrex::Vector<amrex::iMultiFab> targetPPC;
  bool isTargetPPCDefined = false;
  bool doNeedFillNewCell = false;
  bool particlesInitialized = false;

  // public methods
public:
  // Shared mesh queries (n_lev, Geom, DistributionMap, cell_status,
  // get_base_grid, lev_string, get_finest_lev, ...) are inherited from
  // GridAccess. The operations below are PIC-specific.
  const amrex::iMultiFab &target_PPC(int iLev) const { return targetPPC[iLev]; }
  void set_body(const amrex::Real *center, const amrex::Real radius) {
    grid.set_body(center, radius);
  }
  void set_body_region(const std::string &selector) {
    grid.set_body_region(selector);
  }
  ParticleBC::Type &body_particle_bc() { return grid.bodyParticleBC; }
  ParticleBC::Type body_particle_bc() const { return grid.bodyParticleBC; }

  Pic(Grid &gridIn, FluidInterface *fluidIn, TimeCtr *tcIn, int id,
      PicSolverMode solverMode)
      : GridAccess(gridIn),
        useHybridPIC(solverMode == PicSolverMode::Hybrid),
        fieldSolverMode(solverMode),
        fi(fluidIn),
        tc(tcIn),
        gridID(id) {
    gridName = std::string("FLEKS") + std::to_string(gridID);
    printPrefix = gridName + " pic: ";
    if (fieldSolverMode == PicSolverMode::Explicit) {
      useExplicitPIC = true;
      solveEM = false;
      // The charge-conserving current keeps Gauss's law without the
      // particle-position correction (#DIVE turns it back on).
      doCorrectDivE = false;
    } else if (fieldSolverMode == PicSolverMode::Hybrid) {
      useExplicitPIC = false;
      solveEM = false;
    } else if (fieldSolverMode == PicSolverMode::None) {
      useExplicitPIC = false;
      solveEM = false;
    } else {
      useExplicitPIC = false;
      solveEM = true;
    }
    eSolver.set_tol(1e-6);
    eSolver.set_nIter(200);

    divESolver.set_tol(0.01);
    divESolver.set_nIter(20);

    //-----------------------------------------------------
    centerB.resize(n_lev_max());
    nodeB.resize(n_lev_max());
    nodeB0.resize(n_lev_max());
    centerB0.resize(n_lev_max());
    nodeE0.resize(n_lev_max());
    centerBtotal.resize(n_lev_max());
    nodeEtotalScratch_.resize(n_lev_max());
    dBdt.resize(n_lev_max());
    nodeE.resize(n_lev_max());
    nodeEth.resize(n_lev_max());
    nodeEmf.resize(n_lev_max());
    divB.resize(n_lev_max());
    hypPhi.resize(n_lev_max());
    centerLapB.resize(n_lev_max());
    nodeHyperE.resize(n_lev_max());
    centerBstage.resize(n_lev_max());
    nodeEstage.resize(n_lev_max());
    nodeJ.resize(n_lev_max());
    nodeJexpl.resize(n_lev_max());
    nodeBstage.resize(n_lev_max());
    nodeHybridMoments.resize(n_lev_max());
    nodeHybridMomentsPrev.resize(n_lev_max());
    nodeUpwindFaceJump.resize(n_lev_max());
    centerPe.resize(n_lev_max());
    nodeEambi.resize(n_lev_max());
    nodeRhoTemp.resize(n_lev_max());
    centerBstart.resize(n_lev_max());
    centerBstar.resize(n_lev_max());
    if (n_lev_max() > 1) {
      relaxTarget.resize(n_lev_max());
      relaxResidual.resize(n_lev_max());
      relaxCurl.resize(n_lev_max());
      relaxCurlT.resize(n_lev_max());
      relaxDir.resize(n_lev_max());
      coveredBDrift.resize(n_lev_max(), 0.0);
    }
    kStage.resize(n_lev_max());
    for (int iL = 0; iL < n_lev_max(); ++iL)
      kStage[iL].resize(4);
    etaHyperLev.resize(n_lev_max(), 0.0);
    targetPPC.resize(n_lev_max());
    if (reportParticleQuality) {
      particleQuality.resize(n_lev_max());
    }
    eBg.resize(n_lev_max());
    uBg.resize(n_lev_max());

    mMach.resize(n_lev_max());

    centerNetChargeOld.resize(n_lev_max());
    centerNetChargeN.resize(n_lev_max());
    centerNetChargeNew.resize(n_lev_max());

    centerDivE.resize(n_lev_max());
    centerPhi.resize(n_lev_max());
    divEInMF.resize(n_lev_max());
    divEOutMF.resize(n_lev_max());

    nodeMM.resize(n_lev_max());
    centerMM.resize(n_lev_max());

    jHat.resize(n_lev_max());

    solverVecMF.resize(n_lev_max());
    solverMatvecMF.resize(n_lev_max());
    solverTempNode3.resize(n_lev_max());
    solverWallInMF.resize(n_lev_max());
    solverCenterLapMF.resize(n_lev_max());
    solverTempCenter3.resize(n_lev_max());
    solverTempCenter1.resize(n_lev_max());
    solverRhsNode1.resize(n_lev_max());
    solverRhsNode2.resize(n_lev_max());
    centerDB.resize(n_lev_max());
    nodeCurlB.resize(n_lev_max());
    smoothScratchMF.resize(n_lev_max());
    projectScratchMF.resize(n_lev_max());

#ifdef _PT_COMPONENT_
    kineticSource = true;
    initEM = false;
    solveEM = false;

    doCorrectDivE = false;

    pMode = PartMode::Neutral;
#endif
  };
  ~Pic() {
    if (picLogStream.is_open()) {
      picLogStream.close();
    }
  };

  void free_memory();

  void update(bool doReportIn = false);

  PicParticles *get_particle_pointer(int i) {
    return (i >= 0 && i < static_cast<int>(parts.size())) ? parts[i].get()
                                                          : nullptr;
  }
  bool use_pic() const { return usePIC; }
  const ParticlesInfo &get_particles_info() const { return pInfo; }
  bool are_particles_initialized() const { return particlesInitialized; }
  // TODO: no longer needed if we fix the output variable ordering.
  bool get_useHybridPIC() const { return useHybridPIC; }

  PicSolverMode get_field_solver_mode() const { return fieldSolverMode; }
  void set_report_options(int dnReportLBIn, bool doCompactIn) {
    dnReportLB = dnReportLBIn;
    doCompact = doCompactIn;
  }
  void set_standalone(bool isStandaloneIn) { isStandalone = isStandaloneIn; }
  void set_composite_solver(bool useIn, bool isAutoIn = false) {
    useCompositeSolver = useIn;
    isCompositeAuto = isAutoIn;
  }
  bool is_implicit_pic() const {
    return fieldSolverMode == PicSolverMode::Implicit;
  }
  bool is_explicit_pic() const {
    return fieldSolverMode == PicSolverMode::Explicit;
  }
  bool is_hybrid_pic() const {
    return fieldSolverMode == PicSolverMode::Hybrid;
  }
  bool is_field_solver_active() const {
    return fieldSolverMode != PicSolverMode::None;
  }

  // Returns the cell-centered coarse-to-fine interpolater to use.  For the
  // hybrid solver (useHybridPIC), uses CellConservativeLinear (lincc_interp,
  // 2nd-order conservative with slope limiting) for higher accuracy at
  // coarse-fine interfaces.  For the full-PIC solver, keeps CellBilinear
  // (cell_bilinear_interp).
  amrex::Interpolater *get_cell_interp() const {
    return (useHybridPIC || useCurlUpwindB)
               ? static_cast<amrex::Interpolater *>(&amrex::lincc_interp)
               : static_cast<amrex::Interpolater *>(
                     &amrex::cell_bilinear_interp);
  }

  void set_stateOH(OHInterface *in) {
    reject_moment_fluid_source(in != nullptr);
    stateOH = in;
  }
  void set_sourceOH(OHInterface *in) { sourcePT2OH = in; }
  void set_fluid_source(SourceInterface *in) {
    reject_moment_fluid_source(in != nullptr);
    source = in;
  }

  //--------------Initialization begin-------------------------------
  void pre_regrid();
  void post_regrid(MeshChangeReason reason = MeshChangeReason::Topology);

  void distribute_arrays(MeshChangeReason reason = MeshChangeReason::Topology);

  void fill_new_cells();
  void fill_new_fields();
  void fill_E_B_fields(bool fillAll = false);

  void fill_new_node_E(bool fillAll, int iLevFill);

  void fill_new_node_B(bool fillAll, int iLevFill);
  void fill_new_center_B(bool fillAll, int iLevFill);
  void shield_initial_dipole_B(int iLev);

  void fill_particles();

  // Narrow facade used by InitialCondition plug-ins (see InitialCondition.h).
  // These expose only the field arrays an IC needs; the facade is NOT a friend
  // of Pic.
  amrex::MultiFab &get_node_E(int iLev) { return nodeE[iLev]; }
  amrex::MultiFab &get_node_B(int iLev) { return nodeB[iLev]; }
  amrex::MultiFab &get_center_B(int iLev) { return centerB[iLev]; }
  PicICFields ic_fields() { return PicICFields(*this); }

  void init_source(const FluidInterface &interfaceIn) {
    // To be implemented

    //   sourceInterface = interfaceIn;
  }

  //----------------Initialization end-------------------------------

  void charge_exchange();

  void sum_moments(bool updateDt = false, bool seedHybridPrev = false,
                   bool fullMoments = true);
  void ensure_full_moments() {
    if (usePIC && !hasFullMoments_) {
      sum_moments(false, false, true);
      if (useHybridPIC)
        smooth_moments();
    }
  }

  void calc_mach_number();
  // Convert SI input parameters to code units after normalization is finalized.
  void finalize_units_conversion();
  void convert_resistivity();
  void convert_electron_density0();
  void convert_electron_heat_conduction();
  void convert_electron_collision();
  void convert_electron_aniso();
  void convert_electron_body();
  void convert_electron_neutral_cooling();
  void convert_inflow_state();
  // Turn the SI input of #DIPOLE / #CRUSTALFIELD into code units and read the
  // spherical harmonic coefficients.
  void convert_intrinsic_B();
  void convert_ionosphere_emission();
  void convert_body_reservoir();
  // Fill the background B0 (nodeB0 / centerB0) and optional inductive E0
  // (nodeE0) arrays from the analytic field at code time tCode (< 0 uses
  // tc->get_time()).
  void fill_intrinsic_B(amrex::Real tCode = -1.0);
  // Refresh time-dependent B0/E0 arrays when tCode differs from the last
  // evaluated time (no-op for static fields or repeated timestamps).
  void refresh_intrinsic_fields(amrex::Real tCode);
  // Regional resistivity / hyper-resistivity setup and update methods.
  void set_region_shapes(const amrex::Vector<std::shared_ptr<Shape> > &shapes) {
    if (useHybridPIC && (hasRegionalResistivity_ || hasRegionalHyper_)) {
      regionShapes = shapes;
    }
    define_pic_region(shapes);
  }
  void init_regional_fields();
  void init_regional_fields(int iLev);
  void fill_regional_resistivity_field(int iLev);
  void fill_regional_hyper_field(int iLev);
  void update_regional_hyper_grid_mode(amrex::Real dt);
  // Cell-centered total field: returns `src + B0` built in a scratch array, or
  // `src` itself when no intrinsic field is configured.
  amrex::MultiFab &total_center_B(amrex::MultiFab &src, int iLev);
  // Nodal total electric field for non-hybrid solvers (`src + nodeE0`, or
  // `src` itself when hybrid PIC is active or inductive E0 is absent).
  const amrex::MultiFab &total_node_E(const amrex::MultiFab &src, int iLev);
  const amrex::Vector<amrex::MultiFab> &total_node_E(
      const amrex::Vector<amrex::MultiFab> &src);
  const IntrinsicBField *get_intrinsic_B() const { return intrinsicB_.get(); }

  void calc_mass_matrix();
  void calc_mass_matrix_amr();
  void init_boundary_node_mm_comm(int iLev);
  void sum_boundary_node_mm(int iLev);

  void update_part_loc_to_half_stage();

  void particle_mover(int pushStage = 0);
  // Particle bookkeeping after the push: resampling, charge exchange, sources
  // and boundary injection.
  void finish_particle_push();
  void advance_particles_and_sources(int pushStage = 0);

  void re_sampling();

  void fill_source_particles();

  // Populate a FluidInterface state with the particle fluid moments
  // (density, velocity, pressure) and the hybrid electron state, so that
  // source terms (recombination, chemistry, charge exchange) can evaluate
  // their rates against the current plasma.
  void fill_plasma_state(FluidInterface &dst);

  // Scale the production of a UserSource by the inverse outside-body fraction
  // of the cells around each node.
  void mask_body_source(SourceInterface &src);

  // Radius of the inner body [m], 0 without one.
  amrex::Real get_body_radius_si() const {
    return use_body() ? get_body_radius() * fi->get_No2SiL() : 0.0;
  }

  amrex::Real get_photochem_radius_si() const { return photochemRadiusSI_; }
  bool use_photochem_boundary() const { return usePhotochemBoundary_; }
  void set_photochem_boundary(bool use, amrex::Real r = 0.0) {
    usePhotochemBoundary_ = use;
    photochemRadiusSI_ = r;
  }

  void inject_particles_for_new_cells() {
    if (!usePIC)
      return;

    ensure_wave_bc_initialized();
    for (int i : kineticSpecies_) {
      if (has_particles(i))
        parts[i]->add_particles_domain(!particlesInitialized, fluid_cells());
    }
  }

  void inject_particles_for_boundary_cells() {
    if (!usePIC)
      return;

    ensure_wave_bc_initialized();
    for (int i : kineticSpecies_) {
      if (has_particles(i))
        parts[i]->inject_particles_at_boundary();
    }
  }

  //------------Coupler related begin--------------
  void update_cells_for_pt();
  void get_fluid_state_for_points(const int nDim, const int nPoint,
                                  const amrex::Real *const xyz_I,
                                  amrex::Real *const data_I, const int nVar);
  void read_param(const std::string &command, ReadParam &param);
  void post_process_param();

  void report_bc_warnings(const std::string &context);
  void apply_periodicity_autofill(const amrex::Geometry &gm);
  void validate_bc_pairing(const amrex::Geometry &gm, bool isStandalone);
  //------------Coupler related end--------------

  //-------------Moment fluids (src/PicMomentFluid.cpp)-------------
  void init_moment_fluid();
  void check_moment_fluid_options() const;
  void check_pic_region_options() const;
  // Index of a species in momentFluid, -1 if it has only particles.
  int fluid_index(int iSpecies) const {
    return momentFluid ? momentFluid->index_of(iSpecies) : -1;
  }
  // Number of moments of a species, 0 if it has only particles.
  int n_fluid_moment(int iSpecies) const {
    const int iFluid = fluid_index(iSpecies);
    return iFluid < 0 ? 0 : momentFluid->n_moment(iFluid);
  }
  // True if the fluid species are particles in a part of the domain.
  bool has_pic_region() const {
    return momentFluid && momentFluid->has_region();
  }
  // Moments of a species on the nodes from its particles and its fluid. Returns
  // the local energy sum.
  amrex::Real sum_moments_with_fluid(int iSpecies);
  bool has_particles(int iSpecies) const {
    return fluid_index(iSpecies) < 0 || has_pic_region();
  }
  // True if at least one species has particles.
  bool has_particle_species() const {
    return !momentFluid || momentFluid->n_species() < nSpecies ||
           has_pic_region();
  }
  // Not 0 in the cells outside the PIC region. Null without a region.
  const amrex::MultiFab *fluid_cells() const {
    return has_pic_region() ? &momentFluid->fluid_mask() : nullptr;
  }
  // Without particles there is nothing to correct: the fluid conserves charge.
  bool use_divE_correction() const {
    return doCorrectDivE && has_particle_species();
  }
  void check_particle_charge() const;

  // Dynamic PIC region (src/PicDynamicRegion.cpp).
  void define_pic_region(const amrex::Vector<std::shared_ptr<Shape> > &shapes);
  // Read the blocks of the region before the grid is distributed.
  void read_restart_region();
  void save_restart_region(const std::string &prefix) const;
  // Let the triggers choose the first PIC cells from the initial condition,
  // before the particles exist. fill_new_cells() then fills them as in full
  // PIC. Returns true if the boxes should move to other processes first.
  bool find_first_pic_region();
  // Change the region at the start of a step and convert the cells that enter
  // or leave it.
  void update_pic_region();
  void convert_pic_cells();
  amrex::Vector<int> find_pic_triggers();
  amrex::MultiFab get_electron_state();
  amrex::Real region_imbalance() const;
  // The PIC region has changed so much that the boxes should move to other
  // processes.
  bool needs_load_balance() const { return needsLoadBalance_; }
  // Remove the particles of the cells with change < 0. Returns their moments
  // for every fluid.
  amrex::Vector<amrex::MultiFab> take_leaving_cells(
      const amrex::iMultiFab &change);
  // Parts of take_leaving_cells().
  amrex::Vector<amrex::MultiFab> get_smooth_moments(
      const amrex::iMultiFab &change);
  void remove_leaving_particles(const amrex::iMultiFab &change,
                                const amrex::iMultiFab &isEdge,
                                const amrex::Vector<amrex::Real> &factor);
  void report_pic_region();
  amrex::Real max_transport_number() const;
  // Stop if a restart would not use all the files of its species.
  void check_restart_species() const;
  // Replace the particles of some species by fluids or the reverse.
  void convert_species(std::unique_ptr<MomentFluid> newFluid);
  // Parts of convert_species().
  amrex::MultiFab particle_center_moments(int iSpecies, amrex::Real shift);
  amrex::GpuArray<amrex::Real, 5> total_species_moments(int iSpecies);
  amrex::Real convert_to_fluid(const std::vector<int> &iSpecies,
                               MomentFluid &newFluid,
                               const amrex::MultiFab &target,
                               amrex::Real shift);
  amrex::Real convert_to_particles(const std::vector<int> &iSpecies,
                                   amrex::Real shift);
  void report_species_change(int iSpecies,
                             const amrex::GpuArray<amrex::Real, 5> &before);
  // Shift the particles of the given species until their charge density at the
  // cell centers is the target. Returns the largest remaining difference
  // relative to the mean charge density of these species.
  amrex::Real fit_particle_charge(const std::vector<int> &iSpecies,
                                  const amrex::MultiFab &target);
  // The sources are created after the parameters are read.
  void reject_moment_fluid_source(bool hasSource) const {
    if (hasSource && momentFluid)
      amrex::Abort("#MOMENTFLUID does not support source terms.");
  }
  void update_moment_fluid();
  // Give the fluid the moments of the particles in the PIC cells.
  void fill_pic_cells();
  // Push the particles and exchange them with the fluid across the faces of the
  // PIC region.
  void advance_particles_and_interface();
  // Charge density of the fluids and div(E) for the output.
  void update_moment_fluid_charge();
  // Warn if the initial state violates Gauss's law.
  void check_moment_fluid_charge();
  void limit_fluid_dt(bool isNewFluid = false);
  // Parts of update_moment_fluid(). The two solve functions return the
  // tolerance of the residual.
  amrex::Real check_transport_number(
      const MomentFluid::TransportRate &rate) const;
  void check_gyration_number() const;
  amrex::Real solve_moment_fluid(const amrex::MultiFab &rhsMF, int iLev);
  amrex::Real solve_moment_fluid_passes(const amrex::MultiFab &rhsMF, int iLev);
  void check_moment_fluid_residual(amrex::Real norm, amrex::Real tolerance);
  void set_interface_flux();
  // The velocity of the comoving frame if #COMOVING leaves the current of the
  // net charge out in all cells, otherwise null.
  const amrex::MultiFab *comoving_flow(int iLev) const {
    const bool useFrame =
        solveFieldInCoMov && has_particle_species() && !has_pic_region();
    return useFrame ? &uBg[iLev] : nullptr;
  }
  amrex::Real load_moment_fluid_rhs(const amrex::MultiFab &rhsMF, int iLev);
  void calc_moment_fluid_residual(const amrex::MultiFab &rhsMF,
                                  amrex::MultiFab &residual, int iLev);
  // Upwind diffusion of E and B with fluids (src/PicFluidUpwind.cpp).
  void calc_fluid_upwind_E(int iLev);
  void add_fluid_upwind_E(const amrex::MultiFab &vecMF,
                          amrex::MultiFab &matvecMF, int iLev) const;
  void add_fluid_upwind_B(int iLev);

  //-------------Electric field solver begin-------------
  // The part of update_E_M_dot_E() that belongs to the particles.
  void apply_mass_matrix(const amrex::MultiFab &inMF, amrex::MultiFab &outMF,
                         int iLev);
  void update_E();
  void update_E_impl();
  void update_E_composite();
  void composite_setup();
  void composite_prolong(amrex::Vector<amrex::MultiFab> &mf, int nComp);
  void composite_fold(amrex::Vector<amrex::MultiFab> &mf, int nComp,
                      bool doWallImage = true);
  void composite_scatter(const double *const p,
                         amrex::Vector<amrex::MultiFab> &mf);
  void composite_unpack(const double *const p,
                        amrex::Vector<amrex::MultiFab> &mf);
  void composite_complete(amrex::Vector<amrex::MultiFab> &mf);
  void composite_mask(amrex::Vector<amrex::MultiFab> &mf);
  void composite_matvec(const amrex::Vector<amrex::MultiFab> &vecIn,
                        amrex::Vector<amrex::MultiFab> &vecOut,
                        const bool useZeroBC);
  void composite_matvec_core(const bool useZeroBC);
  void solve_E_composite_amrex(const double *const eOld);
  void composite_gather(const amrex::Vector<amrex::MultiFab> &mf,
                        double *const p);
  void composite_curl_transpose(amrex::MultiFab &center, amrex::MultiFab &out,
                                int iLev);
  void composite_matvec(const double *vecIn, double *vecOut,
                        const bool useZeroBC = true);
  void composite_set_fixed_rows(amrex::MultiFab &out,
                                const amrex::MultiFab &dirichlet,
                                const amrex::MultiFab &wall, const int iLev);
  void composite_rhs(double *rhs);
  void composite_fill_E(const double *const p,
                        amrex::Vector<amrex::MultiFab> &mf);
  void composite_fill_ghost(amrex::Vector<amrex::MultiFab> &mf,
                            const int bcMode);
  void composite_smooth_J();
  void composite_self_test();
  amrex::Real calc_E_field_energy_composite();
  bool use_composite_solver() const {
    if (useCompositeSolver)
      return true;
    return isCompositeAuto && fieldSolverMode == PicSolverMode::Implicit &&
           n_lev() > 1 && !amrex::Gpu::inLaunchRegion();
  }
  void update_E_expl();
  void solve_E_gmres(int iLev);
  void solve_E_gmres_amrex(int iLev);
  void solve_E_newton_krylov(int iLev);
  void add_upwind_E_matvec(const amrex::MultiFab &vecMF,
                           amrex::MultiFab &matvecMF, int iLev);
  void blend_div_E_c2c(const amrex::MultiFab &vecMF, int iLev);
  void update_E_rhs(amrex::Real *rhos, int iLev);
  void update_E_rhs(amrex::MultiFab &rhsMF, int iLev);
  void update_E_matvec(const amrex::Real *vecIn, amrex::Real *vecOut, int iLev,
                       const bool useZeroBC = true);
  void update_E_matvec(const amrex::MultiFab &vecIn, amrex::MultiFab &vecOut,
                       int iLev, const bool useZeroBC = true);
  void build_E_preconditioner(amrex::MultiFab &invDiagMF, int iLev,
                              EPrecondType type);
  void sync_nodal_solver_vec(amrex::MultiFab &vecMF, int iLev);
  void update_E_M_dot_E(const amrex::MultiFab &inMF, amrex::MultiFab &outMF,
                        int iLev);
  void convert_1d_to_3d(const amrex::Real *const p, amrex::MultiFab &MF,
                        int iLev);
  void convert_3d_to_1d(const amrex::MultiFab &MF, amrex::Real *const p,
                        int iLev);

  // Where the unknowns of the nodal linear system (the implicit E field) are
  // stored in the 1D solver vectors. The vector holds the boxes in MFIter
  // order; inside a box, the components one after the other, each with the
  // owned active nodes grouped into contiguous x-runs in x-fastest order.
  struct NodeSystemLayout {
    struct XRun {
      int iBeg;
      int iEnd;
      int j;
      int k;
      int vecOffset;
    };
    struct BoxLayout {
      std::vector<XRun> runs;
      int nUnknown = 0;
    };
    amrex::BoxArray ba;
    amrex::DistributionMapping dm;
    bool skipAllBody = false;
    bool skipInterior = false;
    std::vector<BoxLayout> boxes;
  };
  std::vector<NodeSystemLayout> nodeLayout;
  const NodeSystemLayout &node_system_layout(const amrex::MultiFab &MF,
                                             int iLev);

  void smooth_E(amrex::MultiFab &mfE, int iLev);
  void project_down_E();

  void smooth_multifab(amrex::MultiFab &mf, int iLev, int di,
                       amrex::Real coef = 0.5);

  void update_U0_E0();

  void set_swmf_dt_clamped(bool in) { swmfDtClamped_ = in; }
  bool use_physics_adaptive_dt() const;
  void calc_fullpic_dt(amrex::Real &dtNext, bool &doImmediateCut,
                       bool doReport);

  //-------------Hybrid PIC solver (kinetic ions + fluid electrons)-------------
  void smooth_moments();
  void update_B_hybrid();
  void calc_hybrid_dt_and_subcycle(amrex::Real &dtNext, int &nSubNext,
                                   bool doReport);
  // Largest damping rate sum_d 2 a_d / dx_d of the #HYBRIDUPWIND term on
  // level iLev for the bulk speed uMax and active-node maxima of
  // |B|/sqrt(rho_eff) and |B|/rho_eff.
  amrex::Real upwind_max_rate(int iLev, amrex::Real uMax,
                              amrex::Real bOverSqrtRhoMax,
                              amrex::Real bOverRhoMax,
                              bool hasPlasma = true) const;
  // Apply periodic and physical boundary conditions (and coarse-fine interface
  // ghosts on refined levels) to the cell-centered B, e.g. for intermediate RK
  // trial states that need fresh ghosts for the Ohm's law stencils.
  // dtOverride = -2.0 preserves stateful absorbing ghosts on read-only calls;
  // dtOverride = 0.0 initializes absorbing ghosts by zero-gradient clamping;
  // dtOverride > 0.0 advances absorbing ghosts over that stage/substep size.
  void apply_centerB_BC(int iLev, amrex::Real timeOverride = -1.0,
                        amrex::Real dtOverride = -2.0);
  void apply_centerB_BC(int iLev, amrex::MultiFab &mfB,
                        amrex::Real timeOverride = -1.0,
                        amrex::Real dtOverride = -2.0);
  // Evaluate the Ohm's law E = -U_i x B + eta J + (J x B)/rho_q -
  // grad(Pe)/rho_q at an off-member B state (J from `centerBin`,
  // Hall/convection B from `centerBtimeAvg`), writing E into `Eout`. Ion
  // moments are time-interpolated between nodeHybridMomentsPrev (J^{n-1/2}) and
  // nodeHybridMoments (J^{n+1/2}) at the sub-step fraction `hstep`: X =
  // (0.5-hstep)X^{n-1/2} + (0.5+hstep)X^{n+1/2}.
  void assemble_ohm_E(const amrex::MultiFab &centerBin,
                      const amrex::MultiFab &centerBtimeAvg,
                      amrex::MultiFab &Eout, int iLev, amrex::Real hstep,
                      bool includeAmbi = true, amrex::Real timeOverride = -1.0,
                      bool populateNodeJ = true);
  void compute_ambipolar_E(
      amrex::Vector<amrex::MultiFab> *centerBOverride = nullptr);
  void compute_ambipolar_E(int iLev,
                           amrex::MultiFab *centerBOverride = nullptr);
  // One Faraday stage on all levels: kStage[iLev][iK] = curl(E_Ohm), with
  // E assembled from Bin at moment fraction hstep, then synchronized
  // across levels.
  void faraday_stage_rhs(amrex::Vector<amrex::MultiFab> &Bin, int iK,
                         amrex::Real hstep, bool includeAmbi,
                         amrex::Real timeOverride = -1.0);
  void build_emf_sync_cache(int iLev, int fineNGrow);
  // Set the fine nodal E on the coarse-fine interfaces from the coarse E.
  void sync_emf_at_interface(amrex::Vector<amrex::MultiFab> &nodeEmf,
                             amrex::Real timeOverride = -1.0);
  // Fill the fine-level ghost nodes of E from the coarse E.
  void fill_ghost_emf_from_coarse(amrex::Vector<amrex::MultiFab> &nodeEmf,
                                  amrex::Real timeOverride = -1.0,
                                  bool applyBC = true);
  // Relax the layer-1 fine ghost B on iLev toward the coarse interpolation
  // with a discrete-curl correction supported strictly on outer ghost nodes,
  // preserving fine-level valid cells and div(B) to machine precision.
  void relax_ghost_B_to_coarse(int iLev, amrex::Real relaxWeight = 1.0,
                               int maxIter = 10);
  // One-way: fill fine-level interface edge nodes AND ghost nodes from coarse
  // E, leaving coarse E untouched.
  void fill_interface_and_ghost_emf_from_coarse(
      amrex::Vector<amrex::MultiFab> &nodeEmf, amrex::Real timeOverride = -1.0);
  // Number of ghost layers advanced by the Faraday stage update on iLev.
  int faraday_ngrow(int iLev) const {
    return ((useHybridPIC || useCurlUpwindB) && iLev > 0) ? 1 : 0;
  }
  // True when Bz does not enter div(B), i.e. when the grid has no z extent:
  // either a true-2D AMReX build or a 3D build with a single cell in z
  // (fake 2D, where the two z node planes coincide).  `nDim` is the
  // compile-time amrex::SpaceDim, so a bare `nDim == 2` test silently excludes
  // the fake-2D case in a 3D build -- always use this helper instead.
  bool is_bz_div_free() const { return (nDim == 2) || is_fake_2d(); }
  // Per-level div(B) report split into interface / covered / interior cells.
  void report_divB_amr();
  // Max |avg(B_fine) - B_coarse| over the covered cells of iLev, measured
  // before any restriction overwrites them, stored into coveredBDrift[iLev].
  void measure_covered_B_drift(int iLev);
  // Relax the covered coarse B on iLev toward the restriction of the fine B
  // with a discrete-curl correction, so the coarse div(B) is preserved.
  // When vacRelaxWeight is in [0, relaxWeight) in semi-implicit full-PIC,
  // smoothly attenuate covered-B relaxation from relaxWeight (dense plasma)
  // down to vacRelaxWeight (evacuated wake, chi_p << 1).
  void relax_covered_B_to_fine(int iLev, amrex::Real relaxWeight = 1.0,
                               amrex::Real vacRelaxWeight = -1.0);
  void save_current_moments_to_prev();
  void seed_first_hybrid_step();

  //-------------Explicit Full PIC solver (kinetic ions + kinetic electrons)---
  void advance_explicit_full_pic();
  // Subcycled Maxwell advance over dt with the current J in every sub-step.
  void update_EB_explicit_leapfrog(amrex::Real dt, int nSub,
                                   const amrex::Vector<amrex::MultiFab> &J);
  // Push the kinetic species (pushStage as in Particles::mover) and set J to
  // their charge-conserving current, smoothed with #SMOOTHJ. trialOnly: the
  // particles are not changed.
  void push_and_deposit_explicit_current(int pushStage,
                                         amrex::Vector<amrex::MultiFab> &J,
                                         bool trialOnly = false);
  void smooth_explicit_current(amrex::Vector<amrex::MultiFab> &J);
  void advance_B_half_step(amrex::Real dtSub, amrex::Real tSub = -1.0);
  void advance_E_step(amrex::Real dtSub, const amrex::MultiFab &currentMF,
                      int iLev, amrex::Real tSub = -1.0);
  void advance_explicit_pc(amrex::Real dt);

  //-------------Evolved electron pressure (#ELECTRONPRESSURE)-----------------
  // Advance the scalar electron pressure by one PIC step, operator split:
  //   dPe/dt + div(u_e Pe) + (gamma_e-1) Pe div(u_e)
  //       = (gamma_e-1) [ div(kappa_hat . grad(Te)) + H_ei ]
  // update_Pe_hybrid(iLev, dt) is the orchestrator; the terms of the split are
  // the methods below, in the order they are applied.
  void update_Pe_hybrid();
  void update_Pe_hybrid(int iLev, amrex::Real dt);
  // u_e = U_i - J/(e*n_e) evaluated on the nodes.
  void electron_velocity_at_nodes(int iLev);
  // TVD/MUSCL advection of Pe plus the compression (pdV) term.
  void advect_electron_pressure(int iLev, amrex::Real dt);
  // Couple ionization/emission/reservoir sources and recombination sink to Pe.
  void apply_electron_pressure_sources(int iLev, amrex::Real dt);
  // Spitzer electron heat conduction; a no-op when heatCondKappa0 is 0.
  void apply_electron_heat_conduction(int iLev, amrex::Real dt);
  // Seed Pe from the algebraic polytropic closure using the current density.
  void init_electron_pressure();
  void init_electron_pressure(int iLev);
  // Interpolate the state onto boxes created by a regrid.
  void fill_new_electron_pressure();
  // Seed newly activated level-0 cells (and refresh BCs) after mid-run regrid.
  void refresh_new_electron_pressure();
  // Zero-gradient ghosts, used by the pressure field and scratch.
  void apply_pe_zero_gradient_bc(int iLev, amrex::MultiFab &mf);
  void apply_centerPe_BC(int iLev);
  void extrapolate_body_ue(int iLev);
  void apply_centerPe_body_bc(int iLev, amrex::MultiFab &mf);
  void apply_photochem_electron_bc(int iLev, amrex::Real dt,
                                   bool instantReset = false);
  // Fake-2D (single z cell) ghost clamp for a cell-centered field (all comps).
  void apply_fake2d_k_clamp(amrex::MultiFab &mf);
  // Charge-to-mass ratio q_s/m_s of species s in proton units (used to weight
  // mass-moment deposits into hybrid charge density and ion current).
  amrex::Real species_charge_to_mass(int s) const;
  // Upper bound on rho_q / rho_m across kinetic ion species for hybrid CFL.
  amrex::Real max_ion_charge_to_mass() const;
  // True when any kinetic ion species has q_s/m_s != 1 (so rho_q != rho_m).
  bool needs_separate_hybrid_moments() const;
  // Hybrid nodal moments (nodeHybridMoments when separate, else alias to
  // nodePlasma[nSpecies]).
  amrex::MultiFab &hybrid_moments(int iLev);
  const amrex::MultiFab &hybrid_moments(int iLev) const;
  // Nodal ion density -> cell-centered n_e. useGrownTile also covers the
  // coarse-fine interface nodes, which compute_ambipolar_E needs.
  void compute_electron_density(int iLev, amrex::MultiFab &nodalRho,
                                amrex::MultiFab &cellRho, bool useGrownTile);
  // Populate centerPeRho[iLev] from smoothed, body-masked, AMR-filled
  // hybrid_moments(iLev) and fill its AMR and domain boundary ghosts.
  void update_electron_density_from_hybrid(int iLev);
  // Deep-vacuum density threshold for evolved Pe regularization.
  amrex::Real pe_vacuum_density() const;
  void compute_node_electron_pressure(int iLev, const amrex::MultiFab &nodeNe,
                                      amrex::MultiFab &nodePe);
  // Maximum evolved electron temperature (in code units) on active cells.
  amrex::Real max_evolved_Te(int iLev) const;
  void update_max_evolved_Te();
  // Conservative face-centered heat conduction helper (evolves scalar comp of
  // `state` using cell densities `rho` and total field `bTot`).
  void solve_heat_conduction_scalar(
      int iLev, amrex::Real dt, amrex::MultiFab &state, int iStateComp,
      const amrex::MultiFab &rho, const amrex::MultiFab &bTot,
      amrex::Real kappaScale, amrex::Real energyScale,
      const amrex::MultiFab *coarseState = nullptr, int iCoarseComp = 0);
  // Resistive Ohmic heating hook: dPe/dt = (gamma_e - 1) * eta * |J|^2.
  void add_ohmic_heating(int iLev, amrex::Real dt);
  // Electron-ion collisional thermal equilibration (heat exchange) hook:
  // dPe/dt = (Pi - Pe) / tau_eq, point-implicit formulation.
  void add_electron_ion_heating(int iLev, amrex::Real dt);
  // Build/refresh cached cell-centered neutral densities [cm^-3].
  void ensure_center_neutral_density(int iLev);
  // Electron-neutral collisional cooling (elastic + optional inelastic),
  // point-implicit formulation.
  void add_electron_neutral_cooling(int iLev, amrex::Real dt);
  // Marginal-stability & baseline isotropization for gyrotropic CGL electrons.
  void apply_electron_isotropization(int iLev, amrex::Real dt);
  // Auto-seed reference B0 for Le et al. (2009) closure from level-0 mean |B|.
  void init_le2009_b0();
  // Evaluate (Pe, PePar, PePerp) at cell (i,j,k) for Le et al. (2009) EOS.
  void eval_le2009_cell_pressures(int iLev, const amrex::MFIter &mfi,
                                  amrex::IntVect ijk, amrex::Real &peOut,
                                  amrex::Real &peParOut, amrex::Real &pePerpOut,
                                  amrex::Real *neOut = nullptr,
                                  HostFabCache *cache = nullptr) const;

  //-------------Electric field solver end-------------

  void update_B();

  void prepare_node_chi_p();
  void prepare_upwind_E_speed();
  void prepare_curl_upwind_vac_speed();
  void add_curl_upwind_E(amrex::MultiFab &nodeEmf, int iLev);
  void add_ghost_curl_upwind_E(amrex::MultiFab &nodeEmf, int iLev);

  void correct_B(int iLev);

  void solve_hyp_phi(int iLev);

  //-------------div(B) diagnostic begin----------------
  void ensure_divB(int iLev);
  void ensure_centerDivB(int iLev);
  void ensure_hypPhi(int iLev);
  // Refresh both div(B) diagnostics from the current B.
  void compute_divB(int iLev);
  //-------------div(B) diagnostic end------------------

  //-------------div(E) correction begin----------------
  void divE_correction();
  void amr_divE_correction();
  void divE_accurate_matvec(const amrex::Real *vecIn, amrex::Real *vecOut,
                            int iLev);
  void divE_accurate_matvec(const amrex::MultiFab &inMF, amrex::MultiFab &outMF,
                            int iLev);
  void divE_accurate_matvec_impl(amrex::MultiFab &inMF, amrex::MultiFab &outMF,
                                 int iLev);
  void build_divE_preconditioner(amrex::MultiFab &invDiagMF,
                                 const amrex::iMultiFab &dotMask,
                                 int iLev) const;
  void divE_correct_particle_position();
  void sum_to_center(bool isBeforeCorrection);
  void sum_to_center_amr(bool isBeforeCorrection, int iLev);
  // Single-solve div(E) correction for AMR (#DIVE useSingleSolve), see
  // src/PicDivESingleSolve.cpp.
  void single_solve_divE_correction();
  void build_single_solve_divE_mask_and_diag();
  void single_solve_divE_matvec_core();
  void single_solve_divE_matvec(const double *vecIn, double *vecOut);
  void single_solve_divE_matvec(const amrex::Vector<amrex::MultiFab> &vecIn,
                                amrex::Vector<amrex::MultiFab> &vecOut);
  void single_solve_divE_self_test();
  void clear_single_solve_divE_cache();
  void sum_to_center_single_solve(bool isBeforeCorrection);
  void dive_extend(amrex::Vector<amrex::MultiFab> &mf);
  void dive_fold(amrex::Vector<amrex::MultiFab> &mf);
  void dive_scatter(const double *const p, amrex::Vector<amrex::MultiFab> &mf);
  int dive_gather(const amrex::Vector<amrex::MultiFab> &mf, double *const p);
  void calculate_phi(LinearSolver &solver, int iLev, bool reportSolver = true);
  //-------------div(E) correction end----------------

  void report_load_balance(bool doReportSummary = true,
                           bool doReportDetail = false);

  void calc_cost_per_cell(BalanceStrategy balanceStrategy, int cellWeight,
                          ParticleTracker *pt = nullptr);

  //--------------- IO begin--------------------------------
  void find_output_list(const PlotWriter &writerIn, long int &nPointAllProc,
                        VectorPointList &pointList_II, amrex::RealVect &xMin_D,
                        amrex::RealVect &xMax_D);

  void get_field_var(const VectorPointList &pointList_II,
                     const std::vector<std::string> &sVar_I,
                     MDArray<amrex::Real> &var_II);
  amrex::Real get_var(std::string_view var, const int iLev,
                      const amrex::IntVect ijk, const amrex::MFIter &mfi,
                      bool isValidMFI = true);
  void save_restart_header(std::ofstream &headerFile);
  void save_restart_data();
  amrex::Vector<std::array<int, 3> > read_select_particle_input();
  void read_restart();
  void write_log(bool doForce = false, bool doCreateFile = false);
  void write_plots(bool doForce = false);
  void write_amrex(const PlotWriter &pw, amrex::Real const timeNow,
                   int const iCycle);
  void write_amrex_field(const PlotWriter &pw, amrex::Real const timeNow,
                         int const iCycle,
                         const std::string plotVars = "X E B plasma",
                         const std::string filenameIn = std::string(),
                         const amrex::BoxArray baOut = amrex::BoxArray());
  void write_amrex_field(const PlotWriter &pw, amrex::Real const timeNow,
                         int const iCycle, const std::string plotVars,
                         const std::string filenameIn,
                         const amrex::Vector<amrex::BoxArray> &baOutLevels);
  void write_amrex_particle(const PlotWriter &pw, amrex::Real const timeNow,
                            int const iCycle);

  amrex::Vector<amrex::BoxArray> get_cut_box_arrays(
      const amrex::BoxArray &baOut0) const;

  void set_IO_geom(amrex::Vector<amrex::Geometry> &geomIO,
                   const PlotWriter &pw);
  //--------------- IO end--------------------------------

  //--------------- Boundary begin ------------------------
  // Dispatch boundary conditions for electromagnetic fields (`isB` selects B vs
  // E).
  void apply_field_bc(const amrex::iMultiFab &status, amrex::MultiFab &mf,
                      const int iStart, const int nComp, GETVALUE func,
                      const int iLev, const bool isB,
                      amrex::Real dtOverride = -1.0,
                      amrex::Real timeOverride = -1.0);

  // Generic fill: zero-gradient copy on open faces, or values from `func`.
  void apply_BC(const amrex::iMultiFab &status, amrex::MultiFab &mf,
                const int iStart, const int nComp, GETVALUE func,
                const int iLev, const BoxBC<FieldBC::Type> *bc = nullptr,
                bool skipCoarseFineGhosts = false);

  // The linear, homogeneous part of the electric-field BC (no prescribed
  // values): what a correction to E, such as the GMRES vector, must obey.
  void apply_field_bc_homogeneous(const amrex::iMultiFab &status,
                                  amrex::MultiFab &mf, const int iLev);

  // Conducting wall: zero normal B / tangential E, mirror remaining components.
  void apply_conducting_wall(const amrex::iMultiFab &status,
                             amrex::MultiFab &mf, const int iStart,
                             const int nComp, const int iLev,
                             const BoxBC<FieldBC::Type> &bc, bool isB);

  // Absorbing wall: matched-impedance ghost-cell blending.
  void apply_absorbing_wall(const amrex::iMultiFab &status, amrex::MultiFab &mf,
                            const int iStart, const int nComp, const int iLev,
                            const BoxBC<FieldBC::Type> &bc, bool isB,
                            amrex::Real dtOverride = -1.0);

  // Inflow wall: pin physical boundary face nodes and fill ghost cells/nodes.
  void apply_inflow_wall(const amrex::iMultiFab &status, amrex::MultiFab &mf,
                         const int iStart, const int nComp, const int iLev,
                         const BoxBC<FieldBC::Type> &bc, bool isB,
                         GETVALUE func = nullptr,
                         amrex::Real timeOverride = -1.0);

  //--- Inner body field boundary (see #BODY / #BODYBOUNDARY) ---
  // These act on the nodes/cells flagged with bit::iBody_ and use the radial
  // direction from the body center as the surface normal.
  //
  // The body is split into a one-cell-thick surface layer, where the field
  // boundary condition acts, and the interior, which is a cavity with E = 0 and
  // B frozen at its initial value.
  // linetied   : E = 0 on every body node.
  // conducting : E <- (E.n) n on the surface nodes (E_t = 0, E_r kept) and
  //              E = 0 in the interior;
  //              B <- B - (B.n) n on the surface cells/nodes (B_r = 0).
  // insulating : nothing (the fields pass through the body).
  void zero_body_E(amrex::MultiFab &mf, const int iLev);
  void zero_body_interior_E(amrex::MultiFab &mf, const int iLev);
  void project_body_E(amrex::MultiFab &mf, const int iLev);
  void project_body_B(amrex::MultiFab &mf, const int iLev);
  void fill_body_E_insulating(amrex::MultiFab &mf, const int iLev);
#ifdef _MI_COUPLING_
  void init_ionosphere();
  void ensure_fac_shell_cache();
  void ensure_body_iono_cache(const int iLev);
  void refresh_body_iono_E(const int iLev);
  void update_ionosphere(bool force = false);
  void extract_ionosphere_fac(std::vector<amrex::Real> &jrOutwardSI);
  void apply_body_E_ionosphere(amrex::MultiFab &mf, const int iLev);
#endif

  // Dispatch the electric-field condition selected by #BODYBOUNDARY.
  void apply_body_E_bc(amrex::MultiFab &mf, const int iLev);

  void reset_body_net_charge_inc();
  void accumulate_body_net_charge();

  // Inject wave source into boundary ghost cells (iField: 0 = B, 1 = E).
  // Collectively initialize #TURBULENTINFLOW across all MPI ranks before any
  // field or boundary-particle evaluation.
  void ensure_wave_bc_initialized(bool allowUniformFallback = true);

  void apply_wave_field(const amrex::iMultiFab &status, amrex::MultiFab &mf,
                        const int iStart, const int nComp, const int iLev,
                        const BoxBC<FieldBC::Type> &bc, int iField,
                        amrex::Real t, GETVALUE func = nullptr);

  // Compute wave velocity perturbation for particle injection.
  // waveFaceMask is a 6-bit mask (bit 2*d + side) of domain wave faces that
  // the ghost cell lies outside of, or -1 to match the first active wave face.
  void wave_velocity_kick(const amrex::Real *pos, amrex::Real t,
                          amrex::Real &dvx, amrex::Real &dvy, amrex::Real &dvz,
                          int waveFaceMask = -1, int iSpecies = -1,
                          amrex::Real charge = 0.0);

  // Fill external Dirichlet (coupled / fixed) ghost cells from func.
  void fill_ext_dir(const amrex::iMultiFab &status, amrex::MultiFab &mf,
                    const int iStart, const int nComp, GETVALUE func,
                    const int iLev, const BoxBC<FieldBC::Type> *bc = nullptr,
                    bool skipCoarseFineGhosts = false,
                    amrex::Real timeOverride = -1.0);

  amrex::Real get_zero(amrex::MFIter &mfi, amrex::IntVect ijk, int iVar,
                       int iLev) {
    return 0.0;
  }

  inline amrex::Real get_node_fluid_u(amrex::MFIter &mfi, amrex::IntVect ijk,
                                      int iVar, const int iLev, int iFluid) {
    amrex::Real u;
    if (iVar == ix_)
      u = fi->get_fluid_ux(mfi, ijk, iFluid, iLev);
    if (iVar == iy_)
      u = fi->get_fluid_uy(mfi, ijk, iFluid, iLev);
    if (iVar == iz_)
      u = fi->get_fluid_uz(mfi, ijk, iFluid, iLev);

    return u;
  }

  inline amrex::Real get_node_E(amrex::MFIter &mfi, amrex::IntVect ijk,
                                int iVar, const int iLev) {
    amrex::Real e;
    if (iVar == ix_)
      e = fi->get_ex(mfi, ijk, iLev);
    if (iVar == iy_)
      e = fi->get_ey(mfi, ijk, iLev);
    if (iVar == iz_)
      e = fi->get_ez(mfi, ijk, iLev);

    return e;
  }

  inline amrex::Real get_node_B(amrex::MFIter &mfi, amrex::IntVect ijk,
                                int iVar, const int iLev) {
    amrex::Real b;
    if (iVar == ix_)
      b = fi->get_bx(mfi, ijk, iLev);
    if (iVar == iy_)
      b = fi->get_by(mfi, ijk, iLev);
    if (iVar == iz_)
      b = fi->get_bz(mfi, ijk, iLev);

    return b;
  }

  inline amrex::Real get_center_B(amrex::MFIter &mfi, amrex::IntVect ijk,
                                  int iVar, const int iLev) {
    return fi->get_center_b(mfi, ijk, iVar, iLev);
  }

  inline amrex::Real get_center_E(amrex::MFIter &mfi, amrex::IntVect ijk,
                                  int iVar, const int iLev) {
    amrex::Real e;
    if (iVar == ix_)
      e = fi->get_ex(mfi, ijk, iLev);
    if (iVar == iy_)
      e = fi->get_ey(mfi, ijk, iLev);
    if (iVar == iz_)
      e = fi->get_ez(mfi, ijk, iLev);

    return e;
  }

  inline amrex::Real get_center_Pe(amrex::MFIter &mfi, amrex::IntVect ijk,
                                   int iVar, const int iLev) {
    return fi->get_pe(mfi, ijk, iLev);
  }

  //--------------- Boundary end ------------------------

  void WriteDivEErrorToParaView() {
    const bool maskBody = use_body() && !is_body_insulating();
    amrex::Vector<amrex::MultiFab> errorDivE;
    errorDivE.resize(n_lev());
    for (int iLev = 0; iLev < n_lev(); iLev++) {
      errorDivE[iLev].define(boxArray(iLev), DistributionMap(iLev), 1,
                             get_n_ghost());
      errorDivE[iLev].setVal(0.0);

      for (amrex::MFIter mfi(errorDivE[iLev]); mfi.isValid(); ++mfi) {
        const amrex::Box &box = mfi.validbox();
        const amrex::Array4<amrex::Real> error = errorDivE[iLev][mfi].array();
        const amrex::Array4<amrex::Real const> divEcc =
            centerDivE[iLev][mfi].const_array();
        const amrex::Array4<amrex::Real const> qcc =
            centerNetChargeN[iLev][mfi].const_array();
        const amrex::Array4<int const> status =
            cell_status(iLev)[mfi].const_array();

        parallel_for_omp(box, [=] AMREX_GPU_DEVICE(int i, int j,
                                                   int k) noexcept {
          error(i, j, k) =
              sqrt(pow((4.0 * dPI * qcc(i, j, k) - 1.0 * divEcc(i, j, k)), 2));
          if (bit::is_refined(status(i, j, k)) ||
              (maskBody && bit::is_body(status(i, j, k)))) {
            error(i, j, k) = 0;
          }
        });
      }
    }
    grid.write_mf(errorDivE, finestLevel(), "errorDivE");
  }

  void SetTargetPPC(int npresplitcells) {
    if (pInfo.isPPVconstant && pInfo.doPreSplitting) {
      amrex::Abort(
          "ConstantPPV and PreSplitting cannot be true at the same time");
    }
    const int basePPC = product(pInfo.nPartPerCell);
    for (int iLev = 0; iLev < n_lev(); iLev++) {
      for (amrex::MFIter mfi(targetPPC[iLev]); mfi.isValid(); ++mfi) {
        const amrex::Box &box = mfi.fabbox();
        const auto ppcArr = targetPPC[iLev][mfi].array();
        parallel_for_omp(box,
                         [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
                           amrex::IntVect ijk = { AMREX_D_DECL(i, j, k) };
                           ppcArr(ijk, 0) = basePPC;
                         });
      }
    }
    for (int iLev = 0; iLev < n_lev(); iLev++) {
      const int refRatioMax = (pInfo.isPPVconstant || pInfo.doPreSplitting)
                                  ? refRatio(iLev).max()
                                  : 1;
      int levelPPC = basePPC;
      if (pInfo.isPPVconstant && !is_fake_2d()) {
        int tmp = 1;
        for (int i = 0; i < nDim; i++) {
          const int n =
              static_cast<int>(pInfo.nPartPerCell[i] / pow(refRatioMax, iLev));
          tmp *= std::max(n, pInfo.minPPCPerDim);
        }
        levelPPC = tmp;
      }
      const bool doPreSplitting = pInfo.doPreSplitting;
      const int preSplitPPC =
          static_cast<int>(basePPC * pow(refRatioMax, nDim));
      for (amrex::MFIter mfi(targetPPC[iLev]); mfi.isValid(); ++mfi) {
        const amrex::Box &box = mfi.validbox();
        const auto ppcArr = targetPPC[iLev][mfi].array();
        const auto status = cell_status(iLev)[mfi].const_array();
        parallel_for_omp(
            box, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
              amrex::IntVect ijk = { AMREX_D_DECL(i, j, k) };
              ppcArr(ijk, 0) = levelPPC;
              if (doPreSplitting) {
                for (int ii = -npresplitcells; ii <= npresplitcells; ii++) {
                  for (int jj = -npresplitcells; jj <= npresplitcells; jj++) {
                    for (int kk = -npresplitcells; kk <= npresplitcells; kk++) {
                      amrex::IntVect ijk2 =
                          ijk + amrex::IntVect{ AMREX_D_DECL(ii, jj, kk) };
                      if (bit::is_refined(status(ijk2)) &&
                          !bit::is_refined(status(ijk))) {
                        ppcArr(ijk, 0) = preSplitPPC;
                      }
                    }
                  }
                }
              }
            });
      }
    }
    if (pInfo.doPreSplitting && finestLevel() > 0 &&
        !hasWarnedTargetPPCClearance_) {
      hasWarnedTargetPPCClearance_ = true;
      warn_target_ppc_clearance(npresplitcells);
    }
  }

  void WriteParticleQualityToParaView() {
    if (parts.size() < 2)
      return;
    parts[0]->calculate_particle_quality(particleQuality);
    grid.write_mf(particleQuality, finestLevel(), "particleQuality0");
    parts[1]->calculate_particle_quality(particleQuality);
    grid.write_mf(particleQuality, finestLevel(), "particleQuality1");
  }
  // Sums over this MPI process, reduced in write_log.
  amrex::Real calc_E_field_energy();
  amrex::Real calc_B_field_energy();
  void fill_intrinsic_fields_impl(bool fillB, bool fillE);

private:
  bool hasWarnedTargetPPCClearance_ = false;
  mutable HostFabCache ioCache;
  void warn_target_ppc_clearance(int npresplitcells);
};

void find_output_list_caller(const PlotWriter &writerIn,
                             long int &nPointAllProc,
                             VectorPointList &pointList_II,
                             amrex::RealVect &xMin_D, amrex::RealVect &xMax_D);

void get_field_var_caller(const VectorPointList &pointList_II,
                          const std::vector<std::string> &sVar_I,
                          MDArray<amrex::Real> &var_II);

#endif
