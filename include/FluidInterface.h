#ifndef _FLUIDINTERFACE_H_
#define _FLUIDINTERFACE_H_

#include <array>
#include <memory>

#include <AMReX_Box.H>
#include <AMReX_BoxArray.H>
#include <AMReX_DistributionMapping.H>
#include <AMReX_Geometry.H>
#include <AMReX_IndexType.H>
#include <AMReX_IntVect.H>
#include <AMReX_MultiFab.H>
#include <AMReX_Print.H>
#include <AMReX_REAL.H>
#include <AMReX_RealBox.H>
#include <AMReX_Vector.H>
#include <AMReX_VisMF.H>

#include "Constants.h"
#include "GpuBackend.h"
#include "Grid.h"
#include "GridAccess.h"
#include "GridUtility.h"
#include "ReadParam.h"

// Immutable SI<->normalized conversion factors, computed once from a
// FluidInterface and shared read-only (shared_ptr<const>) by all interfaces.
class FluidInterface; // forward declaration; defined later in this header

using Basis3x3 = std::array<std::array<amrex::Real, 3>, 3>;

class NormalizationParams {
public:
  NormalizationParams() = default;
  // Build the derived normalization from fi.
  NormalizationParams(const FluidInterface& fi, bool scalarOnly = false);

  // Derived temperature conversions.
  amrex::Real si2noT() const { return Si2NoL / Si2NoV; }
  amrex::Real no2siT() const { return Si2NoV / Si2NoL; }

  // normalization units for length, velocity, mass and charge
  // Normalized q/m == 1 for proton in CGS units
  amrex::Real Lnorm = 1, Unorm = 1;
  amrex::Real Mnorm = 0, Qnorm = 0;

  amrex::Vector<amrex::Real> Si2No_V, No2Si_V;
  amrex::Real Si2NoM = 0, Si2NoV = 0, Si2NoRho = 0, Si2NoB = 0, Si2NoP = 0,
              Si2NoJ = 0, Si2NoL = 0, Si2NoE = 0;
  amrex::Real No2SiV = 0, No2SiL = 0;

private:
  void calc_normalization_units(amrex::Real lNormSI, amrex::Real uNormSI,
                                amrex::Real mNormSI);
  void compute_var_conversions(const FluidInterface& fi);
};

class FluidInterfaceParameters {
protected:
  FluidInterfaceParameters() = default;
  FluidInterfaceParameters(const FluidInterfaceParameters& fip) = default;

public:
  FluidInterfaceParameters& operator=(const FluidInterfaceParameters& fip) =
      default;

protected:
  static const int OhmUe_ = 1, OhmUi_ = 2, OhmUMHD_ = 3;

  amrex::Real tStartSI;

  int nCellPerPatch = 1;

  // If true, nodeFluid contains (Jx, Jy, Jz)
  bool useCurrent = true;

  int nDimFluid;

  // Number of variables passing between MHD and PIC.
  int nVarFluid = 0;

  // Number of fluid at the MHD side. One 'fluid' has its own density,
  // velocity and pressure. Electron can be one fluid.
  int nFluid = 1;

  // Number of species at the MHD side. One 'species' only has its own density.
  int nSpeciesFluid = 0;

  // Total number of ion/electron species exist in the fluid code.
  int nIon = -1;

  // These default flags are set for stand-alone PIC initialization
  bool useMultiSpecies = false;
  bool useMultiFluid = false;
  bool useElectronFluid = true;
  bool useAnisoP = false;
  bool useMhdPe = false;
  bool useHybridPIC = false;

  amrex::Vector<int> iRho_I, iRhoUx_I, iRhoUy_I, iRhoUz_I, iPpar_I, iP_I, iUx_I,
      iUy_I, iUz_I;

  int iBx = -1, iBy = -1, iBz = -1;
  int iEx = -1, iEy = -1, iEz = -1;
  int iPe = -1, iRhoTotal = -1, iLevSet = -1;

  // Variable names of nodeFluid.
  amrex::Vector<std::string> varNames;

  //-------------------------------------------------------------------
  int nS = 0;                        // number of particle species
  amrex::Vector<amrex::Real> MoMi_S; // masses for the particles species
  amrex::Vector<amrex::Real> QoQi_S; // charge for each particle species
  //-------------------------------------------------------------------

  // temperature ratio for electrons: PeRatio = Pe/Ptotal
  amrex::Real PeRatio = 0;

  // Sum of masses of each particle species
  amrex::Real SumMass = 0, invSumMass = 0;

  int iJx, iJy, iJz;

  // Normalization base scalars, read from SWMF iParam/norm or from
  // #NORMALIZATION/#SCALINGFACTOR/#PLANETRADIUS.
  amrex::Real lNormSI = 1.0, uNormSI = 1.0, mNormSI = 1.0;
  amrex::Real rPlanetSi = 1.0, ScalingFactor = 1.0, MhdNo2SiL = 1.0;

  // Read-only once published; changable via finalize_normalization().
  std::shared_ptr<const NormalizationParams> normParams =
      std::make_shared<const NormalizationParams>();

  amrex::Vector<amrex::Real> uniformState;
  bool isShockTube = false;
  amrex::Real shockPosition = 0.0;
  amrex::Real shockSlope = 0.0;
  amrex::Real shockPeL = 0.0, shockPeR = 0.0;
  amrex::Vector<amrex::Real> shockStateL, shockStateR;

public:
  // Inflow boundary upstream state per species in code units.
  struct InflowVel {
    amrex::Real nDens = -1.0;
    amrex::Real vth = 0.0; // sqrt(kT/m)
    amrex::Real ux = 0.0, uy = 0.0, uz = 0.0;
  };
  amrex::Vector<InflowVel> inflowState;
  bool inflowDefined = false;

protected:
  bool useResist = false;
  amrex::Real etaSI = 0, etaNO = 0;
  int OhmU = OhmUe_;

  bool initFromSWMF;

  std::string restartOut = component + "/restartOUT/";

  // Exosphere neutral profile parameters
  std::string exosphereType = "None";
  int nExoComponent = 0;
  // Profile of each component: exosphereType, or with typeProfile "Mixed"
  // the typeComponent read for each component.
  amrex::Vector<std::string> exoTypeC;
  amrex::Vector<amrex::Real> exoN0;
  amrex::Vector<amrex::Real> exoH0;
  amrex::Vector<amrex::Real> exoT0;
  amrex::Vector<amrex::Real> exoK0;

public:
  amrex::Vector<std::string> get_var_names() const { return varNames; }
  void set_var_names(const amrex::Vector<std::string>& names) {
    varNames = names;
  }

  void set_restart_out_dir(std::string dir) {
    restartOut = dir.empty() ? component + "/restartOUT/" : dir;
  }
  std::string get_restart_out_dir() const { return restartOut; }

  bool get_inflow_defined() const { return inflowDefined; }
  const InflowVel* get_inflow_vel(const int iS) const {
    if (!inflowDefined || iS < 0 || iS >= inflowState.size())
      return nullptr;
    return &inflowState[iS];
  }
  void set_inflow_state(const amrex::Vector<InflowVel>& s) { inflowState = s; }
  void set_inflow_defined(bool v) { inflowDefined = v; }
  const amrex::Vector<amrex::Real>& get_uniform_state() const {
    return uniformState;
  }
  bool get_is_shock_tube() const { return isShockTube; }
  amrex::Real get_shock_position() const { return shockPosition; }
  amrex::Real get_shock_slope() const { return shockSlope; }
  amrex::Real get_shock_pe_l() const {
    return normParams ? shockPeL * normParams->Si2NoP : shockPeL;
  }
  amrex::Real get_shock_pe_r() const {
    return normParams ? shockPeR * normParams->Si2NoP : shockPeR;
  }
  amrex::Real get_shock_pe_l_si() const { return shockPeL; }
  amrex::Real get_shock_pe_r_si() const { return shockPeR; }

  int get_n_exo_component() const { return nExoComponent; }
  const std::string& get_exosphere_type() const { return exosphereType; }
  const std::string& get_exo_type(int iC) const {
    static const std::string kNone = "None";
    if (iC < 0 || iC >= static_cast<int>(exoTypeC.size()))
      return kNone;
    return exoTypeC[iC];
  }
  amrex::Real get_exo_n0(int iC) const {
    return (iC >= 0 && iC < static_cast<int>(exoN0.size())) ? exoN0[iC] : 0.0;
  }
  amrex::Real get_exo_H0(int iC) const {
    return (iC >= 0 && iC < static_cast<int>(exoH0.size())) ? exoH0[iC] : 0.0;
  }
  amrex::Real get_exo_T0(int iC) const {
    return (iC >= 0 && iC < static_cast<int>(exoT0.size())) ? exoT0[iC] : 0.0;
  }
  amrex::Real get_exo_k0(int iC) const {
    return (iC >= 0 && iC < static_cast<int>(exoK0.size())) ? exoK0[iC] : 0.0;
  }
};

// Compact POD view of FluidInterface field arrays and Ohm's law parameters for
// device-side boundary evaluation.
struct FluidFieldView {
  static constexpr int kOhmUe = 1, kOhmUi = 2, kOhmUMHD = 3;

  amrex::Array4<amrex::Real const> nodeArr;
  amrex::Array4<amrex::Real const> centerBArr;

  bool hasNodeFluid = false;
  bool hasCenterB = false;
  bool initFromSWMF = false;
  bool useHybridPIC = false;
  bool useElectronFluid = true;
  bool useMultiFluid = false;
  bool useMultiSpecies = false;
  bool useResist = false;
  int OhmU = kOhmUe;
  int nS = 0;
  int nIon = -1;
  int iBx = -1, iBy = -1, iBz = -1;
  int iEx = -1, iEy = -1, iEz = -1;
  int iJx = -1, iJy = -1, iJz = -1;
  amrex::Real invSumMass = 0.0;
  amrex::Real etaNO = 0.0;

  KernelArray<int> iRho_I, iUx_I, iUy_I, iUz_I;
  KernelArray<amrex::Real> MoMi_S, QoQi_S;

  AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE amrex::Real get_node_B(
      int i, int j, int k, int iVar) const {
    const int comp = (iVar == 0) ? iBx : ((iVar == 1) ? iBy : iBz);
    return nodeArr(i, j, k, comp);
  }

  AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE amrex::Real get_center_B(
      int i, int j, int k, int iVar) const {
    return centerBArr(i, j, k, iVar);
  }

  AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE amrex::Real get_number_density(
      int i, int j, int k, int is) const {
    if (!initFromSWMF && is < iRho_I.size()) {
      return nodeArr(i, j, k, iRho_I[is]) / MoMi_S[is];
    }
    if (useHybridPIC) {
      const int idx = (useMultiFluid || useMultiSpecies) ? is : 0;
      if (idx < iRho_I.size() && iRho_I[idx] >= 0) {
        const amrex::Real rho = nodeArr(i, j, k, iRho_I[idx]);
        return (is < MoMi_S.size() && MoMi_S[is] > 0.0) ? (rho / MoMi_S[is])
                                                        : rho;
      }
      return 0.0;
    }
    if (useElectronFluid) {
      return nodeArr(i, j, k, iRho_I[is]) / MoMi_S[is];
    }
    if (useMultiFluid || useMultiSpecies) {
      if (is == 0) {
        amrex::Real numDens = 0.0;
        for (int iIon = 0; iIon < nIon; ++iIon)
          numDens += nodeArr(i, j, k, iRho_I[iIon]) / MoMi_S[iIon + 1];
        return numDens;
      }
      return nodeArr(i, j, k, iRho_I[is - 1]) / MoMi_S[is];
    }
    return nodeArr(i, j, k, iRho_I[0]) * invSumMass;
  }

  AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE amrex::Real get_u_comp(
      int i, int j, int k, int is, const KernelArray<int>& iU_I, int iJ) const {
    if (!initFromSWMF && useElectronFluid && is < iU_I.size() &&
        iU_I[is] >= 0) {
      return nodeArr(i, j, k, iU_I[is]);
    }
    if (useHybridPIC) {
      const int idx = useMultiFluid ? is : 0;
      return (idx < iU_I.size() && iU_I[idx] >= 0) ? nodeArr(i, j, k, iU_I[idx])
                                                   : amrex::Real(0.0);
    }
    if (useElectronFluid) {
      return nodeArr(i, j, k, iU_I[is]);
    }
    if (useMultiFluid) {
      if (is == 0) {
        const amrex::Real jVal = nodeArr(i, j, k, iJ);
        const amrex::Real ne = get_number_density(i, j, k, 0);
        amrex::Real u = jVal / (QoQi_S[0] * ne);
        for (int iIon = 0; iIon < nIon; ++iIon) {
          const amrex::Real ui =
              (!initFromSWMF && useElectronFluid && (iIon + 1) < iU_I.size() &&
               iU_I[iIon + 1] >= 0)
                  ? nodeArr(i, j, k, iU_I[iIon + 1])
                  : nodeArr(i, j, k, iU_I[iIon]);
          const amrex::Real ni = get_number_density(i, j, k, iIon + 1);
          u += ni * ui / ne;
        }
        return u;
      }
      return nodeArr(i, j, k, iU_I[is - 1]);
    }
    amrex::Real moq = MoMi_S[0] / QoQi_S[0];
    if (is == 0) {
      amrex::Real rhoit = 0.0, qit = 0.0;
      for (int iIon = 0; iIon < nIon; ++iIon) {
        const amrex::Real numi = get_number_density(i, j, k, iIon + 1);
        rhoit += numi * MoMi_S[iIon + 1];
        qit += numi * QoQi_S[iIon + 1];
      }
      moq = (qit != 0.0) ? (rhoit / qit) : amrex::Real(0.0);
    }
    amrex::Real rhot = 0.0;
    for (int is0 = 0; is0 < nS; ++is0)
      rhot += MoMi_S[is0] * get_number_density(i, j, k, is0);
    amrex::Real u = nodeArr(i, j, k, iU_I[0]);
    if (rhot != 0.0)
      u -= moq * nodeArr(i, j, k, iJ) / rhot;
    return u;
  }

  AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void get_hybrid_ui(
      int i, int j, int k, amrex::Real& ux, amrex::Real& uy,
      amrex::Real& uz) const {
    if (nS <= 1) {
      ux = get_u_comp(i, j, k, 0, iUx_I, iJx);
      uy = get_u_comp(i, j, k, 0, iUy_I, iJy);
      uz = get_u_comp(i, j, k, 0, iUz_I, iJz);
      return;
    }
    amrex::Real qSum = 0.0, uxSum = 0.0, uySum = 0.0, uzSum = 0.0;
    for (int s = 0; s < nS; ++s) {
      const amrex::Real qs = (s < QoQi_S.size()) ? QoQi_S[s] : amrex::Real(1.0);
      const amrex::Real qn = qs * get_number_density(i, j, k, s);
      if (qn != 0.0) {
        qSum += qn;
        uxSum += qn * get_u_comp(i, j, k, s, iUx_I, iJx);
        uySum += qn * get_u_comp(i, j, k, s, iUy_I, iJy);
        uzSum += qn * get_u_comp(i, j, k, s, iUz_I, iJz);
      }
    }
    if (qSum != 0.0) {
      ux = uxSum / qSum;
      uy = uySum / qSum;
      uz = uzSum / qSum;
    } else {
      ux = get_u_comp(i, j, k, 0, iUx_I, iJx);
      uy = get_u_comp(i, j, k, 0, iUy_I, iJy);
      uz = get_u_comp(i, j, k, 0, iUz_I, iJz);
    }
  }

  AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE amrex::Real get_node_E(
      int i, int j, int k, int iVar) const {
    if (useElectronFluid) {
      const int comp = (iVar == 0) ? iEx : ((iVar == 1) ? iEy : iEz);
      return nodeArr(i, j, k, comp);
    }
    amrex::Real ux = 0.0, uy = 0.0, uz = 0.0;
    if (useHybridPIC) {
      get_hybrid_ui(i, j, k, ux, uy, uz);
    } else if (OhmU == kOhmUe) {
      if (iVar != 0)
        ux = get_u_comp(i, j, k, 0, iUx_I, iJx);
      if (iVar != 1)
        uy = get_u_comp(i, j, k, 0, iUy_I, iJy);
      if (iVar != 2)
        uz = get_u_comp(i, j, k, 0, iUz_I, iJz);
    } else if (OhmU == kOhmUi) {
      if (iVar != 0)
        ux = get_u_comp(i, j, k, 1, iUx_I, iJx);
      if (iVar != 1)
        uy = get_u_comp(i, j, k, 1, iUy_I, iJy);
      if (iVar != 2)
        uz = get_u_comp(i, j, k, 1, iUz_I, iJz);
    } else if (OhmU == kOhmUMHD) {
      const amrex::Real r0 = MoMi_S[0] / (MoMi_S[0] + MoMi_S[1]);
      const amrex::Real r1 = amrex::Real(1.0) - r0;
      if (iVar != 0)
        ux = r0 * get_u_comp(i, j, k, 0, iUx_I, iJx) +
             r1 * get_u_comp(i, j, k, 1, iUx_I, iJx);
      if (iVar != 1)
        uy = r0 * get_u_comp(i, j, k, 0, iUy_I, iJy) +
             r1 * get_u_comp(i, j, k, 1, iUy_I, iJy);
      if (iVar != 2)
        uz = r0 * get_u_comp(i, j, k, 0, iUz_I, iJz) +
             r1 * get_u_comp(i, j, k, 1, iUz_I, iJz);
    }
    const amrex::Real bx = (iVar != 0) ? nodeArr(i, j, k, iBx) : 0.0;
    const amrex::Real by = (iVar != 1) ? nodeArr(i, j, k, iBy) : 0.0;
    const amrex::Real bz = (iVar != 2) ? nodeArr(i, j, k, iBz) : 0.0;
    amrex::Real e = (iVar == 0)   ? (uz * by - uy * bz)
                    : (iVar == 1) ? (ux * bz - uz * bx)
                                  : (uy * bx - ux * by);
    if (useResist) {
      const int iJ = (iVar == 0) ? iJx : ((iVar == 1) ? iJy : iJz);
      e += etaNO * nodeArr(i, j, k, iJ);
    }
    return e;
  }
};

class FluidInterface : public GridAccess, public FluidInterfaceParameters {
  // NormalizationParams is a derived, immutable snapshot of fi's parameters.
  friend class NormalizationParams;

protected:
  // The shared Grid reference and the mesh queries live in GridAccess.
  FluidType myType = PICFluid;

  std::string tag;
  std::string gridName;
  std::string printPrefix;
  int gridID;

  amrex::Vector<amrex::MultiFab> nodeFluid;
  amrex::Vector<amrex::MultiFab> centerB;

  bool isnodeFluidReady = false;

public:
  // Shared mesh queries (n_lev, Geom(iLev), DistributionMap, cell_status,
  // get_base_grid, lev_string, get_finest_lev, ...) are inherited from
  // GridAccess.

  FluidInterface(Grid& gridIn, std::string tag,
                 const amrex::Vector<int>& iParam,
                 const amrex::Vector<amrex::Real>& norm,
                 const amrex::Vector<amrex::Real>& paramComm,
                 bool useHybridIn = false);

  FluidInterface(Grid& gridIn, std::string tag, bool useHybridIn = false,
                 FluidType typeIn = PICFluid)
      : GridAccess(gridIn), myType(typeIn), tag(tag), gridID(gridIn.get_id()) {
    gridName = std::string("FLEKS") + std::to_string(gridID);
    printPrefix = tag.empty() ? gridName + ": " : gridName + " " + tag + ": ";
    initFromSWMF = false;
    useHybridPIC = useHybridIn;

    if (myType != PICFluid)
      nS = 0;
  }

  // Initialization from other FluidInterface
  FluidInterface(Grid& gridIn, const FluidInterface& other, int id,
                 std::string tag, FluidType typeIn = PICFluid)
      : GridAccess(gridIn),
        FluidInterfaceParameters(other),
        myType(typeIn),
        tag(tag),
        gridID(id) {
    gridName = std::string("FLEKS") + std::to_string(gridID);
    printPrefix = tag.empty() ? gridName + ": " : gridName + " " + tag + ": ";
  }

  virtual ~FluidInterface() = default;

  FluidType my_type() { return myType; }

  // Copy the FluidInterfaceParameters slice from another FluidInterface.
  // Used by Domain to keep the source / test-particle grids' parameters in
  // sync with the primary fluid interface: they are copy-constructed from
  // *fi before read_param populates *fi, so their snapshot is stale until
  // this sync runs.  Only the FluidInterfaceParameters members are copied;
  // the Grid data and SourceInterface / UserSource members are preserved.
  void sync_fluid_interface_params(const FluidInterface& other) {
    static_cast<FluidInterfaceParameters&>(*this) =
        static_cast<const FluidInterfaceParameters&>(other);
  }

  void set_period_start_si(amrex::Real t) { tStartSI = t; }

  amrex::Real get_period_start_si() const { return tStartSI; }

  void save_amrex_file();

  void read_param(const std::string& command, ReadParam& param);

  void post_process_param(bool receiveICOnly);

  virtual void post_regrid() {
    // Array redistribution creates fine nodes before their fluid state can be
    // interpolated from the retained coarse level.
    distribute_arrays();
    fill_new_cells();
  }

  void distribute_arrays();
  void fill_new_cells();

  int count_couple_node_number();

  int loop_through_node(std::string action, amrex::Real* const pos_DI = nullptr,
                        const amrex::Real* const data = nullptr,
                        const int* const index = nullptr);

  void find_mpi_rank_for_points(const int nPoint,
                                const amrex::Real* const xyz_I,
                                int* const rank_I);

  void get_couple_node_loc(amrex::Real* const pos_DI);

  void set_node_fluid(const amrex::Real* const data, const int* const index,
                      const std::vector<std::string>& names);

  void set_node_fluid();

  void set_node_fluid(const FluidInterface& other);

  void set_node_fluid_to_zero() {
    for (int iLev = 0; iLev < n_lev(); ++iLev)
      nodeFluid[iLev].setVal(0.0);
  }

  void calc_current();

  void normalize_fluid_variables();

  void convert_moment_to_velocity(bool phyNodeOnly = false, bool doWarn = true);

  void set_plasma_charge_and_mass(amrex::Real qomEl);

  // Publish the immutable normParams; scalarOnly skips per-variable factors.
  void finalize_normalization(bool scalarOnly = false);

  void analyze_var_names(bool useNeutral = false);

  /** Get normal and perpendicular unit vectors relative to magnetic field */
  void calc_mag_base_vector(const amrex::Real Bx, const amrex::Real By,
                            const amrex::Real Bz, Basis3x3& norm_DD) const;

  void calc_fluid_state(const amrex::Real* dataPIC_I,
                        amrex::Real* dataFluid_I) const;
  void calc_fluid_state_hybrid(const amrex::Real* dataPIC_I,
                               amrex::Real* dataFluid_I) const;

  void print_info() const;

  void get_for_points(const int nDim, const int nPoint,
                      const amrex::Real* const xyz_I, amrex::Real* const data_I,
                      const int nVar, const amrex::Real coef = 1,
                      const amrex::Vector<int>& idxMap = {});

  void get_moments_for_points(const int nDim, const int nPoint,
                              const amrex::Real* const xyz_I,
                              amrex::Real* const data_I, const int nVar,
                              const amrex::Real coef) {
    amrex::Vector<int> idxMap;
    idxMap.reserve(5 * nFluid);
    for (int i = 0; i < nFluid; i++) {
      idxMap.push_back(iRho_I[i]);
      idxMap.push_back(iRhoUx_I[i]);
      idxMap.push_back(iRhoUy_I[i]);
      idxMap.push_back(iRhoUz_I[i]);
      idxMap.push_back(iP_I[i]);
    }

    if (nVar != idxMap.size()) {
      amrex::Print() << "nVar = " << nVar
                     << " idxMap.size() = " << idxMap.size() << std::endl;
      amrex::Abort("Error: nVar != idxMap.size(). It is likely BATSRUS was "
                   "compiled with incorrect equation module.");
    }
    get_for_points(nDim, nPoint, xyz_I, data_I, nVar, coef, idxMap);
  }

  int get_nCellPerPatch() const { return nCellPerPatch; }

  bool get_UseAnisoP() const { return (useAnisoP); }

  bool get_useElectronFluid() const { return useElectronFluid; }

  bool get_useHybridPIC() const { return useHybridPIC; }

  bool get_useMhdPe() const { return useMhdPe; }
  int get_iPe() const { return iPe; }

  // Slots of species `is` in nodeFluid. Only meaningful for a stand-alone
  // state (one rho/u/p group per species, see post_process_param).
  int get_iRho(int is) const { return iRho_I[is]; }
  int get_iUx(int is) const { return iUx_I[is]; }
  int get_iUy(int is) const { return iUy_I[is]; }
  int get_iUz(int is) const { return iUz_I[is]; }
  int get_iP(int is) const { return iP_I[is]; }

  amrex::MultiFab& get_node_fluid(int iLev) { return nodeFluid[iLev]; }
  const amrex::MultiFab& get_node_fluid(int iLev) const {
    return nodeFluid[iLev];
  }
  bool has_node_fluid(int iLev) const {
    return iLev >= 0 && iLev < static_cast<int>(nodeFluid.size()) &&
           !nodeFluid[iLev].empty();
  }
  amrex::MultiFab& get_center_B_mf(int iLev) { return centerB[iLev]; }
  const amrex::MultiFab& get_center_B_mf(int iLev) const {
    return centerB[iLev];
  }
  bool has_center_B_mf(int iLev) const {
    return iLev >= 0 && iLev < static_cast<int>(centerB.size()) &&
           !centerB[iLev].empty();
  }
  bool is_node_fluid_ready() const { return isnodeFluidReady; }
  bool is_init_from_swmf() const { return initFromSWMF; }

  amrex::Real get_MoMi(int is) const {
    return (is >= 0 && is < static_cast<int>(MoMi_S.size())) ? MoMi_S[is] : 1.0;
  }
  amrex::Real get_QoQi(int is) const {
    return (is >= 0 && is < static_cast<int>(QoQi_S.size())) ? QoQi_S[is] : 1.0;
  }

  template <typename Type>
  amrex::Real get_pe(const amrex::MFIter& mfi, const Type xyz,
                     const int iLev = 0) const {
    if (iPe >= 0) {
      return get_value(mfi, xyz, iPe, iLev);
    } else if (!iP_I.empty() && iP_I[0] >= 0 && PeRatio > 0.0) {
      return PeRatio * get_value(mfi, xyz, iP_I[0], iLev);
    }
    return 0.0;
  }

  int get_fluid_dimension() const { return (nDimFluid); }

  int get_nS() const { return nS; }

  int get_nFluid() const { return nFluid; }

  const amrex::Vector<std::string>& get_var_names() const { return varNames; }

  // Read-only accessors for the shared, frozen normalization state.
  amrex::Real get_Si2NoL() const { return (normParams->Si2NoL); }
  amrex::Real get_Si2NoM() const { return (1. / mNormSI); }
  amrex::Real get_Si2NoRho() const { return normParams->Si2NoRho; }
  amrex::Real get_Si2NoV() const { return normParams->Si2NoV; }
  amrex::Real get_Si2NoB() const { return normParams->Si2NoB; }
  amrex::Real get_Si2NoP() const { return normParams->Si2NoP; }

  amrex::Real get_lnorm_si() const { return lNormSI; }
  amrex::Real get_unorm_si() const { return uNormSI; }
  amrex::Real get_mnorm_si() const { return mNormSI; }

  amrex::Real get_cLight_SI() const { return uNormSI; }

  amrex::Real get_rPlanet_SI() const { return rPlanetSi; }

  int get_scaling_factor() const { return ScalingFactor; }

  amrex::Real get_MhdNo2SiL() const { return (MhdNo2SiL); }

  amrex::Real get_Si2No_V(int idx) const { return normParams->Si2No_V[idx]; }

  amrex::Real get_No2Si_V(int idx) const { return normParams->No2Si_V[idx]; }
  amrex::Real get_No2SiL() const { return (normParams->No2SiL); }
  amrex::Real get_No2SiRho() const { return (1. / normParams->Si2NoRho); }
  amrex::Real get_No2SiV() const { return (1. / normParams->Si2NoV); }
  amrex::Real get_No2SiB() const { return (1. / normParams->Si2NoB); }
  amrex::Real get_No2SiE() const {
    return (normParams->Si2NoE > 0.0 ? 1. / normParams->Si2NoE : 1.0);
  }
  amrex::Real get_No2SiP() const { return (1. / normParams->Si2NoP); }
  amrex::Real get_No2SiJ() const { return (1. / normParams->Si2NoJ); }
  amrex::Real get_No2SiM() const { return mNormSI; }

  amrex::Real get_species_mass(int i) const { return MoMi_S[i]; }
  amrex::Real get_species_charge(int i) const { return QoQi_S[i]; }

  // Derived temperature + MHD-length conversions.
  amrex::Real get_Si2NoT() const { return normParams->si2noT(); }
  amrex::Real get_No2SiT() const { return normParams->no2siT(); }
  amrex::Real get_MhdNo2NoL() const { return (MhdNo2SiL * normParams->Si2NoL); }

  void sum_boundary() {
    timing_func("FI::sum_boundary");
    for (int iLev = 0; iLev < n_lev(); ++iLev)
      nodeFluid[iLev].SumBoundary(Geom(iLev).periodicity());

    for (int iLev = n_lev() - 2; iLev >= 0; iLev--) {
      sum_two_lev_interface_node(
          nodeFluid[iLev], nodeFluid[iLev + 1], 0, nodeFluid[iLev].nComp(),
          refRatio(iLev), Geom(iLev), Geom(iLev + 1), node_status(iLev + 1));
    }

    // Correct domain edge nodes
    for (int iLev = 0; iLev < n_lev() - 1; iLev++) {
      interp_from_coarse_to_fine_for_domain_edge(
          nodeFluid[iLev], nodeFluid[iLev + 1], 0, nodeFluid[iLev].nComp(),
          refRatio(iLev), Geom(iLev), Geom(iLev + 1), node_status(iLev + 1));
    }
  }

  void fill_boundary() {
    timing_func("FI::fill_boundary");
    for (int iLev = 0; iLev < n_lev(); ++iLev) {
      if (!nodeFluid[iLev].empty())
        nodeFluid[iLev].FillBoundary(Geom(iLev).periodicity());
    }
  }

  virtual int get_neu_source_region(const amrex::MFIter& mfi,
                                    const amrex::IntVect ijk,
                                    const int iLev) const {
    return -1;
  }

  void set_resistivity(amrex::Real etaSIIn) {
    // In SI unit R = u_si*L_si/eta_si, where eta_si is magnetic
    // diffusivity with unit m^2/s. In normalized CGS unit R =
    // u_pic*L_pic/(eta_pic/4pi), where eta_pic is also magnetic
    // diffusivity. Magnetic Reynolds number R should not change, so
    // eta_pic = 4*pi*eta_si*Si2NoV*Si2NoL.
    etaSI = etaSIIn;
    useResist = etaSI > 0;
    if (useResist)
      etaNO = fourPI * etaSI * normParams->Si2NoV * normParams->Si2NoL;
  }

  void set_ohm_u(std::string ss) {
    if (ss.find("ue") != std::string::npos) {
      OhmU = OhmUe_;
    } else if (ss.find("ui") != std::string::npos) {
      OhmU = OhmUi_;
    } else if (ss.find("umhd") != std::string::npos) {
      OhmU = OhmUMHD_;
    } else {
      amrex::Print() << "Error: unknown velocity type: " << ss
                     << " It should be 'ue', 'ui' or 'umhd' " << std::endl;
      amrex::Abort(" ");
    }
  }

  void save_restart_data() {
    if (is_grid_empty())
      return;

    const std::string prefix = get_restart_out_dir() + gridName;
    write_restart_mf(nodeFluid, prefix + "_Interface_nodeFluid");
    write_restart_mf(centerB, prefix + "_Interface_centerB");
  }

  void read_restart() {
    if (is_grid_empty())
      return;

    amrex::Print() << "FluidInterface::read_restart() start....." << std::endl;
    const std::string prefix = component + "/restartIN/" + gridName;
    read_restart_mf(nodeFluid, prefix + "_Interface_nodeFluid", false);
    read_restart_mf(centerB, prefix + "_Interface_centerB", false);
    isnodeFluidReady = true;
  }

  void add_rho_to_loc(const amrex::Real& val, const amrex::MFIter& mfi,
                      const amrex::RealVect xyz, const int iFluid,
                      const int iLev) {
    add_to_mf(val, nodeFluid[iLev], mfi, Geom(iLev), xyz, iRho_I[iFluid]);
  }

  void add_mx_to_loc(const amrex::Real& val, const amrex::MFIter& mfi,
                     const amrex::RealVect xyz, const int iFluid,
                     const int iLev) {
    add_to_mf(val, nodeFluid[iLev], mfi, Geom(iLev), xyz, iRhoUx_I[iFluid]);
  }

  void add_my_to_loc(const amrex::Real& val, const amrex::MFIter& mfi,
                     const amrex::RealVect xyz, const int iFluid,
                     const int iLev) {
    add_to_mf(val, nodeFluid[iLev], mfi, Geom(iLev), xyz, iRhoUy_I[iFluid]);
  }

  void add_mz_to_loc(const amrex::Real& val, const amrex::MFIter& mfi,
                     const amrex::RealVect xyz, const int iFluid,
                     const int iLev) {
    add_to_mf(val, nodeFluid[iLev], mfi, Geom(iLev), xyz, iRhoUz_I[iFluid]);
  }

  void add_p_to_loc(const amrex::Real& val, const amrex::MFIter& mfi,
                    const amrex::RealVect xyz, const int iFluid,
                    const int iLev) {
    add_to_mf(val, nodeFluid[iLev], mfi, Geom(iLev), xyz, iP_I[iFluid]);
  }

  void add_to_loc(const amrex::Real& val, const amrex::MFIter& mfi,
                  const amrex::RealVect xyz, const int iVar, const int iLev) {
    add_to_mf(val, nodeFluid[iLev], mfi, Geom(iLev), xyz, iVar);
  }

  amrex::Real get_center_b(const amrex::MFIter& mfi, const amrex::IntVect ijk,
                           const int iDir, const int iLev = 0) const {
    const auto& arr = centerB[iLev][mfi].array();
    return arr(ijk, iDir);
  }

  amrex::Real get_value(const amrex::MFIter& mfi, const amrex::IntVect ijk,
                        const int iVar, const int iLev = 0) const {
    const auto& arr = nodeFluid[iLev][mfi].array();
    return arr(ijk, iVar);
  }

  amrex::Real get_value(const amrex::MFIter& mfi, const amrex::RealVect xyz,
                        const int iVar, const int iLev = 0) const {
    return get_value_at_loc(nodeFluid[iLev], mfi, Geom(iLev), xyz, iVar);
  }

  template <typename T>
  amrex::Real get_number_density(const amrex::MFIter& mfi, const T xyz,
                                 const int is, const int iLev = 0) const {
    amrex::Real Rho, NumDens;

    if (!initFromSWMF && is < static_cast<int>(iRho_I.size())) {
      Rho = get_value(mfi, xyz, iRho_I[is], iLev);
      return Rho / MoMi_S[is];
    }

    if (useHybridPIC) {
      if (useMultiFluid || useMultiSpecies) {
        if (is < static_cast<int>(iRho_I.size()) && iRho_I[is] >= 0) {
          Rho = get_value(mfi, xyz, iRho_I[is], iLev);
          return (is < static_cast<int>(MoMi_S.size()) && MoMi_S[is] > 0.0)
                     ? (Rho / MoMi_S[is])
                     : Rho;
        }
      } else {
        if (!iRho_I.empty() && iRho_I[0] >= 0) {
          Rho = get_value(mfi, xyz, iRho_I[0], iLev);
          return (is < static_cast<int>(MoMi_S.size()) && MoMi_S[is] > 0.0)
                     ? (Rho / MoMi_S[is])
                     : Rho;
        }
      }
      return 0.0;
    }

    if (useElectronFluid) {
      Rho = get_value(mfi, xyz, iRho_I[is], iLev);
      NumDens = Rho / MoMi_S[is];
    } else if (useMultiFluid || useMultiSpecies) {
      if (is == 0) {
        // Electron
        NumDens = 0;
        for (int iIon = 0; iIon < nIon; ++iIon) {
          Rho = get_value(mfi, xyz, iRho_I[iIon], iLev);
          NumDens += Rho / MoMi_S[iIon + 1];
        }
      } else {
        // Ion
        Rho = get_value(mfi, xyz, iRho_I[is - 1], iLev);
        NumDens = Rho / MoMi_S[is];
      }
    } else {
      // Electrons and iones have same density, ignoring is
      Rho = get_value(mfi, xyz, iRho_I[0], iLev);
      NumDens = Rho * invSumMass;
    }
    return (NumDens);
  }

  template <typename Type>
  amrex::Real get_u(const amrex::MFIter& mfi, const Type xyz, const int is,
                    const amrex::Vector<int>& iU_I, const int iJ,
                    const int iLev = 0) const {

    amrex::Real U, J, Rhoit, Qit, Rhot;

    // A stand-alone state (#UNIFORMSTATE layout, also used by the PIC plasma
    // state and the source terms) stores one velocity per species, as
    // get_number_density() and get_p() assume. The hybrid branch below
    // describes the single-fluid MHD layout of a coupled run instead.
    if (!initFromSWMF && useElectronFluid &&
        is < static_cast<int>(iU_I.size()) && iU_I[is] >= 0) {
      return get_value(mfi, xyz, iU_I[is], iLev);
    }

    if (useHybridPIC) {
      if (useMultiFluid) {
        if (is < static_cast<int>(iU_I.size()) && iU_I[is] >= 0) {
          return get_value(mfi, xyz, iU_I[is], iLev);
        }
      } else {
        if (!iU_I.empty() && iU_I[0] >= 0) {
          return get_value(mfi, xyz, iU_I[0], iLev);
        }
      }
      return 0.0;
    }

    if (useElectronFluid) {
      U = get_value(mfi, xyz, iU_I[is], iLev);
    } else if (useMultiFluid) {
      if (is == 0) {
        // Electron
        /** Ue = (J - sum(ni*qi*Ui))/(ne*qe)
               = J/(ne*qe) + sum(ni*Ui)/ne */
        amrex::Real Ui, ni, ne;
        J = get_value(mfi, xyz, iJ, iLev);
        ne = get_number_density(mfi, xyz, 0, iLev);
        U = J / (QoQi_S[0] * ne);

        for (int iIon = 0; iIon < nIon; ++iIon) {
          Ui = get_u(mfi, xyz, iIon + 1, iU_I, iJ, iLev);
          ni = get_number_density(mfi, xyz, iIon + 1, iLev);
          U += ni * Ui / ne;
        }
      } else {
        // Ion
        U = get_value(mfi, xyz, iU_I[is - 1], iLev);
      }
    } else {
      // Single fluid or multi-species.

      // Ui = U_{MHD} - me/qe*J/Rho;
      // where Rho is total density include electrons.
      // Ue = U_{MHD} - Rhoit/Qit*J/Rho;
      // where Rhoit = sum(ni*Mi), Qit = sum(ni*Qi).

      amrex::Real moq, Numi;
      if (is == 0) {
        Rhoit = 0;
        Qit = 0;
        for (int iIon = 0; iIon < nIon; ++iIon) {
          Numi = get_number_density(mfi, xyz, iIon + 1, iLev);
          Rhoit += Numi * MoMi_S[iIon + 1];
          Qit += Numi * QoQi_S[iIon + 1];
        }
        moq = 0;
        if (Qit != 0)
          moq = Rhoit / Qit;
      } else
        moq = MoMi_S[0] / QoQi_S[0];

      Rhot = 0;
      for (int is0 = 0; is0 < nS; ++is0) {
        Rhot += MoMi_S[is0] * get_number_density(mfi, xyz, is0, iLev);
      }

      U = get_value(mfi, xyz, iU_I[0], iLev);
      J = get_value(mfi, xyz, iJ, iLev);

      if (Rhot != 0)
        U -= moq * J / Rhot;
    }
    return U;
  }

  template <typename T>
  amrex::Real get_fluid_mass_density(const amrex::MFIter& mfi, const T xyz,
                                     const int is, const int iLev = 0) const {
    return get_value(mfi, xyz, iRho_I[is], iLev);
  }

  template <typename Type>
  amrex::Real get_fluid_p(const amrex::MFIter& mfi, const Type xyz,
                          const int is, const int iLev = 0) const {
    return get_value(mfi, xyz, iP_I[is], iLev);
  }

  template <typename Type>
  amrex::Real get_fluid_uth(const amrex::MFIter& mfi, const Type xyz,
                            const int is, const int iLev = 0) const {
    // 'uth' returned by this method is defined as: uth = sqrt(kT/m)
    // PV = nkT
    // kT/m = PV/(nm) = P/rho
    // So, uth = sqrt(P/rho)
    amrex::Real uth = 0, p, rho;
    p = get_fluid_p(mfi, xyz, is, iLev);
    rho = get_fluid_mass_density(mfi, xyz, is, iLev);
    if (rho > 0)
      uth = sqrt(p / rho);
    return uth;
  }

  template <typename Type>
  amrex::Real get_fluid_ux(const amrex::MFIter& mfi, const Type xyz,
                           const int is, const int iLev = 0) const {
    return get_value(mfi, xyz, iUx_I[is], iLev);
  }

  template <typename Type>
  amrex::Real get_fluid_uy(const amrex::MFIter& mfi, const Type xyz,
                           const int is, const int iLev = 0) const {
    return get_value(mfi, xyz, iUy_I[is], iLev);
  }

  template <typename Type>
  amrex::Real get_fluid_uz(const amrex::MFIter& mfi, const Type xyz,
                           const int is, const int iLev = 0) const {
    return get_value(mfi, xyz, iUz_I[is], iLev);
  }

  template <typename Type>
  amrex::Real get_ux(const amrex::MFIter& mfi, const Type xyz, const int is,
                     const int iLev = 0) const {
    return get_u(mfi, xyz, is, iUx_I, iJx, iLev);
  }

  template <typename Type>
  amrex::Real get_uy(const amrex::MFIter& mfi, const Type xyz, const int is,
                     const int iLev = 0) const {
    return get_u(mfi, xyz, is, iUy_I, iJy, iLev);
  }

  template <typename Type>
  amrex::Real get_uz(const amrex::MFIter& mfi, const Type xyz, const int is,
                     const int iLev = 0) const {
    return get_u(mfi, xyz, is, iUz_I, iJz, iLev);
  }

  template <typename Type>
  amrex::Real get_ppar(const amrex::MFIter& mfi, const Type xyz, const int is,
                       const int iLev = 0) const {
    amrex::Real P;
    if (useMultiSpecies || useMultiFluid) {
      amrex::Abort("get_ppar has not been implemented for "
                   "multifluid/multispecies!");
    }

    if (useHybridPIC) {
      if (useMhdPe) {
        return get_value(mfi, xyz, iPpar_I[0], iLev);
      } else {
        return get_value(mfi, xyz, iPpar_I[0], iLev) * (1.0 - PeRatio);
      }
    }

    if (useElectronFluid) {
      P = get_value(mfi, xyz, iPpar_I[is], iLev);
    } else if (useMhdPe) {
      if (is == 0)
        P = get_value(mfi, xyz, iPe, iLev); // Electron
      if (is == 1)
        P = get_value(mfi, xyz, iPpar_I[0], iLev); // Ion
    } else {
      P = get_value(mfi, xyz, iPpar_I[0], iLev);
      if (is == 0)
        P *= PeRatio;
      else if (is == 1)
        P *= (1 - PeRatio);
    }

    return P;
  }

  template <typename Type>
  amrex::Real get_p(const amrex::MFIter& mfi, const Type xyz, const int is,
                    const int iLev = 0) const {
    if (!initFromSWMF && is < static_cast<int>(iP_I.size())) {
      return get_value(mfi, xyz, iP_I[is], iLev);
    }

    if (useHybridPIC) {
      if (useMultiFluid) {
        if (is < static_cast<int>(iP_I.size()) && iP_I[is] >= 0) {
          return get_value(mfi, xyz, iP_I[is], iLev);
        }
        return 0.0;
      } else {
        amrex::Real pTotIon = 0.0;
        if (!iP_I.empty() && iP_I[0] >= 0) {
          pTotIon = get_value(mfi, xyz, iP_I[0], iLev);
          if (!useMhdPe) {
            pTotIon *= (1.0 - PeRatio);
          }
        }
        if (useMultiSpecies && nIon > 1) {
          amrex::Real numTot = 0.0;
          for (int iIon = 0; iIon < nIon; ++iIon) {
            numTot += get_number_density(mfi, xyz, iIon, iLev);
          }
          if (numTot > 0.0) {
            return pTotIon * (get_number_density(mfi, xyz, is, iLev) / numTot);
          }
        }
        return pTotIon;
      }
    }

    amrex::Real P = 0.0;

    if (useElectronFluid) {
      P = get_value(mfi, xyz, iP_I[is], iLev);
    } else if (useMultiFluid) {
      // Multi-fluid.
      if (is == 0)
        P = get_value(mfi, xyz, iPe, iLev); // Electron
      else
        P = get_value(mfi, xyz, iP_I[is - 1], iLev); // Ion
    } else {
      // Single-fluid and multi-species.
      if (!useMhdPe) {
        P = get_value(mfi, xyz, iP_I[0], iLev);
        if (is == 0)
          P *= PeRatio;
        else if (is > 0)
          P *= (1 - PeRatio);
      } else {
        if (is == 0)
          P = get_value(mfi, xyz, iPe, iLev); // Electron
        else if (is > 0)
          P = get_value(mfi, xyz, iP_I[0], iLev); // Ion
      }

      // Split pressure among ions.
      if (useMultiSpecies && is > 0) {
        amrex::Real Numit;
        Numit = 0; // Number of all ions.
        for (int iIon = 0; iIon < nIon; ++iIon)
          Numit += get_number_density(mfi, xyz, iIon + 1, iLev);

        P *= get_number_density(mfi, xyz, is, iLev) / Numit;
      }
    }
    return P;
  }

  template <typename Type>
  amrex::Real get_pxx(const amrex::MFIter& mfi, const Type xyz, const int is,
                      const int iLev = 0) const {
    amrex::Real Pxx;
    if (useAnisoP) {
      amrex::Real Bx = get_value(mfi, xyz, iBx, iLev);
      amrex::Real By = get_value(mfi, xyz, iBy, iLev);
      amrex::Real Bz = get_value(mfi, xyz, iBz, iLev);
      amrex::Real Bt2 = Bx * Bx + By * By + Bz * Bz;

      amrex::Real Ppar = get_ppar(mfi, xyz, is, iLev);
      amrex::Real P = get_p(mfi, xyz, is, iLev);
      amrex::Real Pperp = 0.5 * (3.0 * P - Ppar);

      Pxx = Pperp + (Ppar - Pperp) * Bx * Bx / Bt2;

    } else {
      Pxx = get_p(mfi, xyz, is, iLev);
    }
    const amrex::Real ux = get_ux(mfi, xyz, is, iLev);
    return (QoQi_S[is] * (Pxx / MoMi_S[is] +
                          get_number_density(mfi, xyz, is, iLev) * ux * ux));
  }

  template <typename Type>
  amrex::Real get_pyy(const amrex::MFIter& mfi, const Type xyz, const int is,
                      const int iLev = 0) const {
    amrex::Real Pyy;
    if (useAnisoP) {
      amrex::Real Bx = get_value(mfi, xyz, iBx, iLev);
      amrex::Real By = get_value(mfi, xyz, iBy, iLev);
      amrex::Real Bz = get_value(mfi, xyz, iBz, iLev);
      amrex::Real Bt2 = Bx * Bx + By * By + Bz * Bz;

      amrex::Real Ppar = get_ppar(mfi, xyz, is, iLev);
      amrex::Real P = get_p(mfi, xyz, is, iLev);
      amrex::Real Pperp = 0.5 * (3.0 * P - Ppar);

      Pyy = Pperp + (Ppar - Pperp) * By * By / Bt2;

    } else {
      Pyy = get_p(mfi, xyz, is, iLev);
    }
    const amrex::Real uy = get_uy(mfi, xyz, is, iLev);
    return (QoQi_S[is] * (Pyy / MoMi_S[is] +
                          get_number_density(mfi, xyz, is, iLev) * uy * uy));
  }

  template <typename Type>
  amrex::Real get_pzz(const amrex::MFIter& mfi, const Type xyz, const int is,
                      const int iLev = 0) const {
    amrex::Real Pzz;
    if (useAnisoP) {
      amrex::Real Bx = get_value(mfi, xyz, iBx, iLev);
      amrex::Real By = get_value(mfi, xyz, iBy, iLev);
      amrex::Real Bz = get_value(mfi, xyz, iBz, iLev);
      amrex::Real Bt2 = Bx * Bx + By * By + Bz * Bz;

      amrex::Real Ppar = get_ppar(mfi, xyz, is, iLev);
      amrex::Real P = get_p(mfi, xyz, is, iLev);
      amrex::Real Pperp = 0.5 * (3.0 * P - Ppar);

      Pzz = Pperp + (Ppar - Pperp) * Bz * Bz / Bt2;

    } else {
      Pzz = get_p(mfi, xyz, is, iLev);
    }
    const amrex::Real uz = get_uz(mfi, xyz, is, iLev);
    return (QoQi_S[is] * (Pzz / MoMi_S[is] +
                          get_number_density(mfi, xyz, is, iLev) * uz * uz));
  }

  template <typename Type>
  amrex::Real get_pxy(const amrex::MFIter& mfi, const Type xyz, const int is,
                      const int iLev = 0) const {
    amrex::Real Pxy = 0;
    if (useAnisoP) {
      amrex::Real Bx = get_value(mfi, xyz, iBx, iLev);
      amrex::Real By = get_value(mfi, xyz, iBy, iLev);
      amrex::Real Bz = get_value(mfi, xyz, iBz, iLev);
      amrex::Real Bt2 = Bx * Bx + By * By + Bz * Bz;

      amrex::Real Ppar = get_ppar(mfi, xyz, is, iLev);
      amrex::Real P = get_p(mfi, xyz, is, iLev);
      amrex::Real Pperp = 0.5 * (3.0 * P - Ppar);

      Pxy = (Ppar - Pperp) * Bx * By / Bt2;
    }

    return QoQi_S[is] *
           (Pxy / MoMi_S[is] + get_number_density(mfi, xyz, is, iLev) *
                                   get_ux(mfi, xyz, is, iLev) *
                                   get_uy(mfi, xyz, is, iLev));
  }

  template <typename Type>
  amrex::Real get_pxz(const amrex::MFIter& mfi, const Type xyz, const int is,
                      const int iLev = 0) const {
    amrex::Real Pxz = 0;
    if (useAnisoP) {
      amrex::Real Bx = get_value(mfi, xyz, iBx, iLev);
      amrex::Real By = get_value(mfi, xyz, iBy, iLev);
      amrex::Real Bz = get_value(mfi, xyz, iBz, iLev);
      amrex::Real Bt2 = Bx * Bx + By * By + Bz * Bz;

      amrex::Real Ppar = get_ppar(mfi, xyz, is, iLev);
      amrex::Real P = get_p(mfi, xyz, is, iLev);
      amrex::Real Pperp = 0.5 * (3.0 * P - Ppar);

      Pxz = (Ppar - Pperp) * Bx * Bz / Bt2;
    }

    return QoQi_S[is] *
           (Pxz / MoMi_S[is] + get_number_density(mfi, xyz, is, iLev) *
                                   get_ux(mfi, xyz, is, iLev) *
                                   get_uz(mfi, xyz, is, iLev));
  }

  template <typename Type>
  amrex::Real get_pyz(const amrex::MFIter& mfi, const Type xyz, const int is,
                      const int iLev = 0) const {
    amrex::Real Pyz = 0;
    if (useAnisoP) {
      amrex::Real Bx = get_value(mfi, xyz, iBx, iLev);
      amrex::Real By = get_value(mfi, xyz, iBy, iLev);
      amrex::Real Bz = get_value(mfi, xyz, iBz, iLev);
      amrex::Real Bt2 = Bx * Bx + By * By + Bz * Bz;

      amrex::Real Ppar = get_ppar(mfi, xyz, is, iLev);
      amrex::Real P = get_p(mfi, xyz, is, iLev);
      amrex::Real Pperp = 0.5 * (3.0 * P - Ppar);

      Pyz = (Ppar - Pperp) * By * Bz / Bt2;
    }

    return QoQi_S[is] *
           (Pyz / MoMi_S[is] + get_number_density(mfi, xyz, is, iLev) *
                                   get_uy(mfi, xyz, is, iLev) *
                                   get_uz(mfi, xyz, is, iLev));
  }

  template <typename Type>
  amrex::Real get_uth_iso(const amrex::MFIter& mfi, const Type xyz,
                          const int is, const int iLev = 0) const {
    amrex::Real uth = 0, p, ni;
    p = get_p(mfi, xyz, is, iLev);
    ni = get_number_density(mfi, xyz, is, iLev);
    // A node pressure from few particles can come out slightly negative.
    if (ni > 0 && p > 0)
      uth = sqrt(p / (ni * MoMi_S[is]));
    return uth;
  }

  template <typename Type>
  void set_particle_uth_iso(const int iLev, const amrex::MFIter& mfi,
                            const Type xyz, amrex::Real* u, amrex::Real* v,
                            amrex::Real* w, const amrex::Real rand1,
                            const amrex::Real rand2, const amrex::Real rand3,
                            const amrex::Real rand4, const int is,
                            const amrex::Real uthIn = -1) const {
    amrex::Real harvest, prob, theta, uth;

    // u = X velocity
    harvest = rand1;
    prob = sqrt(-2.0 * log(1.0 - .999999999 * harvest));
    harvest = rand2;
    theta = 2.0 * M_PI * harvest;
    uth = (uthIn >= 0 ? uthIn : get_uth_iso(mfi, xyz, is, iLev));

    (*u) = uth * prob * cos(theta);
    // v = Y velocity
    (*v) = uth * prob * sin(theta);
    // w = Z velocity
    harvest = rand3;
    prob = sqrt(-2.0 * log(1.0 - .999999999 * harvest));
    harvest = rand4;
    theta = 2.0 * M_PI * harvest;
    (*w) = uth * prob * cos(theta);
  }

  template <typename Type>
  void set_particle_uth_aniso(const int iLev, const amrex::MFIter& mfi,
                              const Type xyz, amrex::Real* u, amrex::Real* v,
                              amrex::Real* w, const amrex::Real rand1,
                              const amrex::Real rand2, const amrex::Real rand3,
                              const amrex::Real rand4, const int is,
                              const amrex::Real uthParIn = -1,
                              const amrex::Real uthPerpIn = -1) const {
    amrex::Real Bx, By, Bz, P, Ppar, Pperp, Uthperp, Uthpar, Uthperp1, Uthperp2,
        prob, theta;
    Basis3x3 norm_DD;
    // indices for the norm_DD matrix
    enum { Norm_ = 0, Perp1_ = 1, Perp2_ = 2, X_ = 0, Y_ = 1, Z_ = 2 };

    if (useMultiFluid || useMultiSpecies) {
      amrex::Abort("setFluidanisoUth has not been implemented for "
                   "multifluid/multispecies!");
    }

    // Get number density and B at the particle position
    amrex::Real ni = get_number_density(mfi, xyz, is, iLev);
    Bx = get_value(mfi, xyz, iBx, iLev);
    By = get_value(mfi, xyz, iBy, iLev);
    Bz = get_value(mfi, xyz, iBz, iLev);

    // Get Parallel and perpendicular pressure
    Ppar = get_ppar(mfi, xyz, is, iLev);
    P = get_p(mfi, xyz, is, iLev);
    Pperp = 0.5 * (3.0 * P - Ppar);

    // Get 3 unit vectors spanning the vector space (stack-allocated, zero heap)
    calc_mag_base_vector(Bx, By, Bz, norm_DD);

    // Get the thermal velocities
    prob = sqrt(-2.0 * log(1.0 - .999999999 * rand1));
    theta = 2.0 * M_PI * rand2;
    Uthpar = uthParIn >= 0 ? uthParIn
                           : sqrt(Ppar / (MoMi_S[is] * ni)) * prob * cos(theta);

    prob = sqrt(-2.0 * log(1.0 - .999999999 * rand3));
    theta = 2.0 * M_PI * rand4;
    Uthperp =
        uthPerpIn >= 0 ? uthPerpIn : sqrt(Pperp / (MoMi_S[is] * ni)) * prob;
    Uthperp1 = Uthperp * cos(theta);
    Uthperp2 = Uthperp * sin(theta);

    // Set particle thermal velocity
    (*u) = Uthpar * norm_DD[Norm_][X_] + Uthperp1 * norm_DD[Perp1_][X_] +
           Uthperp2 * norm_DD[Perp2_][X_];
    (*v) = Uthpar * norm_DD[Norm_][Y_] + Uthperp1 * norm_DD[Perp1_][Y_] +
           Uthperp2 * norm_DD[Perp2_][Y_];
    (*w) = Uthpar * norm_DD[Norm_][Z_] + Uthperp1 * norm_DD[Perp1_][Z_] +
           Uthperp2 * norm_DD[Perp2_][Z_];
  }

  template <typename Type>
  amrex::Real get_bx(const amrex::MFIter& mfi, const Type xyz,
                     const int iLev = 0) const {
    return get_value(mfi, xyz, iBx, iLev);
  }

  template <typename Type>
  amrex::Real get_by(const amrex::MFIter& mfi, const Type xyz,
                     const int iLev = 0) const {
    return get_value(mfi, xyz, iBy, iLev);
  }

  template <typename Type>
  amrex::Real get_bz(const amrex::MFIter& mfi, const Type xyz,
                     const int iLev = 0) const {
    return get_value(mfi, xyz, iBz, iLev);
  }

  template <typename Type>
  void get_hybrid_ui(const amrex::MFIter& mfi, const Type xyz, const int iLev,
                     amrex::Real& ux, amrex::Real& uy, amrex::Real& uz) const {
    if (nS <= 1) {
      ux = get_ux(mfi, xyz, 0, iLev);
      uy = get_uy(mfi, xyz, 0, iLev);
      uz = get_uz(mfi, xyz, 0, iLev);
      return;
    }
    amrex::Real qSum = 0.0, uxSum = 0.0, uySum = 0.0, uzSum = 0.0;
    for (int s = 0; s < nS; ++s) {
      const amrex::Real qs =
          (s < static_cast<int>(QoQi_S.size())) ? QoQi_S[s] : 1.0;
      const amrex::Real qn = qs * get_number_density(mfi, xyz, s, iLev);
      if (qn != 0.0) {
        qSum += qn;
        uxSum += qn * get_ux(mfi, xyz, s, iLev);
        uySum += qn * get_uy(mfi, xyz, s, iLev);
        uzSum += qn * get_uz(mfi, xyz, s, iLev);
      }
    }
    if (qSum != 0.0) {
      ux = uxSum / qSum;
      uy = uySum / qSum;
      uz = uzSum / qSum;
    } else {
      ux = get_ux(mfi, xyz, 0, iLev);
      uy = get_uy(mfi, xyz, 0, iLev);
      uz = get_uz(mfi, xyz, 0, iLev);
    }
  }

  template <typename Type>
  amrex::Real get_ex(const amrex::MFIter& mfi, const Type xyz,
                     const int iLev = 0) const {
    amrex::Real Ex;
    if (useElectronFluid) {
      Ex = get_value(mfi, xyz, iEx, iLev);
    } else {
      const bool UseGradPe = false;

      amrex::Real uz = 0, uy = 0;

      if (useHybridPIC) {
        amrex::Real ux = 0;
        get_hybrid_ui(mfi, xyz, iLev, ux, uy, uz);
      } else if (OhmU == OhmUe_) {
        uz = get_uz(mfi, xyz, 0, iLev);
        uy = get_uy(mfi, xyz, 0, iLev);
      } else if (OhmU == OhmUi_) {
        uz = get_uz(mfi, xyz, 1, iLev);
        uy = get_uy(mfi, xyz, 1, iLev);
      } else if (OhmU == OhmUMHD_) {
        const amrex::Real r0 = MoMi_S[0] / (MoMi_S[0] + MoMi_S[1]);
        const amrex::Real r1 = 1 - r0;
        uz = r0 * get_uz(mfi, xyz, 0, iLev) + r1 * get_uz(mfi, xyz, 1, iLev);
        uy = r0 * get_uy(mfi, xyz, 0, iLev) + r1 * get_uy(mfi, xyz, 1, iLev);
      }

      Ex = uz * get_by(mfi, xyz, iLev) - uy * get_bz(mfi, xyz, iLev);

      if (UseGradPe) {
        amrex::Real ne = get_number_density(mfi, xyz, 0, iLev);
        amrex::Real gradpe = get_grad_pe_x(mfi, xyz, iLev);
        Ex -= gradpe / fabs(QoQi_S[0] * ne);
      }

      if (useResist) {
        Ex += etaNO * get_value(mfi, xyz, iJx, iLev);
      }
    }
    return Ex;
  }

  template <typename Type>
  amrex::Real get_ey(const amrex::MFIter& mfi, const Type xyz,
                     const int iLev = 0) const {
    amrex::Real Ey;
    if (useElectronFluid) {
      Ey = get_value(mfi, xyz, iEy, iLev);
    } else {
      const bool UseGradPe = false;

      amrex::Real ux = 0, uz = 0;

      if (useHybridPIC) {
        amrex::Real uy = 0;
        get_hybrid_ui(mfi, xyz, iLev, ux, uy, uz);
      } else if (OhmU == OhmUe_) {
        uz = get_uz(mfi, xyz, 0, iLev);
        ux = get_ux(mfi, xyz, 0, iLev);
      } else if (OhmU == OhmUi_) {
        uz = get_uz(mfi, xyz, 1, iLev);
        ux = get_ux(mfi, xyz, 1, iLev);
      } else if (OhmU == OhmUMHD_) {
        const amrex::Real r0 = MoMi_S[0] / (MoMi_S[0] + MoMi_S[1]);
        const amrex::Real r1 = 1 - r0;
        uz = r0 * get_uz(mfi, xyz, 0, iLev) + r1 * get_uz(mfi, xyz, 1, iLev);
        ux = r0 * get_ux(mfi, xyz, 0, iLev) + r1 * get_ux(mfi, xyz, 1, iLev);
      }

      Ey = ux * get_bz(mfi, xyz, iLev) - uz * get_bx(mfi, xyz, iLev);

      if (UseGradPe) {
        amrex::Real ne = get_number_density(mfi, xyz, 0, iLev);
        amrex::Real gradpe = get_grad_pe_y(mfi, xyz, iLev);
        Ey -= gradpe / fabs(QoQi_S[0] * ne);
      }

      if (useResist) {
        Ey += etaNO * get_value(mfi, xyz, iJy, iLev);
      }
    }

    return Ey;
  }

  template <typename Type>
  amrex::Real get_ez(const amrex::MFIter& mfi, const Type xyz,
                     const int iLev = 0) const {
    amrex::Real Ez;
    if (useElectronFluid) {
      Ez = get_value(mfi, xyz, iEz, iLev);
    } else {
      const bool UseGradPe = false;

      amrex::Real ux = 0, uy = 0;

      if (useHybridPIC) {
        amrex::Real uz = 0;
        get_hybrid_ui(mfi, xyz, iLev, ux, uy, uz);
      } else if (OhmU == OhmUe_) {
        ux = get_ux(mfi, xyz, 0, iLev);
        uy = get_uy(mfi, xyz, 0, iLev);
      } else if (OhmU == OhmUi_) {
        ux = get_ux(mfi, xyz, 1, iLev);
        uy = get_uy(mfi, xyz, 1, iLev);
      } else if (OhmU == OhmUMHD_) {
        const amrex::Real r0 = MoMi_S[0] / (MoMi_S[0] + MoMi_S[1]);
        const amrex::Real r1 = 1 - r0;
        ux = r0 * get_ux(mfi, xyz, 0, iLev) + r1 * get_ux(mfi, xyz, 1, iLev);
        uy = r0 * get_uy(mfi, xyz, 0, iLev) + r1 * get_uy(mfi, xyz, 1, iLev);
      }

      Ez = uy * get_bx(mfi, xyz, iLev) - ux * get_by(mfi, xyz, iLev);

      if (UseGradPe) {
        amrex::Real ne = get_number_density(mfi, xyz, 0, iLev);
        amrex::Real gradpe = get_grad_pe_z(mfi, xyz, iLev);
        Ez -= gradpe / fabs(QoQi_S[0] * ne);
      }

      if (useResist) {
        Ez += etaNO * get_value(mfi, xyz, iJz, iLev);
      }
    }
    return Ez;
  }

  // Calculate grad(pe) at node (x,y,z). If this node is at the boundary of
  // the fab, it will return grad(pe) at a node that is one cell away from the
  // boundary. Only works when useElectronFluid is False.
  amrex::Real get_grad_pe_x(const amrex::MFIter& mfi, amrex::IntVect ijk,
                            const int iLev) const {
    const amrex::Box& box = mfi.fabbox();
    const auto lo = amrex::lbound(box);
    const auto hi = amrex::ubound(box);

    if (ijk[ix_] == lo.x) {
      ijk[ix_] += 1;
    } else if (ijk[ix_] == hi.x) {
      ijk[ix_] -= 1;
    }

    amrex::IntVect ijkL = ijk;
    amrex::IntVect ijkR = ijk;

    ijkL[ix_] += 1;
    ijkR[ix_] -= 1;

    amrex::Real gradpe =
        0.5 * Geom(iLev).InvCellSize(ix_) *
        (get_p(mfi, ijkL, 0, iLev) - get_p(mfi, ijkR, 0, iLev));

    return gradpe;
  }

  amrex::Real get_grad_pe_y(const amrex::MFIter& mfi, amrex::IntVect ijk,
                            const int iLev) const {

    const amrex::Box& box = mfi.fabbox();
    const auto lo = amrex::lbound(box);
    const auto hi = amrex::ubound(box);

    if (ijk[iy_] == lo.y) {
      ijk[iy_] += 1;
    } else if (ijk[iy_] == hi.y) {
      ijk[iy_] -= 1;
    }

    amrex::IntVect ijkL = ijk;
    amrex::IntVect ijkR = ijk;

    ijkL[iy_] += 1;
    ijkR[iy_] -= 1;

    amrex::Real gradpe =
        0.5 * Geom(iLev).InvCellSize(iy_) *
        (get_p(mfi, ijkL, 0, iLev) - get_p(mfi, ijkR, 0, iLev));

    return gradpe;
  }

  bool can_make_field_view() const {
    return iRho_I.size() <= nKernelArrayMax &&
           iUx_I.size() <= nKernelArrayMax && iUy_I.size() <= nKernelArrayMax &&
           iUz_I.size() <= nKernelArrayMax &&
           MoMi_S.size() <= nKernelArrayMax && QoQi_S.size() <= nKernelArrayMax;
  }

  FluidFieldView field_view(int iLev, const amrex::MFIter& mfi) const {
    FluidFieldView v;
    if (iLev >= 0 && iLev < static_cast<int>(nodeFluid.size()) &&
        !nodeFluid[iLev].empty()) {
      v.nodeArr = nodeFluid[iLev][mfi].const_array();
      v.hasNodeFluid = true;
    }
    if (iLev >= 0 && iLev < static_cast<int>(centerB.size()) &&
        !centerB[iLev].empty()) {
      v.centerBArr = centerB[iLev][mfi].const_array();
      v.hasCenterB = true;
    }
    v.initFromSWMF = initFromSWMF;
    v.useHybridPIC = useHybridPIC;
    v.useElectronFluid = useElectronFluid;
    v.useMultiFluid = useMultiFluid;
    v.useMultiSpecies = useMultiSpecies;
    v.useResist = useResist;
    v.OhmU = OhmU;
    v.nS = nS;
    v.nIon = nIon;
    v.iBx = iBx;
    v.iBy = iBy;
    v.iBz = iBz;
    v.iEx = iEx;
    v.iEy = iEy;
    v.iEz = iEz;
    v.iJx = iJx;
    v.iJy = iJy;
    v.iJz = iJz;
    v.invSumMass = invSumMass;
    v.etaNO = etaNO;
    v.iRho_I = make_kernel_array<int>(iRho_I);
    v.iUx_I = make_kernel_array<int>(iUx_I);
    v.iUy_I = make_kernel_array<int>(iUy_I);
    v.iUz_I = make_kernel_array<int>(iUz_I);
    v.MoMi_S = make_kernel_array<amrex::Real>(MoMi_S);
    v.QoQi_S = make_kernel_array<amrex::Real>(QoQi_S);
    return v;
  }

  amrex::Real get_grad_pe_z(const amrex::MFIter& mfi, amrex::IntVect ijk,
                            const int iLev) const {
    if (nDim <= 2)
      return 0.0;

    const amrex::Box& box = mfi.fabbox();
    const auto lo = amrex::lbound(box);
    const auto hi = amrex::ubound(box);

    if (ijk[iz_] == lo.z) {
      ijk[iz_] += 1;
    } else if (ijk[iz_] == hi.z) {
      ijk[iz_] -= 1;
    }

    amrex::IntVect ijkL = ijk;
    amrex::IntVect ijkR = ijk;

    ijkL[iz_] += 1;
    ijkR[iz_] -= 1;

    amrex::Real gradpe =
        0.5 * Geom(iLev).InvCellSize(iz_) *
        (get_p(mfi, ijkL, 0, iLev) - get_p(mfi, ijkR, 0, iLev));

    return gradpe;
  }
};
#endif
