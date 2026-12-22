#ifndef _DOMAIN_H_
#define _DOMAIN_H_

#include <memory>
#include <set>
#include <string>
#include <vector>

#include <AMReX_AmrMesh.H>
#include <AMReX_Box.H>
#include <AMReX_Geometry.H>
#include <AMReX_IntVect.H>
#include <AMReX_RealBox.H>
#include <AMReX_Vector.H>

#include "FleksDistributionMap.h"
#include "GridInfo.h"
#include "OHInterface.h"
#include "ParticleTracker.h"
#include "Pic.h"
#include "ReadParam.h"
#include "RefineRegions.h"
#include "SourceInterface.h"

enum class ParameterOwner { Pic, ParticleTracker, Source, FluidInterface };

class Domain {
private:
  // Inputs used to construct Grid; runtime geometry belongs to Grid.
  static constexpr int nGst = 2;
  static constexpr int coord = 0;
  amrex::Vector<int> nCell = { 1, 1, 1 };
  amrex::IntVect maxBlockSize = amrex::IntVect(8);
  amrex::IntVect periodicity = amrex::IntVect(0);
  amrex::RealBox domainBox;
  int refinementRatio = 2;
  bool isFake2D = false;

  void set_periodicity(int iDir, bool isPeriodic) {
    periodicity[iDir] = isPeriodic ? 1 : 0;
  }

  GridInfo gridInfo;
  int iGrid = 1;
  int iDecomp = 1;
  int gridID = 1;
  std::string printPrefix;
  std::string gridName;
  bool initialRegridPending = true;
  bool doSplitLevs = false;
  amrex::Vector<std::shared_ptr<Shape> > shapeList;
  std::set<std::string> shapeNames;

  void add_shape(const std::shared_ptr<Shape> &shape) {
    const std::string name = shape->get_name();
    if (!shapeNames.insert(name).second)
      amrex::Abort("Duplicate #REGION name: " + name);
    shapeList.push_back(shape);
  }
  // Read first by read_construction_parameters(): they decide whether and
  // how grid, fi, pic and pt are constructed.
  bool doRestart = false;
  bool initFromSWMF = true;
  bool receiveICOnly = false;
  bool useHybridPIC = false;
  PicSolverMode fieldSolverMode = PicSolverMode::Implicit;
  // #FIELDSOLVER implicit1: one implicit solve over all AMR levels.
  bool useCompositeSolver = false;
  // Without a #FIELDSOLVER command the implicit solver uses the single solve
  // on a refined grid and the level solver otherwise.
  bool isCompositeAuto = true;
  bool usePT = false;

  // Read by read_param() together with the other commands.
  bool doRestartPT = false;
  bool doRestartFIOnly = false;
  bool doRegridOnRestart = false;
  bool useSource = false;

  // Number of files per AMReX output.
  int nFileField = 64;
  int nFileParticle = 256;

  // Load-balancing strategy.
  BalanceStrategy balanceStrategy = BalanceStrategy::Cell;
  int cellWeight = 10;

  // Reporting options.
  int dnReportLB = 100;
  bool doCompact = true;

  // Set from init()'s argument, not from a command.
  bool isStandalone = false;

  void set_field_solver_mode(const std::string &modeStr);

  ReadParam readParam;
  std::vector<std::string> sourceParameterCommands;

  ParticleTrackerInfo ptInfo;

  bool isTCInitialized = false;
  bool readingSessionUpdate = false;

  bool find_parameter_owner(const std::string &command,
                            ParameterOwner &owner) const;
  static bool is_construction_command(const std::string &command);
  void prepare_grid_info(const amrex::Vector<amrex::Real> &info,
                         amrex::Geometry &geometry, amrex::AmrInfo &amrInfo);

public:
  std::unique_ptr<TimeCtr> tc;

  // Single simulation grid owned by Domain. Declared before consumers so
  // it is destroyed after them.
  std::unique_ptr<Grid> grid;

  std::unique_ptr<Pic> pic;
  std::unique_ptr<ParticleTracker> pt;

  // fi stores EM field and/or the fluid quantities that are used to generate
  // particles.
  std::unique_ptr<FluidInterface> fi;

  std::unique_ptr<SourceInterface> source;

  // Stand-alone runs only: the plasma state of the PIC particles, refreshed
  // every step, from which the source terms take their plasma-dependent rates
  // (fi is the frozen #UNIFORMSTATE there and must not be used).
  std::unique_ptr<FluidInterface> plasmaState;

  // So far, stateOH is only used for OH-PT coupling. It stores the plasma
  // variables obtained from OH.
  std::unique_ptr<OHInterface> stateOH;
  // The Neu->Ion source for PT->OH coupling.
  std::unique_ptr<OHInterface> sourcePT2OH;
  //--------------------------------

  int couplerMarker;

public:
  Domain() { tc = std::make_unique<TimeCtr>(); }

  ~Domain() = default;

  void update(amrex::Real timeLimit = -1.0);

  //--------------Initialization begin-------------------------------
  void init(const amrex::Real time = 0, const int iDomain = 1,
            const std::string &paramString = std::string(),
            const amrex::Vector<int> &paramInt = amrex::Vector<int>(),
            const amrex::Vector<amrex::Real> &paramRegion =
                amrex::Vector<amrex::Real>(),
            const amrex::Vector<amrex::Real> &paramComm =
                amrex::Vector<amrex::Real>(),
            const bool isStandaloneIn = false);
  void update_param(const std::string &paramString);
  void set_ic();
  //----------------Initialization end-------------------------------

  //------------Coupler related begin--------------
  void set_state_var(amrex::Real *data, int *index,
                     std::vector<std::string> &names);

  int get_grid_nodes_number();

  void get_grid(amrex::Real *pos_DI);

  void find_mpi_rank_for_points(const int nPoint,
                                const amrex::Real *const xyz_I,
                                int *const rank_I);

  void get_fluid_state_for_points(const int nDim, const int nPoint,
                                  const amrex::Real *const xyz_I,
                                  amrex::Real *const data_I, const int nVar);
  void get_source_for_points(const int nDim, const int nPoint,
                             const amrex::Real *const xyz_I,
                             amrex::Real *const data_I, const int nVar);
  void refresh_source(const FluidInterface &state);

  //------------Coupler related end--------------

  //--------------- IO begin--------------------------------
  void read_param();

  // Read the commands that decide whether and how grid, fi, pic and pt are
  // constructed; the caller rolls back so read_param() reads the rest.
  void read_construction_parameters();
  void save_restart(std::string restartOutDir = "");
  void save_restart_header();
  void save_restart_data();
  void read_restart();
  void write_plots(bool doForce = false);
  void write_logs(bool doForce = false);
  //--------------- IO end----------------------------------

  //-------------- grid begin-------------------------------
  // Preparing grid information for Grid/AmrCore initialization.
  void regrid();
  void receive_grid_info(int *status = nullptr);
  //-------------- grid end---------------------------------

  void load_balance();

  // void make_data();
  void init_time_ctr();

  bool receive_ic_only() const { return receiveICOnly; };

  int get_iGrid() const { return iGrid; }
  int get_iDecomp() const { return iDecomp; }
  int get_dim() const {
    return grid ? grid->get_dim() : ((isFake2D || nDim == 2) ? 2 : nDim);
  }
};

#endif
