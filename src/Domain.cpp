#include <algorithm>
#include <array>
#include <cctype>
#include <cstddef>
#include <iomanip>
#include <map>
#include <set>
#include <sstream>

#include "Domain.h"
#include "GridUtility.h"
#include "Shape.h"
#include "UserSource.h"

using namespace amrex;

bool Domain::find_parameter_owner(const std::string &command,
                                  ParameterOwner &owner) const {
  // clang-format off
  static const std::set<std::string> picCommands = {
    // Handled by Pic::read_param().
    "#ABSORB", "#ADAPTIVESOURCEPPC", "#AUTOSUBCYCLE", "#BFIELDBOXBOUNDARY",
    "#BODY", "#BODYBOUNDARY", "#BODYRESERVOIR", "#INNERBOUNDARY", "#BSUBCYCLE", "#CMAXE", "#COIL", "#COILWAVEFORM", "#COMOVING",
    "#CONSTANTPPV", "#CRUSTALFIELD", "#CRUSTALORIENTATION", "#DIPOLE", "#DISCONTINUITY", "#DISCRETIZATION",
    "#DISCRETIZE", "#DIVB", "#DIVE", "#DYNAMICREGION", "#EFIELDSOLVER", "#ELECTRON",
    "#ELECTRONADVECTION", "#ELECTRONANISO", "#ELECTRONBODY", "#ELECTRONCOLLISION",
    "#ELECTRONCONDUCTION", "#ELECTRONHEATING", "#ELECTRONNEUTRALCOOLING", "#ELECTRONPRESSURE",
    "#ELECTRONTEMPERATURE", "#FADEEVIC", "#FASTMERGE",
    "#FIELDBOXBOUNDARY", "#FIELDINTEGRATOR", "#FIELDSUBCYCLE", "#FIXEDUMAX",
    "#FORCEFREEIC", "#GEMIC", "#HALLTERM", "#HYBRIDUPWIND", "#HYPERRESISTIVITY",
    "#INFLOW", "#IONOSPHERE", "#IONOSPHEREEMISSION", "#KINETICSOURCE", "#LAGGEDLIMITER", "#MAXCHARGEEXCHANGERATE",
    "#MEMORY", "#MERGELIGHT", "#MINIMUMDENSITY", "#MINPARTICLESPERCELL", "#MOMENTFLUID", "#OHION",
    "#PARTICLEBOXBOUNDARY", "#PARTICLELEVRATIO", "#PARTICLEPUSHER", "#PARTICLES", "#PARTMODE",
    "#PIC", "#PICREGION", "#PRESPLITTING", "#RANDOMPARTICLESLOCATION",
    "#REGIONHYPERRESISTIVITY", "#REGIONRESISTIVITY", "#RESAMPLING", "#SPLITTING", "#OVERRIDESPLITTING",
    "#RESISTIVITY", "#SAVEDFLUID", "#SELECTPARTICLE", "#SMOOTHE", "#SMOOTHJ", "#SMOOTHMOMENTS",
    "#SOURCEPARTICLES", "#SUPID", "#TESTCASE", "#TOROIDALFIELD", "#TURBULENTINFLOW", "#UPWINDB", "#UPWINDE",
    "#VACUUM", "#WAVEBC", "#WAVEBCWINDOW", "#WAVEIC"
  };
  // clang-format on
  static const std::set<std::string> fiCommands = {
    // Handled by FluidInterface::read_param().
    "#EXOSPHERE",    "#FLUIDVARNAMES", "#NORMALIZATION", "#OHMSLAW",
    "#PLANETRADIUS", "#PLASMA",        "#SCALINGFACTOR", "#SHOCKPOSITION",
    "#SHOCKTUBE",    "#UNIFORMSTATE"
  };
  static const std::set<std::string> ptCommands = {
    // Handled by ParticleTrackerInfo::read_param().
    "#TESTPARTICLENUMBER", "#TPCELLINTERVAL", "#TPINITFROMPIC",
    "#TPOUTPUT",           "#TPPARTICLES",    "#TPPUSHER",
    "#TPREGION",           "#TPRELATIVISTIC", "#TPSAVE",
    "#TPSAVEAT",           "#TPSTATESI"
  };

  if (picCommands.count(command))
    owner = ParameterOwner::Pic;
  else if (fiCommands.count(command))
    owner = ParameterOwner::FluidInterface;
  else if (ptCommands.count(command))
    owner = ParameterOwner::ParticleTracker;
  else if (std::count(sourceParameterCommands.begin(),
                      sourceParameterCommands.end(), command))
    owner = ParameterOwner::Source;
  else
    return false;
  return true;
}

//========================================================
// Commands read by read_construction_parameters(): they decide whether
// and how grid, fi, pic and pt are constructed, so they are read first.
bool Domain::is_construction_command(const std::string &command) {
  static const std::set<std::string> commands = {
    // Grid geometry.
    "#GEOMETRY", "#NCELL", "#MAXBLOCKSIZE", "#PERIODICITY", "#REFINEMENTRATIO",
    // Where grid and fi come from.
    "#RESTART", "#INITFROMSWMF", "#RECEIVEICONLY",
    // Which objects are constructed, and how.
    "#FIELDSOLVER", "#HYBRIDPIC", "#SOLVEEM", "#PARTICLETRACKER"
  };
  return commands.count(command) > 0;
}

//========================================================
void Domain::init(Real time, const int iDomain, const std::string &paramString,
                  const Vector<int> &paramInt, const Vector<Real> &paramRegion,
                  const Vector<Real> &paramComm, const bool isStandaloneIn) {

  isStandalone = isStandaloneIn;

  tc->set_time_si(time);

  gridID = iDomain;
  gridName = std::string("FLEKS") + std::to_string(gridID);
  printPrefix = gridName + ": ";

#ifdef _PT_COMPONENT_
  useSource = true;
#endif

  { // It looks like the file saving may crash if the size of a single file is
    // too large. The numbers 64 and 2048 are chosen empirically.
    const int nFileBase = 64;
    int np = floor(ParallelDescriptor::NProcs() / 2048.0) + 1;
    nFileField = np * nFileBase;
    nFileParticle = np * nFileBase * 4;
  }

  readParam = paramString;

  if (!paramInt.empty())
    if (paramInt[0] == 2 && nDim == 3)
      isFake2D = true;

  // Read the commands needed to construct grid, fi, pic and pt, then rewind so
  // read_param() can read the rest once they exist.
  read_construction_parameters();
  readParam.roll_back();

  if (fleksUseGpu && initFromSWMF) {
    Abort("GPU builds currently support standalone Hybrid PIC runs only "
          "(#INITFROMSWMF F).");
  }

  Geometry geometry;
  AmrInfo amrInfo;
  prepare_grid_info(paramRegion, geometry, amrInfo);

  grid = std::make_unique<Grid>(geometry, amrInfo, nGst, gridID);

  if (receiveICOnly) {
    fi = std::make_unique<FluidInterface>(*grid, "fi", useHybridPIC);
    ptInfo.set_fluid_interface(fi.get());
    read_param();

    gridInfo.init(nCell[ix_], nCell[iy_], nCell[iz_], fi->get_nCellPerPatch());

    return;
  }

  if (initFromSWMF) {
    fi = std::make_unique<FluidInterface>(
        *grid, "fi", paramInt,
        Vector<Real>(paramRegion.begin() + 18, paramRegion.end()), paramComm,
        useHybridPIC);
  } else {
    fi = std::make_unique<FluidInterface>(*grid, "fi", useHybridPIC);
  }

  ptInfo.set_fluid_interface(fi.get());
  pic =
      std::make_unique<Pic>(*grid, fi.get(), tc.get(), gridID, fieldSolverMode);
  pic->set_composite_solver(useCompositeSolver, isCompositeAuto);

  if (usePT)
    pt = std::make_unique<ParticleTracker>(*grid, fi.get(), tc.get(), gridID,
                                           ptInfo);

  // Create the source object before read_param so that ionization
  // commands (#PHOTOIONIZATION, #ELECTRONIMPACT, #CHARGEEXCHANGE)
  // can be dispatched to source->read_param().
  source = std::make_unique<UserSource>(*grid, *fi, gridID, "picSource",
                                        SourceFluid);
  source->register_parameter_commands(sourceParameterCommands);

  read_param();

  init_time_ctr();

#ifdef _PT_COMPONENT_
  stateOH = std::make_unique<OHInterface>(*grid, *fi, gridID, "stateOH",
                                          InteractionFluid);

  sourcePT2OH = std::make_unique<OHInterface>(*grid, *fi, gridID, "sourcePT2OH",
                                              SourceFluid);

  sourcePT2OH->set_period_start_si(tc->get_time_si());

  pic->set_stateOH(stateOH.get());
  pic->set_sourceOH(sourcePT2OH.get());
#endif

  // #SOURCE command sets useSource during read_param; discard the
  // source object if user did not request a source.
  if (!useSource) {
    source.reset();
  } else {
    amrex::Print() << source->get_info() << " is used for source" << std::endl;
    pic->set_fluid_source(source.get());
    source->set_inner_radius_si(pic->get_body_radius_si());
    if (pic->use_photochem_boundary()) {
      amrex::Real rPhoto = pic->get_photochem_radius_si();
      if (rPhoto <= 0.0) {
        rPhoto = std::max(pic->get_body_radius_si(), fi->get_rPlanet_SI());
      }
      source->set_photochem_radius_si(rPhoto);
    }
  }

  // Copy-constructed after read_param so that it carries fi's final layout.
  if (source && !initFromSWMF)
    plasmaState = std::make_unique<FluidInterface>(*grid, *fi, gridID,
                                                   "picPlasmaState", PICFluid);

  gridInfo.init(nCell[ix_], nCell[iy_], nCell[iz_], fi->get_nCellPerPatch());

  fi->print_info();

  if (source)
    source->print_info();

  if (stateOH)
    stateOH->print_info();

  if (sourcePT2OH)
    sourcePT2OH->print_info();

  pic->init_source(*fi);

  if (doRestart) {
    // Restoring the restart data before coupling with GM, because the PIC grid
    // may change again during coupling.
    read_restart();
  }
};

//========================================================
void Domain::update(Real timeLimit) {
  std::string funcName = "Domain::update";
  timing_func(funcName);
  StreamOrderedRegion singleStream;

  bool doReport = tc->monitor.is_time_to();

  regrid();

  if (tc->loadBalance.is_time_to() || pic->needs_load_balance()) {
    load_balance();
  }

  if (pic->is_grid_empty()) {
    if (tc->get_dt_si() <= 0) {
      tc->set_dt_si(tc->get_dummy_dt_si());
    }
  }

  const Real t0 = tc->get_time_si();
  // update time, step number.
  tc->update(timeLimit);
  const Real dtStep = tc->get_dt();
  const Real nextDtStep = tc->get_next_dt();

  if (doReport && !doCompact) {
    const Real t1 = tc->get_time_si();
    Print() << "\n==== " << printPrefix << " Cycle " << tc->get_cycle()
            << " from t = " << std::setprecision(6) << t0
            << " (s) to t = " << std::setprecision(6) << t1
            << " (s) with dt = " << std::setprecision(6) << tc->get_dt_si()
            << " (s) ====" << std::endl;
  }

  // Compute exosphere source terms.
  // - Standalone: computed every step using the live kinetic plasma moments.
  // - GM-PC: computed when GM supplies a new fluid state, and refreshed if
  //   the PIC timestep changes between couplings so that stiff reaction
  //   sources remain consistent with the exponential particle loss.
  // - OH-PT: not applicable; charge_exchange() handles source terms.
  if (source && !stateOH) {
    if (!initFromSWMF) {
      pic->fill_plasma_state(*plasmaState);
      refresh_source(*plasmaState);
    } else if (source->get_dt_si() != tc->get_dt_si()) {
      refresh_source(*fi);
    }
  }

  pic->update(doReport);

  write_plots();

  pic->write_log();

  if (pt) {
    pt->update(*pic, doReport, dtStep, nextDtStep);
    pt->write_log();
  }

  tc->restore_unconstrained_dt();

  if (tc->restart.is_time_to()) {
    save_restart();
  }
};

//========================================================
void Domain::update_param(const std::string &paramString) {
  readParam = paramString;
  // Initial parsing builds the first mesh; only later sessions can dirty an
  // existing refinement hierarchy.
  readingSessionUpdate = true;
  read_param();
  readingSessionUpdate = false;
  init_time_ctr();
};

//========================================================
void Domain::prepare_grid_info(const Vector<Real> &info, Geometry &geometry,
                               AmrInfo &amrInfo) {
  // If MHD is 2D, PIC has to be periodic in the z-direction.
  if (isFake2D)
    set_periodicity(iz_, true);

  bool setGridFromSWMF = !doRestart && initFromSWMF && !receiveICOnly;

  if (setGridFromSWMF) {
    // If restart, the grid info will be read from restart.H

    Real si2noL = 1. / info[18];

    int n = 0;
    for (int i = 0; i < nDim; ++i) {
      Real phyMin = info[n++] * si2noL; // Lmin
      Real phyMax = phyMin + info[n++] * si2noL;
      Real dx = info[n++] * si2noL; // dx
      nCell[i] = (int)((phyMax - phyMin) / dx + 0.5);

      if (isFake2D && i == iz_) {
        phyMin = 0;
        phyMax = dx;
      }

      domainBox.setLo(i, phyMin);
      domainBox.setHi(i, phyMax);
    }
  }

  const IntVect centerBoxLo(0);
  IntVect centerBoxHi;
  for (int i = 0; i < nDim; ++i)
    centerBoxHi[i] = nCell[i] - 1;
  const Box centerBox(centerBoxLo, centerBoxHi);

  geometry.define(centerBox, &domainBox, coord, periodicity.getVect());

  amrInfo.max_level = config::nLevMax - 1;

  // The value of blocking_factor constrains grid creation in that in that
  // each grid must be divisible by blocking_factor. Note that both the domain
  // (at each level) and max_grid_size must be divisible by blocking_factor,
  // and that blocking_factor must be either 1 or a power of 2 (otherwise the
  // gridding algorithm would not in fact create grids divisible by
  // blocking_factor because of how blocking_factor is used in the gridding
  // algorithm).
  amrInfo.blocking_factor.clear();
  // Fake 2D has one z cell at every level, so neither blocking nor refinement
  // may require an additional z cell on a fine level.
  for (int iLev = 0; iLev <= amrInfo.max_level; iLev++) {
    amrInfo.blocking_factor.push_back(isFake2D ? IntVect(AMREX_D_DECL(2, 2, 1))
                                               : IntVect(2));
  }

  amrInfo.ref_ratio.clear();
  for (int iLev = 0; iLev < amrInfo.max_level; iLev++) {
    amrInfo.ref_ratio.push_back(
        isFake2D ? IntVect(AMREX_D_DECL(refinementRatio, refinementRatio, 1))
                 : IntVect(refinementRatio));
  }

  amrInfo.max_grid_size.clear();
  amrInfo.max_grid_size.push_back(maxBlockSize);

  // Buffer cells around each tagged cell. AMREX default is 1.
  amrInfo.n_error_buf.clear();
  amrInfo.n_error_buf.push_back(IntVect(0));

  Print() << printPrefix << "Domain range = " << domainBox << std::endl;
  Print() << printPrefix << "Center box = " << centerBox << std::endl;
}

//========================================================
void Domain::load_balance() {
  timing_func("Domain::load_balance");

  pic->calc_cost_per_cell(balanceStrategy, cellWeight, pt.get());

  grid->load_balance(nullptr, doSplitLevs);

  fi->post_regrid();

  pic->post_regrid(MeshChangeReason::LoadBalance);
  pic->report_load_balance(true, true);
  pic->inject_particles_for_boundary_cells();

  if (source)
    source->post_regrid();

  if (plasmaState)
    plasmaState->post_regrid();

  if (stateOH)
    stateOH->post_regrid();

  if (sourcePT2OH)
    sourcePT2OH->post_regrid();

  if (pt)
    pt->post_regrid();

  iGrid++;
  iDecomp++;
}

//========================================================
void Domain::regrid() {

  std::string nameFunc = "Domain::regrid";

  // A changed #REFINEREGION needs a regrid even if the coupled base region is
  // unchanged.
  // If the PIC grid is empty at the beginning, gridInfo.is_grid_new() is
  // false, but it is still required to run the rest of the function to
  // initialize variables. That's why we need initialRegridPending here.
  if (!gridInfo.is_grid_new() && !initialRegridPending &&
      !grid->refinement_modified())
    return;

  Print() << printPrefix << nameFunc << " is called" << std::endl;

  timing_func(nameFunc);

  const Box &centerBox = grid->Geom(0).Domain();
  BoxList bl;
  get_boxlist_from_region(bl, gridInfo, centerBox.smallEnd(),
                          centerBox.bigEnd());
  BoxArray activeRegion(bl);

  long nCellPic = 0;
  for (const auto &bx : bl) {
    nCellPic += bx.numPts();
  }

  Print() << "=====" << printPrefix << "Base Grid Information Summary========="
          << "\n Number of Boxes to describe active region = "
          << activeRegion.size()
          << "\n Number of active cells                    = " << nCellPic
          << "\n Number of domain cells                    = "
          << centerBox.numPts()
          << "\n Ratio: (active cell)/(Domain cell)        = "
          << nCellPic / centerBox.d_numPts()
          << "\n===================================================="
          << std::endl;

  // A restored hierarchy may already match the received region. Re-running
  // consumer hooks would request initialization of already restored fields.
  if (!grid->is_new_grid() && activeRegion == grid->get_base_grid() &&
      !grid->refinement_modified()) {
    gridInfo.is_grid_new(false);
    initialRegridPending = false;
    return;
  }

  if (pic) {
    pic->pre_regrid();
  }
  if (pt) {
    pt->pre_regrid();
  }

  grid->regrid(activeRegion);

  fi->post_regrid();

  if (source) {
    source->post_regrid();
  }

  if (plasmaState) {
    plasmaState->post_regrid();
  }

  if (stateOH) {
    stateOH->post_regrid();
  }
  if (sourcePT2OH) {
    sourcePT2OH->post_regrid();
  }

  if (pic) {
    pic->post_regrid();

    // Do not fill cells before initial particle setup (e.g. #REGRIDONRESTART
    // on a fluid-only restart marks the refinement policy modified before
    // set_ic()).
    if (grid->refinement_modified() && pic->are_particles_initialized()) {
      pic->fill_new_cells();
      // Add functions to fill in EM fields for new cells.
      // Some thoughts:
      // 1. We should probably fill in coarse level cells with EM fields from
      // fine level cells before applying AMR
      // 2. Fill in new cells by interpolating from coarse lev.
      // 3. FluidInterface should be also filled in with similar methods.
      // 4. use bit::is_new() to check if the cell is newly created.
    }
  }

  if (pt) {
    pt->post_regrid();
  }

  iGrid++;
  iDecomp++;

  // Set gridInfo, which contains active PIC region information, to false,
  // otherwise, Domain::regrid() will be executed every step.
  gridInfo.is_grid_new(false);
  initialRegridPending = false;
  grid->clear_refinement_modified();
}

//========================================================
void Domain::receive_grid_info(int *status) { gridInfo.set_status(status); }

//========================================================
void Domain::set_ic() {

  if (receiveICOnly)
    return;

  // If it is restart, the values should have been restored before coupling
  // with GM. See Domain::init().
  if (!(doRestart && !doRestartFIOnly)) {

    fi->set_node_fluid();

    // The boxes with the first PIC cells move to their processes before these
    // cells get particles. Otherwise a few processes would create them all.
    if (pic->find_first_pic_region())
      load_balance();

    pic->fill_new_cells();

    write_plots(true);
    pic->write_log(true, true);
  }

  if (!doRestartPT && pt) {
    pt->set_ic(*pic);
    pt->write_log(true, true);
  }
}

//========================================================
void Domain::set_state_var(Real *data, int *index,
                           std::vector<std::string> &names) {
  std::string funcName = "Domain::set_state_var";
  timing_func(funcName);

  std::string sourceComp = "GM";
#ifdef _PT_COMPONENT_
  sourceComp = "OH";
#endif

  Print() << printPrefix << " " << sourceComp << " -> " << component
          << " coupling at t =" << tc->get_time_si() << " (s)" << std::endl;

  if (receiveICOnly) {
    fi->set_node_fluid(data, index, names);
    // For some cases, the variables information is not unknown until the first
    // couping is called.
    init_time_ctr();

  } else {
    if (stateOH) {
      // PT mode
      stateOH->set_node_fluid(data, index, names);
      if (sourcePT2OH->get_var_names().empty()) {
        sourcePT2OH->set_var_names(stateOH->get_var_names());
        sourcePT2OH->analyze_var_names();
        sourcePT2OH->distribute_arrays();
      }
    } else {
      fi->set_node_fluid(data, index, names);
      pic->update_cells_for_pt();
    }

    // Compute exosphere source terms (photoionization, electron impact,
    // exosphere charge exchange) for standalone and GM-PC modes. In OH-PT
    // mode (stateOH exists), the source is handled entirely by
    // Pic::charge_exchange() using OH-PT charge exchange physics, so
    // set_source must not be called here.
    if (source && !stateOH) {
      refresh_source(*fi);
    }
  }
}

//========================================================
void Domain::refresh_source(const FluidInterface &state) {
  source->set_dt_si(tc->get_dt_si());
  source->set_source(state);
  pic->mask_body_source(*source);
  source->convert_moment_to_velocity(true, false);
  source->fill_boundary();
  source->fill_loss_boundary();
  source->fill_recomb_frac_boundary();
  source->fill_electron_pe_src_boundary();
}

//========================================================
int Domain::get_grid_nodes_number() { return fi->count_couple_node_number(); }

//========================================================
void Domain::get_grid(Real *pos_DI) { fi->get_couple_node_loc(pos_DI); }

//========================================================
void Domain::find_mpi_rank_for_points(const int nPoint, const Real *const xyz_I,
                                      int *const rank_I) {
  fi->find_mpi_rank_for_points(nPoint, xyz_I, rank_I);
}

//========================================================
void Domain::get_fluid_state_for_points(const int nDim, const int nPoint,
                                        const Real *const xyz_I,
                                        Real *const data_I, const int nVar) {
  pic->get_fluid_state_for_points(nDim, nPoint, xyz_I, data_I, nVar);
}

//========================================================
void Domain::get_source_for_points(const int nDim, const int nPoint,
                                   const Real *const xyz_I, Real *const data_I,
                                   const int nVar) {
  if (!sourcePT2OH)
    return;

  Print() << printPrefix << component
          << " -> OH coupling at t =" << tc->get_time_si() << " (s)"
          << std::endl;
  Real t0 = sourcePT2OH->get_period_start_si();
  Real t1 = tc->get_time_si();
  Print() << printPrefix << " t0 = " << t0 << " t1 = " << t1 << std::endl;
  Real invDt = 0;
  if (t1 - t0 > Real(1e-35))
    invDt = 1. / (t1 - t0);

  sourcePT2OH->sum_boundary();

  sourcePT2OH->get_moments_for_points(nDim, nPoint, xyz_I, data_I, nVar, invDt);

  sourcePT2OH->set_period_start_si(t1);

  sourcePT2OH->set_node_fluid_to_zero();
}

//========================================================
void Domain::read_restart() {
  std::string restartDir = component + "/restartIN/";

  std::string headerFileName(restartDir + gridName + "_amrex_restart.H");

  Vector<char> fileCharPtr;
  ParallelDescriptor::ReadAndBcastFile(headerFileName, fileCharPtr);
  std::string fileCharPtrString(fileCharPtr.dataPtr());
  std::istringstream is(fileCharPtrString, std::istringstream::in);

  std::string line, word;

  std::getline(is, line);
  if (line.substr(0, 13) != "#GRIDBOXARRAY")
    Abort("Domain::read_restart: wrong header file format.");

  int nLev;
  is >> nLev;

  Vector<BoxArray> bas;
  bas.resize(nLev);
  for (int iLev = 0; iLev < nLev; iLev++) {
    bas[iLev].readFrom(is);
    is.ignore(100000, '\n');
  }

  // The region decides how the boxes are spread over the processes.
  if (!doRestartFIOnly)
    pic->read_restart_region();
  grid->restore_grid(bas);

  //----------------------------------------------------------------

  fi->post_regrid();
  fi->read_restart();

  if (source)
    source->post_regrid();
  if (plasmaState)
    plasmaState->post_regrid();
  if (stateOH)
    stateOH->post_regrid();
  if (sourcePT2OH)
    sourcePT2OH->post_regrid();

  pic->post_regrid(MeshChangeReason::Restart);
  if (!doRestartFIOnly) {
    pic->read_restart();
    write_plots(true);
    pic->write_log(true, true);
  }

  if (pt) {
    pt->post_regrid();
    if (!doRestartFIOnly && doRestartPT) {
      pt->read_restart();
      pt->write_log(true, true);
    }
  }

  if (doRegridOnRestart) {
    grid->mark_refinement_modified();
  }

  tc->restart.is_time_to();
}

//========================================================
void Domain::save_restart(std::string restartOutDir) {
  fi->set_restart_out_dir(restartOutDir);

  save_restart_header();
  save_restart_data();
}

//========================================================
void Domain::save_restart_data() {
  fi->save_restart_data();
  if (pic)
    pic->save_restart_data();
  if (pt)
    pt->save_restart_data();
}

//========================================================
void Domain::save_restart_header() {

  if (ParallelDescriptor::IOProcessor()) {
    Print() << printPrefix
            << "Saving restart file at time = " << tc->get_time_si() << " (s)"
            << std::endl;

    VisMF::IO_Buffer ioBuffer(VisMF::IO_Buffer_Size);

    std::ofstream headerFile;

    headerFile.rdbuf()->pubsetbuf(ioBuffer.dataPtr(), ioBuffer.size());

    std::string headerFileName(fi->get_restart_out_dir() + gridName +
                               "_restart.H");

    headerFile.open(headerFileName.c_str(),
                    std::ofstream::out | std::ofstream::trunc);

    if (!headerFile.good()) {
      FileOpenFailed(headerFileName);
    }

    headerFile.precision(17);

    headerFile << std::scientific;

    /*
    The format of the header:

    #COMMAND
    value TAB TAB [TAB] name

    The third TAB is added if the length of value is less than 8 characters.
    Otherwise there are 2 TABS. The “name" should agree with the description
    in the PARAM.XML file.
    */

    headerFile << "Restart header\n\n";

    std::string command_suffix = "_" + gridName + "\n";

    doRestart = !fi->is_grid_empty();
    headerFile << "#RESTART" + command_suffix;
    headerFile << (doRestart ? "T" : "F") << "\t\t\tdoRestart\n";
    headerFile << "\n";

    if (receiveICOnly) {
      headerFile << "#RESTARTFIONLY" + command_suffix;
      headerFile << "T"
                 << "\t\t\tdoRestartFIOnly\n";
      headerFile << "\n";
    }

#ifdef _PT_COMPONENT_
    headerFile << "#FLUIDVARNAMES" + command_suffix;
    const Vector<std::string> names = fi->get_var_names();
    headerFile << names.size() << "\t\t\tnVar\n";
    for (int i = 0; i < names.size(); ++i) {
      headerFile << names[i] << "\t\t\tvarName\n";
    }
    headerFile << "\n";
#endif

    headerFile << "#NSTEP" + command_suffix;
    headerFile << tc->get_cycle() << "\t\t\tnStep\n";
    headerFile << "\n";

    headerFile << "#TIMESIMULATION" + command_suffix;
    headerFile << tc->get_time_si() << "\t\ttimeSimulation\n";
    headerFile << "\n";

    headerFile << "#TIMESTEP" + command_suffix;
    bool useFixedDt = tc->get_cfl() <= 0;
    headerFile << (useFixedDt ? "T" : "F") << "\t\t\tuseFixedDt\n";
    if (useFixedDt) {
      headerFile << tc->get_dt_si() << "\t\tdt\n";
    } else {
      headerFile << tc->get_cfl() << "\t\tcfl\n";
    }
    headerFile << "\n";

    if (!useFixedDt) {
      headerFile << "#DT" + command_suffix;
      headerFile << tc->get_dt_si() << "\t\tdtSI\n";
      headerFile << tc->get_next_dt_si() << "\t\tdtNextSI\n";
    }

    headerFile << "\n";

    // Geometry
    const auto &geometry = grid->Geom(0);
    const auto &problemDomain = geometry.ProbDomain();
    headerFile << "#GEOMETRY" + command_suffix;
    for (int i = 0; i < nDim; ++i) {
      headerFile << problemDomain.lo(i) << "\t\tmin\n";
      headerFile << problemDomain.hi(i) << "\t\tmax\n";
    }
    headerFile << "\n";

    // Cell
    headerFile << "#NCELL" + command_suffix;
    for (int i = 0; i < nDim; ++i) {
      headerFile << geometry.Domain().length(i) << "\t\tnCell\n";
    }
    headerFile << "\n";

    // Block size
    headerFile << "#MAXBLOCKSIZE" << command_suffix;
    for (int i = 0; i < nDim; ++i) {
      headerFile << maxBlockSize[i] << "\t\tmaxBlockSize\n";
    }
    headerFile << "\n";

    if (pic)
      pic->save_restart_header(headerFile);

    if (pt)
      pt->save_restart_header(headerFile);

    headerFile << "\n";
  }

  // Header file for AMREX grid information.
  if (ParallelDescriptor::IOProcessor()) {
    VisMF::IO_Buffer ioBuffer(VisMF::IO_Buffer_Size);

    std::ofstream headerFile;

    headerFile.rdbuf()->pubsetbuf(ioBuffer.dataPtr(), ioBuffer.size());

    std::string headerFileName(fi->get_restart_out_dir() + gridName +
                               "_amrex_restart.H");

    headerFile.open(headerFileName.c_str(),
                    std::ofstream::out | std::ofstream::trunc);

    if (!headerFile.good()) {
      FileOpenFailed(headerFileName);
    }

    // Grid box array
    headerFile << "#GRIDBOXARRAY \n";
    headerFile << grid->n_lev() << "\n";
    for (int iLev = 0; iLev < grid->n_lev(); iLev++) {
      grid->boxArray(iLev).writeOn(headerFile);
      headerFile << "\n";
    }
    headerFile << "\n";
  }
}

//========================================================
void Domain::init_time_ctr() {
  if (isTCInitialized)
    return;

  // There is not enought information for initialize the time ctr at this
  // moment.
  if (fi->get_nS() < 1)
    return;

  tc->set_si2no(fi->get_Si2NoT());

  { //----------Init plot data------------------------

    //------ Scalar parameters.----------
    std::vector<std::string> scalarName_I;
    std::vector<Real> scalarVar_I;
    std::string ms = "mS", qs = "qS";
    const int nS = fi->get_nS();
    for (int i = 0; i < nS; ++i) {
      scalarName_I.push_back(ms + std::to_string(i));
      scalarName_I.push_back(qs + std::to_string(i));
      scalarVar_I.push_back(fi->get_species_mass(i));
      scalarVar_I.push_back(fi->get_species_charge(i) /
                            fi->get_scaling_factor());
    }
    scalarName_I.push_back("cLight");
    scalarVar_I.push_back(fi->get_cLight_SI());
    scalarName_I.push_back("rPlanet");
    scalarVar_I.push_back(fi->get_rPlanet_SI());
    //-------------------------------------

    for (auto &plot : tc->plots) {
      auto &writer = plot.writer;

      // Pass information to writers.
      writer.set_nDim(fi->get_fluid_dimension());
      writer.set_iRegion(gridID);
      const auto &geometry = grid->Geom(0);
      const auto &problemDomain = geometry.ProbDomain();
      writer.set_domainMin_D(
          { AMREX_D_DECL(problemDomain.lo(ix_), problemDomain.lo(iy_),
                         problemDomain.lo(iz_)) });

      writer.set_domainMax_D(
          { AMREX_D_DECL(problemDomain.hi(ix_), problemDomain.hi(iy_),
                         problemDomain.hi(iz_)) });

      const Real *dx = geometry.CellSize();
      writer.set_dx_D({ AMREX_D_DECL(dx[ix_], dx[iy_], dx[iz_]) });
      writer.set_nSpecies(nS);
      // TODO: no longer needed if we fix the PIC output variable ordering
      writer.set_useHybridPIC(pic->get_useHybridPIC());
      writer.set_units(fi->get_No2SiL(), fi->get_No2SiV(), fi->get_No2SiB(),
                       fi->get_No2SiRho(), fi->get_No2SiP(), fi->get_No2SiJ(),
                       fi->get_rPlanet_SI());
      writer.set_No2NoL(fi->get_MhdNo2NoL());

      writer.set_scalarValue_I(scalarVar_I);
      writer.set_scalarName_I(scalarName_I);
      writer.set_has_body(pic != nullptr && pic->use_body());
      //--------------------------------------------------
      writer.init();
      // writer.print();
    }
  }

  isTCInitialized = true;
}

//========================================================
void Domain::read_construction_parameters() {
  // Only the commands needed to construct grid, fi, pic and pt are read here;
  // the caller rolls back the stream and read_param() reads the rest.
  std::string command;
  bool hasFieldSolver = false;
  readParam.set_verbose(false);
  readParam.set_command_suffix(gridName);
  readParam.set_component(component);
  while (readParam.get_next_command(command)) {
    if (!is_construction_command(command))
      continue;

    readParam.set_verbose(ParallelDescriptor::IOProcessor());
    Print() << "\n"
            << component << ": " << command << " " << gridName << std::endl;

    if (command == "#RESTART") {
      readParam.read_var("doRestart", doRestart);
      doRestartPT = doRestart;
    } else if (command == "#INITFROMSWMF") {
      readParam.read_var("initFromSWMF", initFromSWMF);
    } else if (command == "#RECEIVEICONLY") {
      readParam.read_var("receiveICOnly", receiveICOnly);
    } else if (command == "#PARTICLETRACKER") {
      readParam.read_var("usePT", usePT);
    } else if (command == "#FIELDSOLVER") {
      hasFieldSolver = true;
      isCompositeAuto = false;
      std::string mode;
      readParam.read_var("fieldSolverMode", mode);
      set_field_solver_mode(mode);
    } else if (command == "#HYBRIDPIC") {
      // Deprecated; #FIELDSOLVER takes priority.
      Print()
          << "  Warning: #HYBRIDPIC is deprecated; use #FIELDSOLVER instead.\n";
      bool useHyb = false;
      readParam.read_var("useHybridPIC", useHyb);
      if (!hasFieldSolver && useHyb)
        set_field_solver_mode("hybrid");
    } else if (command == "#SOLVEEM") {
      // Deprecated; #FIELDSOLVER takes priority.
      Print()
          << "  Warning: #SOLVEEM is deprecated; use #FIELDSOLVER instead.\n";
      bool sEM = true;
      readParam.read_var("solveEM", sEM);
      if (!hasFieldSolver) {
        if (sEM)
          set_field_solver_mode("implicit");
        else if (fieldSolverMode != PicSolverMode::Hybrid)
          set_field_solver_mode("none");
      }
    } else if (command == "#GEOMETRY") {
      for (int i = 0; i < nDim; ++i) {
        Real lo, hi;
        readParam.read_var("min", lo);
        readParam.read_var("max", hi);
        domainBox.setLo(i, lo);
        domainBox.setHi(i, hi);
      }
      if (!domainBox.ok())
        Abort("Error: invalid input!");
    } else if (command == "#NCELL") {
      for (int i = 0; i < nDim; ++i) {
        readParam.read_var("nCell", nCell[i]);
        if (nCell[i] <= 0)
          Abort("Error: invalid input!");
      }
      isFake2D = (nDim == 3) && (nCell[iz_] == 1);

    } else if (command == "#REFINEMENTRATIO") {
      readParam.read_var("refineRatio", refinementRatio);
      if (refinementRatio <= 1)
        Abort("Error: #REFINEMENTRATIO must be > 1");
    } else if (command == "#MAXBLOCKSIZE") {
      // The block size in each direction can not larger than maxBlockSize.
      int tmp;
      for (int i = 0; i < nDim; ++i) {
        readParam.read_var("maxBlockSize", tmp);
        maxBlockSize[i] = tmp;
      }
    } else if (command == "#PERIODICITY") {
      // ReadParam::read_var() is positional -- the description is only echoed
      // back -- so these names just have to match what PARAM.XML documents.
      static const char *isPeriodicName[3] = { "isPeriodicX", "isPeriodicY",
                                               "isPeriodicZ" };
      for (int i = 0; i < nDim; ++i) {
        bool isPeriodic;
        readParam.read_var(isPeriodicName[i], isPeriodic);
        set_periodicity(i, isPeriodic);
      }
    }
    readParam.set_verbose(false);
  }

  if (doRestart && receiveICOnly)
    Abort("#RESTART and #RECEIVEICONLY cannot both be enabled.");
}

//========================================================
void Domain::read_param() {
  // The default values shoudl be set in the constructor.

  std::string command;
  bool refineSelectorsChanged = false;
  bool gridEfficiencyChanged = false;
  readParam.set_verbose(false);
  bool sourceParamsSynced = false;
  readParam.set_command_suffix(gridName);
  readParam.set_component(component);
  while (readParam.get_next_command(command)) {

    // Already read by read_construction_parameters().
    if (is_construction_command(command))
      continue;

    if (command == "#DESCRIPTION" || command == "#STOP" || command == "#RUN") {
      // These commands are processed by the components or ignored.
      // In standalone mode, we skip them for the Domain.
      continue;
    }

    readParam.set_verbose(ParallelDescriptor::IOProcessor());
    Print() << "\n"
            << component << ": " << command << " " << gridName << std::endl;

    ParameterOwner owner;
    if (find_parameter_owner(command, owner)) {
      switch (owner) {
        case ParameterOwner::Pic:
          if (pic)
            pic->read_param(command, readParam);
          break;
        case ParameterOwner::ParticleTracker:
          ptInfo.read_param(command, readParam);
          break;
        case ParameterOwner::Source:
          if (source) {
            // Sync source state once before the first source-specific command.
            if (!sourceParamsSynced) {
              source->sync_fluid_interface_params(*fi);
              sourceParamsSynced = true;
            }
            source->read_param(command, readParam);
          }
          break;
        case ParameterOwner::FluidInterface:
          fi->read_param(command, readParam);
          break;
      }
    } else if (command == "#TPRESTART") {
      readParam.read_var("doTPRestart", doRestartPT);
    } else if (command == "#RESTARTFIONLY") {
      readParam.read_var("doRestartFIOnly", doRestartFIOnly);
    } else if (command == "#REGRIDONRESTART") {
      readParam.read_var("doRegridOnRestart", doRegridOnRestart);
    } else if (command == "#NOUTFILE") {
      readParam.read_var("nFileField", nFileField);
      readParam.read_var("nFileParticle", nFileParticle);
      if (nFileField < 1 || nFileParticle < 1)
        Abort("Invalid #NOUTFILE: nFileField and nFileParticle must be "
              "positive.");
    } else if (command == "#SOURCE") {
      readParam.read_var("useSource", useSource);
    } else if (command == "#LOADBALANCE") {
      std::string strategy;
      readParam.read_var("loadBalanceStrategy", strategy);
      if (strategy.empty())
        Abort("Invalid #LOADBALANCE: loadBalanceStrategy must not be empty.");
      strategy[0] = toupper(strategy[0]);
      if (strategy == "Off") {
        // No load balancing: the blocks keep the default distribution of
        // the grid generation (and of every regrid).
        tc->loadBalance.init(-1, -1);
      } else {
        const auto strategyIt = stringToBalanceStrategy.find(strategy);
        if (strategyIt == stringToBalanceStrategy.end())
          Abort("Invalid #LOADBALANCE strategy '" + strategy +
                "'. Check the supported load-balance strategies.");
        balanceStrategy = strategyIt->second;

        if (balanceStrategy == BalanceStrategy::Hybrid) {
          readParam.read_var("cellWeight", cellWeight);
          if (cellWeight < 1)
            Abort("Invalid #LOADBALANCE: cellWeight must be positive.");
        }
        // Frequency of the load balancing (see PARAM.XML). Before these lines
        // were read, the event was never initialized and the load balancing
        // never ran.
        int dnLB;
        Real dtLB;
        readParam.read_var("dn", dnLB);
        readParam.read_var("dt", dtLB);
        if (dnLB <= 0 && dtLB <= 0)
          Abort("Invalid #LOADBALANCE: dn or dt must be positive.");
        tc->loadBalance.init(dtLB, dnLB);
      }
    } else if (command == "#GRIDEFFICIENCY") {
      const Real oldEfficiency = grid->gridEff();
      Real gridEfficiency = oldEfficiency;
      readParam.read_var("gridEfficiency", gridEfficiency);
      grid->SetGridEff(gridEfficiency);
      gridEfficiencyChanged |= gridEfficiency != oldEfficiency;
    } else if (command == "#REGION") {
      std::string name, type;
      readParam.read_var("name", name);
      readParam.read_var("shape", type);

      std::shared_ptr<Shape> shape;

      if (type == "box") {
        Real lo[nDim], hi[nDim];
        for (int i = 0; i < nDim; ++i) {
          readParam.read_var("min", lo[i]);
          readParam.read_var("max", hi[i]);
        }

        if (SpaceDim > 2 && isFake2D) {
          lo[iz_] = -10 * fabs(hi[ix_] - lo[ix_]);
          hi[iz_] = 10 * fabs(hi[ix_] - lo[ix_]);
        }

        shape = std::make_shared<BoxShape>(name, lo, hi);
      } else if (type == "sphere") {

        Real center[nDim], radius;
        for (int i = 0; i < nDim; ++i) {
          readParam.read_var("center", center[i]);
        }
        readParam.read_var("radius", radius);

        if (SpaceDim > 2 && isFake2D) {
          center[iz_] = 0;
        }

        shape = std::make_shared<Sphere>(name, center, radius);

      } else if (type == "shell") {

        Real center[nDim], rInner, rOuter;
        for (int i = 0; i < nDim; ++i) {
          readParam.read_var("center", center[i]);
        }
        readParam.read_var("rInner", rInner);
        readParam.read_var("rOuter", rOuter);

        if (SpaceDim > 2 && isFake2D) {
          center[iz_] = 0;
        }

        shape = std::make_shared<Shell>(name, center, rInner, rOuter);
      } else if (type == "paraboloid") {
        int iAxis;
        Real center[nDim], height, r1, r2;

        readParam.read_var("iAxis", iAxis);
        for (int i = 0; i < nDim; ++i) {
          readParam.read_var("center", center[i]);
        }
        readParam.read_var("height", height);
        readParam.read_var("r1", r1);
        readParam.read_var("r2", r2);

        if (SpaceDim > 2 && isFake2D) {
          center[iz_] = 0;
        }

        shape =
            std::make_shared<Paraboloid>(name, center, r1, r2, height, iAxis);
      } else if (type == "ellipsoid") {
        Real center[nDim], radii[nDim];
        for (int i = 0; i < nDim; ++i)
          readParam.read_var("center", center[i]);
        for (int i = 0; i < nDim; ++i) {
          readParam.read_var("radius", radii[i]);
          if (radii[i] <= 0.0)
            Abort("Invalid #REGION ellipsoid: radii must be positive.");
        }
        if (SpaceDim > 2 && isFake2D)
          center[iz_] = 0;
        shape = std::make_shared<Ellipsoid>(name, center, radii);
      } else if (type == "cylinder") {
        int iAxis;
        Real center[nDim], radius, height;
        readParam.read_var("iAxis", iAxis);
        if (iAxis < 0 || iAxis > 2)
          Abort("Invalid #REGION cylinder: iAxis must be 0, 1, or 2.");
        for (int i = 0; i < nDim; ++i)
          readParam.read_var("center", center[i]);
        readParam.read_var("radius", radius);
        if (radius <= 0.0)
          Abort("Invalid #REGION cylinder: radius must be positive.");
        readParam.read_var("height", height);
        if (SpaceDim > 2 && isFake2D)
          center[iz_] = 0;
        shape = std::make_shared<Cylinder>(name, center, radius, height, iAxis);
      } else {
        Abort("Unknown #REGION shape: " + type);
      }

      add_shape(shape);

    } else if (command == "#REFINEREGION") {
      int iLev;
      std::string s;
      readParam.read_var("iLev", iLev);

      readParam.read_var("regions", s);
      refineSelectorsChanged |= grid->set_refine_region(iLev, s);

    } else if (command == "#TIMESTEP" || command == "#TIMESTEPPING") {
      bool useFixedDt;
      readParam.read_var("useFixedDt", useFixedDt);
      if (useFixedDt) {
        Real dtSI;
        readParam.read_var("dtSI", dtSI);
        tc->set_dt_si(dtSI);
        tc->set_next_dt_si(dtSI);
        tc->set_cfl(-1);
        tc->set_dt_max_si(dtSI);
      } else {
        Real cfl;
        readParam.read_var("cfl", cfl);
        tc->set_cfl(cfl);
        std::string dtMode;
        if (readParam.read_optional("dtMode", dtMode)) {
          tc->set_dt_mode(dtMode);
        }
        Real cLightMax;
        if (readParam.read_optional("cLightMax", cLightMax)) {
          tc->set_c_light_max(cLightMax);
        }
      }
    } else if (command == "#SAVERESTART") {
      bool doSaveRestart = false;
      readParam.read_var("DoSaveRestart", doSaveRestart);
      if (doSaveRestart) {
        int dnSaveRestart = -1;
        Real dtSaveRestart = -1.0;
        readParam.read_var("DnSaveRestart", dnSaveRestart);
        readParam.read_var("DtSaveRestart", dtSaveRestart);
        tc->restart.init(dtSaveRestart, dnSaveRestart);
        tc->restart.is_time_to();
      } else {
        tc->restart.init(-1.0, -1);
      }
    } else if (command == "#SAVELOG") {
      int dn;
      readParam.read_var("dnSavePic", dn);
      tc->picLog.init(-1, dn);
      readParam.read_var("dnSavePT", dn);
      tc->ptLog.init(-1, dn);
    } else if (command == "#MONITOR") {
      int dn;
      readParam.read_var("dnReport", dn);
      tc->monitor.init(-1, dn);
      readParam.read_optional("dnReportLB", dnReportLB);
      readParam.read_optional("doCompact", doCompact);
    } else if (command == "#SAVEPLOT" || command == "#SAVEIDL") {

      /*
      Example:
      #SAVEPLOT
      6                                 nPlot
      z=0 var real4 planet              plotString
      -1                                dn
      20                                dt
      1                                 dx
      {fluid} ppcS0                     varName
      y=0 fluid real4 planet            plotString
      -100                              dn
      5                                 dt
      -1                                dx
      3d var amrex planet               plotString
      -1                                dn
      10                                dt
      1                                 dx
      {fluid} ppcS0                     varName
      3d fluid real4 planet compact     plotString
      -1                                dn
      10                                dt
      1                                 dx
      cut fluid real8 si                plotString
      -1                                dn
      100                               dt
      5                                 xMin
      10                                xMax
      -2                                yMin
      2                                 yMax
      -2                                zMin
      2                                 zMax
      1                                 dx
      3d particles0 amrex planet        plotString
      -1                                dn
      200                               dt
      1                                 dx
      */

      int nPlot;
      readParam.read_var("nPlotFile", nPlot);

      if (nPlot > 0) {
        tc->plots.clear();
      }

      for (int iPlot = 0; iPlot < nPlot; iPlot++) {

        std::string plotString;
        readParam.read_var("plotString", plotString);
        {
          std::string::size_type pos = plotString.find_first_not_of(' ');
          if (pos != std::string::npos)
            plotString.erase(0, pos);
        }

        int dnSave;
        readParam.read_var("dnSavePlot", dnSave);

        Real dtSave;
        readParam.read_var("dtSavePlot", dtSave);

        RealVect plotMin_D = { AMREX_D_DECL(1, 1, 1) },
                 plotMax_D = { AMREX_D_DECL(-1, -1, -1) };
        if (plotString.find("cut") != std::string::npos) {
          // Output range is 'cut' type.
          for (int iDim = 0; iDim < nDim; iDim++) {
            readParam.read_var("plotMin", plotMin_D[iDim]);
            readParam.read_var("plotMax", plotMax_D[iDim]);
          }
        }

        int dxSave;
        readParam.read_var("dxSavePlot", dxSave);

        std::string plotVar;
        if (plotString.find("var") != std::string::npos) {
          readParam.read_var("plotVar", plotVar);
        }

        PlotCtr pcTmp(ParallelDescriptor::Communicator(), tc.get(), iPlot,
                      dtSave, dnSave, plotString, dxSave, plotVar, plotMin_D,
                      plotMax_D);
        tc->plots.push_back(pcTmp);
      }
      //--------- The commands below exist in restart.H only --------
    } else if (command == "#NSTEP") {
      int nStep;
      readParam.read_var("nStep", nStep);
      tc->set_cycle(nStep);
    } else if (command == "#TIMESIMULATION") {
      Real time;
      readParam.read_var("time", time);
      tc->set_time_si(time);
    } else if (command == "#DT") {
      // NOTE: this command is useful only for CFL based time stepping.
      Real dtSI, dtNextSI;
      readParam.read_var("dtSI", dtSI);
      readParam.read_var("dtNextSI", dtNextSI);
      tc->set_dt_si(dtSI);
      tc->set_next_dt_si(dtNextSI);
    } else {
      Print() << "Error: command = " << command << std::endl;
      Abort("Can not find this command!");
    }
    //--------- The commands above exist in restart.H only --------
    readParam.set_verbose(false);
  } // While

  // Post processing
  // New #REGION definitions become available to selectors, but defining a
  // shape alone must not change the current AMR mesh.
  grid->rebuild_refine_regions(shapeList, shapeNames);
  grid->rebuild_body_region(shapeList, shapeNames);
  if (readingSessionUpdate && (refineSelectorsChanged || gridEfficiencyChanged))
    grid->mark_refinement_modified();

  if (pic) {
    pic->set_report_options(dnReportLB, doCompact);
    pic->set_standalone(isStandalone);
    pic->post_process_param();
    // Autofill and validate periodic boundaries using gm.
    pic->apply_periodicity_autofill(grid->Geom(0));
    pic->validate_bc_pairing(grid->Geom(0), isStandalone);
    pic->report_bc_warnings("read_param");
  }

  fi->post_process_param(receiveICOnly);

  if (pic) {
    pic->finalize_units_conversion();
    pic->set_region_shapes(shapeList);
  }

  // Final sync of source's FluidInterfaceParameters from fi, now that
  // fi->post_process_param() has finalized the derived arrays (MoMi_S,
  // QoQi_S, iRho_I, Si2NoRho, Si2NoP, ...), so source->post_process_param()
  // and base FluidInterface methods use correct, locally-owned data.
  if (source) {
    source->sync_fluid_interface_params(*fi);
    source->post_process_param();
  }

  if (pt) {
    // Resolve species-dependent sizes (dnSave / launchThreshold) now that
    // fi is final, then refresh the tracker from the resolved config.
    ptInfo.post_process_param();
    pt->post_process_param();
    if (pic)
      pt->set_particle_bcs(pic->get_particles_info());
    pt->set_tp_init_shapes(shapeList);
  }

  VisMF::SetNOutFiles(nFileField);

  ParmParse pp("particles");
  pp.add("particles_nfiles", nFileParticle);
}

void Domain::set_field_solver_mode(const std::string &modeStr) {
  std::string s = modeStr;
  for (char &c : s)
    c = std::tolower(c);
  useCompositeSolver = false;
  if (s == "implicit" || s == "semi-implicit") {
    fieldSolverMode = PicSolverMode::Implicit;
    useHybridPIC = false;
  } else if (s == "implicit1") {
    // Implicit solver with a single solve over all AMR levels.
    fieldSolverMode = PicSolverMode::Implicit;
    useHybridPIC = false;
    useCompositeSolver = true;
  } else if (s == "explicit" || s == "explicit-pic") {
    fieldSolverMode = PicSolverMode::Explicit;
    useHybridPIC = false;
  } else if (s == "hybrid" || s == "hybrid-pic") {
    fieldSolverMode = PicSolverMode::Hybrid;
    useHybridPIC = true;
  } else if (s == "none" || s == "off" || s == "false") {
    fieldSolverMode = PicSolverMode::None;
    useHybridPIC = false;
  } else {
    Abort("Invalid #FIELDSOLVER mode '" + modeStr +
          "'. Expected 'implicit', 'implicit1', 'explicit', 'hybrid', or "
          "'none'.");
  }
}

//========================================================
void Domain::write_plots(bool doForce) {
  if (pic)
    pic->write_plots(doForce);
}

//========================================================
void Domain::write_logs(bool doForce) {
  if (pic)
    pic->write_log(doForce, false);
  if (pt)
    pt->write_log(doForce, false);
}
