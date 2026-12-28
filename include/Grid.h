#ifndef _Grid_H_
#define _Grid_H_

#include <algorithm>
#include <memory>
#include <set>

#include <AMReX_AmrCore.H>
#include <AMReX_BCRec.H>
#include <AMReX_Box.H>
#include <AMReX_BoxArray.H>
#include <AMReX_FillPatchUtil.H>
#include <AMReX_Geometry.H>
#include <AMReX_GpuQualifiers.H>
#include <AMReX_IndexType.H>
#include <AMReX_IntVect.H>
#include <AMReX_MultiFab.H>
#include <AMReX_MultiFabUtil.H>
#include <AMReX_Print.H>
#include <AMReX_REAL.H>
#include <AMReX_RealBox.H>
#include <AMReX_SPACE.H>
#include <AMReX_Utility.H>
#include <AMReX_Vector.H>
#include <AMReX_VisMF.H>
#include <AMReX_iMultiFab.H>

#include "Array1D.h"
#include "BC.h"
#include "Constants.h"
#include "InnerBody.h"
#include "PicRegionMap.h"
#include "RefineRegions.h"
#include "TimeCtr.h"

// This class define the grid information, but NOT the data on the grid.
class Grid : public amrex::AmrCore {
protected:
  int nGst;

  std::string printPrefix;
  std::string gridName;
  int gridID;

  // const int coord = 0; // Cartesian grid

  // A collection of boxes to describe the simulation domain. The boxes have
  // been combined if possible. It covers the same region as cGrids[0], but
  // usually contains less boxes.
  amrex::BoxArray activeRegion;

  // The range of activeRegion.
  amrex::Vector<amrex::RealBox> activeDomainRanges;

  // Cell center
  amrex::Vector<amrex::BoxArray>& cGrids = grids;

  amrex::Vector<amrex::BoxArray> cGridsOld;

  // Nodal
  amrex::Vector<amrex::BoxArray> nGrids;

  // Each bit of the integer represents a status of a cell/node. See Bit.h for
  // potential status.
  amrex::Vector<amrex::iMultiFab> cellStatus;
  amrex::Vector<amrex::iMultiFab> nodeStatus;

  amrex::Vector<amrex::MultiFab> cellCost;

  amrex::Vector<std::string> refineRegionsStr;
  RefineRegions refineRegions;

  // The cells with particles (#PICREGION).
  PicRegionMap picRegion;
  // The region that the next load balance spreads instead, if there is one.
  std::unique_ptr<PicRegionMap> nextPicRegion;

  bool isNewGrid = true;

  bool isGridEmpty = false;

  bool isFake2D = false;

  std::string tag;

  // Geometry of the optional absorbing inner body declared by #BODY, in
  // normalized (code) units. The body is static, so the masks and surface
  // normals are built when the grid is (re)generated.
  InnerBody innerBody;
  std::string bodyRegionStr;
  amrex::Vector<amrex::MultiFab> cellBodyNormal;
  amrex::Vector<amrex::MultiFab> nodeBodyNormal;

private:
  // Here is the inheritance chain: AmrInfo -> AmrMesh -> AmrCore -> Grid. We
  // need to copy Grid object sometime, but the copy constructor of AmrCore is
  // deleted. I also do not know how to copy the information in AmrInfo. In
  // order to simplify the copy operation, the following variable is used to
  // install the initial AmrInfo.
  amrex::AmrInfo gridAmrInfo;

  void finish_regrid();

  // Spread a PIC region and all cells evenly over the processes. cellCost is
  // the work for the particles of a cell, by default the same in all of them.
  amrex::DistributionMapping calc_pic_region_map(
      const PicRegionMap& region,
      const amrex::MultiFab* cellCost = nullptr) const;

public:
  Grid(amrex::Geometry const& gm, amrex::AmrInfo const& amrInfo,
       const int nGstIn, int id = 0, std::string tagIn = std::string())
      : AmrCore(gm, amrInfo), nGst(nGstIn), gridID(id) {
    gridAmrInfo = amrInfo;
    tag = tagIn;
    gridName = std::string("FLEKS") + std::to_string(gridID);
    if (tag.empty()) {
      printPrefix = gridName + ": ";
    } else {
      printPrefix = gridName + " " + tag + ": ";
    }

    isFake2D = (nDim == 3) &&
               (Geom(0).Domain().bigEnd(iz_) == Geom(0).Domain().smallEnd(iz_));

    cellStatus.resize(n_lev_max());
    nodeStatus.resize(n_lev_max());
    cellCost.resize(n_lev_max());
    bodyNetCharge.resize(n_lev_max());
    bodyNetChargeInc.resize(n_lev_max());
    cellBodyNormal.resize(n_lev_max());
    nodeBodyNormal.resize(n_lev_max());
    refineRegionsStr.resize(n_lev_max());
    refineRegions.resize(n_lev_max());
    SetGridEff(0.7);
  };

  ~Grid() = default;

  int n_lev() const { return finestLevel() + 1; }

  // n_lev_max() is usually only used for initialization. n_lev() shoudl be used
  // for most purposes.
  int n_lev_max() const { return maxLevel() + 1; }

  AMREX_GPU_HOST_DEVICE int get_dim() const {
    return (isFake2D || nDim == 2) ? 2 : nDim;
  }

  int get_n_ghost() const { return nGst; }

  const amrex::AmrInfo& get_amr_info() const { return gridAmrInfo; }

  amrex::BoxArray get_base_grid() const {
    if (activeRegion.empty() && n_lev() > 0) {
      return boxArray(0);
    }
    return activeRegion;
  }

  bool is_grid_empty() const { return isGridEmpty; }

  // Tells the compiler to consider the base class version of the function
  using amrex::AmrCore::regrid;

  bool is_new_grid() const { return isNewGrid; }
  void is_new_grid(bool in) { isNewGrid = in; }

  amrex::Real get_cell_volume(int iLev) const {
    amrex::Real vol = 1;
    for (int i = 0; i < nDim; i++) {
      vol *= Geom(iLev).CellSize()[i];
    }
    return vol;
  }

  PicRegionMap& pic_region() { return picRegion; }
  // Spread the cells of this region in the next load balance. They do not need
  // to have particles yet.
  void set_next_pic_region(const PicRegionMap& region) {
    nextPicRegion = std::make_unique<PicRegionMap>(region);
  }

  const RefineRegions* get_refine_regions() const { return &refineRegions; }

  bool has_refinement_regions() const {
    return std::any_of(
        refineRegionsStr.begin(), refineRegionsStr.end(),
        [](const std::string& selector) { return !selector.empty(); });
  }

  bool set_refine_region(int iLev, const std::string& selector);

  // Transient geometry does not become a persistent #REFINEREGION selector.
  void replace_refine_region(int iLev, const Regions& region);

  void rebuild_refine_regions(
      const amrex::Vector<std::shared_ptr<Shape> >& shapes,
      const std::set<std::string>& shapeNames);

  const RefineRegions& refinement_regions() const { return refineRegions; }
  bool refinement_modified() const { return refineRegions.is_modified(); }
  void mark_refinement_modified() { refineRegions.mark_modified(); }
  void clear_refinement_modified() { refineRegions.clear_modified(); }

  const amrex::Vector<amrex::RealBox>& domain_range() const {
    return activeDomainRanges;
  }

  const amrex::Vector<amrex::MultiFab>& get_cost() const { return cellCost; }

  amrex::Vector<amrex::DistributionMapping> calc_balanced_maps(
      bool doSplitLevs = false);

  void regrid(const amrex::BoxArray& region);

  void regrid(const Grid* const grid, bool doLoadBalance = false);

  // Restore a saved hierarchy while retaining the pre-restore layout for
  // new-cell classification. No second simulation Grid is constructed.
  void restore_grid(const amrex::Vector<amrex::BoxArray>& boxes);

  virtual void post_regrid() { distribute_grid_arrays(); };

  virtual void load_balance(const Grid* other = nullptr,
                            bool doSplitLevs = false);

  void set_ba_and_dm(const Grid* grid) {
    SetFinestLevel(grid->finestLevel());
    for (int iLev = 0; iLev < n_lev(); iLev++) {
      SetBoxArray(iLev, grid->boxArray(iLev));
      SetDistributionMap(iLev, grid->DistributionMap(iLev));
    }
  }

  void set_ba_and_dm(const amrex::Vector<amrex::BoxArray>& baIn) {
    SetFinestLevel(static_cast<int>(baIn.size()) - 1);
    for (int iLev = 0; iLev < n_lev(); iLev++) {
      SetBoxArray(iLev, baIn[iLev]);
      amrex::DistributionMapping dm =
          baIn[iLev].empty() ? amrex::DistributionMapping()
                             : amrex::DistributionMapping(baIn[iLev]);
      SetDistributionMap(iLev, dm);
    }
    for (int iLev = n_lev(); iLev < n_lev_max(); iLev++) {
      ClearBoxArray(iLev);
      ClearDistributionMap(iLev);
    }
  }

  void set_ba_and_dm(const amrex::Vector<amrex::BoxArray>& baIn,
                     const amrex::Vector<amrex::DistributionMapping>& dmIn) {
    SetFinestLevel(static_cast<int>(baIn.size()) - 1);
    for (int iLev = 0; iLev < n_lev(); iLev++) {
      SetBoxArray(iLev, baIn[iLev]);
      SetDistributionMap(iLev, dmIn[iLev]);
    }
    for (int iLev = n_lev(); iLev < n_lev_max(); iLev++) {
      ClearBoxArray(iLev);
      ClearDistributionMap(iLev);
    }
  }

  bool is_inside_domain(const amrex::Real* loc) const {
    for (const auto& rb : activeDomainRanges) {
      if (rb.contains(loc))
        return true;
    }
    return false;
  }

  //---- Grid query accessors for composition ----
  const amrex::BoxArray& node_box_array(int iLev) const { return nGrids[iLev]; }
  const amrex::Vector<amrex::BoxArray>& node_box_arrays() const {
    return nGrids;
  }
  const amrex::BoxArray& active_region_ref() const { return activeRegion; }
  amrex::Vector<amrex::MultiFab>& cell_cost() { return cellCost; }
  bool is_fake_2d() const { return isFake2D; }
  const amrex::Vector<amrex::iMultiFab>& cell_status() const {
    return cellStatus;
  }
  int get_id() const { return gridID; }
  const std::string& get_name() const { return gridName; }

  //---- Inner body (see the #BODY command) ----

  bool use_body() const {
    return innerBody.is_active() || !bodyRegionStr.empty();
  }

  bool is_body_sphere() const { return innerBody.is_sphere(); }

  // Particle condition on the body surface, set by #BODYBOUNDARY. It lives
  // here, next to the geometry, because the particles only see the Grid.
  ParticleBC::Type bodyParticleBC = ParticleBC::absorb;

  // Local net absorbed charge per boundary cell (used when bodyParticleBC ==
  // ambipolar).
  amrex::Vector<amrex::MultiFab> bodyNetCharge;
  // Per-step net charge increments across blocks (summed via SumBoundary).
  amrex::Vector<amrex::MultiFab> bodyNetChargeInc;

  amrex::MultiFab& body_net_charge(int iLev = 0) { return bodyNetCharge[iLev]; }
  const amrex::MultiFab& body_net_charge(int iLev = 0) const {
    return bodyNetCharge[iLev];
  }
  bool has_body_net_charge(int iLev = 0) const {
    return iLev < static_cast<int>(bodyNetCharge.size()) &&
           !bodyNetCharge[iLev].empty();
  }

  amrex::MultiFab& body_net_charge_inc(int iLev = 0) {
    return bodyNetChargeInc[iLev];
  }
  const amrex::MultiFab& body_net_charge_inc(int iLev = 0) const {
    return bodyNetChargeInc[iLev];
  }
  bool has_body_net_charge_inc(int iLev = 0) const {
    return iLev < static_cast<int>(bodyNetChargeInc.size()) &&
           !bodyNetChargeInc[iLev].empty();
  }

  const amrex::MultiFab& cell_body_normal(int iLev = 0) const {
    return cellBodyNormal[iLev];
  }
  const amrex::MultiFab& node_body_normal(int iLev = 0) const {
    return nodeBodyNormal[iLev];
  }
  bool has_body_normals(int iLev = 0) const {
    return iLev < static_cast<int>(nodeBodyNormal.size()) &&
           !nodeBodyNormal[iLev].empty();
  }

  amrex::Real get_body_radius() const { return innerBody.get_sphere_radius(); }

  amrex::Real get_body_bounding_radius() const {
    return innerBody.get_bounding_radius(get_dim());
  }

  const amrex::Real* get_body_center() const { return innerBody.get_center(); }

  void get_body_bounds(amrex::Real lo[3], amrex::Real hi[3]) const {
    innerBody.get_bounds(lo, hi);
  }

  const InnerBody& get_body() const { return innerBody; }

  BodyQuery query_body(const amrex::Real* loc) const {
    return innerBody.query(loc, get_dim());
  }

  // Declare a spherical absorbing body. `center` is in code units and may be an
  // nDim-long array; a null pointer means the origin.
  void set_body(const amrex::Real* center, const amrex::Real radius) {
    bodyRegionStr.clear();
    innerBody.set_sphere(center, radius);
  }

  void set_body_box(const amrex::Real* lo, const amrex::Real* hi) {
    bodyRegionStr.clear();
    innerBody.set_box(lo, hi);
  }

  void set_body_ellipsoid(const amrex::Real* center, const amrex::Real* radii) {
    bodyRegionStr.clear();
    innerBody.set_ellipsoid(center, radii);
  }

  void set_body_cylinder(const amrex::Real* center, const amrex::Real radius,
                         const amrex::Real height, const int iAxis) {
    bodyRegionStr.clear();
    innerBody.set_cylinder(center, radius, height, iAxis);
  }

  void set_body_mesh(const std::string& fileName, const amrex::Real scale,
                     const amrex::Real* center, const amrex::Real* rotDeg) {
    bodyRegionStr.clear();
    innerBody.set_mesh(fileName, scale, center, rotDeg);
  }

  void set_body_region(const std::string& selector) {
    bodyRegionStr = selector;
  }

  void rebuild_body_region(const amrex::Vector<std::shared_ptr<Shape> >& shapes,
                           const std::set<std::string>& shapeNames);

  // Is the point 'loc' (code units) inside the body? The test uses the
  // active dimensions, so a fake-2D run evaluates the cross-section in x-y.
  bool is_inside_body(const amrex::Real* loc) const {
    return innerBody.is_inside(loc, get_dim());
  }

  void print_grid_info(bool printBoxes = false);

  // 1. Allocate memory for Fab declared in this class.
  // 2. Set cellStatus and nodeStatus. If cGridsOld is not empty, it will also
  // decide if a cell/node is new or not.
  void distribute_grid_arrays();
  void distribute_grid_arrays(const amrex::Vector<amrex::BoxArray>& cGridsOld);

  // If cGridsOld is provided, it will also decide if a cell is new or not.
  void update_cell_status(const amrex::Vector<amrex::BoxArray>& cGridsOld =
                              amrex::Vector<amrex::BoxArray>());

  // If cGridsOld is provided, it will also decide if a node is new or not.
  void update_node_status(const amrex::Vector<amrex::BoxArray>& cGridsOld =
                              amrex::Vector<amrex::BoxArray>());

  void update_grid_status(const amrex::Vector<amrex::BoxArray>& cGridsOld =
                              amrex::Vector<amrex::BoxArray>()) {
    update_cell_status(cGridsOld);
    update_node_status(cGridsOld);
  }

  const amrex::iMultiFab& cell_status(int iLev) const {
    return cellStatus[iLev];
  }

  const amrex::iMultiFab& node_status(int iLev) const {
    return nodeStatus[iLev];
  }

  std::string lev_string(int iLev) const {
    std::string sLev = "_lev_" + std::to_string(iLev);
    if (n_lev_max() == 1) {
      // Keep backward compatibility.
      sLev = "";
    }
    return sLev;
  }

  /**
   * @brief Resolve the MultiFab restart path for level @p iLev.
   *
   * Falls back between `<baseName>` and `<baseName>_lev_0` when reading a
   * single-level restart written under a different `nLevMax` configuration.
   */
  std::string restart_file_name(const std::string& baseName, int iLev,
                                bool* found = nullptr) const {
    const std::string primary = baseName + lev_string(iLev);
    const bool canFallback = (iLev == 0 && n_lev() == 1);
    if (!canFallback && !found) {
      return primary;
    }
    if (amrex::FileExists(primary + "_H")) {
      if (found)
        *found = true;
      return primary;
    }
    if (canFallback) {
      const std::string alternate =
          n_lev_max() == 1 ? baseName + "_lev_0" : baseName;
      if (amrex::FileExists(alternate + "_H")) {
        amrex::Print() << printPrefix << "restart: '" << primary
                       << "' not found; falling back to '" << alternate << "'."
                       << std::endl;
        if (found)
          *found = true;
        return alternate;
      }
    }
    if (found)
      *found = false;
    return primary;
  }

  /**
   * @brief Write all non-empty active levels of a MultiFab vector to restart
   * files under @p baseName.
   */
  void write_restart_mf(const amrex::Vector<amrex::MultiFab>& mf,
                        const std::string& baseName) const {
    for (int iLev = 0; iLev < n_lev(); ++iLev) {
      if (iLev < static_cast<int>(mf.size()) && !mf[iLev].empty()) {
        amrex::VisMF::Write(mf[iLev], baseName + lev_string(iLev));
      }
    }
  }

  /**
   * @brief Read all non-empty active levels of a MultiFab vector from restart
   * files under @p baseName.
   */
  bool read_restart_mf(amrex::Vector<amrex::MultiFab>& mf,
                       const std::string& baseName, bool fillBoundary = true,
                       bool optional = false) const {
    amrex::Vector<std::string> files(n_lev());
    for (int iLev = 0; iLev < n_lev(); ++iLev) {
      if (iLev >= static_cast<int>(mf.size()) || mf[iLev].empty()) {
        if (optional)
          return false;
        continue;
      }
      bool found = false;
      files[iLev] =
          restart_file_name(baseName, iLev, optional ? &found : nullptr);
      if (optional && !found) {
        return false;
      }
    }
    for (int iLev = 0; iLev < n_lev(); ++iLev) {
      if (iLev < static_cast<int>(mf.size()) && !mf[iLev].empty()) {
        amrex::VisMF::Read(mf[iLev], files[iLev]);
        if (fillBoundary) {
          mf[iLev].FillBoundary(Geom(iLev).periodicity());
        }
      }
    }
    return true;
  }

  // Find the finest level that contains the cell xyz.
  inline int get_finest_lev(const amrex::RealVect& xyz) const {
    for (int iLev = finest_level; iLev >= 0; iLev--) {
      auto idx = Geom(iLev).CellIndex(xyz.begin());
      if (cGrids[iLev].contains(idx)) {
        return iLev;
      }
    }
    amrex::Abort();
    return -1; // To suppress compiler warnings.
  }

  //===========================================================================
  inline int find_mpi_rank_from_coord(const amrex::RealVect& xyz) const {
    for (int iLev = finest_level; iLev >= 0; iLev--) {
      const auto idx = Geom(iLev).CellIndex(xyz.begin());
      for (int ii = 0, n = cGrids[iLev].size(); ii < n; ++ii) {
        if (cGrids[iLev][ii].contains(idx)) {
          return DistributionMap(iLev)[ii];
        }
      }
    }

    amrex::AllPrint() << "xyz = " << xyz << std::endl;
    amrex::Abort("Error: can not find this cell!");
    return -1;
  }

  //===========================================================================
  void calc_node_grids() {
    nGrids.clear();

    if (activeRegion.empty()) {
      // If there is no active cell, still push an empty box array as the base
      // grid
      nGrids.push_back(amrex::BoxArray());
    } else {
      nGrids.resize(finest_level + 1);
      for (int iLev = 0; iLev < n_lev(); iLev++) {
        nGrids[iLev] =
            amrex::convert(cGrids[iLev], amrex::IntVect::TheNodeVector());
      }
    }
  }

  // Make a new level using provided BoxArray and DistributionMapping and
  // fill with interpolated coarse level data.
  //
  // The six virtual hooks below (MakeNewLevelFromCoarse, RemakeLevel,
  // ClearLevel, MakeNewLevelFromScratch, ErrorEst, PostProcessBaseGrids) keep
  // their AMReX names and signatures on purpose: amrex::AmrCore declares them
  // as pure virtual / virtual, so renaming them would silently drop the
  // override and break the regrid path. See the "AMReX API exception" note in
  // doc/Coding_standards.md.
  // overrides the pure virtual function in AmrCore
  virtual void MakeNewLevelFromCoarse(
      int iLev, amrex::Real time, const amrex::BoxArray& ba,
      const amrex::DistributionMapping& dm) override {
    std::string nameFunc = "Grid::MakeNewLevelFromCoarse";
    amrex::Print() << printPrefix << nameFunc << " iLev = " << iLev
                   << std::endl;
  };

  // Remake an existing level using provided BoxArray and DistributionMapping
  // and fill with existing fine and coarse data. overrides the pure virtual
  // function in AmrCore
  virtual void RemakeLevel(int iLev, amrex::Real time,
                           const amrex::BoxArray& ba,
                           const amrex::DistributionMapping& dm) override {
    std::string nameFunc = "Grid::RemakeLevel";
    amrex::Print() << printPrefix << nameFunc << " iLev = " << iLev
                   << std::endl;
  };

  // Delete level data
  // overrides the pure virtual function in AmrCore
  virtual void ClearLevel(int iLev) override {
    std::string nameFunc = "Grid::ClearLevel";
    amrex::Print() << printPrefix << nameFunc << " iLev = " << iLev
                   << std::endl;
  };

  // Make a new level from scratch using provided BoxArray and
  // DistributionMapping. Only used during initialization. overrides the pure
  // virtual function in AmrCore
  virtual void MakeNewLevelFromScratch(
      int iLev, amrex::Real time, const amrex::BoxArray& ba,
      const amrex::DistributionMapping& dm) override {
    std::string nameFunc = "Grid::MakeNewLevelFromScratch";
    amrex::Print() << printPrefix << nameFunc << " iLev = " << iLev
                   << std::endl;
  };

  // 1. "The creation of grids at levels > 0 begins by tagging cells at the
  // coarser level and follows the Berger-Rigoutsos clustering algorithm with
  // the additional constraints of satisfying the blocking_factor and
  // max_grid_size criteria." - AMReX online documentation

  // 2. Berger-Rigoutsos paper: An algorithm for point clustering and grid
  // generation (10.1109/21.120081). The principles for the algorithm are:
  // (1) There should be as little unnecessarily refined area as possible. (2)
  // There should be as few rectangles as possible. (3) The rectangles should
  // ‘fit” the data. (4) The algorithm should be fast.

  // 3. So, even the AMR buffer size is 0 (amrInfo.n_error_buf), the cells
  // that are not tagged in ErrorEst() may still be refined due to the
  // clustering algorithm. Tests show the clustering is pretty smart.
  virtual void ErrorEst(int iLev, amrex::TagBoxArray& tags, amrex::Real time,
                        int ngrow) override {
    std::string nameFunc = "Grid::ErrorEst";
    amrex::Print() << printPrefix << nameFunc << " iLev = " << iLev
                   << std::endl;
    const int maxRegionLevel =
        std::min(n_lev_max() - 2, static_cast<int>(refineRegions.size()) - 1);
    for (amrex::MFIter mfi(tags); mfi.isValid(); ++mfi) {
      const amrex::Box& bx = mfi.validbox();
      const auto tagArr = tags.array(mfi);
      const auto lo = lbound(bx);
      const auto hi = ubound(bx);
      for (int k = lo.z; k <= hi.z; ++k)
        for (int j = lo.y; j <= hi.y; ++j)
          for (int i = lo.x; i <= hi.x; ++i) {
            amrex::Real xyz[nDim];
            Geom(iLev).CellCenter({ AMREX_D_DECL(i, j, k) }, xyz);

            // Loop through all levels from the finest to the current level.
            // If a cell is required to be refined at lev=n (n>=iLev), this
            // cell should be also refined at lev=iLev.
            for (int il = maxRegionLevel; il >= iLev; il--)
              if (refineRegions[il].is_inside(xyz)) {
                tagArr(i, j, k) = amrex::TagBox::SET;
                break;
              }
          }
    }
  };

  virtual void PostProcessBaseGrids(amrex::BoxArray& ba) const override {
    std::string nameFunc = "Grid::PostProcessBaseGrids";
    amrex::Print() << printPrefix << nameFunc << " is called." << std::endl;

    ba = activeRegion;
    const int iLev = 0;
    ba.maxSize(max_grid_size[iLev]);
  };

  void write_mf(amrex::Vector<amrex::MultiFab>& mf, int nlev = -1,
                std::string st = "WriteMF",
                amrex::Vector<std::string> var = {});
};
#endif
