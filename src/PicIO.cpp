#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>

#include <AMReX_PlotFileUtil.H>
#include <AMReX_RealVect.H>
#include <AMReX_Utility.H>

#include "GridUtility.h"
#include "Pic.h"
#include "SimDomains.h"

using namespace amrex;

//==========================================================
void Pic::update_cells_for_pt() {
  // If fill_new_cells is called when PIC component is off, it suggests the test
  // particle component is activated. The test particle component copies EM
  // field from PIC, so PIC EM field should be updated here.
  if (doNeedFillNewCell || !usePIC)
    fill_new_cells();

  return;
}

//==========================================================
void Pic::get_fluid_state_for_points(const int nDim, const int nPoint,
                                     const Real* const xyz_I,
                                     Real* const data_I, const int nVar) {
  std::string nameFunc = "Pic::get_fluid_state_for_points";

  Print() << printPrefix << component
          << " -> GM coupling at t =" << tc->get_time_si() << " (s)"
          << std::endl;

  if (!usePIC) {
    for (int i = 0; i < nVar * nPoint; ++i) {
      data_I[i] = 0;
    }
    return;
  }

  ensure_full_moments();

  // (rho + 3*Moment + 6*p)*nSpecies+ 3*E + 3*B (+ 1 Pe if hybrid);
  const int nVarPerSpecies = 10;
  const int nVarPIC = nSpecies * nVarPerSpecies + 6 + (useHybridPIC ? 1 : 0);
  Vector<Real> dataPIC_I(nVarPIC);

  const int iBx_ = nSpecies * nVarPerSpecies, iBy_ = iBx_ + 1, iBz_ = iBy_ + 1;
  const int iEx_ = iBz_ + 1;

  const RealBox& range = Geom(0).ProbDomain();
  // Only write the valid RealVect components (nDim may exceed AMREX_SPACEDIM).
  const int iDimMax = std::min(nDim, AMREX_SPACEDIM);
  const Real eps = 1e-6 * Geom(0).CellSize()[ix_];
  for (int iPoint = 0; iPoint < nPoint; iPoint++) {
    RealVect xyz(0.0);
    for (int iDim = 0; iDim < iDimMax; iDim++) {
      xyz[iDim] = xyz_I[iPoint * nDim + iDim] * fi->get_Si2NoL();
    }

    // Check if this point is inside this FLEKS domain.
    if (!range.contains(xyz, eps))
      continue;

    const int iLev = get_finest_lev(xyz);

    for (int iSpecies = 0; iSpecies < nSpecies; iSpecies++) {
      for (int iVar = iRho_; iVar <= iPyz_; iVar++) {
        const int iStart = iSpecies * nVarPerSpecies;
        dataPIC_I[iStart + iVar] =
            get_value_at_loc(nodePlasma[iSpecies][iLev], Geom(iLev), xyz, iVar);
      }
    }

    // The fluid component receives the total field, so the frozen intrinsic
    // field is added here.
    const bool hasB0 = use_intrinsic_B() && !nodeB0[iLev].empty();
    const bool hasE0 =
        !useHybridPIC && has_active_inductive_E0() && !nodeE0[iLev].empty();
    for (int iDir = ix_; iDir <= iz_; iDir++) {
      dataPIC_I[iBx_ + iDir] =
          get_value_at_loc(nodeB[iLev], Geom(iLev), xyz, iDir);
      if (hasB0)
        dataPIC_I[iBx_ + iDir] +=
            get_value_at_loc(nodeB0[iLev], Geom(iLev), xyz, iDir);
    }
    for (int iDir = ix_; iDir <= iz_; iDir++) {
      dataPIC_I[iEx_ + iDir] =
          get_value_at_loc(nodeE[iLev], Geom(iLev), xyz, iDir);
      if (hasE0)
        dataPIC_I[iEx_ + iDir] +=
            get_value_at_loc(nodeE0[iLev], Geom(iLev), xyz, iDir);
    }

    if (useHybridPIC) {
      const int iPePIC = iEx_ + 3;
      if (useElectronPressureEq) {
        dataPIC_I[iPePIC] =
            get_value_at_loc(centerPeState[iLev], Geom(iLev), xyz, 0);
      } else {
        const bool hasHybMom =
            useSeparateHybridMoments_
                ? (!nodeHybridMoments.empty() &&
                   iLev < static_cast<int>(nodeHybridMoments.size()) &&
                   !nodeHybridMoments[iLev].empty())
                : (!nodePlasma.empty() &&
                   nSpecies < static_cast<int>(nodePlasma.size()) &&
                   iLev < static_cast<int>(nodePlasma[nSpecies].size()) &&
                   !nodePlasma[nSpecies][iLev].empty());
        if (hasHybMom) {
          const Real ne =
              get_value_at_loc(hybrid_moments(iLev), Geom(iLev), xyz, iRhoQ_);
          const Real p0 = electronDensity0 * electronTemperature;
          const Real invRho0 =
              (electronDensity0 > 0.0) ? (1.0 / electronDensity0) : 0.0;
          dataPIC_I[iPePIC] =
              (electronGamma == 1.0)
                  ? (electronTemperature * ne)
                  : ((ne > 0.0 && electronDensity0 > 0.0)
                         ? p0 * std::pow(ne * invRho0, electronGamma)
                         : 0.0);
        } else {
          dataPIC_I[iPePIC] = 0.0;
        }
      }
    }

    // Combine PIC plasma data into MHD fluid data.
    fi->calc_fluid_state(dataPIC_I.data(), &data_I[iPoint * nVar]);
  }
}

//==========================================================
void Pic::find_output_list(const PlotWriter& writerIn, long int& nPointAllProc,
                           VectorPointList& pointList_II, RealVect& xMin_D,
                           RealVect& xMax_D) {
  if (is_grid_empty())
    return;

  if (n_lev() > 1 && writerIn.get_plotDx() >= 0) {
    Print() << "Error: multi-level grid can not be saved with structured data "
            << "format. Change plotDx of #SAVEPLOT to -1." << std::endl;
    Abort();
  }

  const auto plo = Geom(0).ProbLo();
  const auto phi = Geom(0).ProbHi();

  RealVect xMinL_D = { AMREX_D_DECL(phi[ix_], phi[iy_], phi[iz_]) };
  RealVect xMaxL_D = { AMREX_D_DECL(plo[ix_], plo[iy_], plo[iz_]) };

  const Box& gbx = convert(Geom(0).Domain(), { AMREX_D_DECL(1, 1, 1) });

  const int iLevSave = writerIn.get_ilev_save();

  // For single-cell dimensions (e.g. 2D runs), collapse nodes to the cell
  // center so cut planes match.
  const Box& domBox = Geom(0).Domain();
  const bool singleCell[3] = { (domBox.length(ix_) == 1),
                               (domBox.length(iy_) == 1),
                               (nDim > 2 && domBox.length(iz_) == 1) };

  // The structured format has one node per cell in a periodic direction, so
  // the rightmost (periodic image) nodes are left out. The unstructured
  // format writes them too: a node on the high face of a periodic direction
  // is written by the box that would own it if the domain were not periodic.
  const bool isStructured = writerIn.get_plotDx() >= 0;
  const int activeDim = get_dim();

  for (int iLev = 0; iLev < n_lev(); iLev++) {
    if (iLevSave >= 0 && iLevSave != iLev) {
      continue;
    }
    const auto& geom = Geom(iLev);
    const Box& cellDomain = geom.Domain();
    int iBlock = 0;
    for (MFIter mfi(nodeE[iLev]); mfi.isValid(); ++mfi) {
      const Box& box = mfi.validbox();

      HostFabCache statusCache;
      const auto typeArr = statusCache.array(node_status(iLev), mfi);
      const auto cellArr = statusCache.array(cell_status(iLev), mfi);
      const Box cellBox = convert(box, { AMREX_D_DECL(0, 0, 0) });

      auto lo = box.loVect3d();
      auto hi = box.hiVect3d();

      if (iLev == 0 && isStructured) {
        // Do not output the rightmost nodes for periodic boundary.
        for (int iDim = 0; iDim < nDim; iDim++)
          if ((geom.isPeriodic(iDim)) && gbx.bigEnd(iDim) == hi[iDim])
            hi[iDim]--;
      }

      // Is (i,j,k) a node on the high face of a periodic direction that this
      // box owns when the periodicity is ignored? The owner is the box of the
      // first cell around the node (same search as the 'owner' status in
      // Grid::update_node_status) that is inside the domain and on this level.
      auto is_periodic_image_to_write = [&](int i, int j, int k) {
        if (isStructured)
          return false;
        const int ijk[3] = { i, j, k };
        bool onHighFace = false;
        for (int iDim = 0; iDim < nDim; iDim++)
          if (geom.isPeriodic(iDim) && !singleCell[iDim] &&
              ijk[iDim] == cellDomain.bigEnd(iDim) + 1)
            onHighFace = true;
        if (!onHighFace)
          return false;
        const int dkMin = (activeDim == 2) ? 0 : -1;
        for (int dk = 0; dk >= dkMin; dk--)
          for (int dj = 0; dj >= -1; dj--)
            for (int di = 0; di >= -1; di--) {
              const IntVect iv{ AMREX_D_DECL(i + di, j + dj, k + dk) };
              if (!cellDomain.contains(iv) ||
                  bit::is_lev_boundary(cellArr(i + di, j + dj, k + dk)))
                continue;
              return cellBox.contains(iv);
            }
        return false;
      };

      // Collapse single-cell dimensions to a single node row.
      const int kHi = singleCell[iz_] ? lo[iz_] : hi[iz_];
      const int jHi = singleCell[iy_] ? lo[iy_] : hi[iy_];
      const int iHi = singleCell[ix_] ? lo[ix_] : hi[ix_];

      for (int k = lo[iz_]; k <= kHi; ++k) {
        const Real zp = (nDim > 2)
                            ? (singleCell[iz_] ? geom.CellCenter(lo[iz_], iz_)
                                               : geom.LoEdge(k, iz_))
                            : 0.0;
        for (int j = lo[iy_]; j <= jHi; ++j) {
          const Real yp = singleCell[iy_] ? geom.CellCenter(lo[iy_], iy_)
                                          : geom.LoEdge(j, iy_);
          for (int i = lo[ix_]; i <= iHi; ++i) {
            const Real xp = singleCell[ix_] ? geom.CellCenter(lo[ix_], ix_)
                                            : geom.LoEdge(i, ix_);
            if ((bit::is_owner(typeArr(i, j, k)) ||
                 is_periodic_image_to_write(i, j, k)) &&
                (!bit::is_refined(typeArr(i, j, k)) || iLevSave >= 0) &&
                writerIn.is_inside_plot_region(i, j, k, xp, yp, zp)) {

              pointList_II.push_back({ (Real)i, (Real)j, (Real)k, xp, yp, zp,
                                       (Real)iBlock, (Real)iLev });
              if (xp < xMinL_D[ix_])
                xMinL_D[ix_] = xp;
              if (yp < xMinL_D[iy_])
                xMinL_D[iy_] = yp;
              if (nDim > 2 && zp < xMinL_D[iz_])
                xMinL_D[iz_] = zp;

              if (xp > xMaxL_D[ix_])
                xMaxL_D[ix_] = xp;
              if (yp > xMaxL_D[iy_])
                xMaxL_D[iy_] = yp;
              if (nDim > 2 && zp > xMaxL_D[iz_])
                xMaxL_D[iz_] = zp;
            }
          }
        }
      }
      iBlock++;
    }
  }

  // Only works for 1-level grid.
  if (ParallelDescriptor::MyProc() == 0 && writerIn.get_plotDx() >= 0) {
    int iLev = 0;
    const auto& geom = Geom(iLev);
    // Processor-0 output the inactive PIC nodes for structured output.
    Box gbx = convert(geom.Domain(), { AMREX_D_DECL(1, 1, 1) });

    if (writerIn.is_compact())
      gbx =
          convert(node_box_array(iLev).minimalBox(), { AMREX_D_DECL(1, 1, 1) });

    const auto lo = lbound(gbx);
    const auto hi = ubound(gbx);

    int iMax = hi.x, jMax = hi.y, kMax = hi.z;
    if (geom.isPeriodic(ix_))
      --iMax;
    if (geom.isPeriodic(iy_))
      --jMax;
    if (nDim > 2 && geom.isPeriodic(iz_))
      --kMax;

    // Collapse single-cell dimensions to a single node row.
    if (singleCell[ix_])
      iMax = lo.x;
    if (singleCell[iy_])
      jMax = lo.y;
    if (singleCell[iz_])
      kMax = lo.z;

    for (int k = lo.z; k <= kMax; ++k) {
      const Real zp = (nDim > 2) ? (singleCell[iz_] ? geom.CellCenter(lo.z, iz_)
                                                    : geom.LoEdge(k, iz_))
                                 : 0.0;
      for (int j = lo.y; j <= jMax; ++j) {
        const Real yp =
            singleCell[iy_] ? geom.CellCenter(lo.y, iy_) : geom.LoEdge(j, iy_);
        for (int i = lo.x; i <= iMax; ++i) {
          const Real xp = singleCell[ix_] ? geom.CellCenter(lo.x, ix_)
                                          : geom.LoEdge(i, ix_);
          if (writerIn.is_inside_plot_region(i, j, k, xp, yp, zp) &&
              !node_box_array(iLev).contains(
                  IntVect{ AMREX_D_DECL(i, j, k) })) {
            const int iBlock = -1;
            pointList_II.push_back({ (Real)i, (Real)j, (Real)k, xp, yp, zp,
                                     (Real)iBlock, (Real)iLev });
            if (xp < xMinL_D[ix_])
              xMinL_D[ix_] = xp;
            if (yp < xMinL_D[iy_])
              xMinL_D[iy_] = yp;
            if (nDim > 2 && zp < xMinL_D[iz_])
              xMinL_D[iz_] = zp;

            if (xp > xMaxL_D[ix_])
              xMaxL_D[ix_] = xp;
            if (yp > xMaxL_D[iy_])
              xMaxL_D[iy_] = yp;
            if (nDim > 2 && zp > xMaxL_D[iz_])
              xMaxL_D[iz_] = zp;
          }
        }
      }
    }
  }

  nPointAllProc = pointList_II.size();
  ParallelDescriptor::ReduceLongSum(nPointAllProc);

  // Only reduce/copy the valid RealVect components (nDim may exceed
  // AMREX_SPACEDIM).
  const int iDimMax = std::min(nDim, AMREX_SPACEDIM);
  ParallelDescriptor::ReduceRealMin(xMinL_D.begin(), iDimMax);
  ParallelDescriptor::ReduceRealMax(xMaxL_D.begin(), iDimMax);

  for (int iDim = 0; iDim < iDimMax; ++iDim) {
    xMin_D[iDim] = xMinL_D[iDim];
    xMax_D[iDim] = xMaxL_D[iDim];
  }
}

//==========================================================
void Pic::get_field_var(const VectorPointList& pointList_II,
                        const std::vector<std::string>& sVar_I,
                        MDArray<Real>& var_II) {

  // loop not implemented correctly // Talha

  const int iBlk_ = 6;
  const int iLev_ = 7;

  long nPoint = pointList_II.size();
  int nVar = sVar_I.size();

  long iPoint = 0;

  // The point list is enumerated over the node grid in find_output_list, so
  // iterate the matching MultiFab grid to keep the iBlock / iLev matching
  // consistent.
  Vector<MultiFab>& gridMF = nodeE;
  ioCache.clear();

  for (int iLev = 0; iLev < n_lev(); iLev++) {
    int iBlockCount = 0;
    for (MFIter mfi(gridMF[iLev]); mfi.isValid(); ++mfi) {
      while (iPoint < nPoint) {
        IntVect ijk;
        for (int iDim = 0; iDim < nDim; iDim++) {
          ijk[iDim] = pointList_II[iPoint][iDim];
        }

        const int iBlock = pointList_II[iPoint][iBlk_];
        const int iL = pointList_II[iPoint][iLev_];

        if (iL != iLev)
          break;

        if (ParallelDescriptor::MyProc() == 0 && iBlock == -1) {
          // Processor-0 output the inactive PIC nodes/cells for structured
          // output.
          for (int iVar = 0; iVar < nVar; ++iVar) {
            var_II(iPoint, iVar) = get_var(sVar_I[iVar], iLev, ijk, mfi, false);
          }
          iPoint++;
        } else if (iBlock == iBlockCount) {
          for (int iVar = 0; iVar < nVar; ++iVar) {
            var_II(iPoint, iVar) = get_var(sVar_I[iVar], iLev, ijk, mfi);
          }
          iPoint++;
        } else {
          break;
        }
      }

      ioCache.clear();
      iBlockCount++;
    }
  }
  ioCache.clear();
}

//==========================================================
Real Pic::get_var(std::string_view var, const int iLev, const IntVect ijk,
                  const MFIter& mfi, bool isValidMFI) {
  Real value = 0;
  // Full-PIC-only diagnostics: their arrays are not allocated for hybrid.
  if (useHybridPIC &&
      (var.substr(0, 5) == "jHatx" || var.substr(0, 5) == "jHaty" ||
       var.substr(0, 5) == "jHatz" || var.substr(0, 3) == "nMM" ||
       var.substr(0, 3) == "u0x" || var.substr(0, 3) == "u0y" ||
       var.substr(0, 3) == "u0z" || var.substr(0, 2) == "qc" ||
       var.substr(0, 5) == "divEc" || var.substr(0, 3) == "phi")) {
    return value;
  }
  // 'divB' / 'divBc' are available in hybrid PIC too, allocated on demand.
  if (useHybridPIC &&
      (var.substr(0, 5) == "dBxdt" || var.substr(0, 5) == "dBydt" ||
       var.substr(0, 5) == "dBzdt")) {
    Abort(ToString(var) +
          " is not supported by the hybrid-PIC solver (dBdt is a "
          "full-PIC-only diagnostic).");
  }
  // Mach number (mMach) is a full-PIC-only diagnostic.
  if (useHybridPIC && var.substr(0, 4) == "mach") {
    Abort(ToString(var) +
          " is not supported by the hybrid-PIC solver (Mach number is a "
          "full-PIC-only diagnostic).");
  }
  //--- Inner body (see #BODY) ---
  // No plasma lives inside the body, so the particle-derived moments are
  // reported as zero there and 'body' reports the mask itself. The electric
  // field is zero inside the body by construction, while the magnetic field is
  // reported as it is: the evolved part B1 keeps its initial value in the
  // frozen cavity and the static intrinsic field B0 (see #DIPOLE /
  // #CRUSTALFIELD) exists inside the body just like outside it.
  bool isInsideBody = false;
  if (use_body()) {
    Real xyz[3] = { 0.0, 0.0, 0.0 };
    for (int d = 0; d < nDim; d++)
      xyz[d] = Geom(iLev).LoEdge(ijk, d);
    isInsideBody = is_inside_body(xyz);
  }

  // Decks spell the plot variables in mixed case ('RhoS0' and 'rhoS0' are
  // both in use), so the body-related names are matched case-insensitively.
  std::string varLower{ var };
  for (char& c : varLower) {
    if (c >= 'A' && c <= 'Z')
      c = c - 'A' + 'a';
  }

  if (varLower == "body")
    return isInsideBody ? 1.0 : 0.0;

  // Staircase masks of the one-cell-thick surface shell, where the field
  // boundary condition acts, and of the frozen interior. Unlike 'body', these
  // are the cell masks, i.e. the index div(B) is stored at; the 'N' variants
  // are the node masks, which are what project_body_B() acts on.
  if (varLower == "bodysurf" || varLower == "bodyint" ||
      varLower == "bodysurfn" || varLower == "bodyintn") {
    const bool useNode = (varLower == "bodysurfn" || varLower == "bodyintn");
    if (!use_body() || !isValidMFI)
      return 0.0;
    const auto& stat = useNode ? node_status(iLev) : cell_status(iLev);
    const auto statusArr = ioCache.array(stat, mfi);
    if (varLower == "bodyint" || varLower == "bodyintn")
      return bit::is_body_interior(statusArr(ijk)) ? 1.0 : 0.0;
    return (bit::is_body(statusArr(ijk)) &&
            !bit::is_body_interior(statusArr(ijk)))
               ? 1.0
               : 0.0;
  }

  if (varLower == "bodynx" || varLower == "bodyny" || varLower == "bodynz") {
    if (!use_body() || !isValidMFI || !has_body_normals(iLev))
      return 0.0;
    const int comp =
        (varLower == "bodynx") ? 0 : (varLower == "bodyny" ? 1 : 2);
    return ioCache.array(node_body_normal(iLev), mfi)(ijk, comp);
  }

  // The particle-derived variables (rhoS0, uxS0, jHatx, nMM, ...) are zero
  // inside the body. is_body_moment_var() matches them in both the PC ('S0')
  // and the OH-PT ('Pop1') spelling.
  if (isInsideBody && is_body_moment_var(varLower))
    return 0.0;

  // True when the frozen intrinsic field is available for this level.
  const bool hasB0 = isValidMFI && use_intrinsic_B() && !nodeB0[iLev].empty();
  const bool hasE0 =
      isValidMFI && has_active_inductive_E0() && !nodeE0[iLev].empty();

  if (isValidMFI || var.substr(0, 1) == "X" || var.substr(0, 1) == "Y" ||
      var.substr(0, 1) == "Z") {
    // If not isValidMFI, then it is not possible to output variables other than
    // 'X', 'Y', 'Z'
    if (var.substr(0, 1) == "X") {
      value = Geom(iLev).LoEdge(ijk, ix_);
    } else if (var.substr(0, 1) == "Y") {
      value = Geom(iLev).LoEdge(ijk, iy_);
    } else if (var.substr(0, 1) == "Z") {
      value = nDim > 2 ? Geom(iLev).LoEdge(ijk, iz_) : 0;
    } else if (var.substr(0, 2) == "dx") {
      value = Geom(iLev).CellSize(ix_);
    } else if (var.substr(0, 2) == "Ex") {
      const auto arr = ioCache.array(nodeE[iLev], mfi);
      value = arr(ijk, ix_);
      if (!useHybridPIC && hasE0)
        value += ioCache.array(nodeE0[iLev], mfi)(ijk, ix_);
    } else if (var.substr(0, 2) == "Ey") {
      const auto arr = ioCache.array(nodeE[iLev], mfi);
      value = arr(ijk, iy_);
      if (!useHybridPIC && hasE0)
        value += ioCache.array(nodeE0[iLev], mfi)(ijk, iy_);
    } else if (var.substr(0, 2) == "Ez") {
      const auto arr = ioCache.array(nodeE[iLev], mfi);
      value = arr(ijk, iz_);
      if (!useHybridPIC && hasE0)
        value += ioCache.array(nodeE0[iLev], mfi)(ijk, iz_);
    } else if (var.substr(0, 2) == "Bx") {
      // The plotted magnetic field is the total field B1 + B0.
      const auto arr = ioCache.array(nodeB[iLev], mfi);
      value = arr(ijk, ix_);
      if (hasB0)
        value += ioCache.array(nodeB0[iLev], mfi)(ijk, ix_);
    } else if (var.substr(0, 2) == "By") {
      const auto arr = ioCache.array(nodeB[iLev], mfi);
      value = arr(ijk, iy_);
      if (hasB0)
        value += ioCache.array(nodeB0[iLev], mfi)(ijk, iy_);
    } else if (var.substr(0, 2) == "Bz") {
      const auto arr = ioCache.array(nodeB[iLev], mfi);
      value = arr(ijk, iz_);
      if (hasB0)
        value += ioCache.array(nodeB0[iLev], mfi)(ijk, iz_);
    } else if (var.substr(0, 3) == "B0x") {
      // The frozen intrinsic field alone, for checking the model.
      value = hasB0 ? ioCache.array(nodeB0[iLev], mfi)(ijk, ix_) : 0.0;
    } else if (var.substr(0, 3) == "B0y") {
      value = hasB0 ? ioCache.array(nodeB0[iLev], mfi)(ijk, iy_) : 0.0;
    } else if (var.substr(0, 3) == "B0z") {
      value = hasB0 ? ioCache.array(nodeB0[iLev], mfi)(ijk, iz_) : 0.0;
    } else if (var.substr(0, 5) == "jHatx") {
      if (iLev < static_cast<int>(jHat.size()) && !jHat[iLev].empty())
        value = ioCache.array(jHat[iLev], mfi)(ijk, ix_);
    } else if (var.substr(0, 5) == "jHaty") {
      if (iLev < static_cast<int>(jHat.size()) && !jHat[iLev].empty())
        value = ioCache.array(jHat[iLev], mfi)(ijk, iy_);
    } else if (var.substr(0, 5) == "jHatz") {
      if (iLev < static_cast<int>(jHat.size()) && !jHat[iLev].empty())
        value = ioCache.array(jHat[iLev], mfi)(ijk, iz_);
    } else if (var.substr(0, 3) == "nMM") {
      if (iLev < static_cast<int>(nodeMM.size()) && !nodeMM[iLev].empty()) {
        int ii = extract_int(var);
        const auto arr = ioCache.array(nodeMM[iLev], mfi);
        value = arr(ijk)[ii];
      }
    } else if (var.substr(0, 5) == "dBxdt") {
      if (iLev < static_cast<int>(dBdt.size()) && !dBdt[iLev].empty())
        value = ioCache.array(dBdt[iLev], mfi)(ijk, ix_);
    } else if (var.substr(0, 5) == "dBydt") {
      if (iLev < static_cast<int>(dBdt.size()) && !dBdt[iLev].empty())
        value = ioCache.array(dBdt[iLev], mfi)(ijk, iy_);
    } else if (var.substr(0, 5) == "dBzdt") {
      if (iLev < static_cast<int>(dBdt.size()) && !dBdt[iLev].empty())
        value = ioCache.array(dBdt[iLev], mfi)(ijk, iz_);
    } else if (var.substr(0, 4) == "rhoS" || var.substr(0, 3) == "uxS" ||
               var.substr(0, 3) == "uyS" || var.substr(0, 3) == "uzS" ||
               var.substr(0, 4) == "pXXS" || var.substr(0, 4) == "pYYS" ||
               var.substr(0, 4) == "pZZS" || var.substr(0, 4) == "pXYS" ||
               var.substr(0, 4) == "pXZS" || var.substr(0, 4) == "pYZS" ||
               var.substr(0, 4) == "ppcS" || var.substr(0, 4) == "numS") {

      const auto& plasma = nodePlasma;
      const int idx = extract_int(var);
      if (plasma.empty() || idx < 0 ||
          idx >= static_cast<int>(plasma.size()) - 1 ||
          iLev >= static_cast<int>(plasma[idx].size()) ||
          plasma[idx][iLev].empty()) {
        value = 0;
      } else {
        int iVar = iRho_;

        if (var.substr(0, 4) == "rhoS")
          iVar = iRho_;
        if (var.substr(0, 3) == "uxS")
          iVar = iUx_;
        if (var.substr(0, 3) == "uyS")
          iVar = iUy_;
        if (var.substr(0, 3) == "uzS")
          iVar = iUz_;
        if (var.substr(0, 4) == "pXXS")
          iVar = iPxx_;
        if (var.substr(0, 4) == "pYYS")
          iVar = iPyy_;
        if (var.substr(0, 4) == "pZZS")
          iVar = iPzz_;
        if (var.substr(0, 4) == "pXYS")
          iVar = iPxy_;
        if (var.substr(0, 4) == "pXZS")
          iVar = iPxz_;
        if (var.substr(0, 4) == "pYZS")
          iVar = iPyz_;
        if (var.substr(0, 4) == "ppcS" || var.substr(0, 4) == "numS")
          iVar = iNum_;

        const auto arr = ioCache.array(plasma[idx][iLev], mfi);
        value = arr(ijk, iVar);

        if (var.substr(0, 1) == "u") {
          Real rho = arr(ijk, iRho_);
          if (rho != 0)
            value /= rho;
        }
      }
    } else if (var.substr(0, 2) == "jx" || var.substr(0, 2) == "jy" ||
               var.substr(0, 2) == "jz") {
      // nodeJ is a hybrid-only diagnostic.
      if (useHybridPIC && iLev < static_cast<int>(nodeJ.size()) &&
          !nodeJ[iLev].empty()) {
        const int iDir = (var.substr(0, 2) == "jx")   ? ix_
                         : (var.substr(0, 2) == "jy") ? iy_
                                                      : iz_;
        const auto arr = ioCache.array(nodeJ[iLev], mfi);
        value = arr(ijk, iDir) * (1.0 / fourPI);
      }
    } else if (var.substr(0, 4) == "mach") {
      if (iLev < static_cast<int>(mMach.size()) && !mMach[iLev].empty())
        value = ioCache.array(mMach[iLev], mfi)(ijk);
    } else if (var.substr(0, 2) == "pS") {
      const auto& plasma = nodePlasma;
      const int idx = extract_int(var);
      if (!plasma.empty() && idx >= 0 &&
          idx < static_cast<int>(plasma.size()) &&
          iLev < static_cast<int>(plasma[idx].size()) &&
          !plasma[idx][iLev].empty()) {
        const auto arr = ioCache.array(plasma[idx][iLev], mfi);
        value = (arr(ijk, iPxx_) + arr(ijk, iPyy_) + arr(ijk, iPzz_)) / 3.0;
      }
    } else if (var == "rho" || var == "rhoTot" || var == "ux" ||
               var == "uxTot" || var == "uy" || var == "uyTot" || var == "uz" ||
               var == "uzTot" || var == "p" || var == "pTot" || var == "pXX" ||
               var == "pXXTot" || var == "pYY" || var == "pYYTot" ||
               var == "pZZ" || var == "pZZTot" || var == "pXY" ||
               var == "pXYTot" || var == "pXZ" || var == "pXZTot" ||
               var == "pYZ" || var == "pYZTot" || var == "ppc" ||
               var == "num" || var == "ppcTot" || var == "numTot") {
      if (!nodePlasma.empty() &&
          nSpecies < static_cast<int>(nodePlasma.size()) &&
          iLev < static_cast<int>(nodePlasma[nSpecies].size()) &&
          !nodePlasma[nSpecies][iLev].empty()) {
        const auto arr = ioCache.array(nodePlasma[nSpecies][iLev], mfi);
        if (var == "rho" || var == "rhoTot") {
          value = arr(ijk, iRho_);
        } else if (var == "ux" || var == "uxTot") {
          Real rho = arr(ijk, iRho_);
          value = (rho != 0.0) ? (arr(ijk, iUx_) / rho) : 0.0;
        } else if (var == "uy" || var == "uyTot") {
          Real rho = arr(ijk, iRho_);
          value = (rho != 0.0) ? (arr(ijk, iUy_) / rho) : 0.0;
        } else if (var == "uz" || var == "uzTot") {
          Real rho = arr(ijk, iRho_);
          value = (rho != 0.0) ? (arr(ijk, iUz_) / rho) : 0.0;
        } else if (var == "p" || var == "pTot") {
          value = (arr(ijk, iPxx_) + arr(ijk, iPyy_) + arr(ijk, iPzz_)) / 3.0;
        } else if (var == "pXX" || var == "pXXTot") {
          value = arr(ijk, iPxx_);
        } else if (var == "pYY" || var == "pYYTot") {
          value = arr(ijk, iPyy_);
        } else if (var == "pZZ" || var == "pZZTot") {
          value = arr(ijk, iPzz_);
        } else if (var == "pXY" || var == "pXYTot") {
          value = arr(ijk, iPxy_);
        } else if (var == "pXZ" || var == "pXZTot") {
          value = arr(ijk, iPxz_);
        } else if (var == "pYZ" || var == "pYZTot") {
          value = arr(ijk, iPyz_);
        } else {
          value = arr(ijk, iNum_);
        }
      }
    } else if (var.substr(0, 5) == "PePar" || var.substr(0, 6) == "PePerp") {
      const bool wantPar = (var.substr(0, 5) == "PePar");
      if (useAnisoPe && iLev < static_cast<int>(centerPeState.size()) &&
          !centerPeState[iLev].empty()) {
        const auto arr = ioCache.array(centerPeState[iLev], mfi);
        const Real pe = amrex::max(arr(ijk, 0), peMin);
        const Real pPar = amrex::max(arr(ijk, 1), peMin);
        value = wantPar ? pPar : amrex::max(0.5 * (3.0 * pe - pPar), peMin);
      } else if (useLe2009Pe) {
        Real pe = 0.0, pePar = 0.0, pePerp = 0.0;
        eval_le2009_cell_pressures(iLev, mfi, ijk, pe, pePar, pePerp, nullptr,
                                   &ioCache);
        value = wantPar ? pePar : pePerp;
      } else {
        const Vector<MultiFab>& peVec =
            useElectronPressureEq ? centerPeState : centerPe;
        if (iLev < static_cast<int>(peVec.size()) && !peVec[iLev].empty()) {
          value = ioCache.array(peVec[iLev], mfi)(ijk, 0);
        }
      }
    } else if (var.substr(0, 5) == "TePar" || var.substr(0, 6) == "TePerp") {
      const bool wantPar = (var.substr(0, 5) == "TePar");
      if (use_body() && isValidMFI &&
          iLev < static_cast<int>(cell_status().size()) &&
          !cell_status(iLev).empty() &&
          bit::is_body(ioCache.array(cell_status(iLev), mfi)(ijk))) {
        value = 0.0;
      } else if (useElectronPressureEq &&
                 iLev < static_cast<int>(centerPeState.size()) &&
                 !centerPeState[iLev].empty() &&
                 iLev < static_cast<int>(centerPeRho.size()) &&
                 !centerPeRho[iLev].empty()) {
        const auto peArr = ioCache.array(centerPeState[iLev], mfi);
        const Real pe = amrex::max(peArr(ijk, 0), peMin);
        const Real pComp =
            useAnisoPe
                ? (wantPar
                       ? amrex::max(peArr(ijk, 1), peMin)
                       : amrex::max(0.5 * (3.0 * pe -
                                           amrex::max(peArr(ijk, 1), peMin)),
                                    peMin))
                : pe;
        const Real ne =
            amrex::max(ioCache.array(centerPeRho[iLev], mfi)(ijk), rhoMinOhm);
        value = pComp / ne;
      } else if (useLe2009Pe) {
        Real pe = 0.0, pePar = 0.0, pePerp = 0.0, ne = 0.0;
        eval_le2009_cell_pressures(iLev, mfi, ijk, pe, pePar, pePerp, &ne,
                                   &ioCache);
        const Real pComp = wantPar ? pePar : pePerp;
        value = pComp / amrex::max(ne, rhoMinOhm);
      } else {
        value = 0.0;
      }
    } else if (var.substr(0, 2) == "Pe") {
      // Electron pressure actually used by the Ohm's law: the evolved state
      // when #ELECTRONPRESSURE is on, the closure otherwise.
      if (useLe2009Pe) {
        Real pe = 0.0, pePar = 0.0, pePerp = 0.0;
        eval_le2009_cell_pressures(iLev, mfi, ijk, pe, pePar, pePerp, nullptr,
                                   &ioCache);
        value = pe;
      } else {
        const Vector<MultiFab>& peVec =
            useElectronPressureEq ? centerPeState : centerPe;
        if (iLev < static_cast<int>(peVec.size()) && !peVec[iLev].empty()) {
          const auto arr = ioCache.array(peVec[iLev], mfi);
          value = arr(ijk, 0);
        }
      }
    } else if (var.substr(0, 2) == "Te") {
      // Electron temperature in code units; only meaningful when the electron
      // pressure equation or Le (2009) closure is active.
      if (use_body() && isValidMFI &&
          iLev < static_cast<int>(cell_status().size()) &&
          !cell_status(iLev).empty() &&
          bit::is_body(ioCache.array(cell_status(iLev), mfi)(ijk))) {
        value = 0.0;
      } else if (useElectronPressureEq &&
                 iLev < static_cast<int>(centerPeState.size()) &&
                 !centerPeState[iLev].empty() &&
                 iLev < static_cast<int>(centerPeRho.size()) &&
                 !centerPeRho[iLev].empty()) {
        const Real pe =
            amrex::max(ioCache.array(centerPeState[iLev], mfi)(ijk, 0), peMin);
        const Real ne =
            amrex::max(ioCache.array(centerPeRho[iLev], mfi)(ijk), rhoMinOhm);
        value = pe / ne;
      } else if (useLe2009Pe) {
        Real pe = 0.0, pePar = 0.0, pePerp = 0.0, ne = 0.0;
        eval_le2009_cell_pressures(iLev, mfi, ijk, pe, pePar, pePerp, &ne,
                                   &ioCache);
        value = pe / amrex::max(ne, rhoMinOhm);
      } else {
        value = 0.0;
      }
    } else if (var.substr(0, 3) == "E0x") {
      value = 0.0;
      if (!useHybridPIC && iLev < static_cast<int>(eBg.size()) &&
          !eBg[iLev].empty())
        value += ioCache.array(eBg[iLev], mfi)(ijk, ix_);
      if (hasE0)
        value += ioCache.array(nodeE0[iLev], mfi)(ijk, ix_);
    } else if (var.substr(0, 3) == "E0y") {
      value = 0.0;
      if (!useHybridPIC && iLev < static_cast<int>(eBg.size()) &&
          !eBg[iLev].empty())
        value += ioCache.array(eBg[iLev], mfi)(ijk, iy_);
      if (hasE0)
        value += ioCache.array(nodeE0[iLev], mfi)(ijk, iy_);
    } else if (var.substr(0, 3) == "E0z") {
      value = 0.0;
      if (!useHybridPIC && iLev < static_cast<int>(eBg.size()) &&
          !eBg[iLev].empty())
        value += ioCache.array(eBg[iLev], mfi)(ijk, iz_);
      if (hasE0)
        value += ioCache.array(nodeE0[iLev], mfi)(ijk, iz_);
    } else if (var.substr(0, 5) == "Eindx") {
      value = hasE0 ? ioCache.array(nodeE0[iLev], mfi)(ijk, ix_) : 0.0;
    } else if (var.substr(0, 5) == "Eindy") {
      value = hasE0 ? ioCache.array(nodeE0[iLev], mfi)(ijk, iy_) : 0.0;
    } else if (var.substr(0, 5) == "Eindz") {
      value = hasE0 ? ioCache.array(nodeE0[iLev], mfi)(ijk, iz_) : 0.0;
    } else if (var.substr(0, 3) == "u0x") {
      if (iLev < static_cast<int>(uBg.size()) && !uBg[iLev].empty())
        value = ioCache.array(uBg[iLev], mfi)(ijk, ix_);
    } else if (var.substr(0, 3) == "u0y") {
      if (iLev < static_cast<int>(uBg.size()) && !uBg[iLev].empty())
        value = ioCache.array(uBg[iLev], mfi)(ijk, iy_);
    } else if (var.substr(0, 3) == "u0z") {
      if (iLev < static_cast<int>(uBg.size()) && !uBg[iLev].empty())
        value = ioCache.array(uBg[iLev], mfi)(ijk, iz_);
    } else if (var.substr(0, 2) == "qc") {
      if (iLev < static_cast<int>(centerNetChargeN.size()) &&
          !centerNetChargeN[iLev].empty())
        value = ioCache.array(centerNetChargeN[iLev], mfi)(ijk);
    } else if (var.substr(0, 5) == "divEc") {
      if (iLev < static_cast<int>(centerDivE.size()) &&
          !centerDivE[iLev].empty())
        value = ioCache.array(centerDivE[iLev], mfi)(ijk);
    } else if (var.substr(0, 5) == "divBc") {
      // Diagnostic: reads zero when it was never requested.
      if (iLev < centerDivB.size() && !centerDivB[iLev].empty()) {
        const auto arr = ioCache.array(centerDivB[iLev], mfi);
        value = arr(ijk);
      }
    } else if (var.substr(0, 4) == "divB") {
      // Allocated on demand in hybrid PIC: report zero when not requested.
      if (iLev < divB.size() && !divB[iLev].empty()) {
        const auto arr = ioCache.array(divB[iLev], mfi);
        value = arr(ijk);
      }
    } else if (var.substr(0, 3) == "phi") {
      if (iLev < static_cast<int>(centerPhi.size()) && !centerPhi[iLev].empty())
        value = ioCache.array(centerPhi[iLev], mfi)(ijk);
    } else if (var.substr(0, 4) == "rank") {
      value = ParallelDescriptor::MyProc();
    } else if (var.substr(0, 5) == "block") {
      value = mfi.index();
    } else if (var.substr(0, 9) == "neuregion") {
      if (stateOH) {
        value = stateOH->get_neu_source_region(mfi, ijk, iLev);
      } else {
        value = -1;
      }
    } else {
      value = 0;
    }
  }

  return value;
}

//==========================================================
void Pic::save_restart_data() {
  if (is_grid_empty())
    return;

  const std::string restartDir = fi->get_restart_out_dir();
  const std::string prefix = restartDir + gridName;

  write_restart_mf(nodeE, prefix + "_nodeE");
  write_restart_mf(nodeB, prefix + "_nodeB");
  write_restart_mf(centerB, prefix + "_centerB");
  if (useHyperbolicCleaning) {
    write_restart_mf(hypPhi, prefix + "_hypPhi");
  }
  if (useElectronPressureEq) {
    write_restart_mf(centerPeState, prefix + "_centerPeState");
  }
  if (usePIC && useHybridPIC && !nodeHybridMomentsPrev.empty() &&
      !nodeHybridMomentsPrev[0].empty()) {
    write_restart_mf(nodeHybridMomentsPrev, prefix + "_nodeHybridMomentsPrev");
  }
  if (grid.use_body() && grid.bodyParticleBC == ParticleBC::ambipolar) {
    write_restart_mf(grid.bodyNetCharge, prefix + "_bodyNetCharge");
  }
#ifdef _MI_COUPLING_
  if (is_body_ionosphere() && ionosphere_ && ionosphere_->is_initialized()) {
    if (ParallelDescriptor::IOProcessor()) {
      std::ofstream ionoFile(prefix + "_ionosphere.bin", std::ios::binary);
      const auto& pot = ionosphere_->get_potential();
      const int nTh = ionosphere_->n_theta();
      const int nPh = ionosphere_->n_phi();
      ionoFile.write(reinterpret_cast<const char*>(&nTh), sizeof(int));
      ionoFile.write(reinterpret_cast<const char*>(&nPh), sizeof(int));
      ionoFile.write(reinterpret_cast<const char*>(pot.data()),
                     pot.size() * sizeof(Real));
    }
  }
#endif

  save_restart_region(prefix);
  if (usePIC && !parts.empty()) {
    constexpr int kNum = PicParticles::kNumRestartTallies;
    Vector<Real> tallyBuf(static_cast<size_t>(nSpecies) * kNum, 0.0);
    for (int i = 0; i < nSpecies && i < static_cast<int>(parts.size()); ++i) {
      parts[i]->get_restart_tallies(&tallyBuf[static_cast<size_t>(i) * kNum]);
    }
    ParallelDescriptor::ReduceRealSum(tallyBuf.data(), tallyBuf.size(),
                                      ParallelDescriptor::IOProcessorNumber());
    const std::string tallyPath = prefix + "_tallies.dat";
    int writeOk = 1;
    if (ParallelDescriptor::IOProcessor()) {
      std::ofstream tf(tallyPath);
      if (!tf.is_open()) {
        writeOk = 0;
      } else {
        tf << "FLEKS_TALLIES_V1 " << nSpecies << " " << kNum << "\n";
        tf << std::setprecision(17) << std::scientific;
        for (int i = 0; i < nSpecies; ++i) {
          for (int j = 0; j < kNum; ++j) {
            if (j > 0)
              tf << " ";
            tf << tallyBuf[static_cast<size_t>(i) * kNum + j];
          }
          tf << "\n";
        }
        tf.flush();
        const bool okBeforeClose = tf.good();
        tf.close();
        writeOk = (okBeforeClose && !tf.fail()) ? 1 : 0;
      }
    }
    ParallelDescriptor::Bcast(&writeOk, 1,
                              ParallelDescriptor::IOProcessorNumber());
    if (writeOk == 0) {
      Abort("Pic::save_restart_data: failed to write restart tally file '" +
            tallyPath + "'.");
    }
  }

  for (int iPart = 0; iPart < parts.size(); iPart++) {
    const int iFluid = fluid_index(iPart);
    if (iFluid >= 0) {
      write_restart_mf(momentFluid->get_state(iFluid),
                       prefix + "_fluid" + std::to_string(iPart));
      if (has_pic_region())
        write_restart_mf(momentFluid->exchange_memory(iFluid),
                         prefix + "_exchange" + std::to_string(iPart));
    }
    if (!has_particles(iPart))
      continue;
    parts[iPart]->label_particles_outside_active_region();
    parts[iPart]->redistribute_particles();
    parts[iPart]->Checkpoint(restartDir,
                             gridName + "_particles" + std::to_string(iPart));
  }
  inject_particles_for_boundary_cells();
}

//==========================================================
void Pic::save_restart_header(std::ofstream& headerFile) {
  std::string command_suffix = "_" + gridName + "\n";

  if (ParallelDescriptor::IOProcessor()) {
    headerFile << "#ELECTRON" + command_suffix;
    headerFile << qomEl << "\t\telectronChargePerMass\n";
    headerFile << "\n";

    headerFile << "#PARTICLES" + command_suffix;
    for (int i = 0; i < nDim; ++i) {
      headerFile << pInfo.nPartPerCell[i] << "\t\t\tnParticle\n";
    }
    headerFile << "\n";

    headerFile << "#SUPID" + command_suffix;
    headerFile << nSpecies << "\t\t\tnSpecies\n";
    for (int i = 0; i < nSpecies; ++i) {
      headerFile << (i < static_cast<int>(parts.size()) ? parts[i]->sup_id()
                                                        : 1)
                 << "\t\t\tsupID\n";
    }
    headerFile << "\n";

    if (hasUsedFluid_) {
      headerFile << "#SAVEDFLUID" + command_suffix;
      headerFile << nSpecies << "\t\t\tnSpecies\n";
      for (int i = 0; i < nSpecies; ++i)
        headerFile << n_fluid_moment(i) << "\t\t\tnMoment\n";
      headerFile << (has_pic_region() ? "T" : "F") << "\t\t\thasPicRegion\n";
      headerFile << "\n";
    }
  }
}

//==========================================================
void Pic::read_restart() {
  Print() << "Pic::read_restart() start....." << std::endl;
  check_restart_species();

  const std::string restartDir = component + "/restartIN/";
  const std::string prefix = restartDir + gridName;

  read_restart_mf(nodeE, prefix + "_nodeE");
  read_restart_mf(nodeB, prefix + "_nodeB");
  read_restart_mf(centerB, prefix + "_centerB");
  if (useHyperbolicCleaning) {
    for (int iLev = 0; iLev < n_lev(); ++iLev) {
      ensure_hypPhi(iLev);
    }
    if (read_restart_mf(hypPhi, prefix + "_hypPhi", true, true)) {
      for (int iLev = 0; iLev < n_lev(); ++iLev) {
        apply_BC(cell_status(iLev), hypPhi[iLev], 0, hypPhi[iLev].nComp(),
                 nullptr, iLev, nullptr, iLev > 0);
      }
    } else {
      for (int iLev = 0; iLev < n_lev(); ++iLev) {
        hypPhi[iLev].setVal(0.0);
      }
    }
  }

  // The evolved electron pressure is only present in restarts written by a run
  // that had #ELECTRONPRESSURE on. Older files start without it and the field
  // is then seeded from the polytropic closure on the first step.
  if (useElectronPressureEq) {
    bool foundPe = false;
    const std::string peBase = prefix + "_centerPeState";
    const std::string peFile0 = restart_file_name(peBase, 0, &foundPe);
    int fileNComp = 0;
    if (foundPe) {
      if (ParallelDescriptor::IOProcessor()) {
        std::ifstream ifs(peFile0 + "_H");
        if (ifs.is_open()) {
          VisMF::Header hdr;
          ifs >> hdr;
          fileNComp = hdr.m_ncomp;
        }
      }
      ParallelDescriptor::Bcast(&fileNComp, 1,
                                ParallelDescriptor::IOProcessorNumber());
    }

    if (foundPe && useAnisoPe && fileNComp == 1) {
      Vector<MultiFab> tmpPe(n_lev());
      for (int iLev = 0; iLev < n_lev(); ++iLev) {
        tmpPe[iLev].define(centerPeState[iLev].boxArray(),
                           centerPeState[iLev].DistributionMap(), 1,
                           centerPeState[iLev].nGrow());
      }
      if (read_restart_mf(tmpPe, peBase, false, true)) {
        for (int iLev = 0; iLev < n_lev(); ++iLev) {
          MultiFab::Copy(centerPeState[iLev], tmpPe[iLev], 0, 0, 1, 0);
          MultiFab::Copy(centerPeState[iLev], tmpPe[iLev], 0, 1, 1, 0);
          if (!(usePIC && useHybridPIC)) {
            centerPeRho[iLev].setVal(0.0);
            apply_centerPe_BC(iLev);
          }
        }
        peStateInitialized_ = true;
        if (!(usePIC && useHybridPIC)) {
          update_max_evolved_Te();
        }
        Print() << "  restart: seeded anisotropic PePar = Pe from 1-comp "
                << "checkpoint.\n";
      } else {
        peStateInitialized_ = false;
      }
    } else if (read_restart_mf(centerPeState, peBase, false, true)) {
      if (!(usePIC && useHybridPIC)) {
        for (int iLev = 0; iLev < n_lev(); ++iLev) {
          centerPeRho[iLev].setVal(0.0);
          apply_centerPe_BC(iLev);
        }
      }
      peStateInitialized_ = true;
      if (!(usePIC && useHybridPIC)) {
        update_max_evolved_Te();
      }
    } else {
      Print() << "  restart: no electron pressure file found; Pe will be "
              << "seeded from the polytropic closure on the first step.\n";
      peStateInitialized_ = false;
    }
  }

  for (int iPart = 0; iPart < parts.size(); iPart++) {
    const int iFluid = fluid_index(iPart);
    if (iFluid >= 0) {
      read_restart_mf(momentFluid->get_state(iFluid),
                      prefix + "_fluid" + std::to_string(iPart));
      if (has_pic_region())
        read_restart_mf(momentFluid->exchange_memory(iFluid),
                        prefix + "_exchange" + std::to_string(iPart));
    }
    if (has_particles(iPart)) {
      parts[iPart]->Restart(restartDir,
                            gridName + "_particles" + std::to_string(iPart));
    }
  }
  if (momentFluid)
    momentFluid->check_region();
  particlesInitialized = true;

  if (usePIC &&
      (pInfo.doPreSplitting || (pInfo.isPPVconstant && !is_fake_2d()))) {
    SetTargetPPC(2);
    isTargetPPCDefined = true;
    for (int i = 0; i < nSpecies; i++) {
      parts[i]->set_is_target_ppc_defined(isTargetPPCDefined);
    }
  }

  inject_particles_for_boundary_cells();

  if (usePIC && !parts.empty()) {
    constexpr int kNum = PicParticles::kNumRestartTallies;
    Vector<Real> tallyBuf(static_cast<size_t>(nSpecies) * kNum, 0.0);
    const std::string tallyPath = prefix + "_tallies.dat";
    int status = 0; // 0 = absent (legacy checkpoint), 1 = valid, -1 = invalid
    if (ParallelDescriptor::IOProcessor()) {
      std::error_code ec;
      const bool exists = std::filesystem::exists(tallyPath, ec);
      if (ec) {
        status = -1;
        Print() << "Pic::read_restart: cannot stat restart tally file '"
                << tallyPath << "': " << ec.message() << "\n";
      } else if (!exists) {
        status = 0;
        Print() << "  restart: no tally file '" << tallyPath
                << "' found; continuing with fresh diagnostic tallies.\n";
      } else {
        std::ifstream tf(tallyPath);
        if (!tf.is_open()) {
          status = -1;
          Print() << "Pic::read_restart: cannot open restart tally file '"
                  << tallyPath << "'.\n";
        } else {
          std::string tag;
          int fSpec = 0, fNum = 0;
          bool ok = (tf >> tag >> fSpec >> fNum) && tag == "FLEKS_TALLIES_V1" &&
                    fSpec == nSpecies && fNum == kNum;
          if (!ok) {
            Print() << "Pic::read_restart: invalid header in restart tally "
                    << "file '" << tallyPath << "'.\n";
          } else {
            for (Long idx = 0; idx < tallyBuf.size(); ++idx) {
              if (!(tf >> tallyBuf[idx]) || !std::isfinite(tallyBuf[idx])) {
                ok = false;
                Print() << "Pic::read_restart: truncated or non-finite value "
                        << "in restart tally file '" << tallyPath << "'.\n";
                break;
              }
            }
          }
          if (ok) {
            std::string extra;
            if (tf >> extra) {
              ok = false;
              Print() << "Pic::read_restart: unexpected trailing token '"
                      << extra << "' in restart tally file '" << tallyPath
                      << "'.\n";
            }
          }
          status = ok ? 1 : -1;
        }
      }
    }
    ParallelDescriptor::Bcast(&status, 1,
                              ParallelDescriptor::IOProcessorNumber());
    if (status == -1) {
      Abort("Pic::read_restart: invalid or unreadable restart tally file '" +
            tallyPath + "'.");
    }
    if (status == 1) {
      for (int i = 0; i < nSpecies && i < static_cast<int>(parts.size()); ++i) {
        parts[i]->set_restart_tallies(
            ParallelDescriptor::IOProcessor()
                ? &tallyBuf[static_cast<size_t>(i) * kNum]
                : nullptr);
      }
    }
  }

  if (grid.use_body() && grid.bodyParticleBC == ParticleBC::ambipolar) {
    read_restart_mf(grid.bodyNetCharge, prefix + "_bodyNetCharge", true, true);
  }

  if (usePIC) {
    sum_moments();
    // div(E)-correction fields are full-PIC only.
    if (!useHybridPIC) {
      if (!has_particle_species()) {
        // sum_moments() has calculated the charge.
      } else if (finestLevel() == 0) {
        sum_to_center(false);
        // The first call only counts half of the charge of the particles.
        if (momentFluid)
          sum_to_center(false);
      } else if (use_divE_correction() && useSingleSolveDivE) {
        sum_to_center_single_solve(false);
      } else if (use_divE_correction()) {
        for (int iLev = 0; iLev <= finestLevel(); ++iLev) {
          sum_to_center_amr(false, iLev);
        }
      }
    } else {
      smooth_moments();
      if (useElectronPressureEq && peStateInitialized_) {
        for (int iLev = 0; iLev < n_lev(); ++iLev) {
          update_electron_density_from_hybrid(iLev);
          apply_centerPe_BC(iLev);
        }
        update_max_evolved_Te();
      }
      // Checkpointed velocities are already staggered at t^n - dt_prev/2, so a
      // restarted run continues without taking another half-step seed.
      isFirstHybridStep = false;
      dtPrevHybrid = tc ? tc->get_dt() : 0.0;
      if (!read_restart_mf(nodeHybridMomentsPrev,
                           prefix + "_nodeHybridMomentsPrev", true, true)) {
        seed_first_hybrid_step();
      }
    }
  }

  // The default of doNeedFillNewCell is true. The PIC cells have been filled in
  // here, so turn it of
  doNeedFillNewCell = false;

  fill_intrinsic_B();
#ifdef _MI_COUPLING_
  if (is_body_ionosphere() && ionosphere_ && ionosphere_->is_initialized()) {
    const int nTh = ionosphere_->n_theta();
    const int nPh = ionosphere_->n_phi();
    std::vector<Real> pot(static_cast<size_t>(nTh) * nPh, 0.0);
    int loaded = 0;
    if (ParallelDescriptor::IOProcessor()) {
      std::ifstream ionoFile(prefix + "_ionosphere.bin", std::ios::binary);
      if (ionoFile.is_open()) {
        int rTh = 0, rPh = 0;
        ionoFile.read(reinterpret_cast<char*>(&rTh), sizeof(int));
        ionoFile.read(reinterpret_cast<char*>(&rPh), sizeof(int));
        if (rTh == nTh && rPh == nPh) {
          ionoFile.read(reinterpret_cast<char*>(pot.data()),
                        pot.size() * sizeof(Real));
          if (ionoFile.good())
            loaded = 1;
        }
      }
    }
    ParallelDescriptor::Bcast(&loaded, 1,
                              ParallelDescriptor::IOProcessorNumber());
    if (loaded) {
      ParallelDescriptor::Bcast(pot.data(), pot.size(),
                                ParallelDescriptor::IOProcessorNumber());
      ionosphere_->set_potential(pot);
    }
  }
#endif

  if (doSelectParticle) {
    Vector<std::array<int, 3> > selectParticleInput =
        read_select_particle_input();
    for (int iPart = 0; iPart < parts.size(); iPart++) {
      parts[iPart]->select_particle(selectParticleInput);
    }
  }
}

//==========================================================
Vector<std::array<int, 3> > Pic::read_select_particle_input() {

  Print() << "Pic::read_select_particel_input() started..... "
          << selectParticleInputFile << "\n";

  VisMF::IO_Buffer ioBuffer(VisMF::GetIOBufferSize());

  Vector<char> fileCharPtr;
  ParallelDescriptor::ReadAndBcastFile(selectParticleInputFile, fileCharPtr);
  std::string fileCharPtrString(fileCharPtr.dataPtr());
  std::istringstream is(fileCharPtrString, std::istringstream::in);

  int numParticles;

  is >> numParticles;

  Vector<std::array<int, 3> > selectParticleInput;

  int currentCpu, currentSupid, currentId;
  for (int ip = 0; ip < numParticles; ip++) {
    is >> currentCpu >> currentSupid >> currentId;
    std::array<int, 3> currentParticleIds{ { currentCpu, currentSupid,
                                             currentId } };
    selectParticleInput.push_back(currentParticleIds);
  }

  Print() << std::endl;

  Print() << "Pic::read_select_particel_input() finished..... " << numParticles
          << " particles to trace." << std::endl;

  return selectParticleInput;
}

//==========================================================
// Compare the mass and the macroparticle count of each species with their
// values at the first log line. They are sums over all MPI processes; call
// on the IO processor. A change means that particles are lost or created by
// mistake, as when a refined level deleted the particles leaving it through
// a periodic face: the run stops.
void Pic::check_particle_conservation(const Real* mass, const Real* count) {
  // Not in a single precision build (amrex::Real is float): the sums are
  // not accurate enough there, and the counts are not exact as reals.
  if (sizeof(Real) < sizeof(double) || !is_particle_system_closed())
    return;
  if (logMass0_.empty()) {
    logMass0_.assign(mass, mass + nSpecies);
    logCount0_.assign(count, count + nSpecies);
    return;
  }
  // Round-off of the sums: the particles change processes and order.
  const Real massTolerance = 1e-10;
  for (int i = 0; i < nSpecies; ++i) {
    if (logCount0_[i] < 0)
      logCount0_[i] = count[i];
    std::stringstream ss;
    if (logMass0_[i] > 0 &&
        std::abs(mass[i] / logMass0_[i] - 1) > massTolerance) {
      ss << "the mass of species " << i << " changed by the factor "
         << std::setprecision(15) << mass[i] / logMass0_[i]
         << " although nothing creates or removes particles.";
    } else if (!doReSampling && !has_pic_region() &&
               count[i] != logCount0_[i]) {
      // The counts are integers and their sums are exact. Splitting and
      // merging change the count, not the mass. So does the exchange of
      // particles with the fluids around a PIC region.
      ss << "the number of macroparticles of species " << i << " changed from "
         << static_cast<Long>(logCount0_[i]) << " to "
         << static_cast<Long>(count[i]) << " without resampling.";
    } else {
      continue;
    }
    Abort(printPrefix + " particle conservation violated by step " +
          std::to_string(tc->get_cycle()) + ": " + ss.str() +
          " This is a bug in FLEKS.");
  }
}

//==========================================================
void Pic::write_log(bool doForce, bool doCreateFile) {
#ifdef _PC_COMPONENT_
  if (is_grid_empty() || !usePIC)
    return;

  const int wCol = 24;
  const int wStep = 10;
  // The mass of each species and the number of macroparticles are always
  // written: they must stay constant when nothing creates or removes
  // particles, which shows a particle loss directly. The diagnostics below
  // exist in standalone runs only, and only for the commands they diagnose.
  const bool standaloneLog = isStandalone;
  const bool logFaces = standaloneLog && log_face_budget();
  const bool logBodyQ = standaloneLog && use_body();

  if (doCreateFile && ParallelDescriptor::IOProcessor()) {
    if (picLogStream.is_open()) {
      picLogStream.close();
    }
    std::stringstream ss;
    ss << component << "/plots/log_pic_n" << std::setfill('0') << std::setw(8)
       << tc->get_cycle() << ".log";
    logFile = ss.str();
    picLogStream.open(logFile.c_str());
    picLogStream << std::left << std::setw(wCol) << "time" << "\t"
                 << std::setw(wStep) << "nStep" << "\t" << std::setw(wCol)
                 << "Etot" << "\t" << std::setw(wCol) << "Ee" << "\t"
                 << std::setw(wCol) << "Eb" << "\t" << std::setw(wCol)
                 << "Epart";
    for (int i = 0; i < nSpecies; ++i) {
      std::string sName = "Epart" + std::to_string(i);
      picLogStream << "\t" << std::setw(wCol) << sName;
    }
    // Cumulative tallies of the particles absorbed by the inner body
    // (#BODY). Appended at the end so that the existing columns keep their
    // positions.
    if (use_body()) {
      picLogStream << "\t" << std::setw(wCol) << "nBodyAbsorb" << "\t"
                   << std::setw(wCol) << "qBodyAbsorb" << "\t"
                   << std::setw(wCol) << "mBodyAbsorb";
    }
    if (ionoEmission.use || bodyReservoir.use) {
      picLogStream << "\t" << std::setw(wCol) << "nBodyInject" << "\t"
                   << std::setw(wCol) << "mBodyInject";
    }
    // Total mass of the particles of each species (code units): a check of
    // mass conservation, or of the source and loss terms against their
    // analytic rates.
    for (int i = 0; i < nSpecies; ++i) {
      std::string sName = "Mpart" + std::to_string(i);
      picLogStream << "\t" << std::setw(wCol) << sName;
    }
    if (logFaces) {
      const char* fName[6] = { "xm", "xp", "ym", "yp", "zm", "zp" };
      for (int i = 0; i < nSpecies; ++i)
        for (int f = 0; f < 2 * nDim; ++f)
          picLogStream << "\t" << std::setw(wCol)
                       << std::string("mIn_") + fName[f] + "_S" +
                              std::to_string(i)
                       << "\t" << std::setw(wCol)
                       << std::string("mOut_") + fName[f] + "_S" +
                              std::to_string(i);
    }
    // Number of macroparticles of all species and levels (memory,
    // resampling). It is exactly constant without resampling, sources and
    // open boundaries.
    picLogStream << "\t" << std::setw(wCol) << "nParticles";
    for (int i = 0; i < nSpecies; ++i)
      picLogStream << "\t" << std::setw(wCol) << "nPart" + std::to_string(i);
    // Cumulative signed charge absorbed by the body, per species.
    if (logBodyQ)
      for (int i = 0; i < nSpecies; ++i)
        picLogStream << "\t" << std::setw(wCol) << "qBodyS" + std::to_string(i);
    picLogStream << std::endl;
  }

  if (tc->picLog.is_time_to(doForce)) {
    if (plasmaEnergy.empty()) {
      plasmaEnergy.resize(nSpecies + 1, 0.0);
      iTot = nSpecies;
    }

    // All quantities of the log are sums over the MPI processes. The local
    // sums are collected in the order of the columns and reduced together.
    Vector<Real> sums;
    sums.push_back(calc_E_field_energy());
    sums.push_back(calc_B_field_energy());
    sums.push_back(plasmaEnergy[iTot]);
    for (int i = 0; i < nSpecies; ++i)
      sums.push_back(plasmaEnergy[i]);
    // Cumulative number / charge / mass of the particles absorbed by the
    // inner body (#BODY), summed over all species.
    if (use_body()) {
      Real nAbsorb = 0, qAbsorb = 0, mAbsorb = 0;
      for (auto& part : parts) {
        nAbsorb += part->get_body_absorb_count();
        qAbsorb += part->get_body_absorb_charge();
        mAbsorb += part->get_body_absorb_mass();
      }
      sums.insert(sums.end(), { nAbsorb, qAbsorb, mAbsorb });
    }
    // Cumulative number / mass of the particles injected at the body
    // (#IONOSPHEREEMISSION / #BODYRESERVOIR), summed over all species.
    if (ionoEmission.use || bodyReservoir.use) {
      Real nInject = 0, mInject = 0;
      for (auto& part : parts) {
        nInject += part->get_body_inject_count();
        mInject += part->get_body_inject_mass();
      }
      sums.insert(sums.end(), { nInject, mInject });
    }
    const int iMass = sums.size();
    for (int i = 0; i < nSpecies; ++i) {
      Real sum = has_particles(i) ? parts[i]->total_moments(true)[0] : 0.0;
      if (fluid_index(i) >= 0)
        sum += momentFluid->sum_mass(fluid_index(i));
      sums.push_back(sum);
    }
    // Mass injected through / removed across each face, per species.
    if (logFaces)
      for (int i = 0; i < nSpecies; ++i)
        for (int f = 0; f < 2 * nDim; ++f) {
          sums.push_back(parts[i]->get_face_in_mass(f));
          sums.push_back(parts[i]->get_face_out_mass(f));
        }
    const int iCount = sums.size();
    for (int i = 0; i < nSpecies; ++i)
      sums.push_back(
          static_cast<Real>(parts[i]->TotalNumberOfParticles(true, true)));
    if (logBodyQ)
      for (int i = 0; i < nSpecies; ++i)
        sums.push_back(parts[i]->get_body_absorb_charge());

    ParallelDescriptor::ReduceRealSum(sums.data(), sums.size(),
                                      ParallelDescriptor::IOProcessorNumber());

    if (ParallelDescriptor::IOProcessor()) {
      if (!picLogStream.is_open()) {
        picLogStream.open(logFile.c_str(), std::fstream::app);
      }
      Real nParticles = 0;
      for (int i = 0; i < nSpecies; ++i)
        nParticles += sums[iCount + i];

      picLogStream.precision(15);
      picLogStream << std::scientific;
      picLogStream << std::setw(wCol) << tc->get_time_si() << "\t"
                   << std::setw(wStep) << tc->get_cycle() << "\t"
                   << std::setw(wCol) << (sums[0] + sums[1] + sums[2]);
      for (int i = 0; i < static_cast<int>(sums.size()); ++i) {
        // The total count stands in front of the counts of the species.
        if (i == iCount)
          picLogStream << "\t" << std::setw(wCol) << nParticles;
        picLogStream << "\t" << std::setw(wCol) << sums[i];
      }
      picLogStream << std::endl;
      // After the line is written: the log shows the values of this step.
      check_particle_conservation(&sums[iMass], &sums[iCount]);
    }
  }
#endif
}

//==========================================================
void Pic::write_plots(bool doForce) {
  if (is_grid_empty())
    return;
  bool ensuredFullMoments = false;
  for (auto& plot : tc->plots) {
    if (plot.is_time_to(doForce)) {
#ifdef _PT_COMPONENT_
      if (usePIC && !isMomentsUpdated) {
        sum_moments(false);
      }
#endif
      if (!ensuredFullMoments && !plot.writer.is_particle()) {
        ensure_full_moments();
        ensuredFullMoments = true;
      }
      Print() << printPrefix << " Saving plot at time = " << tc->get_time_si()
              << " (s) for " << plot.writer.get_plotString() << std::endl;
      if (plot.writer.is_amrex_format() || plot.writer.is_hdf5_format()) {
        write_amrex(plot.writer, tc->get_time_si(), tc->get_cycle());
      } else {
        // Cell-centered variables are written at the node of the cell's low
        // corner. The nodes on the high face of a periodic direction read a
        // ghost cell (the periodic image of the first cell), so fill it.
        for (int iLev = 0; iLev < n_lev(); ++iLev) {
          const auto period = Geom(iLev).periodicity();
          for (auto* mf : { &centerB, &centerNetChargeN, &centerDivE,
                            &centerPhi, &centerPe, &centerPeState, &centerPeRho,
                            &centerDivB, &divB }) {
            if (iLev < (int)mf->size() && !(*mf)[iLev].empty() &&
                (*mf)[iLev].nGrow() > 0)
              (*mf)[iLev].FillBoundary(period);
          }
        }
        plot.writer.write(tc->get_time_si(), tc->get_cycle(),
                          find_output_list_caller, get_field_var_caller);
      }
    }
  }
}

//==========================================================
void Pic::write_amrex(const PlotWriter& pw, Real const timeNow,
                      int const iCycle) {

  if (pw.is_particle()) {
    write_amrex_particle(pw, timeNow, iCycle);
  } else {
    write_amrex_field(pw, timeNow, iCycle);
  }
}

//==========================================================
void Pic::write_amrex_particle(const PlotWriter& pw, Real const timeNow,
                               int const iCycle) {
  int iSpecies = pw.get_particleSpecies();
  if (!usePIC || iSpecies < 0 || iSpecies >= static_cast<int>(parts.size()))
    return;

  std::string dirName = pw.get_amrex_filename(timeNow, iCycle);

  Vector<int> writeRealComp;
  for (int i = 0; i < nPicPartReal; ++i) {
    writeRealComp.push_back(1);
  }

  Vector<std::string> realCompNames;
  realCompNames.resize(nPicPartReal);
  realCompNames[PicParticles::iup_] = "velocity_x";
  realCompNames[PicParticles::ivp_] = "velocity_y";
  realCompNames[PicParticles::iwp_] = "velocity_z";
  realCompNames[PicParticles::iqp_] = "weight";

  if (PicParticles::imu_ < nPicPartReal)
    realCompNames[PicParticles::imu_] = "mu";

  Vector<int> writeIntComp;
  for (int i = 0; i < nPicPartInt; ++i) {
    writeIntComp.push_back(1);
  }
  Vector<std::string> intCompNames;
  intCompNames.resize(nPicPartInt);
  intCompNames[iSupID_] = "supid";

  Real no2outL = pw.No2OutTable("X");
  Real no2outV = pw.No2OutTable("u");
  Real no2outM = pw.No2OutTable("mass");

  RealBox outRange;

  bool isCut = pw.get_plotString().find("cut") != std::string::npos;

  if (isCut)
    for (int iDim = 0; iDim < nDim; iDim++) {
      outRange.setLo(iDim, pw.get_plotMin_D(iDim) * no2outL);
      outRange.setHi(iDim, pw.get_plotMax_D(iDim) * no2outL);
    }

  BoxArray baIO;
  if (isCut) {
    // Find the box that contains the output region.
    const auto lo = outRange.lo();
    const auto hi = outRange.hi();

    const auto plo = Geom(0).ProbLo();
    const auto dx = Geom(0).CellSize();

    IntVect glo = Geom(0).Domain().smallEnd();
    IntVect ghi = Geom(0).Domain().bigEnd();

    IntVect cellLo, cellHi;

    for (int i = 0; i < nDim; ++i) {
      cellLo[i] = fastfloor((lo[i] / no2outL - plo[i]) / dx[i]);
      cellHi[i] = fastfloor((hi[i] / no2outL - plo[i]) / dx[i]);
      if (cellLo[i] < glo[i])
        cellLo[i] = glo[i];
      if (cellHi[i] > ghi[i])
        cellHi[i] = ghi[i];
    }

    if (is_fake_2d()) {
      cellLo[iz_] = 0;
      cellHi[iz_] = 0;
    }

    Box bxOut(cellLo, cellHi);
    BoxList bl;
    int iLev = 0;
    for (long i = 0; i < boxArray(iLev).size(); ++i) {
      Box ba = boxArray(iLev)[i];
      if (ba.intersects(bxOut)) {
        bl.push_back(ba);
      }
    }
    baIO.define(bl);

  } else {
    baIO = boxArray(0);
  }

  // Create a new grid for saving data in IO units
  Vector<Geometry> geomOut(n_lev());
  set_IO_geom(geomOut, pw);

  Grid gridIO(geomOut[0], get_amr_info(), get_n_ghost(), -gridID);

  Vector<BoxArray> baIO_levels;
  if (isCut) {
    baIO_levels = get_cut_box_arrays(baIO);
    gridIO.set_ba_and_dm(baIO_levels);
  } else {
    gridIO.set_ba_and_dm(&grid);
  }

  IOParticles particlesOut(*parts[iSpecies].get(), &gridIO, no2outL, no2outV,
                           no2outM, outRange);

  // Saving field/coordinates information. It is required by yt for unknown
  // reasons.
  write_amrex_field(pw, timeNow, iCycle, "E B", dirName, baIO_levels);

  particlesOut.WritePlotFile(dirName, "particles", writeRealComp, writeIntComp,
                             realCompNames, intCompNames);
}

void Pic::set_IO_geom(Vector<Geometry>& geomIO, const PlotWriter& pw) {
  for (int iLev = 0; iLev < n_lev(); iLev++) {
    // Creating geomIO, which uses output length unit, for amrex format output.
    RealBox boxRangeOut;
    Real no2outL = pw.No2OutTable("X");

    for (int i = 0; i < nDim; ++i) {
      boxRangeOut.setLo(i, Geom(iLev).ProbLo(i) * no2outL);
      boxRangeOut.setHi(i, Geom(iLev).ProbHi(i) * no2outL);
    }
    Array<int, nDim> periodicity;
    for (int i = 0; i < nDim; ++i)
      periodicity[i] = Geom(iLev).isPeriodic(i);
    geomIO[iLev].define(Geom(iLev).Domain(), boxRangeOut, Geom(iLev).Coord(),
                        periodicity);
  }
}

Vector<BoxArray> Pic::get_cut_box_arrays(const BoxArray& baOut0) const {
  Vector<BoxArray> baLev(n_lev());
  if (baOut0.empty()) {
    return baLev;
  }

  const BoxArray baOutCell =
      baOut0.ixType().cellCentered()
          ? baOut0
          : amrex::convert(baOut0, IndexType::TheCellType());
  IntVect ratio = IntVect::TheUnitVector();
  for (int iLev = 0; iLev < n_lev(); ++iLev) {
    if (iLev == 0) {
      baLev[iLev] = baOutCell;
    } else {
      ratio *= refRatio(iLev - 1);
      BoxArray baRefined = amrex::refine(baOutCell, ratio);
      baLev[iLev] = amrex::intersect(boxArray(iLev), baRefined);
    }
  }

  while (baLev.size() > 1 && baLev.back().empty()) {
    baLev.pop_back();
  }

  return baLev;
}

//==========================================================
void Pic::write_amrex_field(const PlotWriter& pw, Real const timeNow,
                            int const iCycle, const std::string plotVars,
                            const std::string filenameIn,
                            const BoxArray baOut) {
  write_amrex_field(pw, timeNow, iCycle, plotVars, filenameIn,
                    baOut.empty() ? Vector<BoxArray>{}
                                  : get_cut_box_arrays(baOut));
}

//==========================================================
void Pic::write_amrex_field(const PlotWriter& pw, Real const timeNow,
                            int const iCycle, const std::string plotVars,
                            const std::string filenameIn,
                            const Vector<BoxArray>& baOutLevels) {

  // Save node-centered or cell-centered data. AMReX IO and most visualization
  // tools expect cell-centered data. So the node-centered output looks strange
  // in most visualization tools and it is only useful for debugging.
  const bool saveNode = pw.save_node();

  const int nLevOut =
      baOutLevels.empty() ? n_lev() : static_cast<int>(baOutLevels.size());

  Vector<Geometry> geomOut(n_lev());

  set_IO_geom(geomOut, pw);

  int nVarOut = 0;

  if (plotVars.find("X") != std::string::npos)
    nVarOut += 3;

  if (plotVars.find("B") != std::string::npos)
    nVarOut += 3;

  if (plotVars.find("E") != std::string::npos)
    nVarOut += 3;

  if (usePIC && plotVars.find("plasma") != std::string::npos)
    nVarOut += nMoments * nSpecies;

  // The body mask is only saved when a body exists, so that the plotfile
  // variable list stays the same for every other run. (plotVars only selects
  // the groups above -- X, E, B, plasma -- it does not list single variables.)
  const bool saveBody = use_body();
  if (saveBody)
    nVarOut += 1;

  // The electron pressure and temperature diagnostics (#ELECTRONPRESSURE or
  // #ELECTRONANISO le2009) are cell-centered, so they are only meaningful in
  // cell-centered output.
  const bool savePeVars = (useElectronPressureEq || useLe2009Pe) && !saveNode;
  if (savePeVars)
    nVarOut += (useAnisoPe || useLe2009Pe) ? 6 : 2;

  // Save cell-centered, instead of the nodal, values, because the AMReX
  // document says some visualization tools assumes the AMReX format outputs
  // are cell-centered.

  Vector<MultiFab> out(nLevOut);
  Vector<std::string> varNames;
#ifdef _PC_COMPONENT_
  bool isDensityZero = false;
  int zeroI = 0, zeroJ = 0, zeroK = 0, zeroLev = 0;
#endif
  for (int iLev = 0; iLev < nLevOut; iLev++) {
    if (saveNode) {
      out[iLev].define(node_box_array(iLev), DistributionMap(iLev), nVarOut, 0);
    } else {
      out[iLev].define(boxArray(iLev), DistributionMap(iLev), nVarOut, 0);
    }

    int iStart = 0;

    varNames.clear();

    if (plotVars.find("X") != std::string::npos) {
      //--------------Coordinates-------------------------
      MultiFab xyz(out[iLev], make_alias, 0, 3);
      const auto ploArr = Geom(iLev).ProbLoArray();
      const auto dxArr = Geom(iLev).CellSizeArray();
      const Real shift = saveNode ? Real(0.0) : Real(0.5);

      for (MFIter mfi(xyz, stream_ordered_mfi()); mfi.isValid(); ++mfi) {
        const Box& box = mfi.validbox();
        const auto cellArr = xyz[mfi].array();
        parallel_for_omp(box, [=] AMREX_GPU_DEVICE(int i, int j, int k) {
          cellArr(i, j, k, ix_) = ploArr[ix_] + (i + shift) * dxArr[ix_];
          cellArr(i, j, k, iy_) = ploArr[iy_] + (j + shift) * dxArr[iy_];
          cellArr(i, j, k, iz_) =
              (nDim > 2) ? (ploArr[iz_] + (k + shift) * dxArr[iz_]) : Real(0.0);
        });
      }
      iStart += 3;
      varNames.push_back("X");
      varNames.push_back("Y");
      varNames.push_back("Z");
    }

    if (plotVars.find("B") != std::string::npos) {
      //------------------B---------------
      // The AMReX plot file carries the total field, B1 + B0.
      if (saveNode) {
        MultiFab::Copy(out[iLev], nodeB[iLev], 0, iStart, nodeB[iLev].nComp(),
                       0);
        if (use_intrinsic_B() && !nodeB0[iLev].empty())
          MultiFab::Add(out[iLev], nodeB0[iLev], 0, iStart,
                        nodeB0[iLev].nComp(), 0);
      } else {
        MultiFab::Copy(out[iLev], centerB[iLev], 0, iStart, nodeB[iLev].nComp(),
                       0);
        if (use_intrinsic_B() && !centerB0[iLev].empty())
          MultiFab::Add(out[iLev], centerB0[iLev], 0, iStart,
                        centerB0[iLev].nComp(), 0);
      }

      iStart += nodeB[iLev].nComp();
      varNames.push_back("Bx");
      varNames.push_back("By");
      varNames.push_back("Bz");
    }

    if (plotVars.find("E") != std::string::npos) {
      //-----------------E-----------------------------
      if (saveNode) {
        MultiFab::Copy(out[iLev], nodeE[iLev], 0, iStart, nodeE[iLev].nComp(),
                       0);
        if (!useHybridPIC && has_active_inductive_E0() && !nodeE0[iLev].empty())
          MultiFab::Add(out[iLev], nodeE0[iLev], 0, iStart,
                        nodeE0[iLev].nComp(), 0);
      } else {
        const MultiFab& eOut = total_node_E(nodeE[iLev], iLev);
        average_node_to_cellcenter(out[iLev], iStart, eOut, 0, eOut.nComp(), 0);
      }
      iStart += nodeE[iLev].nComp();
      varNames.push_back("Ex");
      varNames.push_back("Ey");
      varNames.push_back("Ez");
    }

    if (usePIC && plotVars.find("plasma") != std::string::npos) {
      //-------------plasma---------------------

      // The order of the varname should be consistent with nodePlasma.
      Vector<std::string> plasmaNames = { "rho", "ux",  "uy",  "uz",
                                          "pxx", "pyy", "pzz", "pxy",
                                          "pxz", "pyz", "ppc" };

      for (int iSpecies = 0; iSpecies < nSpecies; iSpecies++) {
        MultiFab& plasma = nodePlasma[iSpecies][iLev];

        MultiFab rho(plasma, make_alias, iRho_, 1);

        // Get momentums
        MultiFab ux(plasma, make_alias, iMx_, 1);
        MultiFab uy(plasma, make_alias, iMy_, 1);
        MultiFab uz(plasma, make_alias, iMz_, 1);

        const bool hasBody = use_body();
        for (MFIter mfi(plasma, stream_ordered_mfi()); mfi.isValid(); ++mfi) {
          // Convert momentum to velocity;
          const Box& box = mfi.validbox();
          const Array4<Real> plasmaArr = plasma[mfi].array();
          const Array4<Real> uxArr = ux[mfi].array();
          const Array4<Real> uyArr = uy[mfi].array();
          const Array4<Real> uzArr = uz[mfi].array();
          // There is no plasma inside the inner body (see #BODY), so the
          // zero-density diagnostic below must not fire there.
          const Array4<int const> statusArr =
              node_status(iLev)[mfi].const_array();

          parallel_for_omp(box, [=] AMREX_GPU_DEVICE(int i, int j, int k) {
            if (hasBody && bit::is_body(statusArr(i, j, k)))
              return;
            const Real r = plasmaArr(i, j, k, iRho_);
            if (r > 0) {
              uxArr(i, j, k) = plasmaArr(i, j, k, iUx_) / r;
              uyArr(i, j, k) = plasmaArr(i, j, k, iUy_) / r;
              uzArr(i, j, k) = plasmaArr(i, j, k, iUz_) / r;
            }
          });
        }
#ifdef _PC_COMPONENT_
        {
          const auto pArrays = plasma.const_arrays();
          const auto stArrays = node_status(iLev).const_arrays();
          const int foundZero = ParReduce(
              TypeList<ReduceOpMax>{}, TypeList<int>{}, plasma, IntVect(0),
              [=] AMREX_GPU_DEVICE(int nb, int i, int j, int k)
                  noexcept -> GpuTuple<int> {
                    if (hasBody && bit::is_body(stArrays[nb](i, j, k)))
                      return { 0 };
                    return { pArrays[nb](i, j, k, iRho_) > 0 ? 0 : 1 };
                  });
          if (foundZero > 0) {
            isDensityZero = true;
            for (MFIter mfi(plasma); mfi.isValid(); ++mfi) {
              const Box& box = mfi.validbox();
              HostFabCache zeroCache;
              const auto pArr = zeroCache.array(plasma, mfi);
              const auto stArr = zeroCache.array(node_status(iLev), mfi);
              amrex::LoopOnCpu(box, [&](int i, int j, int k) {
                if (hasBody && bit::is_body(stArr(i, j, k)))
                  return;
                if (!(pArr(i, j, k, iRho_) > 0)) {
                  zeroLev = iLev;
                  zeroI = i;
                  zeroJ = j;
                  zeroK = k;
                }
              });
            }
          }
        }
#endif

        MultiFab pl(plasma, make_alias, iRho_, nMoments);
        if (saveNode) {
          MultiFab::Copy(out[iLev], pl, 0, iStart, pl.nComp(), 0);
        } else {
          average_node_to_cellcenter(out[iLev], iStart, pl, 0, pl.nComp(), 0);
        }

        iStart += pl.nComp();
        for (auto& var : plasmaNames) {
          std::string name = var + "S" + std::to_string(iSpecies);
#ifdef _PT_COMPONENT_
          //  For OH-PT: rhoS0 => rhoPop1, rhoS1 => rhoPop2
          name = var + "Pop" + std::to_string(iSpecies + 1);
#endif
          varNames.push_back(name);
        }

        // Convert velocity to momentum
        MultiFab::Multiply(ux, rho, 0, 0, 1, 0);
        MultiFab::Multiply(uy, rho, 0, 0, 1, 0);
        MultiFab::Multiply(uz, rho, 0, 0, 1, 0);
      }
    }

    if (saveBody) {
      //-------------body mask---------------------
      const auto& status = saveNode ? node_status(iLev) : cell_status(iLev);

      for (MFIter mfi(out[iLev]); mfi.isValid(); ++mfi) {
        const Box& box = mfi.validbox();
        const Array4<Real>& outArr = out[iLev][mfi].array();
        const Array4<int const>& statusArr = status[mfi].array();

        ParallelFor(box, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
          outArr(i, j, k, iStart) =
              bit::is_body(statusArr(i, j, k)) ? 1.0 : 0.0;
        });
      }

      iStart += 1;
      varNames.push_back("body");
    }

    if (savePeVars) {
      const Real peMinOut = peMin;
      const Real rhoMinOut = rhoMinOhm;
      if (useLe2009Pe) {
        for (MFIter mfi(out[iLev]); mfi.isValid(); ++mfi) {
          const Box& box = mfi.validbox();
          HostFabCache leCache;
          host_fill_fab(
              out[iLev], mfi, box,
              [&](MFIter&, int i, int j, int k, const Array4<Real>& outArr) {
                Real pe = 0.0, pPar = 0.0, pPerp = 0.0, ne = 0.0;
                eval_le2009_cell_pressures(iLev, mfi,
                                           IntVect{ AMREX_D_DECL(i, j, k) }, pe,
                                           pPar, pPerp, &ne, &leCache);
                const Real neSafe = amrex::max(ne, rhoMinOut);
                outArr(i, j, k, iStart) = pe;
                outArr(i, j, k, iStart + 1) = pe / neSafe;
                outArr(i, j, k, iStart + 2) = pPar;
                outArr(i, j, k, iStart + 3) = pPerp;
                outArr(i, j, k, iStart + 4) = pPar / neSafe;
                outArr(i, j, k, iStart + 5) = pPerp / neSafe;
              });
        }
        iStart += 6;
        varNames.push_back("Pe");
        varNames.push_back("Te");
        varNames.push_back("PePar");
        varNames.push_back("PePerp");
        varNames.push_back("TePar");
        varNames.push_back("TePerp");
      } else {
        // centerPeState is allocated whenever useElectronPressureEq is true.
        MultiFab::Copy(out[iLev], centerPeState[iLev], 0, iStart, 1, 0);
        iStart += 1;
        varNames.push_back("Pe");

        // Te = Pe/n_e, recomputed directly from the same two arrays so it
        // always matches the Pe written alongside it.
        const bool hasBody = use_body() &&
                             iLev < static_cast<int>(cell_status().size()) &&
                             !cell_status(iLev).empty();
        for (MFIter mfi(out[iLev]); mfi.isValid(); ++mfi) {
          const Box& box = mfi.validbox();
          const Array4<Real>& outArr = out[iLev][mfi].array();
          const Array4<Real const>& peArr = centerPeState[iLev][mfi].array();
          const Array4<Real const>& rhoArr = centerPeRho[iLev][mfi].array();
          const Array4<int const> cStat =
              hasBody ? cell_status(iLev)[mfi].const_array()
                      : Array4<int const>();
          ParallelFor(box, [=] AMREX_GPU_DEVICE(int i, int j, int k) {
            if (hasBody && bit::is_body(cStat(i, j, k))) {
              outArr(i, j, k, iStart) = 0.0;
              return;
            }
            const Real ne = amrex::max(rhoArr(i, j, k), rhoMinOut);
            outArr(i, j, k, iStart) = amrex::max(peArr(i, j, k), peMinOut) / ne;
          });
        }
        iStart += 1;
        varNames.push_back("Te");

        if (useAnisoPe) {
          for (MFIter mfi(out[iLev]); mfi.isValid(); ++mfi) {
            const Box& box = mfi.validbox();
            const Array4<Real>& outArr = out[iLev][mfi].array();
            const Array4<Real const>& peArr = centerPeState[iLev][mfi].array();
            const Array4<Real const>& rhoArr = centerPeRho[iLev][mfi].array();
            const Array4<int const> cStat =
                hasBody ? cell_status(iLev)[mfi].const_array()
                        : Array4<int const>();
            ParallelFor(box, [=] AMREX_GPU_DEVICE(int i, int j, int k) {
              const Real pe = amrex::max(peArr(i, j, k, 0), peMinOut);
              const Real pPar = amrex::max(peArr(i, j, k, 1), peMinOut);
              const Real pPerp = amrex::max(0.5 * (3.0 * pe - pPar), peMinOut);
              outArr(i, j, k, iStart) = pPar;
              outArr(i, j, k, iStart + 1) = pPerp;
              if (hasBody && bit::is_body(cStat(i, j, k))) {
                outArr(i, j, k, iStart + 2) = 0.0;
                outArr(i, j, k, iStart + 3) = 0.0;
              } else {
                const Real ne = amrex::max(rhoArr(i, j, k), rhoMinOut);
                outArr(i, j, k, iStart + 2) = pPar / ne;
                outArr(i, j, k, iStart + 3) = pPerp / ne;
              }
            });
          }
          iStart += 4;
          varNames.push_back("PePar");
          varNames.push_back("PePerp");
          varNames.push_back("TePar");
          varNames.push_back("TePerp");
        }
      }
    }

    for (int i = 0; i < out[iLev].nComp(); ++i) {
      Real no2out = pw.No2OutTable(varNames[i]);
      out[iLev].mult(no2out, i, 1);
    }

    // No plasma lives inside the body: report the particle-derived variables
    // as zero there, like Pic::get_var does for the .out files.
    if (use_body())
      mask_body_vars(out[iLev],
                     saveNode ? node_status(iLev) : cell_status(iLev),
                     varNames);
  }

  std::string filename;
  if (pw.is_amrex_format()) {
    filename = pw.get_amrex_filename(timeNow, iCycle);
  } else {
    filename = pw.get_hdf5_filename(timeNow, iCycle);
  }

  Print() << "Filename: " << filename << std::endl;

  if (!filenameIn.empty()) {
    filename = filenameIn;
  }

  if (saveNode)
    filename += "_node";

  if (!baOutLevels.empty()) {
    for (int iLev = 0; iLev < nLevOut; ++iLev) {
      BoxArray baLev = baOutLevels[iLev];
      if (saveNode && !baLev.empty()) {
        baLev = amrex::convert(baLev, amrex::IntVect::TheNodeVector());
      }

      DistributionMapping dm =
          baLev.empty() ? DistributionMapping() : DistributionMapping(baLev);
      distribute_FabArray(out[iLev], baLev, dm);
    }
  }

  Vector<const MultiFab*> mf(nLevOut);
  Vector<int> steps(nLevOut);
  for (int iLev = 0; iLev < nLevOut; iLev++) {
    mf[iLev] = &out[iLev];
    steps[iLev] = iCycle;
  }

  if (pw.is_amrex_format()) {

    WriteMultiLevelPlotfile(filename, nLevOut, mf, varNames, geomOut, timeNow,
                            steps, refRatio());

  } else if (pw.is_hdf5_format()) {
#ifdef _USE_HDF5_
    WriteMultiLevelPlotfileHDF5(filename, nLevOut, mf, varNames, geomOut,
                                timeNow, steps, refRatio());
#else
    Abort("Error: HDF5 is not enabled. Please recompile AMREX+FLEKS with HDF5 "
          "or save with other formats.");
#endif
  }

  if (ParallelDescriptor::IOProcessor() && pw.is_amrex_format()) {
    // Write FLEKS header
    const std::string headerName = filename + "/FLEKSHeader";
    std::ofstream headerFile;
    headerFile.open(headerName.c_str(), std::ios::out | std::ios::trunc);

    if (!headerFile.good())
      FileOpenFailed(headerName);

    headerFile << pw.get_plotString() << "\n";
    headerFile << fi->get_rPlanet_SI() << "\n";
  }

#ifdef _PC_COMPONENT_
  if (isDensityZero) {
    AllPrint()
        << "\n==========" << printPrefix
        << " Error ===========================\n"
        << "Density is zero at iLev = " << zeroLev << " i = " << zeroI
        << " j = " << zeroJ << " k = " << zeroK << ".\n"
        << "Check the file " << filename << " to see what is going on. \n"
        << "Suggestions:\n"
        << "1) Use the #RESAMPLING command to control the particle number.\n"
        << "2) If 1) does not help, it is likely something is wrong at the PIC "
           "boundary."
        << "\n========================================================\n\n\n"
        << std::endl;

    // An absorbing inner body (#BODY) leaves regions without plasma behind it,
    // so an empty node is expected there and must not stop the run.
    if (use_body()) {
      AllPrint() << printPrefix
                 << "Continuing: an empty region is expected downstream of an "
                 << "absorbing body (#BODY).\n"
                 << std::endl;
    } else {
      Abort();
    }
  }
#endif
}

//==========================================================
void find_output_list_caller(const PlotWriter& writerIn,
                             long int& nPointAllProc,
                             VectorPointList& pointList_II, RealVect& xMin_D,
                             RealVect& xMax_D) {
  fleksDomains(fleksDomains.selected())
      .pic->find_output_list(writerIn, nPointAllProc, pointList_II, xMin_D,
                             xMax_D);
}

//==========================================================
void get_field_var_caller(const VectorPointList& pointList_II,
                          const std::vector<std::string>& sVar_I,
                          MDArray<Real>& var_II) {
  fleksDomains(fleksDomains.selected())
      .pic->get_field_var(pointList_II, sVar_I, var_II);
}
