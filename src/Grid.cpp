#include <sstream>

#include <AMReX_PlotFileUtil.H>

#include "Bit.h"
#include "FleksDistributionMap.h"
#include "GpuBackend.h"
#include "Grid.h"
#include "GridUtility.h"

using namespace amrex;

bool Grid::set_refine_region(int iLev, const std::string& selector) {
  if (iLev < 0 || iLev >= static_cast<int>(refineRegionsStr.size()) - 1)
    amrex::Abort("Invalid refinement level " + std::to_string(iLev) +
                 " in #REFINEREGION: max allowed level is " +
                 std::to_string(static_cast<int>(refineRegionsStr.size()) - 2));

  std::stringstream input(selector);
  std::string token, normalized;
  bool hasNone = false;
  int tokenCount = 0;
  while (input >> token) {
    ++tokenCount;
    hasNone |= token == "none";
    if (!normalized.empty())
      normalized += ' ';
    normalized += token;
  }
  if (hasNone && tokenCount > 1)
    amrex::Abort("Cannot combine 'none' with other regions in #REFINEREGION");
  if (normalized == "none")
    normalized.clear();
  if (refineRegionsStr[iLev] == normalized)
    return false;
  refineRegionsStr[iLev] = normalized;
  return true;
}

void Grid::replace_refine_region(int iLev, const Regions& region) {
  if (iLev < 0 || iLev >= static_cast<int>(refineRegions.size()) - 1)
    amrex::Abort("Invalid refinement level in dynamic refinement update");
  refineRegions[iLev] = region;
  mark_refinement_modified();
}

void Grid::rebuild_refine_regions(const Vector<std::shared_ptr<Shape> >& shapes,
                                  const std::set<std::string>& shapeNames) {
  for (int i = 0; i < static_cast<int>(refineRegionsStr.size()); ++i) {
    std::stringstream input(refineRegionsStr[i]);
    std::string token;
    while (input >> token) {
      if (token.size() < 2 || (token[0] != '+' && token[0] != '-'))
        amrex::Abort("Invalid shape prefix in #REFINEREGION: '" + token +
                     "' (must start with '+' or '-')");
      if (shapeNames.count(token.substr(1)) == 0)
        amrex::Abort("Unknown shape in #REFINEREGION: '" + token.substr(1) +
                     "'");
    }
    refineRegions[i].define(shapes, refineRegionsStr[i]);
  }
}

void Grid::rebuild_body_region(const Vector<std::shared_ptr<Shape> >& shapes,
                               const std::set<std::string>& shapeNames) {
  if (bodyRegionStr.empty())
    return;

  std::stringstream input(bodyRegionStr);
  std::string token;
  bool hasInclude = false;
  while (input >> token) {
    if (token.size() < 2 || (token[0] != '+' && token[0] != '-'))
      amrex::Abort("Invalid shape prefix in #BODY region: '" + token +
                   "' (must start with '+' or '-')");
    if (shapeNames.count(token.substr(1)) == 0)
      amrex::Abort("Unknown shape in #BODY region: '" + token.substr(1) + "'");
    if (token[0] == '+')
      hasInclude = true;
  }
  if (!hasInclude)
    amrex::Abort("Invalid #BODY region '" + bodyRegionStr +
                 "': at least one '+' shape must be included.");

  Regions reg(shapes, bodyRegionStr);
  innerBody.set_region(reg, bodyRegionStr);
}

Vector<DistributionMapping> Grid::calc_balanced_maps(bool doSplitLevs) {
  BL_PROFILE("calc_balanced_maps");

  Vector<DistributionMapping> dmap(n_lev_max());

  if (picRegion.is_used()) {
    // There is no mesh refinement.
    dmap[0] = calc_pic_region_map(&cellCost[0]);
    return dmap;
  }

  Vector<int> rankStart(n_lev(), 0);
  Vector<int> nProcEachLev(n_lev(), ParallelDescriptor::NProcs());

  if (doSplitLevs) {
    Real totalCost = 0;
    Vector<Real> levCost(n_lev());

    for (int iLev = 0; iLev < n_lev(); iLev++) {
      levCost[iLev] = cellCost[iLev].sum();
      totalCost += levCost[iLev];
    }

    for (int iLev = 0; iLev < n_lev(); iLev++) {
      if (iLev == 0) {
        rankStart[iLev] = 0;
      } else {
        rankStart[iLev] = nProcEachLev[iLev - 1] + rankStart[iLev - 1];
      }

      if (iLev < n_lev() - 1) {
        nProcEachLev[iLev] =
            floor(ParallelDescriptor::NProcs() * levCost[iLev] / totalCost);
      } else {
        nProcEachLev[iLev] = ParallelDescriptor::NProcs() - rankStart[iLev];
      }
      Print() << printPrefix << " Ranks from " << rankStart[iLev] << " to "
              << rankStart[iLev] + nProcEachLev[iLev] - 1
              << " are assigned to iLev = " << iLev << std::endl;
    }
  }

  for (int iLev = 0; iLev < n_lev(); iLev++) {
    Vector<int> ord(ParallelDescriptor::NProcs());
    for (int i = 0; i < nProcEachLev[iLev]; ++i) {
      ord[i] = i + rankStart[iLev];
    }

    Real eff;
    dmap[iLev] = FleksDistributionMap::make_balanced_map(
        BalanceMethod::SFC, cellCost[iLev], nProcEachLev[iLev], ord, eff);
  }

  return dmap;
}

//==========================================================
DistributionMapping Grid::calc_pic_region_map(const MultiFab* cellCost) const {
  MultiFab cost(boxArray(0), DistributionMap(0), 1, 0);
  HostFabCache hostCost;
  for (MFIter mfi(cost); mfi.isValid(); ++mfi) {
    const Array4<Real const> cell =
        cellCost ? hostCost.array(*cellCost, mfi) : Array4<Real const>();
    host_fill_fab(
        cost, mfi, mfi.validbox(),
        [&](const MFIter&, int i, int j, int k, const Array4<Real>& arr) {
          const IntVect ijk{ AMREX_D_DECL(i, j, k) };
          arr(i, j, k) = !picRegion.is_inside(ijk) ? 0.0
                         : cell                    ? cell(i, j, k)
                                                   : 1.0;
        });
  }
  return FleksDistributionMap::make_two_load_map(cost,
                                                 ParallelDescriptor::NProcs());
}

//==========================================================
void Grid::load_balance(const Grid* other, bool doSplitLevs) {

  if (other) {
    regrid(other, true);
  } else {
    Vector<DistributionMapping> dmap = calc_balanced_maps(doSplitLevs);

    cGridsOld = cGrids;
    for (int iLev = 0; iLev < n_lev(); iLev++) {
      SetDistributionMap(iLev, dmap[iLev]);
    }

    calc_node_grids();
    print_grid_info();
    isNewGrid = false;
    post_regrid();
  }
}

//==========================================================
void Grid::regrid(const BoxArray& region) {
  std::string nameFunc = "Grid::regrid_base";
  BL_PROFILE(nameFunc);

  // The base boxes can be identical while new refinement tags require a
  // different fine hierarchy. isNewGrid also forces first initialization.
  if (region == activeRegion && !isNewGrid && !refineRegions.is_modified())
    return;

  cGridsOld = cGrids;
  activeRegion = region;

  isGridEmpty = activeRegion.empty();

  if (isGridEmpty) {
    cGrids.clear();
    cGrids.push_back(BoxArray());
  } else {
    // This method will call MakeNewLevelFromScratch() and
    // PostProcessBaseGrids()
    InitFromScratch(0.0);
  }

  finish_regrid();
}

void Grid::regrid(const Grid* const grid, bool doLoadBalance) {
  if (!grid)
    return;

  std::string nameFunc = "Grid::regrid_base";
  BL_PROFILE(nameFunc);

  if (!doLoadBalance) {
    refineRegionsStr = grid->refineRegionsStr;
    refineRegions = grid->refineRegions;
    SetGridEff(grid->gridEff());

    const BoxArray& region = grid->get_base_grid();
    if (region == activeRegion && !isNewGrid && !refineRegions.is_modified())
      return;

    cGridsOld = cGrids;
    activeRegion = region;
  } else {
    // Load balancing changes ownership, not the cells in the hierarchy.
    // Keep the old boxes so retained nodes are not marked as new.
    cGridsOld = cGrids;
  }

  isGridEmpty = activeRegion.empty();

  if (isGridEmpty) {
    cGrids.clear();
    cGrids.push_back(BoxArray());
  } else {
    // Q: Why is it required to set distribution map (inside init_grid())?
    // A: fi and pic should have the same grids and distribution maps.
    // However, it seems AMReX is too smart that it will try to load balance
    // the box arrays so that the distribution maps can be different even
    // the grid is the same. So we need to set the distribution map here.
    set_ba_and_dm(grid);
  }

  finish_regrid();
}

void Grid::restore_grid(const Vector<BoxArray>& boxes) {
  if (boxes.empty() || static_cast<int>(boxes.size()) > n_lev_max())
    Abort("Invalid restart grid level count.");

  cGridsOld = cGrids;
  cGridsOld.resize(n_lev_max());
  activeRegion = boxes[0];
  isGridEmpty = activeRegion.empty();
  SetFinestLevel(static_cast<int>(boxes.size()) - 1);
  for (int iLev = 0; iLev < n_lev(); ++iLev) {
    SetBoxArray(iLev, boxes[iLev]);
    SetDistributionMap(iLev, DistributionMapping(boxes[iLev]));
  }
  for (int iLev = n_lev(); iLev < n_lev_max(); ++iLev) {
    ClearBoxArray(iLev);
    ClearDistributionMap(iLev);
  }
  finish_regrid();
}

void Grid::finish_regrid() {

  // InitFromScratch lowers finest_level without clearing removed levels.
  // Do not retain their boxes: a later refinement would otherwise classify
  // recreated fine nodes as old and skip their fluid initialization.
  for (int iLev = n_lev();
       iLev < n_lev_max() && iLev < static_cast<int>(cGrids.size()); ++iLev) {
    ClearBoxArray(iLev);
    ClearDistributionMap(iLev);
  }

  if (!isGridEmpty && picRegion.is_used())
    SetDistributionMap(0, calc_pic_region_map());

  calc_node_grids();

  print_grid_info();

  // If regrid() is called from from read_restart(), activeRegion is not
  // simplifed. Simplify it here.
  activeRegion = activeRegion.simplified();

  activeDomainRanges.clear();
  for (int iBox = 0; iBox < activeRegion.size(); iBox++) {
    RealBox rb(activeRegion[iBox], Geom(0).CellSize(), Geom(0).Offset());
    activeDomainRanges.push_back(rb);
  }

  isNewGrid = false;

  post_regrid();
}

//============================================================================//
void Grid::print_grid_info(bool printBoxes) {
  Print() << printPrefix << " =======Grid Info========" << std::endl;
  Print() << printPrefix << " n_lev_max = " << n_lev_max() << std::endl;
  Print() << printPrefix << " n_lev     = " << n_lev() << std::endl;

  for (int iLev = 0; iLev < n_lev(); iLev++) {
    Print() << printPrefix << " iLev = " << iLev
            << "\t # of boxes = " << std::setw(9) << cGrids[iLev].size()
            << "\t # of cells = " << std::setw(11) << CountCells(iLev)
            << "\t max_grid_size = " << max_grid_size[iLev] << std::endl;
  }

  if (printBoxes) {
    for (int iLev = 0; iLev < n_lev(); iLev++) {
      Print() << printPrefix << " Boxes of iLev = " << iLev << std::endl;
      for (int ii = 0, n = cGrids[iLev].size(); ii < n; ++ii) {
        Print() << printPrefix << " box " << ii << " = " << cGrids[iLev][ii]
                << std::endl;
      }
    }
  }

  Print() << printPrefix << " =========================\n" << std::endl;
}

//============================================================================//
void Grid::distribute_grid_arrays() { distribute_grid_arrays(cGridsOld); }

//============================================================================//
void Grid::distribute_grid_arrays(const Vector<BoxArray>& cGridsOld) {
  for (int iLev = 0; iLev < n_lev(); iLev++) {
    distribute_FabArray(cellStatus[iLev], cGrids[iLev], DistributionMap(iLev),
                        1, nGst, false);

    distribute_FabArray(nodeStatus[iLev], nGrids[iLev], DistributionMap(iLev),
                        1, nGst, false);

    distribute_FabArray(cellCost[iLev], cGrids[iLev], DistributionMap(iLev), 1,
                        0, false);

    if (use_body()) {
      distribute_FabArray(cellBodyNormal[iLev], cGrids[iLev],
                          DistributionMap(iLev), 3, nGst, false);
      cellBodyNormal[iLev].setVal(0.0);
      distribute_FabArray(nodeBodyNormal[iLev], nGrids[iLev],
                          DistributionMap(iLev), 3, nGst, false);
      nodeBodyNormal[iLev].setVal(0.0);
    }

    if (use_body() && bodyParticleBC == ParticleBC::ambipolar) {
      distribute_FabArray(bodyNetCharge[iLev], cGrids[iLev],
                          DistributionMap(iLev), 1, nGst, true, 0.0);
      distribute_FabArray(bodyNetChargeInc[iLev], cGrids[iLev],
                          DistributionMap(iLev), 1, nGst, false);
      bodyNetChargeInc[iLev].setVal(0.0);
    }
  }

  update_grid_status(cGridsOld);
}

//============================================================================//
void Grid::update_cell_status(const Vector<BoxArray>& cGridsOld) {
  std::string nameFunc = "Grid::update_cell_status";
  BL_PROFILE(nameFunc);

  for (int iLev = 0; iLev < n_lev(); iLev++) {
    if (cellStatus[iLev].empty())
      continue;

    // Set default status for all cells.
    for (MFIter mfi(cellStatus[iLev]); mfi.isValid(); ++mfi) {
      const Box& box = mfi.fabbox();
      const auto& cellArr = cellStatus[iLev][mfi].array();
      ParallelFor(box, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
        bit::set_lev_boundary(cellArr(i, j, k));
        bit::set_not_domain_boundary(cellArr(i, j, k));
      });
    }
    // Set 'boundary', 'new' status.
    for (MFIter mfi(cellStatus[iLev]); mfi.isValid(); ++mfi) {
      const Box& box = mfi.validbox();
      const Array4<int>& cellArr = cellStatus[iLev][mfi].array();
      ParallelFor(box, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
        // Not boundary cell
        bit::set_not_lev_boundary(cellArr(i, j, k));

        // New active cell
        bit::set_new(cellArr(i, j, k));
      });

      if (!cGridsOld.empty()) {
        for (int b = 0, nb = cGridsOld[iLev].size(); b < nb; ++b) {
          const Box isect = box & cGridsOld[iLev][b];
          if (isect.ok()) {
            ParallelFor(isect,
                        [=] AMREX_GPU_DEVICE(int i, int j, int k)
                            noexcept { bit::set_not_new(cellArr(i, j, k)); });
          }
        }
      }
    }

    // Set the 'refined' status
    if (iLev < n_lev() - 1) {
      const int iRefined = 1, iNotRefined = 2;
      auto iRefine = makeFineMask(grids[iLev], dmap[iLev], grids[iLev + 1],
                                  ref_ratio[iLev], iNotRefined, iRefined);

      for (MFIter mfi(cellStatus[iLev]); mfi.isValid(); ++mfi) {
        const Box& box = mfi.validbox();
        const Array4<int>& cellArr = cellStatus[iLev][mfi].array();
        const auto& iRef = iRefine[mfi].array();
        ParallelFor(box, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
          if (iRef(i, j, k) == iRefined) {
            bit::set_refined(cellArr(i, j, k));
          }
        });
      }
    }

    cellStatus[iLev].FillBoundary(Geom(iLev).periodicity());

    // Find domain boundary cells: level boundary cells whose centers are
    // outside the active region. A cell center is never on a level-0 cell
    // face, so it is inside a box of the active region if and only if its
    // level-0 cell is. Testing that in index space, against only the active
    // boxes that overlap this fab, is equivalent to is_inside_domain(), which
    // loops over all boxes for every cell and is very slow for many boxes.
    IntVect ratioToLev0(1);
    for (int lev = 0; lev < iLev; ++lev)
      ratioToLev0 *= ref_ratio[lev];

    for (MFIter mfi(cellStatus[iLev]); mfi.isValid(); ++mfi) {
      const Box& box = mfi.fabbox();
      // Find every active-region box that overlaps the coarsened version of
      // this fab.
      const auto isects =
          activeRegion.intersections(amrex::coarsen(box, ratioToLev0));
      host_fill_fab(
          cellStatus[iLev], mfi, box,
          [&](MFIter&, int i, int j, int k, const Array4<int>& cellArr) {
            if (bit::is_lev_boundary(cellArr(i, j, k))) {
              IntVect iv0 =
                  amrex::coarsen(IntVect(AMREX_D_DECL(i, j, k)), ratioToLev0);
              // A ghost cell beyond a periodic face is the image of a cell on
              // the other side of the domain. Without the wrap, the ghost cells
              // of a refined level that are outside the level and beyond a
              // periodic face were marked as domain boundary, and the particles
              // moving into them were deleted.
              bool isWrapped = false;
              for (int iDim = 0; iDim < nDim; ++iDim) {
                if (!Geom(0).isPeriodic(iDim))
                  continue;
                const int lo0 = Geom(0).Domain().smallEnd(iDim);
                const int n0 = Geom(0).Domain().length(iDim);
                if (iv0[iDim] < lo0 || iv0[iDim] >= lo0 + n0) {
                  iv0[iDim] = lo0 + (((iv0[iDim] - lo0) % n0) + n0) % n0;
                  isWrapped = true;
                }
              }
              bool isInside = false;
              if (isWrapped) {
                isInside = activeRegion.contains(iv0);
              } else {
                for (const auto& isect : isects) {
                  if (isect.second.contains(iv0)) {
                    isInside = true;
                    break;
                  }
                }
              }
              if (!isInside) {
                bit::set_domain_boundary(cellArr(i, j, k));
              }
            }
          });
    }

    // Mark the cells that belong to the absorbing inner body (see #BODY).
    // The body is approximated by the union of the cells whose centers are
    // inside the body geometry, i.e., a staircase boundary with an error of
    // dx/2.
    if (use_body()) {
      const auto plo = Geom(iLev).ProbLoArray();
      const auto dx = Geom(iLev).CellSizeArray();
      const int activeDim = get_dim();
      host_fill(cellStatus[iLev], true,
                [&](MFIter&, int i, int j, int k, const Array4<int>& cellArr) {
                  Real xyz[nDim];
                  xyz[ix_] = plo[ix_] + (i + Real(0.5)) * dx[ix_];
                  if constexpr (nDim > 1)
                    xyz[iy_] = plo[iy_] + (j + Real(0.5)) * dx[iy_];
                  if constexpr (nDim > 2)
                    xyz[iz_] = plo[iz_] + (k + Real(0.5)) * dx[iz_];
                  if (innerBody.is_inside(xyz, activeDim)) {
                    bit::set_body(cellArr(i, j, k));
                  } else {
                    bit::set_not_body(cellArr(i, j, k));
                  }
                });

      // Split the body into a one-cell-thick surface layer, where the field
      // boundary condition acts, and the interior, where the fields are frozen
      // (E = 0 and B at its initial value).
      for (MFIter mfi(cellStatus[iLev]); mfi.isValid(); ++mfi) {
        const Box& box = mfi.validbox();
        const Array4<int>& cellArr = cellStatus[iLev][mfi].array();
        ParallelFor(box, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
          if (!bit::is_body(cellArr(i, j, k))) {
            bit::set_not_body_interior(cellArr(i, j, k));
            return;
          }

          bool isInterior = bit::is_body(cellArr(i - 1, j, k)) &&
                            bit::is_body(cellArr(i + 1, j, k));
          if (nDim > 1)
            isInterior = isInterior && bit::is_body(cellArr(i, j - 1, k)) &&
                         bit::is_body(cellArr(i, j + 1, k));
          if (nDim > 2)
            isInterior = isInterior && bit::is_body(cellArr(i, j, k - 1)) &&
                         bit::is_body(cellArr(i, j, k + 1));

          if (isInterior) {
            bit::set_body_interior(cellArr(i, j, k));
          } else {
            bit::set_not_body_interior(cellArr(i, j, k));
          }
        });
      }
      cellStatus[iLev].FillBoundary(Geom(iLev).periodicity());

      // Precompute outward surface normals on the one-cell-thick body surface
      // layer so GPU/OpenMP BC kernels never invoke host-only geometry.
      cellBodyNormal[iLev].setVal(0.0);
      {
        HostStaging<IArrayBox> statusStage(cellStatus[iLev], false);
        host_fill(
            cellBodyNormal[iLev], false,
            [&](MFIter& mfi, int i, int j, int k, const Array4<Real>& normArr) {
              const int st = cellStatus[iLev][mfi].const_array()(i, j, k);
              if (!bit::is_body(st) || bit::is_body_interior(st)) {
                normArr(i, j, k, 0) = 0.0;
                normArr(i, j, k, 1) = 0.0;
                normArr(i, j, k, 2) = 0.0;
                return;
              }
              Real xyz[nDim];
              xyz[ix_] = plo[ix_] + (i + Real(0.5)) * dx[ix_];
              if constexpr (nDim > 1)
                xyz[iy_] = plo[iy_] + (j + Real(0.5)) * dx[iy_];
              if constexpr (nDim > 2)
                xyz[iz_] = plo[iz_] + (k + Real(0.5)) * dx[iz_];
              const BodyQuery q = innerBody.query(xyz, activeDim);
              normArr(i, j, k, 0) = q.normal[0];
              normArr(i, j, k, 1) = q.normal[1];
              normArr(i, j, k, 2) = q.normal[2];
            });
      }
      cellBodyNormal[iLev].FillBoundary(Geom(iLev).periodicity());
      if (isFake2D && !cellBodyNormal[iLev].empty()) {
        for (MFIter mfi(cellBodyNormal[iLev]); mfi.isValid(); ++mfi) {
          const Box& box = mfi.fabbox();
          const Array4<Real>& normArr = cellBodyNormal[iLev][mfi].array();
          ParallelFor(box, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
            if (k < -1 || k > 1) {
              normArr(i, j, k, 0) = normArr(i, j, 0, 0);
              normArr(i, j, k, 1) = normArr(i, j, 0, 1);
              normArr(i, j, k, 2) = normArr(i, j, 0, 2);
            }
          });
        }
      }
    }

    // Set edge cells and find cells with 'is_refined' neighbors
    for (MFIter mfi(cellStatus[iLev]); mfi.isValid(); ++mfi) {
      const Box& box = mfi.validbox();
      const Array4<int>& cellArr = cellStatus[iLev][mfi].array();
      ParallelFor(box, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
        const int kmin = nDim > 2 ? k - 1 : k;
        const int kmax = nDim > 2 ? k + 1 : k;
        const bool notRefined = !bit::is_refined(cellArr(i, j, k));

        for (int kk = kmin; kk <= kmax; ++kk) {
          for (int jj = j - 1; jj <= j + 1; ++jj) {
            for (int ii = i - 1; ii <= i + 1; ++ii) {
              const int neighbor = cellArr(ii, jj, kk);
              if (bit::is_lev_boundary(neighbor)) {
                bit::set_lev_edge(cellArr(i, j, k));

                if (bit::is_domain_boundary(neighbor)) {
                  bit::set_domain_edge(cellArr(i, j, k));
                }
              }

              if (notRefined && bit::is_refined(neighbor)) {
                bit::set_refined_neighbour(cellArr(i, j, k));
              }
            }
          }
        }
      });
    }

    if (isFake2D) {
      // For the fake 2D cases, in the z-direction, only the first layer
      // ghost cells are filled in correctly by the method FillBoundary.
      if (!cellStatus[iLev].empty())
        for (MFIter mfi(cellStatus[iLev]); mfi.isValid(); ++mfi) {
          const Box& box = mfi.fabbox();
          const Array4<int>& cellArr = cellStatus[iLev][mfi].array();
          ParallelFor(box, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
            if (k < -1 || k > 1)
              cellArr(i, j, k) = cellArr(i, j, 0);
          });
        }
    }
  }
}

//============================================================================//
void Grid::update_node_status(const Vector<BoxArray>& cGridsOld) {
  std::string nameFunc = "Grid::update_node_status()";
  BL_PROFILE(nameFunc);

  for (int iLev = 0; iLev < n_lev(); iLev++) {
    if (nodeStatus[iLev].empty())
      continue;

    // Set default status for all nodes.
    for (MFIter mfi(nodeStatus[iLev]); mfi.isValid(); ++mfi) {
      const Box& box = mfi.fabbox();
      const auto& nodeArr = nodeStatus[iLev][mfi].array();
      ParallelFor(box, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
        bit::set_lev_boundary(nodeArr(i, j, k));
        bit::set_not_domain_boundary(nodeArr(i, j, k));
        bit::set_not_refined(nodeArr(i, j, k));
      });
    }

    BoxArray nodeBAOld;

    if (!cGridsOld.empty()) {
      nodeBAOld = convert(cGridsOld[iLev], IntVect(1));
    }

    // Set 'boundary', 'new' status.
    for (MFIter mfi(nodeStatus[iLev]); mfi.isValid(); ++mfi) {
      const Box& box = mfi.validbox();
      const auto& nodeArr = nodeStatus[iLev][mfi].array();
      ParallelFor(box, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
        // Not boundary cell
        bit::set_not_lev_boundary(nodeArr(i, j, k));

        // New active cell
        bit::set_new(nodeArr(i, j, k));
      });

      if (!nodeBAOld.empty()) {
        for (int b = 0, nb = nodeBAOld.size(); b < nb; ++b) {
          const Box isect = box & nodeBAOld[b];
          if (isect.ok()) {
            ParallelFor(isect,
                        [=] AMREX_GPU_DEVICE(int i, int j, int k)
                            noexcept { bit::set_not_new(nodeArr(i, j, k)); });
          }
        }
      }
    }

    nodeStatus[iLev].FillBoundary(Geom(iLev).periodicity());

    // Find domain boundary cells
    for (MFIter mfi(nodeStatus[iLev]); mfi.isValid(); ++mfi) {
      const Box& box = mfi.fabbox();

      host_fill_fab(
          nodeStatus[iLev], mfi, box,
          [&](MFIter&, int i, int j, int k, const Array4<int>& nodeArr) {
            if (bit::is_lev_boundary(nodeArr(i, j, k))) {
              Real xyz[nDim];
              Geom(iLev).LoNode({ AMREX_D_DECL(i, j, k) }, xyz);
              if (!is_inside_domain(xyz)) {
                bit::set_domain_boundary(nodeArr(i, j, k));
              }
            }
          });
    }

    // Mark the nodes inside the absorbing inner body (see #BODY). The
    // electric field is pinned to zero on these nodes.
    if (use_body()) {
      const auto plo = Geom(iLev).ProbLoArray();
      const auto dx = Geom(iLev).CellSizeArray();
      const int activeDim = get_dim();
      host_fill(nodeStatus[iLev], true,
                [&](MFIter&, int i, int j, int k, const Array4<int>& nodeArr) {
                  Real xyz[nDim];
                  xyz[ix_] = plo[ix_] + i * dx[ix_];
                  if constexpr (nDim > 1)
                    xyz[iy_] = plo[iy_] + j * dx[iy_];
                  if constexpr (nDim > 2)
                    xyz[iz_] = plo[iz_] + k * dx[iz_];
                  if (innerBody.is_inside(xyz, activeDim)) {
                    bit::set_body(nodeArr(i, j, k));
                  } else {
                    bit::set_not_body(nodeArr(i, j, k));
                  }
                });

      // A body node belongs to the frozen interior when all the cells around
      // it belong to the body interior, so that it only sees frozen cells.
      for (MFIter mfi(nodeStatus[iLev]); mfi.isValid(); ++mfi) {
        const Box& box = mfi.validbox();
        const Array4<int>& nodeArr = nodeStatus[iLev][mfi].array();
        const Array4<int const>& cellArr = cellStatus[iLev][mfi].array();
        ParallelFor(box, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
          if (!bit::is_body(nodeArr(i, j, k))) {
            bit::set_not_body_interior(nodeArr(i, j, k));
            return;
          }

          bool isInterior = true;
          for (int kk = (nDim > 2 ? -1 : 0); kk <= 0; ++kk) {
            for (int jj = (nDim > 1 ? -1 : 0); jj <= 0; ++jj) {
              for (int ii = -1; ii <= 0; ++ii) {
                if (!bit::is_body_interior(cellArr(i + ii, j + jj, k + kk))) {
                  isInterior = false;
                }
              }
            }
          }

          if (isInterior) {
            bit::set_body_interior(nodeArr(i, j, k));
          } else {
            bit::set_not_body_interior(nodeArr(i, j, k));
          }
        });
      }
      nodeStatus[iLev].FillBoundary(Geom(iLev).periodicity());

      nodeBodyNormal[iLev].setVal(0.0);
      {
        HostStaging<IArrayBox> statusStage(nodeStatus[iLev], false);
        host_fill(
            nodeBodyNormal[iLev], false,
            [&](MFIter& mfi, int i, int j, int k, const Array4<Real>& normArr) {
              const int st = nodeStatus[iLev][mfi].const_array()(i, j, k);
              if (!bit::is_body(st) || bit::is_body_interior(st)) {
                normArr(i, j, k, 0) = 0.0;
                normArr(i, j, k, 1) = 0.0;
                normArr(i, j, k, 2) = 0.0;
                return;
              }
              Real xyz[nDim];
              xyz[ix_] = plo[ix_] + i * dx[ix_];
              if constexpr (nDim > 1)
                xyz[iy_] = plo[iy_] + j * dx[iy_];
              if constexpr (nDim > 2)
                xyz[iz_] = plo[iz_] + k * dx[iz_];
              const BodyQuery q = innerBody.query(xyz, activeDim);
              normArr(i, j, k, 0) = q.normal[0];
              normArr(i, j, k, 1) = q.normal[1];
              normArr(i, j, k, 2) = q.normal[2];
            });
      }
      nodeBodyNormal[iLev].FillBoundary(Geom(iLev).periodicity());
      if (isFake2D && !nodeBodyNormal[iLev].empty()) {
        for (MFIter mfi(nodeBodyNormal[iLev]); mfi.isValid(); ++mfi) {
          const Box& box = mfi.fabbox();
          const Array4<Real>& normArr = nodeBodyNormal[iLev][mfi].array();
          ParallelFor(box, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
            if (k < 0 || k > 1) {
              normArr(i, j, k, 0) = normArr(i, j, 0, 0);
              normArr(i, j, k, 1) = normArr(i, j, 0, 1);
              normArr(i, j, k, 2) = normArr(i, j, 0, 2);
            }
          });
        }
      }
    }

    for (MFIter mfi(nodeStatus[iLev]); mfi.isValid(); ++mfi) {
      const Box& box = mfi.validbox();
      const Array4<int>& nodeArr = nodeStatus[iLev][mfi].array();
      const auto lo = lbound(box);
      const auto hi = ubound(box);

      { // Set 'owner' status
        const auto& cellBox = convert(box, { AMREX_D_DECL(0, 0, 0) });
        const auto& cell = cellStatus[iLev][mfi].array();
        int diMax = 0, diMin = -1;
        int djMax = 0, djMin = -1;
        int dkMax = 0, dkMin = -1;
        const int activeDim = get_dim();
        if (activeDim == 2) {
          dkMin = 0;
        }
        // Is the box the owner of this node?
        const bool isFake2DLoc = isFake2D;
        auto is_the_box_owner = [=] AMREX_GPU_HOST_DEVICE(int i, int j, int k) {
          for (int dk = dkMax; dk >= dkMin; dk--)
            for (int dj = djMax; dj >= djMin; dj--)
              for (int di = diMax; di >= diMin; di--) {
                if (!bit::is_lev_boundary(cell(i + di, j + dj, k + dk))) {
                  // Find the first CELL that shares this node.
                  if (cellBox.contains(
                          IntVect{ AMREX_D_DECL(i + di, j + dj, k + dk) })) {
                    return true;
                  } else {
                    return false;
                  }
                }
              }
          Abort("Error: something is wrong here!");
          return false;
        };

        ParallelFor(box, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
          if (!isFake2DLoc || k == lo.z) {
            if (i == lo.x || i == hi.x || j == lo.y || j == hi.y ||
                (activeDim == 3 && (k == lo.z || k == hi.z))) {
              // Block boundary nodes.
              if (is_the_box_owner(i, j, k)) {
                bit::set_owner(nodeArr(i, j, k));
              } else {
                bit::set_not_owner(nodeArr(i, j, k));
              }
            } else {
              // Nodes indside the box.
              bit::set_owner(nodeArr(i, j, k));
            }
          }
        });
      }

      // Set the 'edge' status
      // Q: But what is the edge node?
      // A: It is a node at the boundary of a level.
      ParallelFor(box, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
        const int kmin = nDim > 2 ? k - 1 : k;
        const int kmax = nDim > 2 ? k + 1 : k;

        for (int kk = kmin; kk <= kmax; ++kk) {
          for (int jj = j - 1; jj <= j + 1; ++jj) {
            for (int ii = i - 1; ii <= i + 1; ++ii) {
              if (bit::is_lev_boundary(nodeArr(ii, jj, kk))) {
                bit::set_lev_edge(nodeArr(i, j, k));

                if (bit::is_domain_boundary(nodeArr(ii, jj, kk))) {
                  bit::set_domain_edge(nodeArr(i, j, k));
                }
              }
            }
          }
        }
      });

      // Set the 'refined' status for nodes
      const auto& cell = cellStatus[iLev][mfi].array();
      ParallelFor(box, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
        const int kmin = nDim > 2 ? k - 1 : k;
        for (int kk = kmin; kk <= k; ++kk) {
          for (int jj = j - 1; jj <= j; ++jj) {
            for (int ii = i - 1; ii <= i; ++ii) {
              if (bit::is_refined(cell(ii, jj, kk))) {
                bit::set_refined(nodeArr(i, j, k));
              }
            }
          }
        }
      });
    }
  }
}

void Grid::write_mf(Vector<MultiFab>& mf, int nlev, std::string st,
                    Vector<std::string> var) {
  if (nlev == -1) {
    nlev = finest_level + 1;
  } else {
    nlev = nlev + 1;
  }
  Vector<const MultiFab*> tMF;
  tMF.reserve(nlev);
  for (int i = 0; i < nlev; ++i) {
    tMF.push_back(&mf[i]);
  }
  if (var.empty()) {
    var.reserve(mf[0].nComp());
    for (int i = 0; i < mf[0].nComp(); ++i) {
      var.push_back(std::to_string(i + 1));
    }
  }
  Vector<int> tmpVint(nlev + 1, 0);
  WriteMultiLevelPlotfile(st, nlev, tMF, var, geom, 0.0, tmpVint, ref_ratio);
}
