// The PIC region that changes during the run (#DYNAMICREGION): cells change
// from fluid to particles and back at the start of a step. The algorithm is in
// doc/Algorithm.tex, the plan and the results are in
// docs/plans/2026-12-26-dynamic-pic-region.md.
//
// At this time the fluids, E and the velocities of the particles are at t^n and
// the positions are at t^(n+1/2). Two properties of the exchange at the edge of
// the region (src/ParticlesInterface.cpp) have to stay exact:
//   A. The charge of a fluid cell is div(E) / (4 pi).
//   B. The charge of all particles in a connected part of the region is the sum
//      of div(E) / (4 pi) over its cells. The correction of Gauss's law only
//      moves particles inside the region, so it cannot repair the total.
// An initial plasma with a small net charge, for example from rounded input,
// has an error in both. The conversion keeps this error and spreads it evenly.

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <sstream>
#include <type_traits>

#include "GridUtility.h"
#include "MomentFluidKernels.h"
#include "Pic.h"
#include "Timer.h"

using namespace amrex;
using moment_fluid::corner_diff;
using moment_fluid::particle_tensor;
using moment_fluid::sym;

namespace {

// Smooth the moments of the cells that leave the region (change < 0) with the
// weights 1/4, 1/2, 1/4 in each direction. No moment crosses the faces to other
// cells, so all sums stay the same.
void smooth_leaving_cells(MultiFab& moments, const iMultiFab& change,
                          const Geometry& geom) {
  for (int d = 0; d < nDim; ++d) {
    if (geom.Domain().length(d) == 1)
      continue;
    moments.FillBoundary(geom.periodicity());
    const IntVect up = IntVect::TheDimensionVector(d);
    for (MFIter mfi(moments); mfi.isValid(); ++mfi) {
      FArrayBox oldFab(moments[mfi].box(), moments.nComp());
      oldFab.copy<RunOn::Host>(moments[mfi]);
      const Array4<Real const> old = oldFab.const_array();
      const Array4<Real> arr = moments[mfi].array();
      const Array4<int const> sign = change[mfi].const_array();
      LoopOnCpu(mfi.validbox(), moments.nComp(),
                [&](int i, int j, int k, int c) {
                  const IntVect cell{ AMREX_D_DECL(i, j, k) };
                  if (sign(cell) >= 0)
                    return;
                  for (const IntVect& next : { cell + up, cell - up })
                    if (sign(next) < 0)
                      arr(cell, c) += 0.25 * (old(next, c) - old(cell, c));
                });
    }
  }
}

// Sums over the cells of a block for the triggers. They have less noise than
// the cells, and J = curl(B) / (4 pi) has less than the current of the
// particles.
struct BlockSums {
  Real rho = 0.0, momentum[3] = { 0.0 }, p[6] = { 0.0 }, curlB[3] = { 0.0 };

  // state: density, velocity and pressure tensor in the cells.
  BlockSums(const Box& block, const Array4<Real const>& state,
            const Array4<Real const>& nodeB, const moment_fluid::InvDx& invDx) {
    LoopOnCpu(block, [&](int i, int j, int k) {
      rho += state(i, j, k, 0);
      for (int c = 0; c < 3; ++c) {
        const int c1 = (c + 1) % 3, c2 = (c + 2) % 3;
        momentum[c] += state(i, j, k, 0) * state(i, j, k, 1 + c);
        curlB[c] += corner_diff<0>(nodeB, i, j, k, c2, c1, invDx) -
                    corner_diff<0>(nodeB, i, j, k, c1, c2, invDx);
      }
      for (int c = 0; c < 6; ++c)
        p[c] += state(i, j, k, 4 + c);
    });
  }

  Real mean_pressure() const { return (p[0] + p[1] + p[2]) / 3.0; }
  Real thermal_speed() const { return std::sqrt(mean_pressure() / rho); }
  Real current() const {
    return std::hypot(curlB[0], curlB[1], curlB[2]) / fourPI;
  }
  // Root mean square of P / mean - I.
  Real anisotropy() const {
    const Real mean = mean_pressure();
    Real norm2 = 2.0 * (p[3] * p[3] + p[4] * p[4] + p[5] * p[5]);
    for (int c = 0; c < 3; ++c)
      norm2 += (p[c] - mean) * (p[c] - mean);
    return std::sqrt(norm2 / 3.0) / mean;
  }
};

// Mass, momentum, energy and thermal energy of electrons.
struct ElectronSums {
  Real mass = 0.0, momentum[3] = { 0.0, 0.0, 0.0 }, energy = 0.0, thermal = 0.0;

  // Add a fraction of the electrons of a cell with the moments m.
  void add(Real fraction, const Array4<Real const>& m, const IntVect& cell) {
    if (!(m(cell, 0) > 0.0))
      return;
    mass += fraction * m(cell, 0);
    for (int c = 0; c < 3; ++c) {
      const Real flow = m(cell, 1 + c), flux = m(cell, 4 + c);
      momentum[c] += fraction * flow;
      energy += fraction * 0.5 * flux;
      thermal += fraction * 0.5 * (flux - flow * flow / m(cell, 0));
    }
  }
  void add(Real fraction, const ElectronSums& other) {
    mass += fraction * other.mass;
    for (int c = 0; c < 3; ++c)
      momentum[c] += fraction * other.momentum[c];
    energy += fraction * other.energy;
    thermal += fraction * other.thermal;
  }
};

// Sums over the cells of a connected part of the new region. missing is the
// charge density that its particles lack, and edge are the electrons next to
// the leaving cells.
struct NewPart {
  Real missing = 0.0, nCell = 0.0;
  ElectronSums edge;
};

// The same for a part of the old region. absCharge is the charge without signs.
struct OldPart {
  Real missing = 0.0, absCharge = 0.0, nCell = 0.0, nLeaving = 0.0;

  // The error of property B. Every cell keeps its share, so the changes add up
  // to zero and no species gains mass.
  Real error_per_cell() const { return missing / nCell; }
};

// Add up a list of structures of Real over all processes.
template <class T> void sum_over_processes(Vector<T>& list) {
  static_assert(std::is_standard_layout_v<T> && sizeof(T) % sizeof(Real) == 0);
  // The region can vanish.
  if (!list.empty())
    ParallelDescriptor::ReduceRealSum(reinterpret_cast<Real*>(list.data()),
                                      list.size() * sizeof(T) / sizeof(Real));
}

// Change of the velocity and factor of the pressure tensor.
struct Compensation {
  Real kick[3] = { 0.0, 0.0, 0.0 }, heat = 1.0;
};

// The change of the leaving electrons that removes the momentum and energy of
// the added ones.
Compensation find_compensation(const ElectronSums& added,
                               const ElectronSums& leaving) {
  Compensation result;
  Real energy = added.energy;
  for (int c = 0; c < 3; ++c) {
    const Real du = -added.momentum[c] / leaving.mass;
    result.kick[c] = du;
    energy += du * (leaving.momentum[c] + 0.5 * leaving.mass * du);
  }
  result.heat = leaving.thermal > 0.0 ? 1.0 - energy / leaving.thermal : 0.0;
  if (!(result.heat > 0.5))
    Abort("#DYNAMICREGION: too little thermal energy in the cells that leave "
          "the PIC region. Use more particles per cell.");
  return result;
}

// Apply it to the moments of a cell.
void shift_and_heat(const Array4<Real>& m, const IntVect& cell,
                    const Compensation& change) {
  const Real rho = m(cell, 0);
  Real u0[3], u1[3];
  for (int c = 0; c < 3; ++c) {
    u0[c] = m(cell, 1 + c) / rho;
    u1[c] = u0[c] + change.kick[c];
    m(cell, 1 + c) = rho * u1[c];
  }
  for (int c = 0; c < 3; ++c)
    for (int d = c; d < 3; ++d) {
      Real& flux = m(cell, 4 + sym(c, d));
      flux = change.heat * (flux - rho * u0[c] * u0[d]) + rho * u1[c] * u1[d];
    }
}

} // namespace

//==========================================================
void Pic::define_pic_region(const Vector<std::shared_ptr<Shape> >& shapes) {
  // Without this check a mistyped name would silently give another region.
  if (momentFluidParam.picRegion != "none") {
    std::istringstream names(momentFluidParam.picRegion);
    std::string name;
    while (names >> name) {
      const bool isKnown =
          std::any_of(shapes.begin(), shapes.end(), [&](const auto& shape) {
            return shape->get_name() == name.substr(1);
          });
      if ((name[0] != '+' && name[0] != '-') || !isKnown)
        Abort("Invalid #PICREGION: '" + name +
              "' is not a + or - sign with the name of a #REGION.");
    }
  }

  const DynamicRegionParam& param = momentFluidParam.dynamicRegion;
  Array<Real, nDim3> speed;
  for (int d = 0; d < nDim3; ++d)
    speed[d] = param.velocity[d] * 1e3 * fi->get_Si2NoV();
  grid.pic_region().define(shapes, momentFluidParam.picRegion, Geom(0), param,
                           speed, tc->get_time());
}

//==========================================================
void Pic::save_restart_region(const std::string& prefix) const {
  const PicRegionMap& region = grid.pic_region();
  if (!region.is_dynamic() || !ParallelDescriptor::IOProcessor())
    return;
  std::ofstream file(prefix + "_picRegion.txt");
  file << region.to_string(tc->get_cycle()) << std::setprecision(17)
       << electronSpeed_ << "\n";
}

//==========================================================
void Pic::read_restart_region() {
  PicRegionMap& region = grid.pic_region();
  if (!region.is_dynamic())
    return;
  const std::string name =
      component + "/restartIN/" + gridName + "_picRegion.txt";
  if (!FileSystem::Exists(name))
    Abort("#DYNAMICREGION: the restart files are from a run without a dynamic "
          "region: " +
          name + " is missing.");
  Vector<char> text;
  ParallelDescriptor::ReadAndBcastFile(name, text);
  std::istringstream in(text.dataPtr());
  region.read(in, tc->get_cycle());
  // Older files end here. The next check finds the speed again.
  if (!(in >> electronSpeed_))
    electronSpeed_ = 0.0;
}

//==========================================================
// Density, velocity and pressure tensor of the electrons in all cells.
MultiFab Pic::get_electron_state() {
  const int iLev = 0;
  MomentFluid& fluid = *momentFluid;
  const int s = fluid.neutralizer();
  MultiFab state(boxArray(iLev), DistributionMap(iLev),
                 PicParticles::nFluidState, 0);
  fluid.get_tensor_state(s, nodeB[iLev], state);
  if (momentFluidParam.dynamicRegion.maxAnisotropy <= 0.0 ||
      fluid.n_moment(s) == 10)
    return state;

  // The state of a PIC cell has only the pressures of the fluid model. The
  // particles know the whole tensor, unless they are too few for a pressure.
  MultiFab moments(state.boxArray(), state.DistributionMap(), state.nComp(), 0);
  moments.setVal(0.0);
  parts[fluid.species_id(s)]->add_cell_moments(moments, iLev);
  for (MFIter mfi(state); mfi.isValid(); ++mfi) {
    const Array4<Real const> m = moments[mfi].const_array();
    const Array4<Real> a = state[mfi].array();
    LoopOnCpu(mfi.validbox(), [&](int i, int j, int k) {
      Real p[6];
      if (particle_tensor(m, i, j, k, p))
        for (int c = 0; c < 6; ++c)
          a(i, j, k, 4 + c) = p[c];
    });
  }
  return state;
}

//==========================================================
// Mark the blocks where a trigger fires. The electrons are the species with the
// largest charge per mass.
Vector<int> Pic::find_pic_triggers() {
  const PicRegionMap& region = grid.pic_region();
  const DynamicRegionParam& param = momentFluidParam.dynamicRegion;
  Vector<int> isMarked(region.n_block(), 0);
  if (!param.has_trigger())
    return isMarked;

  const int iLev = 0;
  const int s = momentFluid->neutralizer();
  const Real qom = std::abs(momentFluid->charge_per_mass(s));
  const Real toKelvin = std::pow(fi->get_No2SiV(), 2) *
                        fi->get_species_mass(momentFluid->species_id(s)) *
                        cProtonMassSI / cBoltzmannSI;
  const Box& domain = Geom(iLev).Domain();
  const auto invDx = Geom(iLev).InvCellSizeArray();
  const IntVect size = region.block_size();

  const MultiFab state = get_electron_state();
  Long nFired[3] = { 0, 0, 0 }, nLate = 0;
  electronSpeed_ = 0.0;
  for (MFIter mfi(state); mfi.isValid(); ++mfi) {
    const Box& box = mfi.validbox();
    const IntVect low = box.smallEnd() - domain.smallEnd();
    for (int d = 0; d < nDim; ++d)
      if (low[d] % size[d] != 0 || box.length(d) % size[d] != 0)
        Abort("#DYNAMICREGION: the size of every grid box must be a multiple "
              "of nCellBlock. Change nCellBlock or #MAXBLOCKSIZE.");
    const Array4<Real const> a = state[mfi].const_array();
    const Array4<Real const> b = nodeB[iLev][mfi].const_array();
    const Box blocks(IntVect(0), box.length() / size - 1);
    LoopOnCpu(blocks, [&](int iBlock, int jBlock, int kBlock) {
      const IntVect first =
          box.smallEnd() +
          IntVect{ AMREX_D_DECL(iBlock, jBlock, kBlock) } * size;
      const BlockSums block(Box(first, first + size - 1), a, b,
                            { AMREX_D_DECL(invDx[0], invDx[1], invDx[2]) });
      const Real thermalSpeed = block.thermal_speed();
      const Real te = block.mean_pressure() / block.rho * toKelvin;

      const bool isFired[3] = {
        param.maxDrift > 0.0 &&
            block.current() / (qom * block.rho * thermalSpeed) > param.maxDrift,
        param.maxAnisotropy > 0.0 && block.anisotropy() > param.maxAnisotropy,
        param.maxTe > 0.0 && te > param.maxTe
      };
      for (int t = 0; t < 3; ++t)
        nFired[t] += isFired[t];
      if (!isFired[0] && !isFired[1] && !isFired[2])
        return;
      isMarked[region.block_of(first)] = 1;
      nLate += particlesInitialized && !region.is_inside(first);
      // A direction with one cell has no buffer to cross.
      for (int d = 0; d < nDim; ++d)
        if (domain.length(d) > 1)
          electronSpeed_ = std::max(
              electronSpeed_,
              (std::abs(block.momentum[d]) / block.rho + thermalSpeed) *
                  invDx[d]);
    });
  }
  ParallelDescriptor::ReduceIntMax(isMarked.data(), isMarked.size());
  ParallelDescriptor::ReduceLongSum(nFired, 3);
  ParallelDescriptor::ReduceLongSum(nLate);
  ParallelDescriptor::ReduceRealMax(electronSpeed_);
  std::copy(nFired, nFired + 3, regionReport_.nFired);
  regionReport_.nLate += nLate;
  return isMarked;
}

//==========================================================
// The number of PIC cells on the busiest process over the mean.
Real Pic::region_imbalance() const {
  Long nCell = 0;
  const MultiFab& isFluid = momentFluid->fluid_mask();
  for (MFIter mfi(isFluid); mfi.isValid(); ++mfi) {
    const Array4<Real const> on = isFluid[mfi].const_array();
    LoopOnCpu(mfi.validbox(),
              [&](int i, int j, int k) { nCell += on(i, j, k) == 0.0; });
  }
  Long nMax = nCell;
  ParallelDescriptor::ReduceLongSum(nCell);
  ParallelDescriptor::ReduceLongMax(nMax);
  return nCell > 0 ? Real(nMax) * ParallelDescriptor::NProcs() / nCell : 1.0;
}

//==========================================================
bool Pic::find_first_pic_region() {
  PicRegionMap& region = grid.pic_region();
  if (!momentFluid || !region.is_dynamic() || is_grid_empty())
    return false;
  // A fluid in all cells. fill_new_cells() sets the fields and the fluid again.
  fill_new_fields();
  momentFluid->init_state(*fi, ic_.get(), centerB[0]);
  Vector<int> isMarked = find_pic_triggers();
  if (!region.update(tc->get_time(), tc->get_cycle(), isMarked))
    return false;
  momentFluid->change_region();
  return ParallelDescriptor::NProcs() > 1;
}

//==========================================================
void Pic::update_pic_region() {
  PicRegionMap& region = grid.pic_region();
  // The time and the cycle are those of the end of this step already.
  const long nStep = tc->get_cycle() - 1;
  if (region.is_time_to_check(nStep)) {
    timing_func("Pic::update_pic_region");
    if (ParallelDescriptor::NProcs() > 1 && balancedLoad_ == 0.0)
      balancedLoad_ = region_imbalance();
    Vector<int> isMarked = find_pic_triggers();
    if (region.update(tc->get_time() - tc->get_dt(), nStep, isMarked))
      convert_pic_cells();
  }
  // In every step, because an adaptive time step is not known yet when the
  // first cells are chosen, and it can grow after a check.
  const Real interval = momentFluidParam.dynamicRegion.dnCheck * tc->get_dt();
  regionReport_.nCellHot =
      std::max(regionReport_.nCellHot, electronSpeed_ * interval);
}

//==========================================================
// Convert the cells that entered or left the region in the last update of its
// map. fill_pic_cells() has set the state of the PIC cells to the moments of
// their particles.
void Pic::convert_pic_cells() {
  const PicRegionMap& region = grid.pic_region();
  const int iLev = 0;
  const BoxArray& ba = boxArray(iLev);
  const DistributionMapping& dm = DistributionMap(iLev);
  MomentFluid& fluid = *momentFluid;

  // 1 in the cells that enter the region and -1 in those that leave it.
  iMultiFab change(ba, dm, 1, 1);
  for (MFIter mfi(change); mfi.isValid(); ++mfi) {
    const Array4<int> sign = change[mfi].array();
    LoopOnCpu(mfi.fabbox(), [&](int i, int j, int k) {
      const IntVect cell{ AMREX_D_DECL(i, j, k) };
      sign(cell) = static_cast<int>(region.is_inside(cell)) -
                   static_cast<int>(region.was_inside(cell));
    });
  }

  // New particles with the mass, momentum and pressure tensor of the fluid.
  // Their positions are those at the half step already, so none of them leaves
  // its cell.
  for (int s = 0; s < fluid.n_species(); ++s) {
    MultiFab state(ba, dm, PicParticles::nFluidState, 0);
    fluid.get_tensor_state(s, nodeB[iLev], state);
    parts[fluid.species_id(s)]->sample_fluid_cells(state, change, iLev);
  }

  Vector<MultiFab> moments = take_leaving_cells(change);

  fluid.change_region();
  for (int s = 0; s < fluid.n_species(); ++s)
    fluid.fill_new_fluid_cells(s, nodeB[iLev], moments[s], change);
  fill_pic_cells();
  // The charge of the particles at the start of the step.
  sum_to_center(false);

  // Spread the work again if this can make it much more even.
  constexpr Real maxGrowth = 1.2;
  needsLoadBalance_ = ParallelDescriptor::NProcs() > 1 &&
                      region_imbalance() > maxGrowth * balancedLoad_;
}

//==========================================================
// Moments of the particles of every fluid in the cells, smooth in the cells
// that leave the region. Their noise would become waves of the fluid.
Vector<MultiFab> Pic::get_smooth_moments(const iMultiFab& change) {
  const int iLev = 0;
  constexpr int nSmooth = 2;
  Vector<MultiFab> moments(momentFluid->n_species());
  for (int s = 0; s < moments.size(); ++s) {
    moments[s].define(change.boxArray(), change.DistributionMap(),
                      PicParticles::nFluidState, 1);
    moments[s].setVal(0.0);
    parts[momentFluid->species_id(s)]->add_cell_moments(moments[s], iLev);
    for (int n = 0; n < nSmooth; ++n)
      smooth_leaving_cells(moments[s], change, Geom(iLev));
  }
  return moments;
}

//==========================================================
// Delete the particles of the leaving cells. Multiply the weights of the
// electrons in the edge cells of every part of the region by its factor.
void Pic::remove_leaving_particles(const iMultiFab& change,
                                   const iMultiFab& isEdge,
                                   const Vector<Real>& factor) {
  const int iLev = 0;
  const PicRegionMap& region = grid.pic_region();
  MultiFab weight(change.boxArray(), change.DistributionMap(), 1, 0);
  for (int s = 0; s < momentFluid->n_species(); ++s) {
    const bool isElectron = s == momentFluid->neutralizer();
    for (MFIter mfi(weight); mfi.isValid(); ++mfi) {
      const Array4<Real> w = weight[mfi].array();
      const Array4<int const> sign = change[mfi].const_array();
      const Array4<int const> edge = isEdge[mfi].const_array();
      LoopOnCpu(mfi.validbox(), [&](int i, int j, int k) {
        const IntVect cell{ AMREX_D_DECL(i, j, k) };
        if (sign(cell) < 0)
          w(cell) = 0.0;
        else
          w(cell) = isElectron && edge(cell) ? factor[region.part(cell)] : 1.0;
      });
    }
    parts[momentFluid->species_id(s)]->scale_weights(weight, iLev);
  }
}

//==========================================================
// Delete the particles of the cells that leave the region and return their
// moments for the fluids. Only the electrons change, or whatever species has
// the largest charge per mass:
//   A. In the leaving cells, their density changes until the charge is div(E) /
//      (4 pi). Velocity and temperature stay.
//   B. Every remaining part has lost or gained the opposite charge. The weights
//      of its electrons next to the leaving cells change by a common factor.
// Then the leaving electrons share the momentum and energy that this took, so
// mass, momentum and energy do not change.
Vector<MultiFab> Pic::take_leaving_cells(const iMultiFab& change) {
  const int iLev = 0;
  const BoxArray& ba = boxArray(iLev);
  const DistributionMapping& dm = DistributionMap(iLev);
  const PicRegionMap& region = grid.pic_region();
  const MomentFluid& fluid = *momentFluid;
  const int nFluid = fluid.n_species();
  const int iElectron = fluid.neutralizer();
  const Real qomElectron = fluid.charge_per_mass(iElectron);

  Vector<MultiFab> moments = get_smooth_moments(change);

  // The charge that every cell needs, first without its particles.
  MultiFab missing(ba, dm, 1, 0);
  div_node_to_center(nodeE[iLev], missing, Geom(iLev).InvCellSize());
  missing.mult(1.0 / fourPI);

  Vector<NewPart> newParts(region.n_part());
  Vector<OldPart> oldParts(region.n_old_part());
  iMultiFab isEdge(ba, dm, 1, 0);
  isEdge.setVal(0);
  for (MFIter mfi(missing); mfi.isValid(); ++mfi) {
    const Array4<Real> need = missing[mfi].array();
    const Array4<int const> sign = change[mfi].const_array();
    const Array4<int> edge = isEdge[mfi].array();
    const Array4<Real const> electron = moments[iElectron][mfi].const_array();
    LoopOnCpu(mfi.validbox(), [&](int i, int j, int k) {
      const IntVect cell{ AMREX_D_DECL(i, j, k) };
      const int iOld = region.old_part(cell);
      if (iOld < 0)
        return;
      OldPart& old = oldParts[iOld];
      for (int s = 0; s < nFluid; ++s) {
        const Real charge =
            fluid.charge_per_mass(s) * moments[s][mfi].const_array()(cell, 0);
        need(cell) -= charge;
        old.absCharge += std::abs(charge);
      }
      old.missing += need(cell);
      old.nCell += 1.0;
      if (sign(cell) < 0) {
        old.nLeaving += 1.0;
        return;
      }
      NewPart& part = newParts[region.part(cell)];
      part.missing += need(cell);
      part.nCell += 1.0;
      LoopOnCpu(Box(cell - 1, cell + 1), [&](int i2, int j2, int k2) {
        if (sign(i2, j2, k2) < 0)
          edge(cell) = 1;
      });
      if (edge(cell))
        part.edge.add(1.0, electron, cell);
    });
  }
  sum_over_processes(newParts);
  sum_over_processes(oldParts);

  for (const OldPart& old : oldParts)
    if (old.absCharge > 0.0)
      regionReport_.chargeError = std::max(
          regionReport_.chargeError, std::abs(old.missing) / old.absCharge);

  // What the changes of the weights and of the density add to the electrons of
  // every old part, and the electrons that leave.
  Vector<ElectronSums> added(oldParts.size()), leaving(oldParts.size());

  // Factors of the weights at the edge of every part.
  Vector<Real> factor(newParts.size(), 1.0);
  for (int p = 0; p < newParts.size(); ++p) {
    const NewPart& part = newParts[p];
    const int iOld = region.old_part_of(p);
    const OldPart& old = oldParts[iOld];
    if (old.nLeaving == 0.0)
      continue;
    const Real f = part.edge.mass > 0.0
                       ? (part.missing - old.error_per_cell() * part.nCell) /
                             (qomElectron * part.edge.mass)
                       : 1.0;
    if (!(std::abs(f) < 0.5))
      Abort("#DYNAMICREGION: too few electrons in the PIC region next to the "
            "cells that leave it. Use more particles per cell.");
    factor[p] = 1.0 + f;
    // One process counts the parts, because the sum over all processes follows.
    if (ParallelDescriptor::IOProcessor())
      added[iOld].add(f, part.edge);
  }

  // Density of the electrons in the leaving cells.
  Long nLeft = 0, nEntered = 0;
  Real maxChange = 0.0;
  for (MFIter mfi(missing); mfi.isValid(); ++mfi) {
    const Array4<Real const> need = missing[mfi].const_array();
    const Array4<int const> sign = change[mfi].const_array();
    const Array4<Real> m = moments[iElectron][mfi].array();
    LoopOnCpu(mfi.validbox(), [&](int i, int j, int k) {
      const IntVect cell{ AMREX_D_DECL(i, j, k) };
      nEntered += sign(cell) > 0;
      if (sign(cell) >= 0)
        return;
      ++nLeft;
      if (!(m(cell, 0) > 0.0)) {
        maxChange = 1.0;
        return;
      }
      const int p = region.old_part(cell);
      const Real f = (need(cell) - oldParts[p].error_per_cell()) /
                     (qomElectron * m(cell, 0));
      maxChange = std::max(maxChange, std::abs(f));
      added[p].add(f, m, cell);
      for (int c = 0; c < PicParticles::nFluidState; ++c)
        m(cell, c) *= 1.0 + f;
      leaving[p].add(1.0, m, cell);
    });
  }
  sum_over_processes(added);
  sum_over_processes(leaving);
  ParallelDescriptor::ReduceRealMax(maxChange);
  ParallelDescriptor::ReduceLongSum(nLeft);
  ParallelDescriptor::ReduceLongSum(nEntered);
  if (!(maxChange < 0.9))
    Abort("#DYNAMICREGION: too few electrons in a cell that leaves the PIC "
          "region. Use more particles per cell.");
  regionReport_.nEntered += nEntered;
  regionReport_.nLeft += nLeft;
  regionReport_.electronChange =
      std::max(regionReport_.electronChange, maxChange);

  // The leaving electrons take back the momentum and energy.
  Vector<Compensation> compensation(oldParts.size());
  for (int p = 0; p < oldParts.size(); ++p)
    if (oldParts[p].nLeaving > 0.0)
      compensation[p] = find_compensation(added[p], leaving[p]);
  for (MFIter mfi(change); mfi.isValid(); ++mfi) {
    const Array4<int const> sign = change[mfi].const_array();
    const Array4<Real> m = moments[iElectron][mfi].array();
    LoopOnCpu(mfi.validbox(), [&](int i, int j, int k) {
      const IntVect cell{ AMREX_D_DECL(i, j, k) };
      if (sign(cell) < 0)
        shift_and_heat(m, cell, compensation[region.old_part(cell)]);
    });
  }

  remove_leaving_particles(change, isEdge, factor);
  return moments;
}

//==========================================================
void Pic::report_pic_region() {
  RegionReport& r = regionReport_;
  const DynamicRegionParam& param = momentFluidParam.dynamicRegion;
  Print() << printPrefix << "PIC region: " << std::setprecision(3)
          << 100.0 * grid.pic_region().share() << "% of the cells, "
          << r.nEntered << " cells entered and " << r.nLeft
          << " left, largest change of the electron density "
          << r.electronChange << ", charge error " << r.chargeError
          << std::endl;
  if (param.has_trigger()) {
    Print() << printPrefix << "PIC triggers: " << std::setprecision(3)
            << r.nFired[0] << " blocks with a drift, " << r.nFired[1]
            << " with an anisotropy, " << r.nFired[2] << " with hot electrons, "
            << r.nLate << " times in a fluid block, electrons move "
            << r.nCellHot << " cells between two checks" << std::endl;
    if (r.nCellHot > param.nBuffer * param.nCellBlock)
      Print() << printPrefix
              << "WARNING: the electrons can cross the buffer of the PIC "
                 "region between two checks. Use a smaller dnCheck or a larger "
                 "nBuffer in #DYNAMICREGION."
              << std::endl;
  }
  // The next report shows the same blocks if there is no check until then.
  RegionReport next;
  std::copy(r.nFired, r.nFired + 3, next.nFired);
  r = next;
}
