
#include <algorithm>
#include <numeric>
#include <vector>

#include <AMReX_MultiFab.H>

#include "FleksDistributionMap.h"

using namespace amrex;

namespace {
// Sum of the weights of every box.
Vector<Real> gather_box_sums(const MultiFab& weight) {
  LayoutData<Real> costld(weight.boxArray(), weight.DistributionMap());
  for (MFIter mfi(weight); mfi.isValid(); ++mfi) {
    costld[mfi] = weight[mfi].sum<RunOn::Device>(mfi.validbox(), 0);
  }
  Vector<Real> rcost(weight.size());
  ParallelDescriptor::GatherLayoutDataToVector(
      costld, rcost, ParallelContext::IOProcessorNumberSub());
  ParallelDescriptor::Bcast(rcost.data(), rcost.size(),
                            ParallelContext::IOProcessorNumberSub());
  return rcost;
}

Vector<Long> gather_weights_fleks(const MultiFab& weight) {
  BL_PROFILE("gather_weights_fleks");

  const Vector<Real> rcost = gather_box_sums(weight);
  Real wmax = *std::max_element(rcost.begin(), rcost.end());
  Real scale = (wmax == 0) ? 1.e9_rt : 1.e9_rt / wmax;
  Vector<Long> lcost(rcost.size());
  for (int i = 0; i < rcost.size(); ++i) {
    lcost[i] = static_cast<Long>(rcost[i] * scale) + 1L;
  }
  return lcost;
}
} // namespace

DistributionMapping FleksDistributionMap::make_balanced_map(
    BalanceMethod method, const MultiFab& weight, int nprocs, Real& eff,
    int nmax, bool sort) {
  BL_PROFILE("make_balanced_map_v1");

  Vector<Long> cost = gather_weights_fleks(weight);

  DistributionMapping r;

  switch (method) {
    case BalanceMethod::Knapsack:
      r.KnapSackProcessorMap(cost, nprocs, &eff, sort, nmax);
      break;
    case BalanceMethod::SFC:
      r.SFCProcessorMap(weight.boxArray(), cost, nprocs, eff, sort);
      break;
    default:
      Abort("Unknown BalanceMethod");
      break;
  }

  return r;
}

DistributionMapping FleksDistributionMap::make_balanced_map(
    BalanceMethod method, const MultiFab& weight, int nprocs,
    const Vector<int>& remap, Real& eff, int nmax, bool sort) {
  BL_PROFILE("make_balanced_map_v2");

  if (remap.size() != ParallelDescriptor::NProcs()) {
    Abort("ord.size()!=ParallelDescriptor::NProcs()");
  }

  DistributionMapping dm =
      make_balanced_map(method, weight, nprocs, eff, nmax, sort);

  Vector<int> pmapNew;
  pmapNew.resize(dm.size());

  const Vector<int>& pmap = dm.ProcessorMap();

  for (long i = 0; i < pmap.size(); ++i) {
    pmapNew[i] = remap[pmap[i]];
  }

  return DistributionMapping(pmapNew);
}

// A step alternates between loops over the particles and loops over all cells,
// and the processes wait for each other after both. So a process with many
// particles and few cells would wait as long as one with the reverse, even if
// the sum of their work is the same. Every process gets an equal part of both
// instead: first the boxes with particles, then the others to fill up the
// number of cells. Both follow the space-filling curve of AMReX.
DistributionMapping FleksDistributionMap::make_two_load_map(
    const MultiFab& cost, int nprocs) {
  BL_PROFILE("make_two_load_map");

  const BoxArray& ba = cost.boxArray();
  const Vector<Real> boxCost = gather_box_sums(cost);
  const std::vector<int> curve = makeSFC(ba, true, 1)[0];
  Vector<int> pmap(ba.size(), 0);

  // Cut the listed boxes into one piece per process with loads in proportion to
  // share. A box belongs to the piece that contains its center.
  auto assign = [&](const std::vector<int>& boxes, auto&& load,
                    const std::vector<Real>& share) {
    if (boxes.empty())
      return;
    Real total = 0.0;
    for (int i : boxes)
      total += load(i);
    const Real scale =
        total / std::accumulate(share.begin(), share.end(), Real(0.0));
    int proc = 0;
    Real done = 0.0, end = scale * share[0];
    for (int i : boxes) {
      const Real center = done + 0.5 * load(i);
      while (center > end && proc + 1 < nprocs)
        end += scale * share[++proc];
      pmap[i] = proc;
      done += load(i);
    }
  };

  std::vector<int> withCost, others;
  for (int i : curve)
    (boxCost[i] > 0.0 ? withCost : others).push_back(i);
  assign(
      withCost, [&](int i) { return boxCost[i]; },
      std::vector<Real>(nprocs, 1.0));

  auto n_cell = [&](int i) { return static_cast<Real>(ba[i].numPts()); };
  std::vector<Real> room(nprocs, static_cast<Real>(ba.numPts()) / nprocs);
  for (int i : withCost)
    room[pmap[i]] -= n_cell(i);
  for (Real& r : room)
    r = std::max(r, Real(0.0));
  assign(others, n_cell, room);

  return DistributionMapping(pmap);
}
