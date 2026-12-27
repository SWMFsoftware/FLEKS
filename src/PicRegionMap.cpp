#include <cmath>
#include <limits>
#include <sstream>

#include <AMReX_Loop.H>
#include <AMReX_ParallelDescriptor.H>
#include <AMReX_Print.H>

#include "PicRegionMap.h"

using namespace amrex;

namespace {

int positive_mod(int i, int n) {
  const int m = i % n;
  return m < 0 ? m + n : m;
}

} // namespace

//==========================================================
void PicRegionMap::define(const Vector<std::shared_ptr<Shape> >& shapesIn,
                          const std::string& regionStr, const Geometry& geomIn,
                          const DynamicRegionParam& paramIn,
                          const Array<Real, nDim3>& speedIn, Real time) {
  isUsed = !regionStr.empty();
  shapes.define(shapesIn, regionStr);
  geom = geomIn;
  param = paramIn;
  speed = speedIn;
  if (!is_dynamic() || !isInside.empty())
    return;

  for (int d = 0; d < nDim; ++d) {
    const int n = geom.Domain().length(d);
    // A direction with one cell (fake 2D) has one block.
    blockSize[d] = n > 1 ? param.nCellBlock : 1;
    if (n % blockSize[d] != 0)
      Abort("Invalid #DYNAMICREGION: the number of cells of the grid in each "
            "direction must be a multiple of nCellBlock = " +
            std::to_string(param.nCellBlock) + ".");
    nBlock[d] = n / blockSize[d];
  }
  find_shape_blocks(time);
  isInside = inShapes;
  lastNeeded.assign(isInside.size(), std::numeric_limits<long>::min() / 2);
}

//==========================================================
bool PicRegionMap::is_in_shapes(const IntVect& cell) const {
  const Box& domain = geom.Domain();
  Real xyz[nDim];
  for (int d = 0; d < nDim; ++d) {
    const int lo = domain.smallEnd(d);
    xyz[d] =
        geom.CellCenter(lo + positive_mod(cell[d] - lo, domain.length(d)), d);
    if (shift[d] != 0.0) {
      const Real x = xyz[d] - shift[d] - geom.ProbLo(d);
      const Real size = geom.ProbLength(d);
      xyz[d] = geom.ProbLo(d) + x - size * std::floor(x / size);
    }
  }
  return shapes.is_inside(xyz);
}

//==========================================================
int PicRegionMap::block_of(const IntVect& cell) const {
  const Box& domain = geom.Domain();
  IntVect at;
  for (int d = 0; d < nDim; ++d)
    at[d] = positive_mod(cell[d] - domain.smallEnd(d), domain.length(d)) /
            blockSize[d];
  return index(at);
}

//==========================================================
IntVect PicRegionMap::position(int block) const {
  IntVect at;
  for (int d = 0; d < nDim; ++d) {
    at[d] = block % nBlock[d];
    block /= nBlock[d];
  }
  return at;
}

//==========================================================
int PicRegionMap::index(const IntVect& position) const {
  int block = 0;
  for (int d = nDim - 1; d >= 0; --d)
    block = block * nBlock[d] + positive_mod(position[d], nBlock[d]);
  return block;
}

//==========================================================
bool PicRegionMap::is_moving() const {
  for (int d = 0; d < nDim; ++d)
    if (speed[d] != 0.0)
      return true;
  return false;
}

//==========================================================
// The blocks with at least one cell in the shapes. The processes share the
// work.
void PicRegionMap::find_shape_blocks(Real time) {
  for (int d = 0; d < nDim; ++d)
    shift[d] = speed[d] * time;
  inShapes.assign(AMREX_D_TERM(nBlock[0], *nBlock[1], *nBlock[2]), 0);
  if (shapes.empty())
    return;
  for (int b = ParallelDescriptor::MyProc(); b < inShapes.size();
       b += ParallelDescriptor::NProcs()) {
    const IntVect low = geom.Domain().smallEnd() + position(b) * blockSize;
    LoopOnCpu(Box(low, low + blockSize - 1), [&](int i, int j, int k) {
      if (!inShapes[b] && is_in_shapes({ AMREX_D_DECL(i, j, k) }))
        inShapes[b] = 1;
    });
  }
  ParallelDescriptor::ReduceIntMax(inShapes.data(), inShapes.size());
}

//==========================================================
void PicRegionMap::add_buffer(Vector<int>& blocks) const {
  for (int d = 0; d < nDim; ++d) {
    const Vector<int> old = blocks;
    for (int b = 0; b < old.size(); ++b)
      if (old[b])
        for (int n = -param.nBuffer; n <= param.nBuffer; ++n)
          blocks[index(position(b) + n * IntVect::TheDimensionVector(d))] = 1;
  }
}

//==========================================================
bool PicRegionMap::update(Real time, long cycle, Vector<int>& isMarked) {
  isChecked = true;
  if (is_moving())
    find_shape_blocks(time);
  add_buffer(isMarked);
  Vector<int> blocks(isInside.size());
  for (int b = 0; b < blocks.size(); ++b) {
    if (inShapes[b] || isMarked[b])
      lastNeeded[b] = cycle;
    blocks[b] =
        lastNeeded[b] == cycle || cycle - lastNeeded[b] < param.nHold ? 1 : 0;
  }
  if (blocks == isInside)
    return false;
  wasInside = std::move(isInside);
  isInside = std::move(blocks);

  Vector<int> both(isInside.size());
  for (int b = 0; b < both.size(); ++b)
    both[b] = isInside[b] || wasInside[b];
  nPart = find_parts(isInside, parts);
  nOldPart = find_parts(both, oldParts);
  oldPartOf.resize(nPart);
  for (int b = 0; b < parts.size(); ++b)
    if (parts[b] >= 0)
      oldPartOf[parts[b]] = oldParts[b];
  return true;
}

//==========================================================
// Number the connected parts. Returns their number.
int PicRegionMap::find_parts(const Vector<int>& blocks,
                             Vector<int>& label) const {
  label.assign(blocks.size(), -1);
  int nLabel = 0;
  Vector<int> stack;
  for (int first = 0; first < blocks.size(); ++first) {
    if (!blocks[first] || label[first] >= 0)
      continue;
    label[first] = nLabel;
    stack.push_back(first);
    while (!stack.empty()) {
      const IntVect at = position(stack.back());
      stack.pop_back();
      LoopOnCpu(Box(at - 1, at + 1), [&](int i, int j, int k) {
        const int next = index({ AMREX_D_DECL(i, j, k) });
        if (blocks[next] && label[next] < 0) {
          label[next] = nLabel;
          stack.push_back(next);
        }
      });
    }
    ++nLabel;
  }
  return nLabel;
}

//==========================================================
Real PicRegionMap::share() const {
  Real sum = 0.0;
  for (const int inside : isInside)
    sum += inside;
  return sum / isInside.size();
}

//==========================================================
std::string PicRegionMap::to_string(long cycle) const {
  std::stringstream text;
  for (int d = 0; d < nDim; ++d)
    text << nBlock[d] << " ";
  text << "\n";
  for (int b = 0; b < isInside.size(); ++b)
    text << (isInside[b] ? cycle - lastNeeded[b] : -1)
         << ((b + 1) % nBlock[0] ? " " : "\n");
  return text.str();
}

//==========================================================
void PicRegionMap::from_string(const std::string& text, long cycle) {
  std::stringstream in(text);
  bool isGood = true;
  for (int d = 0; d < nDim; ++d) {
    int n = 0;
    in >> n;
    isGood = isGood && n == nBlock[d];
  }
  for (int b = 0; b < isInside.size(); ++b) {
    long nStep = -1;
    isGood = isGood && in >> nStep;
    isInside[b] = nStep >= 0;
    if (isInside[b])
      lastNeeded[b] = cycle - nStep;
  }
  if (!isGood)
    Abort("#DYNAMICREGION: the blocks in the restart files do not fit the "
          "grid. A restart needs the same nCellBlock.");
  isChecked = true;
}
