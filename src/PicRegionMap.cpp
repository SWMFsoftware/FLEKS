#include <cmath>
#include <sstream>

#include <AMReX_Loop.H>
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
void PicRegionMap::define(const Regions& shapesIn, const Geometry& geomIn,
                          const DynamicRegionParam& paramIn,
                          const Array<Real, nDim3>& speedIn, Real time) {
  shapes = shapesIn;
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
  isInside = find_blocks(time);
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
  int index = 0;
  for (int d = nDim - 1; d >= 0; --d) {
    const int i = positive_mod(cell[d] - domain.smallEnd(d), domain.length(d));
    index = index * nBlock[d] + i / blockSize[d];
  }
  return index;
}

//==========================================================
// The blocks with at least one cell in the shapes.
Vector<char> PicRegionMap::find_blocks(Real time) {
  for (int d = 0; d < nDim; ++d)
    shift[d] = speed[d] * time;
  Vector<char> blocks(AMREX_D_TERM(nBlock[0], *nBlock[1], *nBlock[2]), 0);
  LoopOnCpu(geom.Domain(), [&](int i, int j, int k) {
    const IntVect cell{ AMREX_D_DECL(i, j, k) };
    char& block = blocks[block_of(cell)];
    if (!block && is_in_shapes(cell))
      block = 1;
  });
  return blocks;
}

//==========================================================
bool PicRegionMap::update(Real time) {
  bool isMoving = false;
  for (int d = 0; d < nDim; ++d)
    isMoving = isMoving || speed[d] != 0.0;
  if (!isMoving)
    return false;
  Vector<char> blocks = find_blocks(time);
  if (blocks == isInside)
    return false;
  wasInside = std::move(isInside);
  isInside = std::move(blocks);

  Vector<char> both(isInside.size());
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
int PicRegionMap::find_parts(const Vector<char>& blocks,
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
      int rest = stack.back();
      stack.pop_back();
      IntVect at;
      for (int d = 0; d < nDim; ++d) {
        at[d] = rest % nBlock[d];
        rest /= nBlock[d];
      }
      LoopOnCpu(Box(at - 1, at + 1), [&](int i, int j, int k) {
        const IntVect next{ AMREX_D_DECL(i, j, k) };
        int index = 0;
        for (int d = nDim - 1; d >= 0; --d)
          index = index * nBlock[d] + positive_mod(next[d], nBlock[d]);
        if (blocks[index] && label[index] < 0) {
          label[index] = nLabel;
          stack.push_back(index);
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
  for (const char inside : isInside)
    sum += inside;
  return sum / isInside.size();
}

//==========================================================
std::string PicRegionMap::to_string() const {
  std::stringstream text;
  for (int d = 0; d < nDim; ++d)
    text << nBlock[d] << " ";
  text << "\n";
  for (int b = 0; b < isInside.size(); ++b)
    text << (isInside[b] ? '1' : '0') << ((b + 1) % nBlock[0] ? "" : "\n");
  return text.str();
}

//==========================================================
void PicRegionMap::from_string(const std::string& text) {
  std::stringstream in(text);
  bool isGood = true;
  for (int d = 0; d < nDim; ++d) {
    int n = 0;
    in >> n;
    isGood = isGood && n == nBlock[d];
  }
  char inside = '0';
  for (auto& block : isInside) {
    isGood = isGood && in >> inside && (inside == '0' || inside == '1');
    block = inside == '1';
  }
  if (!isGood)
    Abort("#DYNAMICREGION: the blocks in the restart files do not fit the "
          "grid. A restart needs the same nCellBlock.");
}
