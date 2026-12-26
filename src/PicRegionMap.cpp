#include "PicRegionMap.h"

using namespace amrex;

//==========================================================
// The center of the cell decides.
bool PicRegionMap::is_inside(const IntVect& cell) const {
  const Box& domain = geom.Domain();
  Real xyz[nDim];
  for (int d = 0; d < nDim; ++d) {
    const int n = domain.length(d);
    const int m = (cell[d] - domain.smallEnd(d)) % n;
    xyz[d] = geom.CellCenter(domain.smallEnd(d) + (m < 0 ? m + n : m), d);
  }
  return shapes.is_inside(xyz);
}
