#ifndef _PICREGIONMAP_H_
#define _PICREGIONMAP_H_

#include <AMReX_Geometry.H>
#include <AMReX_IntVect.H>

#include "Regions.h"

// The cells with particles (#PICREGION). Every process can ask for every cell.
class PicRegionMap {
public:
  void define(const Regions& shapesIn, const amrex::Geometry& geomIn) {
    shapes = shapesIn;
    geom = geomIn;
  }

  // False without #PICREGION: all cells can have particles.
  bool is_used() const { return !shapes.empty(); }

  // The index can be outside the domain, which is periodic.
  bool is_inside(const amrex::IntVect& cell) const;

private:
  Regions shapes;
  amrex::Geometry geom;
};

#endif
