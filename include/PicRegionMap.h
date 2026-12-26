#ifndef _PICREGIONMAP_H_
#define _PICREGIONMAP_H_

#include <string>

#include <AMReX_Array.H>
#include <AMReX_Geometry.H>
#include <AMReX_IntVect.H>
#include <AMReX_Vector.H>

#include "Constants.h"
#include "Regions.h"

// Input of #DYNAMICREGION.
struct DynamicRegionParam {
  bool use = false;
  // The region changes by whole blocks of nCellBlock cells in each direction.
  int nCellBlock = 4;
  // Number of steps between two checks.
  int dnCheck = 10;
  // Velocity of the shapes in #PICREGION in km/s.
  amrex::Array<amrex::Real, nDim3> velocity = { 0.0, 0.0, 0.0 };

  bool operator==(const DynamicRegionParam& in) const {
    return use == in.use && nCellBlock == in.nCellBlock &&
           dnCheck == in.dnCheck && velocity == in.velocity;
  }
};

// The cells with particles (#PICREGION). Every process can ask for every cell.
//
// A fixed region holds the cells whose centers are inside the given shapes. A
// dynamic region (#DYNAMICREGION) is a list of blocks of cells, which update()
// changes. Every process keeps the whole list, so all of them make the same
// changes without communication.
class PicRegionMap {
public:
  // speed: velocity of the shapes in code units. The blocks of a dynamic region
  // stay as they are if they exist already.
  void define(const Regions& shapesIn, const amrex::Geometry& geomIn,
              const DynamicRegionParam& paramIn,
              const amrex::Array<amrex::Real, nDim3>& speedIn,
              amrex::Real time);

  // False without #PICREGION: all cells can have particles.
  bool is_used() const { return !shapes.empty(); }
  bool is_dynamic() const { return is_used() && param.use; }
  bool is_time_to_check(long cycle) const {
    return is_dynamic() && cycle % param.dnCheck == 0;
  }

  // The index can be outside the domain, which is periodic.
  bool is_inside(const amrex::IntVect& cell) const {
    return is_dynamic() ? isInside[block_of(cell)] != 0 : is_in_shapes(cell);
  }

  //----------- Dynamic region only -----------------
  // Find the blocks for a new time. Returns false if none has changed.
  bool update(amrex::Real time);
  // Was the cell in the region before the last update()?
  bool was_inside(const amrex::IntVect& cell) const {
    return wasInside[block_of(cell)] != 0;
  }
  // Connected parts of the region, or -1 for a cell outside. Blocks that only
  // share a corner are connected, because particles can cross there. old_part()
  // counts the cells that were in the region before the last update() or are in
  // it now. A part of the region lies in one old part.
  int part(const amrex::IntVect& cell) const { return parts[block_of(cell)]; }
  int old_part(const amrex::IntVect& cell) const {
    return oldParts[block_of(cell)];
  }
  int old_part_of(int iPart) const { return oldPartOf[iPart]; }
  int n_part() const { return nPart; }
  int n_old_part() const { return nOldPart; }
  // Fraction of the cells in the region.
  amrex::Real share() const;

  // The blocks as text for the restart files.
  std::string to_string() const;
  void from_string(const std::string& text);

private:
  // Is the center of a cell in the shapes, which move by shift?
  bool is_in_shapes(const amrex::IntVect& cell) const;
  int block_of(const amrex::IntVect& cell) const;
  amrex::Vector<char> find_blocks(amrex::Real time);
  int find_parts(const amrex::Vector<char>& blocks,
                 amrex::Vector<int>& label) const;

  Regions shapes;
  amrex::Geometry geom;
  DynamicRegionParam param;
  amrex::Array<amrex::Real, nDim3> speed = { 0.0, 0.0, 0.0 };
  amrex::Array<amrex::Real, nDim3> shift = { 0.0, 0.0, 0.0 };

  // Cells per block and blocks of the domain in each direction.
  amrex::IntVect blockSize{ 1 }, nBlock{ 1 };
  amrex::Vector<char> isInside, wasInside;
  amrex::Vector<int> parts, oldParts, oldPartOf;
  int nPart = 0, nOldPart = 0;
};

#endif
