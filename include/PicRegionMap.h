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
  // Number of blocks around a block where a trigger fires.
  int nBuffer = 1;
  // A block stays in the region for this number of steps after it was needed.
  int nHold = 100;
  // Triggers, 0 for none: the drift of the electrons over their thermal speed,
  // the anisotropy of their pressure, and their temperature in K.
  amrex::Real maxDrift = 0.3, maxAnisotropy = 0.0, maxTe = 0.0;
  // Velocity of the shapes in #PICREGION in km/s.
  amrex::Array<amrex::Real, nDim3> velocity = { 0.0, 0.0, 0.0 };

  bool has_trigger() const {
    return maxDrift > 0.0 || maxAnisotropy > 0.0 || maxTe > 0.0;
  }
  bool operator==(const DynamicRegionParam& in) const {
    return use == in.use && nCellBlock == in.nCellBlock &&
           dnCheck == in.dnCheck && nBuffer == in.nBuffer &&
           nHold == in.nHold && maxDrift == in.maxDrift &&
           maxAnisotropy == in.maxAnisotropy && maxTe == in.maxTe &&
           velocity == in.velocity;
  }
};

// The cells with particles (#PICREGION). Every process can ask for every cell.
//
// A fixed region holds the cells whose centers are inside the given shapes. A
// dynamic region (#DYNAMICREGION) is a list of blocks of cells, which update()
// changes. Every process keeps the whole list.
class PicRegionMap {
public:
  // regionStr: the input of #PICREGION. speed: velocity of the shapes in code
  // units. The blocks of a dynamic region stay as they are if they exist
  // already.
  void define(const amrex::Vector<std::shared_ptr<Shape> >& shapesIn,
              const std::string& regionStr, const amrex::Geometry& geomIn,
              const DynamicRegionParam& paramIn,
              const amrex::Array<amrex::Real, nDim3>& speedIn,
              amrex::Real time);

  // False without #PICREGION: all cells can have particles.
  bool is_used() const { return isUsed; }
  bool is_dynamic() const { return isUsed && param.use; }
  // Also in the first step.
  bool is_time_to_check(long cycle) const {
    return is_dynamic() && (cycle % param.dnCheck == 0 || !isChecked);
  }

  // The index can be outside the domain, which is periodic.
  bool is_inside(const amrex::IntVect& cell) const {
    return is_dynamic() ? isInside[block_of(cell)] != 0 : is_in_shapes(cell);
  }

  //----------- Dynamic region only -----------------
  // False before the first update().
  bool is_checked() const { return isChecked; }
  int n_block() const { return isInside.size(); }
  const amrex::IntVect& block_size() const { return blockSize; }
  // Index of the block that contains the cell.
  int block_of(const amrex::IntVect& cell) const;
  // Find the blocks for a new time. isMarked is 1 in the blocks where a trigger
  // has fired, on any process. Returns false if no block has changed.
  bool update(amrex::Real time, long cycle, amrex::Vector<int>& isMarked);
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

  // The blocks as text for the restart files after a step: -1 outside the
  // region, and the number of steps since the block was needed inside.
  std::string to_string(long cycle) const;
  void from_string(const std::string& text, long cycle);

private:
  // Is the center of a cell in the shapes, which move by shift?
  bool is_in_shapes(const amrex::IntVect& cell) const;
  bool is_moving() const;
  // Position of a block in every direction, and the other way round. The
  // position can be outside the domain, which is periodic.
  amrex::IntVect position(int block) const;
  int index(const amrex::IntVect& position) const;
  // Move the shapes and find the blocks that they touch.
  void find_shape_blocks(amrex::Real time);
  // Add nBuffer blocks on every side.
  void add_buffer(amrex::Vector<int>& blocks) const;
  int find_parts(const amrex::Vector<int>& blocks,
                 amrex::Vector<int>& label) const;

  bool isUsed = false;
  Regions shapes;
  amrex::Geometry geom;
  DynamicRegionParam param;
  amrex::Array<amrex::Real, nDim3> speed = { 0.0, 0.0, 0.0 };
  amrex::Array<amrex::Real, nDim3> shift = { 0.0, 0.0, 0.0 };

  // Cells per block and blocks of the domain in each direction.
  amrex::IntVect blockSize{ 1 }, nBlock{ 1 };
  // inShapes: the permanent part of the region.
  amrex::Vector<int> isInside, wasInside, inShapes;
  // The step in which a block was needed the last time.
  amrex::Vector<long> lastNeeded;
  bool isChecked = false;
  amrex::Vector<int> parts, oldParts, oldPartOf;
  int nPart = 0, nOldPart = 0;
};

#endif
