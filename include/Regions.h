#ifndef _REGIONS_H_
#define _REGIONS_H_

#include <algorithm>
#include <cmath>
#include <limits>
#include <memory>
#include <sstream>

#include "Shape.h"

class Regions {
public:
  Regions() = default;

  Regions(const amrex::Vector<std::shared_ptr<Shape> >& in, std::string list) {
    define(in, list);
  }

  void define(const amrex::Vector<std::shared_ptr<Shape> >& in,
              std::string list) {
    shapes = in;

    includeList.clear();
    excludeList.clear();

    std::stringstream ss(list);
    std::string token;
    while (ss >> token) {
      token = amrex::trim(token);
      if (token[0] == '+') {
        includeList.push_back(token.substr(1));
      } else if (token[0] == '-') {
        excludeList.push_back(token.substr(1));
      }
    }
  }

  // Is the 'shape' in the 'list'?
  bool contains(const Shape* shape,
                const amrex::Vector<std::string>& list) const {
    bool doContain = false;

    for (const auto& l : list) {
      if (l == shape->get_name()) {
        doContain = true;
        break;
      }
    }

    return doContain;
  }

  // Is the 'shape' in the include list?
  bool is_include(const Shape* shape) const {
    return contains(shape, includeList);
  }

  // Is the 'shape' in the exclude list?
  bool is_exclude(const Shape* shape) const {
    return contains(shape, excludeList);
  }

  // Is the point 'xyz' inside the include list but outside the exclude list?
  bool is_inside(const amrex::Real* xyz) const {
    bool isIncluded = false;
    for (auto& shape : shapes) {
      if (is_include(shape.get()))
        isIncluded = shape->is_inside(xyz);

      if (isIncluded)
        break;
    }

    bool isExcluded = false;
    for (auto& shape : shapes) {
      if (is_exclude(shape.get()))
        isExcluded = shape->is_inside(xyz);

      if (isExcluded)
        break;
    }

    return isIncluded && !isExcluded;
  }

  bool empty() const { return includeList.empty(); }

  amrex::Real signed_distance(const amrex::Real* xyz,
                              int activeDim = nDim) const {
    if (includeList.empty())
      return std::numeric_limits<amrex::Real>::max();
    amrex::Real dIn = std::numeric_limits<amrex::Real>::max();
    for (const auto& shape : shapes) {
      if (is_include(shape.get()))
        dIn = std::min(dIn, shape->signed_distance(xyz, activeDim));
    }
    amrex::Real dExc = std::numeric_limits<amrex::Real>::lowest();
    for (const auto& shape : shapes) {
      if (is_exclude(shape.get()))
        dExc = std::max(dExc, -shape->signed_distance(xyz, activeDim));
    }
    return std::max(dIn, dExc);
  }

  void get_bounds(amrex::Real lo[3], amrex::Real hi[3]) const {
    bool any = false;
    for (int d = 0; d < 3; ++d) {
      lo[d] = std::numeric_limits<amrex::Real>::max();
      hi[d] = std::numeric_limits<amrex::Real>::lowest();
    }
    for (const auto& shape : shapes) {
      if (!is_include(shape.get()))
        continue;
      amrex::Real sLo[3], sHi[3];
      shape->get_bounds(sLo, sHi);
      for (int d = 0; d < 3; ++d) {
        lo[d] = std::min(lo[d], sLo[d]);
        hi[d] = std::max(hi[d], sHi[d]);
      }
      any = true;
    }
    if (!any) {
      for (int d = 0; d < 3; ++d) {
        lo[d] = 0.0;
        hi[d] = 0.0;
      }
    }
  }

  void normal(const amrex::Real* xyz, int activeDim, amrex::Real n[3],
              amrex::Real eps) const {
    const int dim = std::min(activeDim, nDim);
    amrex::Real pPlus[3] = { 0.0, 0.0, 0.0 };
    amrex::Real pMinus[3] = { 0.0, 0.0, 0.0 };
    for (int d = 0; d < dim; ++d) {
      pPlus[d] = xyz[d];
      pMinus[d] = xyz[d];
    }
    amrex::Real g[3] = { 0.0, 0.0, 0.0 };
    for (int d = 0; d < dim; ++d) {
      pPlus[d] = xyz[d] + eps;
      pMinus[d] = xyz[d] - eps;
      g[d] = (signed_distance(pPlus, activeDim) -
              signed_distance(pMinus, activeDim)) /
             (2.0 * eps);
      pPlus[d] = xyz[d];
      pMinus[d] = xyz[d];
    }
    const amrex::Real norm = std::sqrt(g[0] * g[0] + g[1] * g[1] + g[2] * g[2]);
    if (norm > 0.0) {
      for (int d = 0; d < 3; ++d)
        n[d] = (d < dim) ? (g[d] / norm) : 0.0;
    } else {
      for (int d = 0; d < 3; ++d)
        n[d] = 0.0;
    }
  }

private:
  amrex::Vector<std::shared_ptr<Shape> > shapes;
  amrex::Vector<std::string> includeList;
  amrex::Vector<std::string> excludeList;
};

#endif
