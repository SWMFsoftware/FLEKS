#ifndef _SHAPE_H_
#define _SHAPE_H_

#include <algorithm>
#include <cmath>
#include <limits>
#include <string>

#include <AMReX_Box.H>
#include <AMReX_IntVect.H>
#include <AMReX_RealBox.H>

#include "Constants.h"

// Abstract base class for shapes. All shapes should be defined in normalized
// units
class Shape {
public:
  virtual ~Shape() {}
  virtual bool is_inside(const amrex::Real* xyz) const = 0;

  // Signed distance (< 0 inside, > 0 outside) in activeDim dimensions.
  virtual amrex::Real signed_distance(const amrex::Real* xyz,
                                      int activeDim = nDim) const = 0;

  // Axis-aligned bounding box in code units (lo[3], hi[3]).
  virtual void get_bounds(amrex::Real lo[3], amrex::Real hi[3]) const = 0;

  std::string get_name() const { return name; }

protected:
  std::string name;
};

//=========== Box ===========//
class BoxShape : public Shape {
public:
  BoxShape(const std::string& nameIn, const amrex::Real* lo,
           const amrex::Real* hi) {
    name = nameIn;
    rb.setLo(lo);
    rb.setHi(hi);
  }

  BoxShape(const std::string& nameIn, amrex::RealBox& in) {
    name = nameIn;
    rb = in;
  }

  bool is_inside(const amrex::Real* xyz) const override {
    return rb.contains(xyz);
  }

  amrex::Real signed_distance(const amrex::Real* xyz,
                              int activeDim = nDim) const override {
    amrex::Real outD2 = 0.0;
    amrex::Real maxIn = std::numeric_limits<amrex::Real>::lowest();
    const int dim = std::min(activeDim, nDim);
    for (int i = 0; i < dim; ++i) {
      const amrex::Real d = std::max(rb.lo(i) - xyz[i], xyz[i] - rb.hi(i));
      maxIn = std::max(maxIn, d);
      if (d > 0.0)
        outD2 += d * d;
    }
    return (outD2 > 0.0) ? std::sqrt(outD2) : maxIn;
  }

  void get_bounds(amrex::Real lo[3], amrex::Real hi[3]) const override {
    for (int i = 0; i < 3; ++i) {
      if (i < nDim) {
        lo[i] = rb.lo(i);
        hi[i] = rb.hi(i);
      } else {
        lo[i] = 0.0;
        hi[i] = 0.0;
      }
    }
  }

private:
  amrex::RealBox rb;
};

//========== Sphere =========//
class Sphere : public Shape {
public:
  Sphere(const std::string& nameIn, const amrex::Real* c, amrex::Real r) {
    name = nameIn;

    radius = r;
    for (int i = 0; i < nDim; ++i)
      center[i] = c[i];
  }

  bool is_inside(const amrex::Real* xyz) const override {
    amrex::Real l2 = 0;

    for (int i = 0; i < nDim; ++i) {
      const amrex::Real delta = xyz[i] - center[i];
      l2 += delta * delta;
    }

    return l2 < radius * radius;
  }

  amrex::Real signed_distance(const amrex::Real* xyz,
                              int activeDim = nDim) const override {
    amrex::Real l2 = 0.0;
    const int dim = std::min(activeDim, nDim);
    for (int i = 0; i < dim; ++i) {
      const amrex::Real delta = xyz[i] - center[i];
      l2 += delta * delta;
    }
    return std::sqrt(l2) - radius;
  }

  void get_bounds(amrex::Real lo[3], amrex::Real hi[3]) const override {
    for (int i = 0; i < 3; ++i) {
      if (i < nDim) {
        lo[i] = center[i] - radius;
        hi[i] = center[i] + radius;
      } else {
        lo[i] = 0.0;
        hi[i] = 0.0;
      }
    }
  }

private:
  amrex::Real radius;
  amrex::Real center[nDim];
};

//========= Shell ==========//
class Shell : public Shape {
public:
  Shell(const std::string& nameIn, const amrex::Real* c, amrex::Real rInner,
        amrex::Real rOuter) {
    name = nameIn;

    radiusInner = rInner;
    radiusOuter = rOuter;
    for (int i = 0; i < nDim; ++i)
      center[i] = c[i];
  }

  bool is_inside(const amrex::Real* xyz) const override {
    amrex::Real l2 = 0;
    for (int i = 0; i < nDim; ++i) {
      const amrex::Real delta = xyz[i] - center[i];
      l2 += delta * delta;
    }
    const amrex::Real l = std::sqrt(l2);
    return l < radiusOuter && l > radiusInner;
  }

  amrex::Real signed_distance(const amrex::Real* xyz,
                              int activeDim = nDim) const override {
    amrex::Real l2 = 0.0;
    const int dim = std::min(activeDim, nDim);
    for (int i = 0; i < dim; ++i) {
      const amrex::Real delta = xyz[i] - center[i];
      l2 += delta * delta;
    }
    const amrex::Real l = std::sqrt(l2);
    return std::max(radiusInner - l, l - radiusOuter);
  }

  void get_bounds(amrex::Real lo[3], amrex::Real hi[3]) const override {
    for (int i = 0; i < 3; ++i) {
      if (i < nDim) {
        lo[i] = center[i] - radiusOuter;
        hi[i] = center[i] + radiusOuter;
      } else {
        lo[i] = 0.0;
        hi[i] = 0.0;
      }
    }
  }

private:
  amrex::Real radiusInner, radiusOuter;
  amrex::Real center[nDim];
};

//========= Paraboloid ==========//
class Paraboloid : public Shape {
public:
  // x = 0.5*h{[(y-y0)/r1]^2 + [(z-z0)/r2]^2} + x0
  // y = 0.5*h{[(z-z0)/r1]^2 + [(x-x0)/r2]^2} + y0
  // z = 0.5*h{[(x-x0)/r1]^2 + [(y-y0)/r2]^2} + z0
  Paraboloid(const std::string& nameIn, const amrex::Real* c, amrex::Real r1,
             amrex::Real r2, amrex::Real h, int axis) {
    name = nameIn;
    radius1 = r1;
    radius2 = r2;
    height = h;
    for (int i = 0; i < 3; ++i)
      center[i] = (i < nDim) ? c[i] : 0.0;

    iAxis = axis;
    ir1 = (iAxis + 1) % 3;
    ir2 = (iAxis + 2) % 3;
  }

  bool is_inside(const amrex::Real* xyz) const override {
    const amrex::Real xA = (iAxis < nDim) ? xyz[iAxis] : 0.0;
    const amrex::Real x1 = (ir1 < nDim) ? xyz[ir1] : 0.0;
    const amrex::Real x2 = (ir2 < nDim) ? xyz[ir2] : 0.0;
    const amrex::Real surface =
        0.5 * height *
            (std::pow((x1 - center[ir1]) / radius1, 2) +
             std::pow((x2 - center[ir2]) / radius2, 2)) +
        center[iAxis];

    const int signH = height > 0 ? 1 : -1;

    return (signH * (xA - surface) > 0) &&
           (signH * (xA - center[iAxis]) < signH * height);
  }

  amrex::Real signed_distance(const amrex::Real* xyz,
                              int activeDim = nDim) const override {
    const int dim = std::min(activeDim, nDim);
    const amrex::Real w = (iAxis < dim) ? (xyz[iAxis] - center[iAxis]) : 0.0;
    const amrex::Real u = (ir1 < dim) ? (xyz[ir1] - center[ir1]) : 0.0;
    const amrex::Real v = (ir2 < dim) ? (xyz[ir2] - center[ir2]) : 0.0;

    const amrex::Real fSurf =
        0.5 * height *
        ((u * u) / (radius1 * radius1) + (v * v) / (radius2 * radius2));
    const int signH = height > 0 ? 1 : -1;
    const amrex::Real gx = height * u / (radius1 * radius1);
    const amrex::Real gy = height * v / (radius2 * radius2);
    const amrex::Real gradNorm = std::sqrt(1.0 + gx * gx + gy * gy);
    const amrex::Real dSurf = -signH * (w - fSurf) / gradNorm;
    const amrex::Real dCap = signH * w - std::abs(height);
    return std::max(dSurf, dCap);
  }

  void get_bounds(amrex::Real lo[3], amrex::Real hi[3]) const override {
    lo[iAxis] = std::min(center[iAxis], center[iAxis] + height);
    hi[iAxis] = std::max(center[iAxis], center[iAxis] + height);
    const amrex::Real s = std::sqrt(2.0);
    lo[ir1] = center[ir1] - s * radius1;
    hi[ir1] = center[ir1] + s * radius1;
    lo[ir2] = center[ir2] - s * radius2;
    hi[ir2] = center[ir2] + s * radius2;
  }

private:
  int iAxis, ir1, ir2;
  amrex::Real radius1, radius2;
  amrex::Real center[3];
  amrex::Real height;
};

//========= Ellipsoid ==========//
class Ellipsoid : public Shape {
public:
  Ellipsoid(const std::string& nameIn, const amrex::Real* c,
            const amrex::Real* r) {
    name = nameIn;
    for (int i = 0; i < 3; ++i) {
      center[i] = (i < nDim) ? c[i] : 0.0;
      radii[i] = (i < nDim) ? r[i] : 1.0;
    }
  }

  bool is_inside(const amrex::Real* xyz) const override {
    amrex::Real q = 0.0;
    for (int i = 0; i < nDim; ++i) {
      const amrex::Real d = (xyz[i] - center[i]) / radii[i];
      q += d * d;
    }
    return q < 1.0;
  }

  amrex::Real signed_distance(const amrex::Real* xyz,
                              int activeDim = nDim) const override {
    amrex::Real closest[3];
    amrex::Real dist = 0.0;
    closest_point(xyz, activeDim, closest, dist);
    return dist;
  }

  void closest_point(const amrex::Real* xyz, int activeDim,
                     amrex::Real closest[3], amrex::Real& signedDist) const {
    const int dim = std::min(activeDim, nDim);
    amrex::Real y[3] = { 0.0, 0.0, 0.0 };
    amrex::Real s[3] = { 1.0, 1.0, 1.0 };
    amrex::Real a[3] = { 1.0, 1.0, 1.0 };
    amrex::Real quad = 0.0;
    amrex::Real aMin = std::numeric_limits<amrex::Real>::max();
    amrex::Real aMax = 0.0;
    int iMin = 0;
    for (int i = 0; i < dim; ++i) {
      const amrex::Real dx = xyz[i] - center[i];
      s[i] = (dx < 0.0) ? -1.0 : 1.0;
      y[i] = std::abs(dx);
      a[i] = radii[i];
      const amrex::Real ratio = y[i] / a[i];
      quad += ratio * ratio;
      if (a[i] < aMin) {
        aMin = a[i];
        iMin = i;
      }
      aMax = std::max(aMax, a[i]);
    }
    for (int i = 0; i < 3; ++i)
      closest[i] = (i < dim) ? center[i] : 0.0;

    if (quad == 0.0) {
      closest[iMin] = center[iMin] + aMin;
      signedDist = -aMin;
      return;
    }

    const bool inside = (quad < 1.0);

    // Check degenerate boundary case when all shortest-axis coords vanish.
    if (inside) {
      amrex::Real sumRest = 0.0;
      bool hasMinCoordZero = true;
      for (int i = 0; i < dim; ++i) {
        if (std::abs(a[i] - aMin) <= 1.0e-12 * aMax) {
          if (y[i] > 0.0)
            hasMinCoordZero = false;
        } else {
          const amrex::Real denom = a[i] * a[i] - aMin * aMin;
          const amrex::Real term = a[i] * y[i] / denom;
          sumRest += term * term;
        }
      }
      if (hasMinCoordZero && sumRest < 1.0) {
        amrex::Real d2 = 0.0;
        const amrex::Real qMin = aMin * std::sqrt(std::max(0.0, 1.0 - sumRest));
        bool usedMin = false;
        for (int i = 0; i < dim; ++i) {
          if (std::abs(a[i] - aMin) <= 1.0e-12 * aMax) {
            if (!usedMin) {
              closest[i] = center[i] + s[i] * qMin;
              d2 += qMin * qMin;
              usedMin = true;
            } else {
              closest[i] = center[i];
            }
          } else {
            const amrex::Real qi =
                a[i] * a[i] * y[i] / (a[i] * a[i] - aMin * aMin);
            closest[i] = center[i] + s[i] * qi;
            const amrex::Real delta = y[i] - qi;
            d2 += delta * delta;
          }
        }
        signedDist = -std::sqrt(d2);
        return;
      }
    }

    // Solve g(t) = sum_i (a_i * y_i / (a_i^2 + t))^2 - 1 = 0 by guarded
    // Newton-bisection.
    auto eval_g = [&](amrex::Real t, amrex::Real& dg) {
      amrex::Real g = -1.0;
      dg = 0.0;
      for (int i = 0; i < dim; ++i) {
        if (y[i] == 0.0)
          continue;
        const amrex::Real denom = a[i] * a[i] + t;
        const amrex::Real r = (a[i] * y[i]) / denom;
        g += r * r;
        dg -= 2.0 * r * r / denom;
      }
      return g;
    };

    amrex::Real tLo = 0.0;
    amrex::Real tHi = 0.0;
    if (inside) {
      amrex::Real maxAy = 0.0;
      amrex::Real aPole = aMax;
      for (int i = 0; i < dim; ++i) {
        if (y[i] > 0.0) {
          maxAy = std::max(maxAy, a[i] * y[i]);
          aPole = std::min(aPole, a[i]);
        }
      }
      tLo = -aPole * aPole + 1.0e-12 * aPole * maxAy;
      amrex::Real dgTmp = 0.0;
      while (eval_g(tLo, dgTmp) < 0.0) {
        tLo = 0.5 * (tLo - aPole * aPole);
      }
      tHi = 0.0;
    } else {
      tLo = 0.0;
      amrex::Real normAy = 0.0;
      for (int i = 0; i < dim; ++i)
        normAy += (a[i] * y[i]) * (a[i] * y[i]);
      tHi = std::sqrt(normAy);
      amrex::Real dgTmp = 0.0;
      while (eval_g(tHi, dgTmp) > 0.0) {
        tHi *= 2.0;
      }
    }

    amrex::Real t = 0.5 * (tLo + tHi);
    for (int iter = 0; iter < 40; ++iter) {
      amrex::Real dg = 0.0;
      const amrex::Real g = eval_g(t, dg);
      if (std::abs(g) < 1.0e-14 || (tHi - tLo) <= 1.0e-14 * (1.0 + std::abs(t)))
        break;
      if (g > 0.0)
        tLo = t;
      else
        tHi = t;
      const amrex::Real tNew = (dg != 0.0) ? (t - g / dg) : 0.5 * (tLo + tHi);
      if (tNew > tLo && tNew < tHi)
        t = tNew;
      else
        t = 0.5 * (tLo + tHi);
    }

    amrex::Real d2 = 0.0;
    for (int i = 0; i < dim; ++i) {
      if (y[i] == 0.0) {
        closest[i] = center[i];
        continue;
      }
      const amrex::Real qi = (a[i] * a[i] * y[i]) / (a[i] * a[i] + t);
      closest[i] = center[i] + s[i] * qi;
      const amrex::Real delta = y[i] - qi;
      d2 += delta * delta;
    }
    const amrex::Real dist = std::sqrt(d2);
    signedDist = inside ? -dist : dist;
  }

  void get_bounds(amrex::Real lo[3], amrex::Real hi[3]) const override {
    for (int i = 0; i < 3; ++i) {
      if (i < nDim) {
        lo[i] = center[i] - radii[i];
        hi[i] = center[i] + radii[i];
      } else {
        lo[i] = 0.0;
        hi[i] = 0.0;
      }
    }
  }

private:
  amrex::Real center[3];
  amrex::Real radii[3];
};

//========= Cylinder ==========//
class Cylinder : public Shape {
public:
  Cylinder(const std::string& nameIn, const amrex::Real* c, amrex::Real r,
           amrex::Real h, int axis) {
    name = nameIn;
    radius = r;
    height = h;
    iAxis = axis;
    ir1 = (iAxis + 1) % 3;
    ir2 = (iAxis + 2) % 3;
    for (int i = 0; i < 3; ++i)
      center[i] = (i < nDim) ? c[i] : 0.0;
  }

  bool is_inside(const amrex::Real* xyz) const override {
    return signed_distance(xyz, nDim) < 0.0;
  }

  amrex::Real signed_distance(const amrex::Real* xyz,
                              int activeDim = nDim) const override {
    const int dim = std::min(activeDim, nDim);
    const amrex::Real u = (ir1 < dim) ? (xyz[ir1] - center[ir1]) : 0.0;
    const amrex::Real v = (ir2 < dim) ? (xyz[ir2] - center[ir2]) : 0.0;
    const amrex::Real dr = std::sqrt(u * u + v * v) - radius;

    if (height <= 0.0 || (dim == 2 && iAxis == 2))
      return dr;

    const amrex::Real w = (iAxis < dim) ? (xyz[iAxis] - center[iAxis]) : 0.0;
    const amrex::Real da = std::abs(w) - 0.5 * height;
    const amrex::Real outD = std::hypot(std::max(dr, amrex::Real(0.0)),
                                        std::max(da, amrex::Real(0.0)));
    const amrex::Real inD = std::min(std::max(dr, da), amrex::Real(0.0));
    return outD + inD;
  }

  void get_bounds(amrex::Real lo[3], amrex::Real hi[3]) const override {
    const amrex::Real halfH =
        (height > 0.0) ? (0.5 * height) : amrex::Real(1.0e30);
    lo[iAxis] = center[iAxis] - halfH;
    hi[iAxis] = center[iAxis] + halfH;
    lo[ir1] = center[ir1] - radius;
    hi[ir1] = center[ir1] + radius;
    lo[ir2] = center[ir2] - radius;
    hi[ir2] = center[ir2] + radius;
  }

private:
  int iAxis, ir1, ir2;
  amrex::Real radius, height;
  amrex::Real center[3];
};

#endif
