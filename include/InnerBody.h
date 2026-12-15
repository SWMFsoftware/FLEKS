#ifndef _INNER_BODY_H_
#define _INNER_BODY_H_

#include <memory>
#include <string>

#include <AMReX_REAL.H>

#include "Constants.h"
#include "Regions.h"
#include "Shape.h"
#include "TriangleMesh.h"

enum class BodyType { None, Sphere, Box, Ellipsoid, Cylinder, Region, Mesh };

struct BodyQuery {
  amrex::Real signedDist = 1.0;
  amrex::Real normal[3] = { 0.0, 0.0, 0.0 };
  amrex::Real closest[3] = { 0.0, 0.0, 0.0 };
};

/**
 * @brief Geometry representation for the optional absorbing inner body (#BODY).
 *
 * Encapsulates sphere (fast path), box, ellipsoid, cylinder, #REGION CSG
 * expressions, and closed triangle meshes (.obj/.stl), exposing unified
 * inside/outside tests, bounding boxes, and signed-distance/normal queries.
 */
class InnerBody {
public:
  InnerBody() = default;

  bool is_active() const { return bodyType != BodyType::None; }
  BodyType type() const { return bodyType; }
  bool is_sphere() const { return bodyType == BodyType::Sphere; }

  amrex::Real get_sphere_radius() const {
    return (bodyType == BodyType::Sphere) ? sphereRadius : 0.0;
  }

  amrex::Real get_bounding_radius() const { return boundingRadius; }

  const amrex::Real* get_center() const { return center; }

  void get_bounds(amrex::Real lo[3], amrex::Real hi[3]) const {
    for (int d = 0; d < 3; ++d) {
      lo[d] = bbLo[d];
      hi[d] = bbHi[d];
    }
  }

  void set_sphere(const amrex::Real* c, amrex::Real radius);
  void set_box(const amrex::Real* lo, const amrex::Real* hi);
  void set_ellipsoid(const amrex::Real* c, const amrex::Real* radii);
  void set_cylinder(const amrex::Real* c, amrex::Real radius,
                    amrex::Real height, int iAxis);
  void set_region(const Regions& reg, const std::string& expr);
  void set_mesh(const std::string& fileName, amrex::Real scale,
                const amrex::Real* c, const amrex::Real* rotDeg);

  bool is_inside(const amrex::Real* loc, int activeDim) const;
  BodyQuery query(const amrex::Real* loc, int activeDim) const;
  std::string describe() const;

private:
  BodyType bodyType = BodyType::None;
  amrex::Real center[3] = { 0.0, 0.0, 0.0 };
  amrex::Real sphereRadius = 0.0;
  amrex::Real sphereRadius2 = 0.0;
  amrex::Real bbLo[3] = { 0.0, 0.0, 0.0 };
  amrex::Real bbHi[3] = { 0.0, 0.0, 0.0 };
  amrex::Real boundingRadius = 0.0;

  // Cylinder-specific parameters for exact analytic query.
  amrex::Real cylRadius = 0.0;
  amrex::Real cylHeight = 0.0;
  int cylAxis = 2;

  // Ellipsoid-specific parameters for description and analytic query.
  amrex::Real ellipRadii[3] = { 0.0, 0.0, 0.0 };

  std::shared_ptr<Shape> shape;
  std::shared_ptr<Ellipsoid> ellipsoidShape;
  Regions regions;
  std::string regionExpr;

  std::shared_ptr<TriangleMesh> mesh;
  std::string meshFile;
  amrex::Real meshScale = 1.0;
  amrex::Real meshRotDeg[3] = { 0.0, 0.0, 0.0 };

  void update_bounding_radius_from_box();
};

#endif
