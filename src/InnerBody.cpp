#include <algorithm>
#include <cmath>
#include <limits>
#include <sstream>

#include "InnerBody.h"

using namespace amrex;

namespace {

inline void project_normal_to_active_dim(Real n[3], int activeDim) {
  if (activeDim < 3) {
    n[2] = 0.0;
    const Real n2 = n[0] * n[0] + n[1] * n[1];
    if (n2 > 1.0e-24) {
      const Real invN = 1.0 / std::sqrt(n2);
      n[0] *= invN;
      n[1] *= invN;
    } else {
      n[0] = 0.0;
      n[1] = 0.0;
    }
  }
}

} // namespace

//==========================================================
void InnerBody::update_bounding_radius_from_box() {
  Real r2Max = 0.0;
  for (int d = 0; d < 3; ++d) {
    const Real dLo = std::abs(bbLo[d] - center[d]);
    const Real dHi = std::abs(bbHi[d] - center[d]);
    const Real dm = std::max(dLo, dHi);
    r2Max += dm * dm;
  }
  boundingRadius = std::sqrt(r2Max);
}

//==========================================================
void InnerBody::set_sphere(const Real* c, Real radius) {
  bodyType = BodyType::Sphere;
  sphereRadius = radius;
  sphereRadius2 = radius * radius;
  boundingRadius = radius;
  shape.reset();
  ellipsoidShape.reset();
  mesh.reset();
  regionExpr.clear();
  for (int d = 0; d < 3; ++d) {
    center[d] = (c != nullptr && d < nDim) ? c[d] : 0.0;
    bbLo[d] = (d < nDim) ? (center[d] - radius) : 0.0;
    bbHi[d] = (d < nDim) ? (center[d] + radius) : 0.0;
  }
}

//==========================================================
void InnerBody::set_box(const Real* lo, const Real* hi) {
  bodyType = BodyType::Box;
  sphereRadius = 0.0;
  sphereRadius2 = 0.0;
  ellipsoidShape.reset();
  mesh.reset();
  regionExpr.clear();
  for (int d = 0; d < 3; ++d) {
    bbLo[d] = (d < nDim) ? lo[d] : 0.0;
    bbHi[d] = (d < nDim) ? hi[d] : 0.0;
    center[d] = 0.5 * (bbLo[d] + bbHi[d]);
  }
  shape = std::make_shared<BoxShape>("body_box", bbLo, bbHi);
  update_bounding_radius_from_box();
}

//==========================================================
void InnerBody::set_ellipsoid(const Real* c, const Real* radii) {
  bodyType = BodyType::Ellipsoid;
  sphereRadius = 0.0;
  sphereRadius2 = 0.0;
  mesh.reset();
  regionExpr.clear();
  for (int d = 0; d < 3; ++d) {
    center[d] = (c != nullptr && d < nDim) ? c[d] : 0.0;
    ellipRadii[d] = (d < nDim) ? radii[d] : 1.0;
  }
  ellipsoidShape =
      std::make_shared<Ellipsoid>("body_ellipsoid", center, ellipRadii);
  shape = ellipsoidShape;
  shape->get_bounds(bbLo, bbHi);
  boundingRadius = 0.0;
  for (int d = 0; d < nDim; ++d)
    boundingRadius = std::max(boundingRadius, ellipRadii[d]);
}

//==========================================================
void InnerBody::set_cylinder(const Real* c, Real radius, Real height,
                             int iAxis) {
  bodyType = BodyType::Cylinder;
  sphereRadius = 0.0;
  sphereRadius2 = 0.0;
  cylRadius = radius;
  cylHeight = height;
  cylAxis = iAxis;
  ellipsoidShape.reset();
  mesh.reset();
  regionExpr.clear();
  for (int d = 0; d < 3; ++d)
    center[d] = (c != nullptr && d < nDim) ? c[d] : 0.0;
  shape = std::make_shared<Cylinder>("body_cylinder", center, radius, height,
                                     iAxis);
  shape->get_bounds(bbLo, bbHi);
  update_bounding_radius_from_box();
}

//==========================================================
void InnerBody::set_region(const Regions& reg, const std::string& expr) {
  bodyType = BodyType::Region;
  sphereRadius = 0.0;
  sphereRadius2 = 0.0;
  shape.reset();
  ellipsoidShape.reset();
  mesh.reset();
  regions = reg;
  regionExpr = expr;
  regions.get_bounds(bbLo, bbHi);
  for (int d = 0; d < 3; ++d)
    center[d] = 0.5 * (bbLo[d] + bbHi[d]);
  update_bounding_radius_from_box();
}

//==========================================================
void InnerBody::set_mesh(const std::string& fileName, Real scale, const Real* c,
                         const Real* rotDeg) {
  bodyType = BodyType::Mesh;
  sphereRadius = 0.0;
  sphereRadius2 = 0.0;
  shape.reset();
  ellipsoidShape.reset();
  regionExpr.clear();
  meshFile = fileName;
  meshScale = scale;
  for (int d = 0; d < 3; ++d) {
    center[d] = (c != nullptr && d < nDim) ? c[d] : 0.0;
    meshRotDeg[d] = (rotDeg != nullptr) ? rotDeg[d] : 0.0;
  }
  mesh = std::make_shared<TriangleMesh>();
  mesh->load_from_file(meshFile, meshScale, center, meshRotDeg);
  mesh->get_bounds(bbLo, bbHi);
  boundingRadius = mesh->bounding_radius();
}

//==========================================================
bool InnerBody::is_inside(const Real* loc, int activeDim) const {
  if (bodyType == BodyType::None)
    return false;

  if (bodyType == BodyType::Sphere) {
    Real r2 = 0.0;
    for (int i = 0; i < activeDim; ++i) {
      const Real delta = loc[i] - center[i];
      r2 += delta * delta;
    }
    return r2 < sphereRadius2;
  }

  // O(1) AABB early-out over active dimensions.
  for (int i = 0; i < activeDim; ++i) {
    if (loc[i] < bbLo[i] || loc[i] > bbHi[i])
      return false;
  }

  switch (bodyType) {
    case BodyType::Box:
    case BodyType::Ellipsoid:
    case BodyType::Cylinder:
      return shape->signed_distance(loc, activeDim) < 0.0;
    case BodyType::Region:
      return regions.signed_distance(loc, activeDim) < 0.0;
    case BodyType::Mesh: {
      Real p3[3] = { loc[0], Real(0.0), center[2] };
      if constexpr (nDim > 1)
        p3[1] = loc[1];
      if constexpr (nDim > 2) {
        if (activeDim > 2)
          p3[2] = loc[2];
      }
      return mesh->is_inside(p3);
    }
    default:
      return false;
  }
}

//==========================================================
BodyQuery InnerBody::query(const Real* loc, int activeDim) const {
  BodyQuery q;
  if (bodyType == BodyType::None)
    return q;

  const int dim = std::min(activeDim, nDim);

  switch (bodyType) {
    case BodyType::Sphere: {
      Real dr[3] = { 0.0, 0.0, 0.0 };
      Real r2 = 0.0;
      for (int d = 0; d < dim; ++d) {
        dr[d] = loc[d] - center[d];
        r2 += dr[d] * dr[d];
      }
      const Real r = std::sqrt(r2);
      q.signedDist = r - sphereRadius;
      if (r > 0.0) {
        const Real invR = 1.0 / r;
        for (int d = 0; d < dim; ++d) {
          q.normal[d] = dr[d] * invR;
          q.closest[d] = center[d] + sphereRadius * q.normal[d];
        }
      } else {
        for (int d = 0; d < dim; ++d)
          q.closest[d] = center[d];
      }
      break;
    }
    case BodyType::Box: {
      bool inside = true;
      Real outD2 = 0.0;
      Real bestInDist = std::numeric_limits<Real>::max();
      int bestInAxis = 0;
      Real bestInSign = -1.0;

      for (int d = 0; d < dim; ++d) {
        if (loc[d] < bbLo[d]) {
          inside = false;
          q.closest[d] = bbLo[d];
          const Real delta = bbLo[d] - loc[d];
          outD2 += delta * delta;
        } else if (loc[d] > bbHi[d]) {
          inside = false;
          q.closest[d] = bbHi[d];
          const Real delta = loc[d] - bbHi[d];
          outD2 += delta * delta;
        } else {
          q.closest[d] = loc[d];
          const Real dLo = loc[d] - bbLo[d];
          const Real dHi = bbHi[d] - loc[d];
          if (dLo < bestInDist) {
            bestInDist = dLo;
            bestInAxis = d;
            bestInSign = -1.0;
          }
          if (dHi < bestInDist) {
            bestInDist = dHi;
            bestInAxis = d;
            bestInSign = 1.0;
          }
        }
      }

      if (inside) {
        q.signedDist = -bestInDist;
        q.closest[bestInAxis] =
            (bestInSign < 0.0) ? bbLo[bestInAxis] : bbHi[bestInAxis];
        q.normal[bestInAxis] = bestInSign;
      } else if (outD2 > 0.0) {
        const Real dist = std::sqrt(outD2);
        q.signedDist = dist;
        const Real invD = 1.0 / dist;
        for (int d = 0; d < dim; ++d)
          q.normal[d] = (loc[d] - q.closest[d]) * invD;
      } else {
        // Exactly on box boundary.
        q.signedDist = 0.0;
        q.normal[bestInAxis] = bestInSign;
      }
      break;
    }
    case BodyType::Ellipsoid: {
      ellipsoidShape->closest_point(loc, activeDim, q.closest, q.signedDist);
      const Real dist = std::abs(q.signedDist);
      if (dist > 1.0e-12 * std::max(Real(1.0), boundingRadius)) {
        const Real sign = (q.signedDist < 0.0) ? -1.0 : 1.0;
        const Real invD = sign / dist;
        for (int d = 0; d < dim; ++d)
          q.normal[d] = (loc[d] - q.closest[d]) * invD;
      } else {
        Real g2 = 0.0;
        for (int d = 0; d < dim; ++d) {
          q.normal[d] = (loc[d] - center[d]) / (ellipRadii[d] * ellipRadii[d]);
          g2 += q.normal[d] * q.normal[d];
        }
        if (g2 > 0.0) {
          const Real invG = 1.0 / std::sqrt(g2);
          for (int d = 0; d < dim; ++d)
            q.normal[d] *= invG;
        }
      }
      break;
    }
    case BodyType::Cylinder: {
      const int ir1 = (cylAxis + 1) % 3;
      const int ir2 = (cylAxis + 2) % 3;
      const Real u = (ir1 < dim) ? (loc[ir1] - center[ir1]) : 0.0;
      const Real v = (ir2 < dim) ? (loc[ir2] - center[ir2]) : 0.0;
      const Real ru = std::hypot(u, v);
      const Real dr = ru - cylRadius;

      const bool useAxial =
          (cylHeight > 0.0) && !(activeDim == 2 && cylAxis == 2);
      const Real w =
          (useAxial && cylAxis < dim) ? (loc[cylAxis] - center[cylAxis]) : 0.0;
      const Real da = useAxial ? (std::abs(w) - 0.5 * cylHeight)
                               : -std::numeric_limits<Real>::max();

      Real ur1 = 0.0, ur2 = 0.0;
      if (ru > 0.0) {
        ur1 = u / ru;
        ur2 = v / ru;
      } else if (ir1 < dim) {
        ur1 = 1.0;
      } else if (ir2 < dim) {
        ur2 = 1.0;
      }

      if (dr > 0.0 && da > 0.0) {
        const Real dist = std::hypot(dr, da);
        const Real sw = (w >= 0.0) ? 1.0 : -1.0;
        q.signedDist = dist;
        if (ir1 < dim)
          q.closest[ir1] = center[ir1] + cylRadius * ur1;
        if (ir2 < dim)
          q.closest[ir2] = center[ir2] + cylRadius * ur2;
        if (cylAxis < dim)
          q.closest[cylAxis] = center[cylAxis] + sw * 0.5 * cylHeight;
        const Real invD = 1.0 / dist;
        if (ir1 < dim)
          q.normal[ir1] = dr * ur1 * invD;
        if (ir2 < dim)
          q.normal[ir2] = dr * ur2 * invD;
        if (cylAxis < dim)
          q.normal[cylAxis] = sw * da * invD;
      } else if (dr >= da) {
        q.signedDist = dr;
        if (ir1 < dim) {
          q.closest[ir1] = center[ir1] + cylRadius * ur1;
          q.normal[ir1] = ur1;
        }
        if (ir2 < dim) {
          q.closest[ir2] = center[ir2] + cylRadius * ur2;
          q.normal[ir2] = ur2;
        }
        if (cylAxis < dim) {
          q.closest[cylAxis] = center[cylAxis] + w;
          q.normal[cylAxis] = 0.0;
        }
      } else {
        const Real sw = (w >= 0.0) ? 1.0 : -1.0;
        q.signedDist = da;
        if (ir1 < dim)
          q.closest[ir1] = center[ir1] + u;
        if (ir2 < dim)
          q.closest[ir2] = center[ir2] + v;
        if (cylAxis < dim) {
          q.closest[cylAxis] = center[cylAxis] + sw * 0.5 * cylHeight;
          q.normal[cylAxis] = sw;
        }
      }
      break;
    }
    case BodyType::Region: {
      q.signedDist = regions.signed_distance(loc, activeDim);
      const Real eps = 1.0e-5 * std::max(Real(1.0), boundingRadius);
      regions.normal(loc, activeDim, q.normal, eps);
      for (int d = 0; d < dim; ++d)
        q.closest[d] = loc[d] - q.signedDist * q.normal[d];
      break;
    }
    case BodyType::Mesh: {
      Real p3[3] = { loc[0], Real(0.0), center[2] };
      if constexpr (nDim > 1)
        p3[1] = loc[1];
      if constexpr (nDim > 2) {
        if (activeDim > 2)
          p3[2] = loc[2];
      }
      const MeshQuery mq = mesh->query(p3);
      q.signedDist = mq.signedDist;
      for (int d = 0; d < 3; ++d) {
        q.normal[d] = mq.normal[d];
        q.closest[d] = mq.closest[d];
      }
      project_normal_to_active_dim(q.normal, activeDim);
      break;
    }
    default:
      break;
  }

  return q;
}

//==========================================================
std::string InnerBody::describe() const {
  std::ostringstream os;
  os << "  inner body: ";
  switch (bodyType) {
    case BodyType::None:
      os << "none";
      break;
    case BodyType::Sphere:
      os << "sphere, radius = " << sphereRadius << ", center = (";
      for (int i = 0; i < nDim; ++i)
        os << (i > 0 ? ", " : "") << center[i];
      os << ") [code units]";
      break;
    case BodyType::Box:
      os << "box, bounds = ";
      for (int i = 0; i < nDim; ++i)
        os << (i > 0 ? " x " : "") << "[" << bbLo[i] << ", " << bbHi[i] << "]";
      os << " [code units]";
      break;
    case BodyType::Ellipsoid:
      os << "ellipsoid, radii = (";
      for (int i = 0; i < nDim; ++i)
        os << (i > 0 ? ", " : "") << ellipRadii[i];
      os << "), center = (";
      for (int i = 0; i < nDim; ++i)
        os << (i > 0 ? ", " : "") << center[i];
      os << ") [code units]";
      break;
    case BodyType::Cylinder:
      os << "cylinder, axis = " << cylAxis << ", radius = " << cylRadius
         << ", height = " << cylHeight << ", center = (";
      for (int i = 0; i < nDim; ++i)
        os << (i > 0 ? ", " : "") << center[i];
      os << ") [code units]";
      break;
    case BodyType::Region:
      os << "region '" << regionExpr << "', bounds = ";
      for (int i = 0; i < nDim; ++i)
        os << (i > 0 ? " x " : "") << "[" << bbLo[i] << ", " << bbHi[i] << "]";
      os << " [code units]";
      break;
    case BodyType::Mesh:
      os << "mesh '" << meshFile << "' (" << mesh->num_vertices()
         << " vertices, " << mesh->num_triangles()
         << " triangles), scale = " << meshScale << ", bounds = ";
      for (int i = 0; i < nDim; ++i)
        os << (i > 0 ? " x " : "") << "[" << bbLo[i] << ", " << bbHi[i] << "]";
      os << " [code units]";
      break;
  }
  return os.str();
}
