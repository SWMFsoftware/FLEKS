#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <fstream>
#include <limits>
#include <numeric>
#include <sstream>
#include <string>
#include <unordered_map>
#include <vector>

#include <AMReX.H>
#include <AMReX_ParallelDescriptor.H>
#include <AMReX_Print.H>

#include "Constants.h"
#include "TriangleMesh.h"

using namespace amrex;

namespace {

using Vec3 = std::array<Real, 3>;

inline Vec3 sub3(const Vec3& a, const Vec3& b) {
  return { a[0] - b[0], a[1] - b[1], a[2] - b[2] };
}

inline Vec3 add3(const Vec3& a, const Vec3& b) {
  return { a[0] + b[0], a[1] + b[1], a[2] + b[2] };
}

inline Vec3 scale3(const Vec3& a, Real s) {
  return { a[0] * s, a[1] * s, a[2] * s };
}

inline Real dot3(const Vec3& a, const Vec3& b) {
  return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
}

inline Vec3 cross3(const Vec3& a, const Vec3& b) {
  return { a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2],
           a[0] * b[1] - a[1] * b[0] };
}

inline Real norm2_3(const Vec3& a) { return dot3(a, a); }

inline Vec3 normalize3(const Vec3& a,
                       const Vec3& fallback = { 0.0, 0.0, 0.0 }) {
  const Real n2 = norm2_3(a);
  if (n2 <= 0.0)
    return fallback;
  const Real invN = 1.0 / std::sqrt(n2);
  return { a[0] * invN, a[1] * invN, a[2] * invN };
}

std::string to_lower_str(std::string s) {
  for (char& c : s) {
    c = static_cast<char>(std::tolower(static_cast<unsigned char>(c)));
  }
  return s;
}

uint32_t read_u32_le(const char* p) {
  uint32_t v = 0;
  std::memcpy(&v, p, sizeof(uint32_t));
  return v;
}

float read_f32_le(const char* p) {
  float v = 0.0f;
  std::memcpy(&v, p, sizeof(float));
  return v;
}

struct CellKey {
  int64_t x, y, z;
  bool operator==(const CellKey& o) const {
    return x == o.x && y == o.y && z == o.z;
  }
};

struct CellKeyHash {
  size_t operator()(const CellKey& k) const {
    uint64_t h = static_cast<uint64_t>(k.x) * 73856093ULL;
    h ^= static_cast<uint64_t>(k.y) * 19349663ULL;
    h ^= static_cast<uint64_t>(k.z) * 83492791ULL;
    return static_cast<size_t>(h);
  }
};

// Weld duplicate vertices from STL triangle soups using a spatial grid hash.
void weld_triangle_soup(const std::vector<Vec3>& rawVerts,
                        std::vector<Vec3>& outVerts,
                        std::vector<std::array<int, 3> >& outTris) {
  outVerts.clear();
  outTris.clear();
  if (rawVerts.empty())
    return;

  Vec3 lo = rawVerts[0];
  Vec3 hi = rawVerts[0];
  for (const auto& v : rawVerts) {
    for (int d = 0; d < 3; ++d) {
      lo[d] = std::min(lo[d], v[d]);
      hi[d] = std::max(hi[d], v[d]);
    }
  }
  const Vec3 span = sub3(hi, lo);
  const Real diag = std::sqrt(norm2_3(span));
  if (diag <= 0.0)
    return;
  const Real tol = 1.0e-7 * diag;
  const Real tol2 = tol * tol;
  const Real invTol = 1.0 / tol;

  std::unordered_map<CellKey, std::vector<int>, CellKeyHash> grid;
  grid.reserve(rawVerts.size() / 2 + 16);

  auto get_welded_index = [&](const Vec3& p) -> int {
    const int64_t cx =
        static_cast<int64_t>(std::floor((p[0] - lo[0]) * invTol));
    const int64_t cy =
        static_cast<int64_t>(std::floor((p[1] - lo[1]) * invTol));
    const int64_t cz =
        static_cast<int64_t>(std::floor((p[2] - lo[2]) * invTol));
    for (int64_t dz = -1; dz <= 1; ++dz) {
      for (int64_t dy = -1; dy <= 1; ++dy) {
        for (int64_t dx = -1; dx <= 1; ++dx) {
          const CellKey key{ cx + dx, cy + dy, cz + dz };
          auto it = grid.find(key);
          if (it == grid.end())
            continue;
          for (int idx : it->second) {
            if (norm2_3(sub3(outVerts[idx], p)) <= tol2)
              return idx;
          }
        }
      }
    }
    const int newIdx = static_cast<int>(outVerts.size());
    outVerts.push_back(p);
    grid[CellKey{ cx, cy, cz }].push_back(newIdx);
    return newIdx;
  };

  const int nTri = static_cast<int>(rawVerts.size()) / 3;
  outTris.reserve(nTri);
  for (int t = 0; t < nTri; ++t) {
    const int i0 = get_welded_index(rawVerts[3 * t + 0]);
    const int i1 = get_welded_index(rawVerts[3 * t + 1]);
    const int i2 = get_welded_index(rawVerts[3 * t + 2]);
    outTris.push_back({ i0, i1, i2 });
  }
}

void parse_obj(const std::string& fileName, std::vector<Vec3>& outVerts,
               std::vector<std::array<int, 3> >& outTris) {
  std::ifstream in(fileName);
  if (!in.is_open()) {
    Abort("TriangleMesh: cannot open OBJ file '" + fileName + "'.");
  }

  outVerts.clear();
  outTris.clear();

  std::string line;
  while (std::getline(in, line)) {
    if (line.empty() || line[0] == '#')
      continue;

    std::istringstream iss(line);
    std::string tag;
    iss >> tag;
    if (tag == "v") {
      Real x = 0.0, y = 0.0, z = 0.0;
      if (!(iss >> x >> y >> z)) {
        Abort("TriangleMesh: malformed vertex line in '" + fileName + "'.");
      }
      outVerts.push_back({ x, y, z });
    } else if (tag == "f") {
      std::vector<int> faceIdx;
      std::string tok;
      while (iss >> tok) {
        const size_t slash = tok.find('/');
        const std::string vStr =
            (slash == std::string::npos) ? tok : tok.substr(0, slash);
        if (vStr.empty())
          continue;
        const int rawIdx = std::stoi(vStr);
        const int nV = static_cast<int>(outVerts.size());
        const int idx = (rawIdx > 0) ? (rawIdx - 1) : (nV + rawIdx);
        if (idx < 0 || idx >= nV) {
          Abort("TriangleMesh: out-of-range face vertex index in '" + fileName +
                "'.");
        }
        faceIdx.push_back(idx);
      }
      for (size_t k = 1; k + 1 < faceIdx.size(); ++k) {
        outTris.push_back({ faceIdx[0], faceIdx[k], faceIdx[k + 1] });
      }
    }
  }
}

bool looks_like_binary_stl(const std::vector<char>& buf) {
  if (buf.size() < 84)
    return false;
  const uint32_t nTri = read_u32_le(buf.data() + 80);
  const uint64_t expectedSize = 84ULL + 50ULL * static_cast<uint64_t>(nTri);
  if (buf.size() != expectedSize)
    return false;

  // Check if content after header contains non-ASCII control bytes or lacks
  // ASCII STL keywords, so binary files starting with "solid " still decode
  // as binary.
  const size_t probeEnd = std::min(buf.size(), static_cast<size_t>(512));
  std::string head(buf.data(), buf.data() + probeEnd);
  const std::string headLow = to_lower_str(head);
  if (headLow.find("facet") != std::string::npos &&
      headLow.find("vertex") != std::string::npos) {
    for (size_t i = 0; i < probeEnd; ++i) {
      const unsigned char c = static_cast<unsigned char>(buf[i]);
      if ((c < 32 && c != '\n' && c != '\r' && c != '\t') || c > 126)
        return true;
    }
    return false;
  }
  return true;
}

void parse_stl(const std::string& fileName, std::vector<Vec3>& outVerts,
               std::vector<std::array<int, 3> >& outTris) {
  std::ifstream in(fileName, std::ios::binary | std::ios::ate);
  if (!in.is_open()) {
    Abort("TriangleMesh: cannot open STL file '" + fileName + "'.");
  }
  const std::streamsize fileSize = in.tellg();
  if (fileSize <= 0) {
    Abort("TriangleMesh: STL file '" + fileName + "' is empty.");
  }
  in.seekg(0, std::ios::beg);
  std::vector<char> buf(static_cast<size_t>(fileSize));
  if (!in.read(buf.data(), fileSize)) {
    Abort("TriangleMesh: failed to read STL file '" + fileName + "'.");
  }

  std::vector<Vec3> rawVerts;
  if (looks_like_binary_stl(buf)) {
    const uint32_t nTri = read_u32_le(buf.data() + 80);
    rawVerts.reserve(static_cast<size_t>(nTri) * 3);
    for (uint32_t t = 0; t < nTri; ++t) {
      const char* rec = buf.data() + 84 + static_cast<size_t>(t) * 50;
      for (int iv = 0; iv < 3; ++iv) {
        const char* vp = rec + 12 + iv * 12;
        rawVerts.push_back({ static_cast<Real>(read_f32_le(vp + 0)),
                             static_cast<Real>(read_f32_le(vp + 4)),
                             static_cast<Real>(read_f32_le(vp + 8)) });
      }
    }
  } else {
    std::string content(buf.begin(), buf.end());
    std::istringstream iss(content);
    std::string tok;
    while (iss >> tok) {
      if (to_lower_str(tok) == "vertex") {
        Real x = 0.0, y = 0.0, z = 0.0;
        if (!(iss >> x >> y >> z)) {
          Abort("TriangleMesh: malformed ASCII STL vertex in '" + fileName +
                "'.");
        }
        rawVerts.push_back({ x, y, z });
      }
    }
    if (rawVerts.size() % 3 != 0) {
      Abort("TriangleMesh: ASCII STL vertex count is not a multiple of 3 in '" +
            fileName + "'.");
    }
  }

  weld_triangle_soup(rawVerts, outVerts, outTris);
}

enum class TriFeature {
  Vert0 = 0,
  Vert1 = 1,
  Vert2 = 2,
  Edge01 = 3,
  Edge12 = 4,
  Edge20 = 5,
  Face = 6
};

// Exact closest point on triangle (Ericson, Real-Time Collision Detection,
// Sec. 5.1.5) returning closest point, squared distance, and Voronoi feature.
void closest_point_on_triangle(const Vec3& p, const Vec3& a, const Vec3& b,
                               const Vec3& c, Vec3& qOut, Real& d2Out,
                               TriFeature& featOut) {
  const Vec3 ab = sub3(b, a);
  const Vec3 ac = sub3(c, a);
  const Vec3 ap = sub3(p, a);

  const Real d1 = dot3(ab, ap);
  const Real d2 = dot3(ac, ap);
  if (d1 <= 0.0 && d2 <= 0.0) {
    qOut = a;
    d2Out = norm2_3(ap);
    featOut = TriFeature::Vert0;
    return;
  }

  const Vec3 bp = sub3(p, b);
  const Real d3 = dot3(ab, bp);
  const Real d4 = dot3(ac, bp);
  if (d3 >= 0.0 && d4 <= d3) {
    qOut = b;
    d2Out = norm2_3(bp);
    featOut = TriFeature::Vert1;
    return;
  }

  const Real vc = d1 * d4 - d3 * d2;
  if (vc <= 0.0 && d1 >= 0.0 && d3 <= 0.0) {
    const Real v = d1 / (d1 - d3);
    qOut = add3(a, scale3(ab, v));
    d2Out = norm2_3(sub3(p, qOut));
    featOut = TriFeature::Edge01;
    return;
  }

  const Vec3 cp = sub3(p, c);
  const Real d5 = dot3(ab, cp);
  const Real d6 = dot3(ac, cp);
  if (d6 >= 0.0 && d5 <= d6) {
    qOut = c;
    d2Out = norm2_3(cp);
    featOut = TriFeature::Vert2;
    return;
  }

  const Real vb = d5 * d2 - d1 * d6;
  if (vb <= 0.0 && d2 >= 0.0 && d6 <= 0.0) {
    const Real w = d2 / (d2 - d6);
    qOut = add3(a, scale3(ac, w));
    d2Out = norm2_3(sub3(p, qOut));
    featOut = TriFeature::Edge20;
    return;
  }

  const Real va = d3 * d6 - d5 * d4;
  if (va <= 0.0 && (d4 - d3) >= 0.0 && (d5 - d6) >= 0.0) {
    const Real w = (d4 - d3) / ((d4 - d3) + (d5 - d6));
    qOut = add3(b, scale3(sub3(c, b), w));
    d2Out = norm2_3(sub3(p, qOut));
    featOut = TriFeature::Edge12;
    return;
  }

  const Real denom = 1.0 / (va + vb + vc);
  const Real v = vb * denom;
  const Real w = vc * denom;
  qOut = add3(a, add3(scale3(ab, v), scale3(ac, w)));
  d2Out = norm2_3(sub3(p, qOut));
  featOut = TriFeature::Face;
}

inline Real point_aabb_dist2(const Real p[3], const Real lo[3],
                             const Real hi[3]) {
  Real d2 = 0.0;
  for (int d = 0; d < 3; ++d) {
    if (p[d] < lo[d]) {
      const Real delta = lo[d] - p[d];
      d2 += delta * delta;
    } else if (p[d] > hi[d]) {
      const Real delta = p[d] - hi[d];
      d2 += delta * delta;
    }
  }
  return d2;
}

struct UndirectedEdge {
  int u, v;
  bool operator==(const UndirectedEdge& o) const {
    return u == o.u && v == o.v;
  }
};

struct UndirectedEdgeHash {
  size_t operator()(const UndirectedEdge& e) const {
    return (static_cast<size_t>(e.u) * 73856093ULL) ^
           (static_cast<size_t>(e.v) * 19349663ULL);
  }
};

inline UndirectedEdge make_undirected_edge(int a, int b) {
  return (a < b) ? UndirectedEdge{ a, b } : UndirectedEdge{ b, a };
}

} // namespace

//==========================================================
void TriangleMesh::load_from_file(const std::string& fileName, Real scale,
                                  const Real center[3], const Real rotDeg[3]) {
  if (scale <= 0.0) {
    Abort("TriangleMesh: scale must be positive.");
  }

  for (int d = 0; d < 3; ++d)
    meshCenter[d] = center[d];

  if (ParallelDescriptor::IOProcessor()) {
    const std::string lowerName = to_lower_str(fileName);
    if (lowerName.size() >= 4 &&
        lowerName.substr(lowerName.size() - 4) == ".obj") {
      parse_obj(fileName, vertices, triangles);
    } else if (lowerName.size() >= 4 &&
               lowerName.substr(lowerName.size() - 4) == ".stl") {
      parse_stl(fileName, vertices, triangles);
    } else {
      // Fallback: inspect extensionless files by checking for STL binary size
      // or OBJ vertex lines.
      std::ifstream probe(fileName, std::ios::binary | std::ios::ate);
      if (!probe.is_open()) {
        Abort("TriangleMesh: cannot open mesh file '" + fileName + "'.");
      }
      const std::streamsize fsize = probe.tellg();
      probe.seekg(0, std::ios::beg);
      std::vector<char> head(
          static_cast<size_t>(std::min<std::streamsize>(fsize, 512)));
      if (!head.empty())
        probe.read(head.data(), static_cast<std::streamsize>(head.size()));
      std::string headStr(head.begin(), head.end());
      if (to_lower_str(headStr).find("facet") != std::string::npos ||
          (fsize >= 84 && static_cast<uint64_t>(fsize) ==
                              84ULL + 50ULL * static_cast<uint64_t>(read_u32_le(
                                                  head.data() + 80)))) {
        parse_stl(fileName, vertices, triangles);
      } else {
        parse_obj(fileName, vertices, triangles);
      }
    }

    if (vertices.empty() || triangles.empty()) {
      Abort("TriangleMesh: mesh file '" + fileName +
            "' contains no triangles.");
    }

    // Apply scale, extrinsic X -> Y -> Z Euler rotation, and translation.
    const Real deg2rad = dPI / 180.0;
    const Real rx = rotDeg[0] * deg2rad;
    const Real ry = rotDeg[1] * deg2rad;
    const Real rz = rotDeg[2] * deg2rad;
    const Real cx = std::cos(rx), sx = std::sin(rx);
    const Real cy = std::cos(ry), sy = std::sin(ry);
    const Real cz = std::cos(rz), sz = std::sin(rz);

    // R = Rz * Ry * Rx
    const Real r00 = cz * cy;
    const Real r01 = cz * sy * sx - sz * cx;
    const Real r02 = cz * sy * cx + sz * sx;
    const Real r10 = sz * cy;
    const Real r11 = sz * sy * sx + cz * cx;
    const Real r12 = sz * sy * cx - cz * sx;
    const Real r20 = -sy;
    const Real r21 = cy * sx;
    const Real r22 = cy * cx;

    Vec3 lo = { std::numeric_limits<Real>::max(),
                std::numeric_limits<Real>::max(),
                std::numeric_limits<Real>::max() };
    Vec3 hi = { std::numeric_limits<Real>::lowest(),
                std::numeric_limits<Real>::lowest(),
                std::numeric_limits<Real>::lowest() };
    for (auto& v : vertices) {
      const Real x = v[0] * scale;
      const Real y = v[1] * scale;
      const Real z = v[2] * scale;
      v[0] = r00 * x + r01 * y + r02 * z + meshCenter[0];
      v[1] = r10 * x + r11 * y + r12 * z + meshCenter[1];
      v[2] = r20 * x + r21 * y + r22 * z + meshCenter[2];
      for (int d = 0; d < 3; ++d) {
        lo[d] = std::min(lo[d], v[d]);
        hi[d] = std::max(hi[d], v[d]);
      }
    }
    const Real rawDiag = std::sqrt(norm2_3(sub3(hi, lo)));
    const Real areaTol = 1.0e-30 * rawDiag * rawDiag;

    // Filter degenerate zero-area triangles.
    std::vector<std::array<int, 3> > cleanTris;
    cleanTris.reserve(triangles.size());
    int nDegenerate = 0;
    for (const auto& tri : triangles) {
      const Vec3 e1 = sub3(vertices[tri[1]], vertices[tri[0]]);
      const Vec3 e2 = sub3(vertices[tri[2]], vertices[tri[0]]);
      const Vec3 c = cross3(e1, e2);
      if (std::sqrt(norm2_3(c)) <= areaTol) {
        ++nDegenerate;
        continue;
      }
      cleanTris.push_back(tri);
    }
    if (nDegenerate > 0) {
      Print() << "  Warning: TriangleMesh '" << fileName << "' dropped "
              << nDegenerate << " degenerate zero-area triangle(s).\n";
    }
    triangles.swap(cleanTris);
    if (triangles.empty()) {
      Abort("TriangleMesh: all triangles in '" + fileName +
            "' are degenerate.");
    }

    // Signed volume shifted by AABB midpoint for conditioning.
    const Vec3 refPt = scale3(add3(lo, hi), 0.5);
    Real signedVol = 0.0;
    for (const auto& tri : triangles) {
      const Vec3 a = sub3(vertices[tri[0]], refPt);
      const Vec3 b = sub3(vertices[tri[1]], refPt);
      const Vec3 c = sub3(vertices[tri[2]], refPt);
      signedVol += dot3(a, cross3(b, c));
    }
    signedVol /= 6.0;

    if (std::abs(signedVol) <= 1.0e-30 * rawDiag * rawDiag * rawDiag) {
      Abort("TriangleMesh: mesh '" + fileName + "' has zero enclosed volume.");
    }
    if (signedVol < 0.0) {
      for (auto& tri : triangles) {
        std::swap(tri[1], tri[2]);
      }
      Print() << "  Warning: TriangleMesh '" << fileName
              << "' had inward winding (negative volume); flipped orientation "
                 "to outward.\n";
    }

    // Watertight / manifold topology diagnostic.
    std::unordered_map<UndirectedEdge, int, UndirectedEdgeHash> edgeCounts;
    std::unordered_map<UndirectedEdge, int, UndirectedEdgeHash> dirBalance;
    edgeCounts.reserve(triangles.size() * 2);
    dirBalance.reserve(triangles.size() * 2);
    for (const auto& tri : triangles) {
      for (int e = 0; e < 3; ++e) {
        const int a = tri[e];
        const int b = tri[(e + 1) % 3];
        const UndirectedEdge ue = make_undirected_edge(a, b);
        edgeCounts[ue] += 1;
        dirBalance[ue] += (a < b) ? 1 : -1;
      }
    }
    int nOpen = 0, nNonManifold = 0, nOrientationMismatch = 0;
    for (const auto& kv : edgeCounts) {
      if (kv.second == 1)
        ++nOpen;
      else if (kv.second > 2)
        ++nNonManifold;
      else if (dirBalance[kv.first] != 0)
        ++nOrientationMismatch;
    }
    if (nOpen > 0 || nNonManifold > 0 || nOrientationMismatch > 0) {
      Print() << "  Warning: TriangleMesh '" << fileName
              << "' is not a clean closed manifold (open edges=" << nOpen
              << ", non-manifold edges=" << nNonManifold
              << ", inconsistent edges=" << nOrientationMismatch << ").\n";
    }
  }

  // Broadcast vertices and triangles from rank 0 to all ranks.
  int nVerts = static_cast<int>(vertices.size());
  int nTris = static_cast<int>(triangles.size());
  ParallelDescriptor::Bcast(&nVerts, 1,
                            ParallelDescriptor::IOProcessorNumber());
  ParallelDescriptor::Bcast(&nTris, 1, ParallelDescriptor::IOProcessorNumber());

  std::vector<Real> flatVerts(static_cast<size_t>(nVerts) * 3);
  std::vector<int> flatTris(static_cast<size_t>(nTris) * 3);

  if (ParallelDescriptor::IOProcessor()) {
    for (int i = 0; i < nVerts; ++i) {
      flatVerts[3 * i + 0] = vertices[i][0];
      flatVerts[3 * i + 1] = vertices[i][1];
      flatVerts[3 * i + 2] = vertices[i][2];
    }
    for (int t = 0; t < nTris; ++t) {
      flatTris[3 * t + 0] = triangles[t][0];
      flatTris[3 * t + 1] = triangles[t][1];
      flatTris[3 * t + 2] = triangles[t][2];
    }
  }

  ParallelDescriptor::Bcast(flatVerts.data(), flatVerts.size(),
                            ParallelDescriptor::IOProcessorNumber());
  ParallelDescriptor::Bcast(flatTris.data(), flatTris.size(),
                            ParallelDescriptor::IOProcessorNumber());

  if (!ParallelDescriptor::IOProcessor()) {
    vertices.resize(nVerts);
    triangles.resize(nTris);
    for (int i = 0; i < nVerts; ++i) {
      vertices[i] = { flatVerts[3 * i + 0], flatVerts[3 * i + 1],
                      flatVerts[3 * i + 2] };
    }
    for (int t = 0; t < nTris; ++t) {
      triangles[t] = { flatTris[3 * t + 0], flatTris[3 * t + 1],
                       flatTris[3 * t + 2] };
    }
  }

  build_derived_data();
  build_bvh();
}

//==========================================================
void TriangleMesh::build_derived_data() {
  const int nV = static_cast<int>(vertices.size());
  const int nT = static_cast<int>(triangles.size());

  for (int d = 0; d < 3; ++d) {
    bbLo[d] = std::numeric_limits<Real>::max();
    bbHi[d] = std::numeric_limits<Real>::lowest();
  }
  Real maxR2 = 0.0;
  for (const auto& v : vertices) {
    Real r2 = 0.0;
    for (int d = 0; d < 3; ++d) {
      bbLo[d] = std::min(bbLo[d], v[d]);
      bbHi[d] = std::max(bbHi[d], v[d]);
      const Real delta = v[d] - meshCenter[d];
      r2 += delta * delta;
    }
    maxR2 = std::max(maxR2, r2);
  }
  boundingRadius = std::sqrt(maxR2);
  charLen = std::sqrt(norm2_3(
      sub3({ bbHi[0], bbHi[1], bbHi[2] }, { bbLo[0], bbLo[1], bbLo[2] })));

  faceNormals.assign(nT, { 0.0, 0.0, 1.0 });
  vertexNormals.assign(nV, { 0.0, 0.0, 0.0 });
  edgeNormals.resize(nT);

  std::unordered_map<UndirectedEdge, Vec3, UndirectedEdgeHash> edgeNormalSum;
  edgeNormalSum.reserve(static_cast<size_t>(nT) * 2);

  for (int t = 0; t < nT; ++t) {
    const int i0 = triangles[t][0];
    const int i1 = triangles[t][1];
    const int i2 = triangles[t][2];
    const Vec3& v0 = vertices[i0];
    const Vec3& v1 = vertices[i1];
    const Vec3& v2 = vertices[i2];

    const Vec3 fn = normalize3(cross3(sub3(v1, v0), sub3(v2, v0)));
    faceNormals[t] = fn;

    // Angle-weighted vertex pseudonormals (Baerentzen & Aanaes 2005).
    const Vec3 pts[3] = { v0, v1, v2 };
    const int idx[3] = { i0, i1, i2 };
    for (int c = 0; c < 3; ++c) {
      const Vec3 ePrev = normalize3(sub3(pts[(c + 2) % 3], pts[c]));
      const Vec3 eNext = normalize3(sub3(pts[(c + 1) % 3], pts[c]));
      const Real cosA =
          std::max(Real(-1.0), std::min(Real(1.0), dot3(ePrev, eNext)));
      const Real angle = std::acos(cosA);
      vertexNormals[idx[c]] = add3(vertexNormals[idx[c]], scale3(fn, angle));
    }

    for (int e = 0; e < 3; ++e) {
      const UndirectedEdge ue =
          make_undirected_edge(triangles[t][e], triangles[t][(e + 1) % 3]);
      auto& acc = edgeNormalSum[ue];
      acc = add3(acc, fn);
    }
  }

  for (int i = 0; i < nV; ++i) {
    vertexNormals[i] = normalize3(vertexNormals[i], { 0.0, 0.0, 1.0 });
  }

  for (int t = 0; t < nT; ++t) {
    for (int e = 0; e < 3; ++e) {
      const UndirectedEdge ue =
          make_undirected_edge(triangles[t][e], triangles[t][(e + 1) % 3]);
      edgeNormals[t][e] = normalize3(edgeNormalSum[ue], faceNormals[t]);
    }
  }
}

//==========================================================
void TriangleMesh::build_bvh() {
  const int nT = static_cast<int>(triangles.size());
  bvhNodes.clear();
  bvhTriIndices.resize(nT);
  std::iota(bvhTriIndices.begin(), bvhTriIndices.end(), 0);

  if (nT == 0)
    return;

  std::vector<Vec3> triMin(nT), triMax(nT), triCen(nT);
  for (int t = 0; t < nT; ++t) {
    const Vec3& a = vertices[triangles[t][0]];
    const Vec3& b = vertices[triangles[t][1]];
    const Vec3& c = vertices[triangles[t][2]];
    for (int d = 0; d < 3; ++d) {
      triMin[t][d] = std::min({ a[d], b[d], c[d] });
      triMax[t][d] = std::max({ a[d], b[d], c[d] });
      triCen[t][d] = (a[d] + b[d] + c[d]) / 3.0;
    }
  }

  bvhNodes.reserve(2 * nT);
  build_bvh_node(0, nT, triMin, triMax, triCen);
}

int TriangleMesh::build_bvh_node(int start, int end,
                                 const std::vector<Vec3>& triMin,
                                 const std::vector<Vec3>& triMax,
                                 const std::vector<Vec3>& triCen) {
  const int nodeIdx = static_cast<int>(bvhNodes.size());
  bvhNodes.emplace_back();

  Vec3 lo = { std::numeric_limits<Real>::max(),
              std::numeric_limits<Real>::max(),
              std::numeric_limits<Real>::max() };
  Vec3 hi = { std::numeric_limits<Real>::lowest(),
              std::numeric_limits<Real>::lowest(),
              std::numeric_limits<Real>::lowest() };
  Vec3 cLo = lo;
  Vec3 cHi = hi;

  for (int k = start; k < end; ++k) {
    const int t = bvhTriIndices[k];
    for (int d = 0; d < 3; ++d) {
      lo[d] = std::min(lo[d], triMin[t][d]);
      hi[d] = std::max(hi[d], triMax[t][d]);
      cLo[d] = std::min(cLo[d], triCen[t][d]);
      cHi[d] = std::max(cHi[d], triCen[t][d]);
    }
  }

  for (int d = 0; d < 3; ++d) {
    bvhNodes[nodeIdx].lo[d] = lo[d];
    bvhNodes[nodeIdx].hi[d] = hi[d];
  }

  constexpr int maxLeafTris = 8;
  const int count = end - start;
  if (count <= maxLeafTris) {
    bvhNodes[nodeIdx].left = start;
    bvhNodes[nodeIdx].count = count;
    return nodeIdx;
  }

  int axis = 0;
  Real maxSpan = cHi[0] - cLo[0];
  for (int d = 1; d < 3; ++d) {
    const Real s = cHi[d] - cLo[d];
    if (s > maxSpan) {
      maxSpan = s;
      axis = d;
    }
  }

  const int mid = start + count / 2;
  if (maxSpan > 0.0) {
    std::nth_element(bvhTriIndices.begin() + start, bvhTriIndices.begin() + mid,
                     bvhTriIndices.begin() + end, [&](int ta, int tb) {
                       return triCen[ta][axis] < triCen[tb][axis];
                     });
  }

  const int leftChild = build_bvh_node(start, mid, triMin, triMax, triCen);
  const int rightChild = build_bvh_node(mid, end, triMin, triMax, triCen);
  (void)rightChild; // stored immediately after leftChild subtree

  // Store right child index in left; wait: subtree sizes vary, so keep
  // explicit sibling layout? Store rightChild index in count as negative!
  // Let's keep it crystal clear: count <= 0 encodes internal node:
  // count == 0 is invalid if rightChild != leftChild + 1. Instead, encode
  // rightChild in (-count) when internal!
  bvhNodes[nodeIdx].left = leftChild;
  bvhNodes[nodeIdx].count = -rightChild;
  return nodeIdx;
}

//==========================================================
MeshQuery TriangleMesh::query(const Real p[3]) const {
  MeshQuery res;
  if (bvhNodes.empty())
    return res;

  const Vec3 pt = { p[0], p[1], p[2] };
  Real bestD2 = std::numeric_limits<Real>::max();
  Vec3 bestQ = { 0.0, 0.0, 0.0 };
  int bestTri = 0;
  TriFeature bestFeat = TriFeature::Face;

  int stack[128];
  int sp = 0;
  if (point_aabb_dist2(p, bvhNodes[0].lo, bvhNodes[0].hi) < bestD2) {
    stack[sp++] = 0;
  }

  while (sp > 0) {
    const int nIdx = stack[--sp];
    const BvhNode& node = bvhNodes[nIdx];
    if (point_aabb_dist2(p, node.lo, node.hi) >= bestD2)
      continue;

    if (node.count > 0) {
      for (int k = 0; k < node.count; ++k) {
        const int t = bvhTriIndices[node.left + k];
        const auto& tri = triangles[t];
        Vec3 q;
        Real d2 = 0.0;
        TriFeature feat = TriFeature::Face;
        closest_point_on_triangle(pt, vertices[tri[0]], vertices[tri[1]],
                                  vertices[tri[2]], q, d2, feat);
        if (d2 < bestD2) {
          bestD2 = d2;
          bestQ = q;
          bestTri = t;
          bestFeat = feat;
        }
      }
    } else {
      const int leftIdx = node.left;
      const int rightIdx = -node.count;
      const Real d2L =
          point_aabb_dist2(p, bvhNodes[leftIdx].lo, bvhNodes[leftIdx].hi);
      const Real d2R =
          point_aabb_dist2(p, bvhNodes[rightIdx].lo, bvhNodes[rightIdx].hi);
      // Push farther child first so closer child is popped first.
      if (d2L < d2R) {
        if (d2R < bestD2 && sp < 128)
          stack[sp++] = rightIdx;
        if (d2L < bestD2 && sp < 128)
          stack[sp++] = leftIdx;
      } else {
        if (d2L < bestD2 && sp < 128)
          stack[sp++] = leftIdx;
        if (d2R < bestD2 && sp < 128)
          stack[sp++] = rightIdx;
      }
    }
  }

  Vec3 nPseudo = faceNormals[bestTri];
  const auto& tri = triangles[bestTri];
  switch (bestFeat) {
    case TriFeature::Vert0:
      nPseudo = vertexNormals[tri[0]];
      break;
    case TriFeature::Vert1:
      nPseudo = vertexNormals[tri[1]];
      break;
    case TriFeature::Vert2:
      nPseudo = vertexNormals[tri[2]];
      break;
    case TriFeature::Edge01:
      nPseudo = edgeNormals[bestTri][0];
      break;
    case TriFeature::Edge12:
      nPseudo = edgeNormals[bestTri][1];
      break;
    case TriFeature::Edge20:
      nPseudo = edgeNormals[bestTri][2];
      break;
    case TriFeature::Face:
      nPseudo = faceNormals[bestTri];
      break;
  }

  const Vec3 diff = sub3(pt, bestQ);
  const bool inside = dot3(diff, nPseudo) < 0.0;
  const Real dist = std::sqrt(bestD2);
  res.signedDist = inside ? -dist : dist;
  for (int d = 0; d < 3; ++d)
    res.closest[d] = bestQ[d];

  if (dist > 1.0e-12 * charLen) {
    const Real sign = inside ? -1.0 : 1.0;
    const Real invD = sign / dist;
    for (int d = 0; d < 3; ++d)
      res.normal[d] = diff[d] * invD;
  } else {
    for (int d = 0; d < 3; ++d)
      res.normal[d] = nPseudo[d];
  }
  return res;
}

//==========================================================
bool TriangleMesh::is_inside(const Real p[3]) const {
  if (triangles.empty())
    return false;
  for (int d = 0; d < 3; ++d) {
    if (p[d] < bbLo[d] || p[d] > bbHi[d])
      return false;
  }
  return query(p).signedDist < 0.0;
}

//==========================================================
void TriangleMesh::build_2d_slice(Real zSliceIn) {
  sliceSegs.clear();
  sliceZ = zSliceIn;
  sliceLo[0] = sliceLo[1] = 0.0;
  sliceHi[0] = sliceHi[1] = 0.0;
  sliceCenter[0] = sliceCenter[1] = 0.0;
  sliceBoundingRadius = 0.0;

  if (triangles.empty())
    return;

  const Real segTol = 1.0e-12 * std::max(Real(1.0), charLen);
  const Real segTol2 = segTol * segTol;
  const int nT = static_cast<int>(triangles.size());

  auto extract_at = [&](Real zPlane) {
    sliceSegs.clear();
    Real xLo = std::numeric_limits<Real>::max();
    Real yLo = std::numeric_limits<Real>::max();
    Real xHi = std::numeric_limits<Real>::lowest();
    Real yHi = std::numeric_limits<Real>::lowest();

    for (int t = 0; t < nT; ++t) {
      const auto& tri = triangles[t];
      const Vec3& fn = faceNormals[t];
      if (fn[0] * fn[0] + fn[1] * fn[1] <= 1.0e-24)
        continue;

      // Symbolic perturbation z = zPlane + 0+ guarantees shared edges and
      // planar caps do not produce duplicate or spurious 2D segments.
      bool above[3];
      int nAbove = 0;
      for (int k = 0; k < 3; ++k) {
        above[k] = vertices[tri[k]][2] > zPlane;
        if (above[k])
          ++nAbove;
      }
      if (nAbove == 0 || nAbove == 3)
        continue;

      int singleton = 0;
      for (int k = 0; k < 3; ++k) {
        if (above[k] != (nAbove == 2)) {
          singleton = k;
          break;
        }
      }
      const int o1 = (singleton + 1) % 3;
      const int o2 = (singleton + 2) % 3;

      const Vec3& vs = vertices[tri[singleton]];
      const Vec3& v1 = vertices[tri[o1]];
      const Vec3& v2 = vertices[tri[o2]];

      const Real denom1 = v1[2] - vs[2];
      const Real denom2 = v2[2] - vs[2];
      if (std::abs(denom1) <= 0.0 || std::abs(denom2) <= 0.0)
        continue;

      const Real u1 = (zPlane - vs[2]) / denom1;
      const Real u2 = (zPlane - vs[2]) / denom2;
      const Real ax = vs[0] + u1 * (v1[0] - vs[0]);
      const Real ay = vs[1] + u1 * (v1[1] - vs[1]);
      const Real bx = vs[0] + u2 * (v2[0] - vs[0]);
      const Real by = vs[1] + u2 * (v2[1] - vs[1]);

      const Real ex = bx - ax;
      const Real ey = by - ay;
      const Real len2 = ex * ex + ey * ey;
      if (len2 <= segTol2)
        continue;

      const Real invLen = 1.0 / std::sqrt(len2);
      Real nx = ey * invLen;
      Real ny = -ex * invLen;
      if (nx * fn[0] + ny * fn[1] < 0.0) {
        nx = -nx;
        ny = -ny;
      }

      sliceSegs.push_back(SliceSeg2D{ ax, ay, bx, by, nx, ny });
      xLo = std::min(xLo, std::min(ax, bx));
      yLo = std::min(yLo, std::min(ay, by));
      xHi = std::max(xHi, std::max(ax, bx));
      yHi = std::max(yHi, std::max(ay, by));
    }

    if (!sliceSegs.empty()) {
      sliceLo[0] = xLo;
      sliceLo[1] = yLo;
      sliceHi[0] = xHi;
      sliceHi[1] = yHi;
      sliceCenter[0] = 0.5 * (xLo + xHi);
      sliceCenter[1] = 0.5 * (yLo + yHi);
    }
  };

  extract_at(sliceZ);
  // Handle meshes whose top cap sits flush on z = sliceZ (e.g. z in [-H, 0]).
  if (sliceSegs.empty() && sliceZ >= bbLo[2] && sliceZ <= bbHi[2] &&
      bbHi[2] > bbLo[2]) {
    extract_at(sliceZ - 1.0e-6 * (bbHi[2] - bbLo[2]));
  }

  if (!sliceSegs.empty()) {
    Real maxR2 = 0.0;
    for (const auto& s : sliceSegs) {
      const Real d2a = (s.ax - sliceCenter[0]) * (s.ax - sliceCenter[0]) +
                       (s.ay - sliceCenter[1]) * (s.ay - sliceCenter[1]);
      const Real d2b = (s.bx - sliceCenter[0]) * (s.bx - sliceCenter[0]) +
                       (s.by - sliceCenter[1]) * (s.by - sliceCenter[1]);
      maxR2 = std::max(maxR2, std::max(d2a, d2b));
    }
    sliceBoundingRadius = std::sqrt(maxR2);
  }
}

//==========================================================
bool TriangleMesh::is_inside_2d(Real x, Real y) const {
  if (sliceSegs.empty() || x < sliceLo[0] || x > sliceHi[0] || y < sliceLo[1] ||
      y > sliceHi[1]) {
    return false;
  }
  bool inside = false;
  for (const auto& s : sliceSegs) {
    const bool cond = (s.ay > y) != (s.by > y);
    if (!cond)
      continue;
    const Real xInt = (s.bx - s.ax) * (y - s.ay) / (s.by - s.ay) + s.ax;
    if (x < xInt)
      inside = !inside;
  }
  return inside;
}

//==========================================================
MeshQuery TriangleMesh::query_2d_slice(Real x, Real y) const {
  MeshQuery res;
  if (sliceSegs.empty())
    return res;

  Real bestD2 = std::numeric_limits<Real>::max();
  Real bestQx = 0.0;
  Real bestQy = 0.0;
  size_t bestIdx = 0;

  for (size_t i = 0; i < sliceSegs.size(); ++i) {
    const auto& s = sliceSegs[i];
    const Real abx = s.bx - s.ax;
    const Real aby = s.by - s.ay;
    const Real denom = abx * abx + aby * aby;
    Real t = 0.0;
    if (denom > 0.0) {
      t = ((x - s.ax) * abx + (y - s.ay) * aby) / denom;
      t = std::max(Real(0.0), std::min(Real(1.0), t));
    }
    const Real qx = s.ax + t * abx;
    const Real qy = s.ay + t * aby;
    const Real dx = x - qx;
    const Real dy = y - qy;
    const Real d2 = dx * dx + dy * dy;
    if (d2 < bestD2) {
      bestD2 = d2;
      bestQx = qx;
      bestQy = qy;
      bestIdx = i;
    }
  }

  const bool inside = is_inside_2d(x, y);
  const Real dist = std::sqrt(bestD2);
  res.signedDist = inside ? -dist : dist;
  res.closest[0] = bestQx;
  res.closest[1] = bestQy;
  res.closest[2] = sliceZ;

  const Real scaleTol = 1.0e-12 * std::max(Real(1.0), charLen);
  if (dist > scaleTol) {
    const Real sign = inside ? -1.0 : 1.0;
    const Real invD = sign / dist;
    res.normal[0] = (x - bestQx) * invD;
    res.normal[1] = (y - bestQy) * invD;
    res.normal[2] = 0.0;
  } else {
    // On or within roundoff of the 2D boundary: average incident segment
    // normals.
    const Real incTol = 1.0e-10 * std::max(Real(1.0), charLen);
    const Real incTol2 = incTol * incTol;
    Real nSumX = 0.0;
    Real nSumY = 0.0;
    for (const auto& s : sliceSegs) {
      const Real abx = s.bx - s.ax;
      const Real aby = s.by - s.ay;
      const Real denom = abx * abx + aby * aby;
      Real t = 0.0;
      if (denom > 0.0) {
        t = ((x - s.ax) * abx + (y - s.ay) * aby) / denom;
        t = std::max(Real(0.0), std::min(Real(1.0), t));
      }
      const Real dx = x - (s.ax + t * abx);
      const Real dy = y - (s.ay + t * aby);
      if (dx * dx + dy * dy <= incTol2) {
        nSumX += s.nx;
        nSumY += s.ny;
      }
    }
    const Real n2 = nSumX * nSumX + nSumY * nSumY;
    if (n2 > 0.0) {
      const Real invN = 1.0 / std::sqrt(n2);
      res.normal[0] = nSumX * invN;
      res.normal[1] = nSumY * invN;
    } else {
      res.normal[0] = sliceSegs[bestIdx].nx;
      res.normal[1] = sliceSegs[bestIdx].ny;
    }
    res.normal[2] = 0.0;
  }

  return res;
}
