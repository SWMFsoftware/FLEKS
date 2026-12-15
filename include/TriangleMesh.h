#ifndef _TRIANGLE_MESH_H_
#define _TRIANGLE_MESH_H_

#include <array>
#include <string>
#include <vector>

#include <AMReX_REAL.H>

/**
 * @brief Result of a closest-point / signed-distance query on a closed
 * triangle mesh.
 */
struct MeshQuery {
  amrex::Real signedDist = 1.0;
  amrex::Real normal[3] = { 0.0, 0.0, 0.0 };
  amrex::Real closest[3] = { 0.0, 0.0, 0.0 };
};

/**
 * @brief Closed triangulated surface mesh with BVH-accelerated exact signed
 * distance and angle-weighted pseudonormal sign determination.
 *
 * Supports Wavefront .obj and ASCII/binary .stl files. Rank 0 reads and
 * transforms the mesh, validates closed orientation, and broadcasts vertices
 * and triangles to all MPI ranks.
 */
class TriangleMesh {
public:
  TriangleMesh() = default;

  /**
   * @brief Load a closed triangle mesh from @p fileName on rank 0, transform it
   * into simulation code units, validate orientation, broadcast across MPI, and
   * build pseudonormals and the BVH.
   */
  void load_from_file(const std::string& fileName, amrex::Real scale,
                      const amrex::Real center[3], const amrex::Real rotDeg[3]);

  bool is_empty() const { return triangles.empty(); }
  int num_vertices() const { return static_cast<int>(vertices.size()); }
  int num_triangles() const { return static_cast<int>(triangles.size()); }

  void get_bounds(amrex::Real lo[3], amrex::Real hi[3]) const {
    for (int d = 0; d < 3; ++d) {
      lo[d] = bbLo[d];
      hi[d] = bbHi[d];
    }
  }

  amrex::Real bounding_radius() const { return boundingRadius; }
  amrex::Real char_length() const { return charLen; }
  const amrex::Real* get_center() const { return meshCenter; }

  /**
   * @brief Compute exact signed distance (< 0 inside, > 0 outside), outward
   * unit normal, and closest surface point for 3D point @p p.
   */
  MeshQuery query(const amrex::Real p[3]) const;

  /**
   * @brief Fast inside/outside test using AABB early-out and BVH SDF query.
   */
  bool is_inside(const amrex::Real p[3]) const;

private:
  struct BvhNode {
    amrex::Real lo[3] = { 0.0, 0.0, 0.0 };
    amrex::Real hi[3] = { 0.0, 0.0, 0.0 };
    int left = 0;
    int count = 0; // > 0 for leaf, <= 0 (-rightChild) for internal node
  };

  std::vector<std::array<amrex::Real, 3> > vertices;
  std::vector<std::array<int, 3> > triangles;

  std::vector<std::array<amrex::Real, 3> > faceNormals;
  std::vector<std::array<amrex::Real, 3> > vertexNormals;
  std::vector<std::array<std::array<amrex::Real, 3>, 3> > edgeNormals;

  std::vector<BvhNode> bvhNodes;
  std::vector<int> bvhTriIndices;

  amrex::Real bbLo[3] = { 0.0, 0.0, 0.0 };
  amrex::Real bbHi[3] = { 0.0, 0.0, 0.0 };
  amrex::Real meshCenter[3] = { 0.0, 0.0, 0.0 };
  amrex::Real boundingRadius = 0.0;
  amrex::Real charLen = 0.0;

  void build_derived_data();
  void build_bvh();
  int build_bvh_node(int start, int end,
                     const std::vector<std::array<amrex::Real, 3> >& triMin,
                     const std::vector<std::array<amrex::Real, 3> >& triMax,
                     const std::vector<std::array<amrex::Real, 3> >& triCen);
};

#endif
