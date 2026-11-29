#ifndef CGAL_INTERNAL_SPLAT_SURFACE_RECONSTRUCTION_3_TRIANGULATION_H
#define CGAL_INTERNAL_SPLAT_SURFACE_RECONSTRUCTION_3_TRIANGULATION_H

#include <CGAL/property_map.h>
#include <CGAL/Kernel_traits.h>
#include <CGAL/Delaunay_triangulation_2.h>
#include <CGAL/Exact_predicates_exact_constructions_kernel.h>
#include <CGAL/intersections.h>
#include <CGAL/Polygon_mesh_processing/triangulate_faces.h>
#include <CGAL/boost/graph/dijkstra_shortest_path.h>
#include <CGAL/number_utils.h>
#include <CGAL/Plane_3.h>
#include <CGAL/Projection_traits_3.h>
#include <CGAL/Kernel/global_functions_3.h>
#include <CGAL/Polygon_2.h> 
#include <CGAL/Polygon_mesh_processing/triangulate_hole.h>

#include <iterator>
#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <limits>
#include <vector>

#include "geometry_utils.h"

namespace CGAL {
namespace internal {
namespace Splat_surface_reconstruction_3 {

template <typename Kernel_, typename TriangleMesh>
class Triangulation {
public:
  using Kernel = Kernel_;
  using Point_3 = typename Kernel::Point_3;
  using Point_2 = typename Kernel::Point_2;
  using Vector_3 = typename Kernel::Vector_3;
  using FT = typename Kernel::FT;
  using Grid = Box_grid<Kernel>;

  using vertex_descriptor = typename boost::graph_traits<TriangleMesh>::vertex_descriptor;
  using edge_descriptor = typename boost::graph_traits<TriangleMesh>::edge_descriptor;
  using halfedge_descriptor = typename boost::graph_traits<TriangleMesh>::halfedge_descriptor;
  using face_descriptor = typename boost::graph_traits<TriangleMesh>::face_descriptor;

  using Surface_approximation = typename CGAL::internal::Splat_surface_reconstruction_3::Surface_approximation<Kernel>;

  Triangulation(TriangleMesh& mesh,
    const Grid& grid,
    const Surface_approximation* surface_approximation,
    const std::vector<std::vector<vertex_descriptor>>& mesh_vertices_per_cell,
    const typename TriangleMesh:: template Property_map<vertex_descriptor,Vector_3>& normals_pm,
    bool use_cgal_triangulation = true) 
    : mesh_(mesh)
    , grid_(grid)
    , surface_approximation_(surface_approximation)
    , mesh_vertices_per_cell_(mesh_vertices_per_cell)
    , normals_pm_(normals_pm)
    , use_cgal_triangulation_(use_cgal_triangulation) {}

  ~Triangulation() {}

  void triangulate() {
    std::cout << "Starting triangulation..." << std::endl;
    fill_faces_from_next_cycles();
  }
  
private:

  TriangleMesh& mesh_;
  const Surface_approximation* surface_approximation_;
  const Grid& grid_;
  const std::vector<std::vector<vertex_descriptor>>& mesh_vertices_per_cell_;
  const typename TriangleMesh:: template Property_map<vertex_descriptor,Vector_3>& normals_pm_;
  const bool use_cgal_triangulation_;

  /**
   * @brief Converts closed `next()` cycles into polygonal faces.
   *
   * Every unassigned halfedge is used as the starting point of a boundary walk.
   * Closed cycles containing at least three halfedges are passed to the ear
   * clipping stage.
   *
   * Cycles that do not close within the safety limit are ignored.
  */
  void fill_faces_from_next_cycles()
  {
    const auto null_h = boost::graph_traits<TriangleMesh>::null_halfedge();
    const auto null_f = boost::graph_traits<TriangleMesh>::null_face();

    std::size_t iteration = 0;

    // Walk the current `next()` graph starting from an unassigned halfedge.
    // as a test, first fill all just triangles
    for (halfedge_descriptor start : halfedges(mesh_)) {
      CGAL_assertion(start != null_h);

      // Only keep halfedges that are not yet assigned to a face.
      if (face(start, mesh_) != null_f) {
        continue;
      }

      std::vector<halfedge_descriptor> cycle;
      cycle.reserve(16);

      halfedge_descriptor h = start;
      const std::size_t max_steps = (std::min)((std::size_t)num_halfedges(mesh_), std::size_t(1000)); // If cycle is too long, it is considered a hole.
      bool closed = false;

      for (std::size_t i = 0; i < max_steps; ++i)
      {
        CGAL_assertion(h != null_h);

        CGAL_assertion(face(h, mesh_) == null_f);

        cycle.push_back(h);

        h = next(h, mesh_);
        CGAL_assertion(h != null_h);

        if (h == start) {
          closed = true;
          break;
        }
      }

      if (cycle.size() != 3)
        continue;

      // Only closed cycles with at least three halfedges can represent polygonal faces
      if (!closed || cycle.size() < 3) {
        continue;
      }

      // Ear clipping converts the polygon cycle into triangle faces while preserving
      // the existing halfedge connectivity.
      // TODO: should this have any reason to fail?
      bool success;
      if (use_cgal_triangulation_) {
        CGAL::Polygon_mesh_processing::triangulate_hole(mesh_, start);
        success = true;
      } else {
        success = ear_clip_and_add_faces(cycle);
      }

      // Check that each halfedge in the cycle is now assigned to a non-null face
      if (success) {
        for (halfedge_descriptor h : cycle) {
          CGAL_assertion(face(h, mesh_) != null_f);
        }
      }
    }

    // Write output.
    if (!CGAL::IO::write_polygon_mesh("pre_polygon_filling.obj", mesh_))
    {
      std::cerr << "Error: could not write output mesh!"
                << std::endl;
    }


    // Walk the current `next()` graph starting from an unassigned halfedge.
    for (halfedge_descriptor start : halfedges(mesh_)) {
      CGAL_assertion(start != null_h);

      // Only keep halfedges that are not yet assigned to a face.
      if (face(start, mesh_) != null_f) {
        continue;
      }

      std::vector<halfedge_descriptor> cycle;
      cycle.reserve(16);

      halfedge_descriptor h = start;
      const std::size_t max_steps = (std::min)((std::size_t)num_halfedges(mesh_), std::size_t(1000)); // If cycle is too long, it is considered a hole.
      bool closed = false;

      for (std::size_t i = 0; i < max_steps; ++i)
      {
        CGAL_assertion(h != null_h);

        CGAL_assertion(face(h, mesh_) == null_f);

        cycle.push_back(h);

        h = next(h, mesh_);
        CGAL_assertion(h != null_h);

        if (h == start) {
          closed = true;
          break;
        }
      }

      CGAL_assertion(cycle.size() >= 3);

      // Only closed cycles with at least three halfedges can represent polygonal faces
      if (!closed || cycle.size() < 3) {
        continue;
      }

      // Ear clipping converts the polygon cycle into triangle faces while preserving
      // the existing halfedge connectivity.
      // TODO: should this have any reason to fail?
      bool success;
      if (use_cgal_triangulation_) {
        CGAL::Polygon_mesh_processing::triangulate_hole(mesh_, start);
        success = true;
      } else {
        success = ear_clip_and_add_faces(cycle);
      }

      // Check that each halfedge in the cycle is now assigned to a non-null face
      if (success) {
        for (halfedge_descriptor h : cycle) {
          CGAL_assertion(face(h, mesh_) != null_f);
        }
      }
    }
  }

  /**
   * @brief Finds candidate ears for ear clipping in a polygon cycle.
   *
   * @param cycle The halfedge cycle representing the polygon boundary.
   * @param verts The vertices corresponding to the halfedges in the cycle.
   * @param idx The indices of the vertices to consider for ear clipping.
   * @param disallowed_ear_vertices Vertices that should not be considered as ears.
   * @return A vector of pairs, each containing the "ear score" and the index of the ear vertex.
   */
  std::vector<std::pair<double, std::size_t>> find_ear_candidates(
      const std::vector<halfedge_descriptor>& cycle,
      const std::vector<vertex_descriptor>& verts,
      const std::vector<int>& idx,
      const std::vector<vertex_descriptor>& disallowed_ear_vertices)
  {
    // Verify inputs
    CGAL_assertion(cycle.size() >= 3);
    CGAL_assertion(verts.size() == cycle.size());
    CGAL_assertion(idx.size() == cycle.size());

    // The cycle must be well-formed (properly connected).
    for (std::size_t i = 0; i < cycle.size(); ++i) {
      const halfedge_descriptor h = cycle[i];
      const halfedge_descriptor h_next = cycle[(i+1) % cycle.size()];

      CGAL_assertion(next(h, mesh_) == h_next);
      CGAL_assertion(target(h, mesh_) == source(h_next, mesh_));
      CGAL_assertion(source(h, mesh_) == verts[i]);
      CGAL_assertion(target(h, mesh_) == verts[(i+1) % cycle.size()]);
    }
    

    std::vector<std::pair<double, std::size_t>> ear_candidates;

    // 2D orientation test.
    const auto orient2 = [](const Point_2& a, const Point_2& b, const Point_2& c) {
      return CGAL::orientation(a, b, c);
    };

    for (std::size_t i = 0; i < idx.size(); ++i)
    {
      // Skip disallowed ear vertices
      if (std::find(disallowed_ear_vertices.begin(), disallowed_ear_vertices.end(), verts[idx[i]]) != disallowed_ear_vertices.end())
        continue;

      // Candidate ear = (prev,current,next)
      const std::size_t i0 = idx[(i + idx.size() - 1) % idx.size()];
      const std::size_t i1 = idx[i];
      const std::size_t i2 = idx[(i + 1) % idx.size()];

      if (verts[i0] == verts[i2])
        continue;

      // If there already exists a connection between a and c, we cannot cut this ear 
      auto [he_ac, exists_ac] = halfedge(verts[i0], verts[i2], mesh_);
      if (exists_ac) {
        continue;
      }

      const Point_3& a3 = mesh_.point(verts[i0]);
      const Point_3& b3 = mesh_.point(verts[i1]);
      const Point_3& c3 = mesh_.point(verts[i2]);

      // CHANGED: using normals_pm for angle computation vs box normal
      const Vector_3 b_box_normal = surface_approximation_->box_normal(b3);
      const Vector_3 b_normal = get(normals_pm_, verts[i1]);
      // Vector_3 b_cross_normal = CGAL::cross_product(a3 - b3, c3 - b3);
      // if (b_cross_normal * b_box_normal < 0)
      //   b_cross_normal = -b_cross_normal;
      


      bool wrong_orientation_3d_new = CGAL::internal::Splat_surface_reconstruction_3::orient3<Point_3, Vector_3>(a3, b3, c3, b_box_normal) != CGAL::LEFT_TURN;
      //bool wrong_orientation_3d_splat_normal = CGAL::internal::Splat_surface_reconstruction_3::orient3<Point_3, Vector_3>(a3, b3, c3, b_normal) != CGAL::LEFT_TURN;

      // Positive: left turn, negative: right turn in 3D projection.
      if (wrong_orientation_3d_new)
      {
        // This is fine since it can happen to concave polygons
        continue;
      }

      // check that it doesnt intersect things
      // if (!projection_check(a3, c3, b_box_normal))
      //   continue;

      // CHANGED: removed 2D intersection check

      //const double ang = compute_triangle_angle(a3, b3, c3, b_normal);
      const double ang = CGAL::approximate_angle(a3-b3, c3-b3);
      ear_candidates.emplace_back(ang, i); // Store candidate together with its interior angle.
    }

    return ear_candidates;
  }

  /**
   * @brief Computes the interior angle at vertex b of a triangle defined by points a, b, and c.
   *
   * The angle is computed after projecting the triangle onto the plane defined by the reference normal.
   *
   * @param a The first vertex of the triangle.
   * @param b The second vertex of the triangle (where the angle is measured).
   * @param c The third vertex of the triangle.
   * @param reference_normal The normal vector defining the projection plane.
   * @return The interior angle at vertex b in radians.
   */
  double compute_triangle_angle(const Point_3& a, const Point_3& b, const Point_3& c, const Vector_3& reference_normal) const {
    // First project the points onto the plane defined by the reference normal.
    const Vector_3 n = reference_normal;
    const Vector_3 u = (b - a) - ((b - a) * n) * n;
    const Vector_3 v = CGAL::cross_product(n, u);
    const Point_2 pa = CGAL::internal::Splat_surface_reconstruction_3::project<Point_3, Vector_3, Point_2>(a, a, u, v);
    const Point_2 pb = CGAL::internal::Splat_surface_reconstruction_3::project<Point_3, Vector_3, Point_2>(b, a, u, v);
    const Point_2 pc = CGAL::internal::Splat_surface_reconstruction_3::project<Point_3, Vector_3, Point_2>(c, a, u, v);

    // Compute the interior angle at vertex b in the projected 2D triangle.
    const double angle = CGAL::internal::Splat_surface_reconstruction_3::triangle_angle<Point_2>(pa, pb, pc);
    return angle;
  }

  /**
   * @brief Triangulates a polygonal halfedge cycle using ear clipping.
   *
   * The cycle is projected once onto a local tangent plane. Valid ears are
   * identified using 2D orientation tests, containment tests, and a 3D normal
   * consistency test. Candidate ears are ordered by their interior angle.
   *
   * After an ear is committed, the halfedge cycle is updated and the remaining
   * polygon is processed again. When only three halfedges remain, the final
   * triangle is created directly.
   *
   * @param cycle Halfedge cycle representing a polygon boundary.
   * @return True if the polygon was successfully triangulated, false otherwise.
  */
  bool ear_clip_and_add_faces(std::vector<halfedge_descriptor> cycle) {
    CGAL_assertion(cycle.size() >= 3);

    // 2D orientation test.
    const auto orient2 = [](const Point_2& a, const Point_2& b, const Point_2& c) {
      return CGAL::orientation(a, b, c);
    };

    std::vector<halfedge_descriptor> original_cycle = cycle;

    std::vector<vertex_descriptor> verts;
    verts.reserve(cycle.size());
    for (halfedge_descriptor h : cycle) {
      verts.push_back(source(h, mesh_));
    }

    // Iteratively remove one ear until only one triangle remains.

    std::vector<vertex_descriptor> disallowed_ear_vertices;

    while (cycle.size() > 3) {
      verts.clear();

      verts.reserve(cycle.size());
      for (halfedge_descriptor h : cycle)
        verts.push_back(source(h, mesh_));

      std::vector<int> idx(cycle.size());
      std::iota(idx.begin(), idx.end(), 0);

      // ----------------------------------------------------------------------
      // Find every valid ear.
      // ----------------------------------------------------------------------

      std::vector<std::pair<double, std::size_t>> ear_candidates
        = find_ear_candidates(
            cycle,
            verts,
            idx,
            disallowed_ear_vertices
          );

      // There should always be at least one valid ear unless the polygon has 3 or fewer vertices.
      bool found_ear = !ear_candidates.empty();

      if (!found_ear && cycle.size() > 3) {
        // Attempt manual triangulation for the remaining vertices.
        std::cout << "Attempting manual triangulation for the remaining vertices.\n";
        for (halfedge_descriptor h : cycle) {
          std::cout << "  Halfedge " << h << " from " << source(h, mesh_) << " to " << target(h, mesh_) << "\n";
        }
        std::vector<std::size_t> ear_clip_stack = triangulate_cycle(verts);
        for (std::size_t v_idx : ear_clip_stack) {
          bool is_disallowed_ear = false;
          bool success = commit_ear_step(cycle, v_idx, is_disallowed_ear, false);

          // Decrement all indices greater than the removed ear vertex.
          for (std::size_t& i : ear_clip_stack) {
            if (i > v_idx) --i;
          }
        }
        return true;
      }

      // There should always be at least one valid ear unless the polygon has 3 or fewer vertices.
      CGAL_assertion(found_ear || cycle.size() <= 3);

      // ----------------------------------------------------
      // commit_ear_step must:
      //  - add the ear triangle face,
      //  - update the mesh halfedge wiring,
      //  - erase the ear vertex from 'cycle'.
      // ----------------------------------------------------

      // Try ears from smallest angle to largest until one can be inserted topologically.
      std::sort(ear_candidates.begin(), ear_candidates.end());
      for (const auto& [angle, best_pos] : ear_candidates) {
        // commit_ear_step will now always return true, so no need to check its return value.
        // std::cout << "Trying to commit ear at position " << best_pos << " with angle " << angle << std::endl;
        // std::cout << "That is vertex " << verts[best_pos].idx() << std::endl;
        bool is_disallowed_ear = false;
        bool success = commit_ear_step(cycle, best_pos, is_disallowed_ear, true);

        if (is_disallowed_ear) {
          disallowed_ear_vertices.push_back(verts[best_pos]);
          break;
        }

        if (!success) {
          return false;
        }

        CGAL_assertion(success);
        break;
      }
    }

    CGAL_assertion(cycle.size() == 3);

    // Commit the last remaining triangle.
    if (cycle.size() == 3)
    {
      bool is_disallowed_ear = false;
      bool success = commit_ear_step(cycle, 1, is_disallowed_ear, false);
      CGAL_assertion(success);
    }

    CGAL_assertion(cycle.empty());

    const auto null_f = boost::graph_traits<TriangleMesh>::null_face();

    // All original cycle vertices should now be part of faces in the mesh.
    for (halfedge_descriptor h : original_cycle) {
      if (face(h, mesh_) == null_f) {
        std::cerr << "Halfedge " << h << " is not part of any face.\n";
      }
      CGAL_assertion(face(h, mesh_) != null_f);
    }

    return true;
  }

  /**
   * @brief Commits one ear removal to the halfedge mesh.
   *
   * For an ear
   *
   *   a -> b -> c
   *
   * a new diagonal `a -> c` is created, the triangle `a-b-c` is assigned a face,
   * and the remaining polygon boundary is rewired to replace
   *
   *   a -> b -> c
   *
   * by
   *
   *   a -> c.
   *
   * The supplied cycle is updated to remove the ear vertex.
   *
   * @param cycle Current polygon halfedge cycle.
   * @param ear_pos Position of the ear vertex in `cycle`.
   * @param is_disallowed_ear Output flag indicating if the ear is disallowed.
   * @param perform_projection_check Flag indicating whether to perform the projection check.
   *
   * @return `true` if the ear was successfully committed.
  */
  bool commit_ear_step(std::vector<halfedge_descriptor>& cycle,
                        std::size_t ear_pos,
                        bool& is_disallowed_ear,
                        bool perform_projection_check)
  {
    const auto null_h = boost::graph_traits<TriangleMesh>::null_halfedge();
    const auto null_f = boost::graph_traits<TriangleMesh>::null_face();
    const auto null_v = boost::graph_traits<TriangleMesh>::null_vertex();

    const std::size_t n = cycle.size();

    // Ensure that the cycle has at least three vertices and the ear position is valid.
    CGAL_assertion(n >= 3);
    CGAL_assertion(ear_pos < n);

    // The final cycle already consists of exactly three halfedges, so no new
    // diagonal is needed. Convert the cycle directly into a triangular face.
    if (n == 3) {

      // Here we must have a valid cycle of three triangles
      CGAL_assertion(cycle[0] != null_h && cycle[1] != null_h && cycle[2] != null_h);
      CGAL_assertion(target(cycle[0], mesh_) == source(cycle[1], mesh_));
      CGAL_assertion(target(cycle[1], mesh_) == source(cycle[2], mesh_));
      CGAL_assertion(target(cycle[2], mesh_) == source(cycle[0], mesh_));
      CGAL_assertion(face(cycle[0], mesh_) == null_f);
      CGAL_assertion(face(cycle[1], mesh_) == null_f);
      CGAL_assertion(face(cycle[2], mesh_) == null_f);
      CGAL_assertion(next(cycle[0], mesh_) == cycle[1]);
      CGAL_assertion(next(cycle[1], mesh_) == cycle[2]);
      CGAL_assertion(next(cycle[2], mesh_) == cycle[0]);

      face_descriptor f = add_face(mesh_);
      CGAL_assertion(f != null_f);

      set_halfedge(f, cycle[0], mesh_);
      for (halfedge_descriptor h : cycle) {
        set_face(h, f, mesh_);
      }

      // This shouldn't be necessary with the assertions above
      // set_next(cycle[0], cycle[1], mesh_);
      // set_next(cycle[1], cycle[2], mesh_);
      // set_next(cycle[2], cycle[0], mesh_);

      cycle.clear();
      return true;
    }

    const std::size_t i_ab     = (ear_pos + n - 1) % n;
    const std::size_t i_bc     = ear_pos;
    const std::size_t i_before = (ear_pos + n - 2) % n;
    const std::size_t i_after  = (ear_pos + 1) % n;

    // Identify the two halfedges entering and leaving the ear vertex.
    halfedge_descriptor h_ab = cycle[i_ab];
    halfedge_descriptor h_bc = cycle[i_bc];

    CGAL_assertion(h_ab != null_h && h_bc != null_h);
    if (h_ab == null_h || h_bc == null_h) {
      return false;
    }

    const vertex_descriptor a = source(h_ab, mesh_);
    const vertex_descriptor b = target(h_ab, mesh_);
    const vertex_descriptor c = target(h_bc, mesh_);

    CGAL_assertion(a != null_v && b != null_v && c != null_v);
    CGAL_assertion(source(h_bc, mesh_) == b);

    if (source(h_bc, mesh_) != b) {
      return false;
    }        

    // Create the diagonal a -> c. Its opposite halfedge c -> a is used to close
    // the new triangular face.

    edge_descriptor e = add_edge(mesh_);
    halfedge_descriptor h_ac = halfedge(e, mesh_);
    halfedge_descriptor h_ca = opposite(h_ac, mesh_);

    // h_vavb : va -> vb
    set_target(h_ac, c, mesh_);
    set_target(h_ca, a, mesh_);

    if (halfedge(a, mesh_) == boost::graph_traits<TriangleMesh>::null_halfedge()) {
      set_halfedge(a, h_ca, mesh_);
    }
    if (halfedge(c, mesh_) == boost::graph_traits<TriangleMesh>::null_halfedge()) {
      set_halfedge(c, h_ac, mesh_);
    }

    // The two boundary halfedges of the ear must not already belong to faces.
    CGAL_assertion(face(h_ac, mesh_) == null_f && face(h_ca, mesh_) == null_f);
    CGAL_assertion(face(h_ab, mesh_) == null_f && face(h_bc, mesh_) == null_f);
    if (face(h_ac, mesh_) != null_f && face(h_ca, mesh_) != null_f) {
      return false;
    }
    if (face(h_ab, mesh_) != null_f || face(h_bc, mesh_) != null_f) {
      return false;
    }
    
    // Construct the new triangular face:
    //     a -> b -> c -> a
    face_descriptor f = add_face(mesh_);
    CGAL_assertion(f != null_f);
    if (f == null_f) {
      return false;
    }

    if (face(h_ca, mesh_) != null_f) {
      return false;
    }
    
    set_halfedge(f, h_ab, mesh_);

    set_face(h_ab, f, mesh_);
    set_face(h_bc, f, mesh_);
    set_face(h_ca, f, mesh_);

    halfedge_descriptor h_next_ab = next(h_ab, mesh_);
    halfedge_descriptor h_next_bc = next(h_bc, mesh_);
    halfedge_descriptor h_next_ca = next(h_ca, mesh_);

    set_next(h_ab, h_bc, mesh_);
    set_next(h_bc, h_ca, mesh_);
    set_next(h_ca, h_ab, mesh_);

    // Rewire the remaining boundary:
    // ... -> a -> b -> c -> ...
    // becomes
    // ... -> a -> c -> ...
    halfedge_descriptor h_before = cycle[i_before];
    halfedge_descriptor h_after  = cycle[i_after];
    CGAL_assertion(h_before != null_h && h_after != null_h);

    set_next(h_before, h_ac, mesh_);
    set_next(h_ac, h_after, mesh_);

    if (perform_projection_check) {
      // Check that all vertices of the new triangle have their connections ordered correctly
      std::vector<vertex_descriptor> triangle_vertices = {a, b, c};

      for (const vertex_descriptor v : triangle_vertices) {
        const Vector_3& normal = surface_approximation_->box_normal(mesh_.point(v));
        if (!CGAL::internal::Splat_surface_reconstruction_3::are_vertex_connections_ordered_correctly
          <vertex_descriptor, halfedge_descriptor, Point_3, Vector_3, FT, Point_2, TriangleMesh>
          (v, mesh_, normal))
        {
          is_disallowed_ear = true;

          // Undo all changes made to the mesh
          set_face(h_ab, null_f, mesh_);
          set_face(h_bc, null_f, mesh_);
          set_face(h_ca, null_f, mesh_);

          set_next(h_ab, h_next_ab, mesh_);
          set_next(h_bc, h_next_bc, mesh_);

          set_next(h_before, h_ab, mesh_);

          // Remove edge AC
          mesh_.remove_edge(edge(h_ac, mesh_));

          // Remove the new face f
          mesh_.remove_face(f);

          return false;
        }
      }
    }

    // Update the explicit cycle representation so that the removed ear vertex
    // is no longer part of the polygon being triangulated.
    cycle[i_ab] = h_ac;
    cycle.erase(cycle.begin() + static_cast<std::ptrdiff_t>(i_bc));

    CGAL_assertion(cycle.size() + 1 == n);

    // Verify that the cycle is still valid after removing the ear vertex.
    for (std::size_t i = 0; i < cycle.size(); ++i) {
      CGAL_assertion(next(cycle[i], mesh_) == cycle[(i + 1) % cycle.size()]);
      CGAL_assertion(target(cycle[i], mesh_) == source(cycle[(i + 1) % cycle.size()], mesh_));
      CGAL_assertion(face(cycle[i], mesh_) == null_f);
    }

    // Verify that the newly created face has the correct halfedges.
    CGAL_assertion(face(h_ab, mesh_) == f);
    CGAL_assertion(face(h_bc, mesh_) == f);
    CGAL_assertion(face(h_ca, mesh_) == f);
    CGAL_assertion(next(h_ab, mesh_) == h_bc);
    CGAL_assertion(next(h_bc, mesh_) == h_ca);
    CGAL_assertion(next(h_ca, mesh_) == h_ab);
    CGAL_assertion(source(h_ab, mesh_) == a);
    CGAL_assertion(source(h_bc, mesh_) == b);
    CGAL_assertion(source(h_ca, mesh_) == c);
    CGAL_assertion(target(h_ab, mesh_) == b);
    CGAL_assertion(target(h_bc, mesh_) == c);
    CGAL_assertion(target(h_ca, mesh_) == a);

    return true;
  }

  /**
   * @brief Computes a triangulation for the given cycle of vertices.
   * 
   * @param cycle The cycle of vertices to be triangulated.
   * @return A vector of indices representing the clipped vertices in the order they should be clipped.
   */
  std::vector<std::size_t> triangulate_cycle(const std::vector<vertex_descriptor>& cycle) {

    std::vector<std::size_t> clipped_vertices;
    std::vector<bool> is_cycle_vertex_clipped(cycle.size(), false);
    std::size_t num_ears_remaining = cycle.size();
    bool ok = triangulate_cycle(cycle, is_cycle_vertex_clipped, num_ears_remaining, clipped_vertices);

    std::cout << "Triangulation result: " << (ok ? "success" : "failure") << std::endl;

    if (!ok) {
      std::cout << "Triangulation failed." << std::endl;
      export_halfedge_mesh_json(mesh_, "triangulation_failed.json");
    }

    return clipped_vertices;
  }

  bool triangulate_cycle(const std::vector<vertex_descriptor>& cycle,
    std::vector<bool>& is_cycle_vertex_clipped,
    std::size_t num_ears_remaining,
    std::vector<std::size_t>& clipped_vertices_stack)
  {
    if (num_ears_remaining < 3)
      return false;

    // Exactly one triangle is left
    if (num_ears_remaining == 3) {
      // Find the three remaining vertices
      std::vector<std::size_t> remaining_vertices;
      for (std::size_t i = 0; i < cycle.size(); ++i) {
        if (!is_cycle_vertex_clipped[i])
          remaining_vertices.push_back(i);
      }
      CGAL_assertion(remaining_vertices.size() == 3);

      // Clip one remaining triangle by adding one of its vertices to the clipped vertices stack.
      clipped_vertices_stack.push_back(remaining_vertices[0]);

      if (is_triangulation_geometrically_valid(cycle, clipped_vertices_stack))
        return true;

      clipped_vertices_stack.pop_back();
      return false;
    }

    // Try clipping every remaining ear
    for (std::size_t i = 0; i < cycle.size(); ++i) {
      // Skip vertices that have already been clipped.
      if (is_cycle_vertex_clipped[i])
        continue;

      // Clip the ear
      clipped_vertices_stack.push_back(i);
      is_cycle_vertex_clipped[i] = true;

      if (triangulate_cycle(cycle, is_cycle_vertex_clipped, num_ears_remaining - 1, clipped_vertices_stack))
        return true;

      // Undo the clipping of the ear.
      clipped_vertices_stack.pop_back();
      is_cycle_vertex_clipped[i] = false;
    }
    return false;
  }

  /**
   * @brief Checks if the triangulation formed by the clipped vertices stack is geometrically valid.
   * 
   * @param cycle The cycle of vertices being triangulated.
   * @param clipped_vertices_stack The stack of clipped vertices in the order they were clipped.
   * @return true if the triangulation is geometrically valid, false otherwise.
   */
  bool is_triangulation_geometrically_valid(
    const std::vector<vertex_descriptor>& cycle,
    const std::vector<std::size_t>& clipped_vertices_stack)
  {
    // Check all triangles formed by the clipped vertices stack
    std::vector<vertex_descriptor> remaining_cycle = cycle;

    for (std::size_t i = 0; i < clipped_vertices_stack.size(); ++i) {
      const vertex_descriptor v = cycle[clipped_vertices_stack[i]];

      // This ear represents a triangle formed by the ear vertex and its two adjacent vertices in the remaining cycle.
      // Find the two adjacent vertices of the ear in the remaining cycle.
      std::size_t ear_index = std::distance(remaining_cycle.begin(), std::find(remaining_cycle.begin(), remaining_cycle.end(), v));
      std::size_t prev_index = (ear_index + remaining_cycle.size() - 1) % remaining_cycle.size();
      std::size_t next_index = (ear_index + 1) % remaining_cycle.size();
      const vertex_descriptor v_prev = remaining_cycle[prev_index];
      const vertex_descriptor v_next = remaining_cycle[next_index];

      // Check if the triangle formed by the ear and its adjacent vertices is geometrically valid.
      if (!is_triangle_geometrically_valid(v_prev, v, v_next)) {
        return false;
      }

      auto it = std::find(remaining_cycle.begin(), remaining_cycle.end(), v);
      if (it != remaining_cycle.end()) {
        remaining_cycle.erase(it);
      }
    }

    return true;
  }

  /**
   * @brief Checks if the triangle formed by the given vertices is geometrically valid.
   * 
   * @param v1 The first vertex of the triangle.
   * @param v2 The second vertex of the triangle.
   * @param v3 The third vertex of the triangle.
   * @return true if the triangle is geometrically valid, false otherwise.
   */
  bool is_triangle_geometrically_valid(
    const vertex_descriptor v1,
    const vertex_descriptor v2,
    const vertex_descriptor v3)
  {
    Point_3 p1 = mesh_.point(v1);
    Point_3 p2 = mesh_.point(v2);
    Point_3 p3 = mesh_.point(v3);

    Point_3 min_point(
      std::min({p1.x(), p2.x(), p3.x()}),
      std::min({p1.y(), p2.y(), p3.y()}),
      std::min({p1.z(), p2.z(), p3.z()})
    );

    Point_3 max_point(
      std::max({p1.x(), p2.x(), p3.x()}),
      std::max({p1.y(), p2.y(), p3.y()}),
      std::max({p1.z(), p2.z(), p3.z()})
    );

    int min_cell_x, min_cell_y, min_cell_z;
    int max_cell_x, max_cell_y, max_cell_z;

    if (!grid_.to_grid_coordinates(min_point, min_cell_x, min_cell_y, min_cell_z))
      return false;

    if (!grid_.to_grid_coordinates(max_point, max_cell_x, max_cell_y, max_cell_z))
      return false;
    
    std::unordered_set<face_descriptor> visited_faces;

    for (int x = min_cell_x; x <= max_cell_x; ++x) {
      for (int y = min_cell_y; y <= max_cell_y; ++y) {
        for (int z = min_cell_z; z <= max_cell_z; ++z) {
          std::size_t flat_index = grid_.flat_index(x, y, z);
          for (const vertex_descriptor vtx : mesh_vertices_per_cell_[flat_index]) {
            // Iterate over all attached faces
            for (halfedge_descriptor h : halfedges_around_target(vtx, mesh_)) {

              face_descriptor f = face(h, mesh_);

              if (f == boost::graph_traits<TriangleMesh>::null_face())
                continue; 

              if (next(next(next(h, mesh_), mesh_), mesh_) != h) {
                // no triangle
                continue;
              }

              if (!visited_faces.insert(f).second)
                continue;

              vertex_descriptor v1 = source(h, mesh_);
              vertex_descriptor v2 = target(h, mesh_);
              vertex_descriptor v3 = target(next(h, mesh_), mesh_);

              const Point_3& q1 = mesh_.point(v1);
              const Point_3& q2 = mesh_.point(v2);
              const Point_3& q3 = mesh_.point(v3);

              if (!are_triangles_compatible(p1, p2, p3, q1, q2, q3)) {
                return false;
              }
            }
          }
        }
      }
    }

    return true;
  }
  
  /**
   * @brief Checks if two triangles are geometrically compatible.
   * 
   * @param a The first vertex of the first triangle.
   * @param b The second vertex of the first triangle.
   * @param c The third vertex of the first triangle.
   * @param d The first vertex of the second triangle.
   * @param e The second vertex of the second triangle.
   * @param f The third vertex of the second triangle.
   * @return true if the triangles are compatible, false otherwise.
   */
  bool are_triangles_compatible(
    const Point_3& a,
    const Point_3& b,
    const Point_3& c,
    const Point_3& d,
    const Point_3& e,
    const Point_3& f)
  {
    return !CGAL::internal::Splat_surface_reconstruction_3::triangles_conflict<Kernel>(
      a, b, c, d, e, f
    );
  }












  template <typename Point>
  bool export_halfedge_mesh_json(const CGAL::Surface_mesh<Point>& mesh, const std::string& filename) const
  {
    std::cout << "Start exporting halfedge mesh to " << filename << std::endl;
    using Mesh = CGAL::Surface_mesh<Point>;

    std::ofstream out(filename);
    if (!out) {
      std::cerr << "Could not open " << filename << '\n';
      return false;
    }

    out << "{\n";

    // --------------------------------------------------
    // Vertices: descriptor ID and 3D position
    // --------------------------------------------------
    out << "  \"vertices\": [\n";

    bool first = true;
    for (const auto v : mesh.vertices()) {
      if (!first) out << ",\n";
      first = false;

      const Point& p = mesh.point(v);
      const Vector_3 normal = normals_pm_[v];
      const Vector_3 box_normal = surface_approximation_->box_normal(p);
      Vector_3 cross_product_normal = Vector_3(0, 0, 0);

      bool found_loop = false;

      // Find the longest attached loop
      size_t longest_loop_length = 0;
      halfedge_descriptor longest_loop_halfedge;
      for (const auto h : halfedges_around_target(v, mesh)) {
        size_t loop_length = 0;
        auto h_loop = h;
        bool found_loop_in_this_iteration = false;
        for (size_t i = 0; i < 100; i++) {
          h_loop = next(h_loop, mesh);
          ++loop_length;
          if (h_loop == h) {
            found_loop_in_this_iteration = true;
            found_loop = true;
            break;
          }
        }
        if (loop_length > longest_loop_length) {
          longest_loop_length = loop_length;
          longest_loop_halfedge = h;
        }
      }

      if (found_loop) {
        // Compute the normal based on the cross product of the edges of the longest loop
        Point_3 prev_v = mesh.point(source(longest_loop_halfedge, mesh));
        Point_3 next_v = mesh.point(target(next(longest_loop_halfedge, mesh), mesh));
        Vector_3 to_prev = prev_v - p;
        Vector_3 to_next = next_v - p;
        cross_product_normal = CGAL::cross_product(to_next, to_prev);
        if (cross_product_normal.squared_length() == 0) {
          cross_product_normal = Vector_3(0, 0, 0);
        }
        else {
          cross_product_normal = cross_product_normal / std::sqrt(cross_product_normal.squared_length());
        }
      }

      out << "    {\"id\": " << v.idx()
          << ", \"point\": ["
          << CGAL::to_double(p.x()) << ", "
          << CGAL::to_double(p.y()) << ", "
          << CGAL::to_double(p.z()) << "], "
          << "\"normal\": ["
          << CGAL::to_double(normal.x()) << ", "
          << CGAL::to_double(normal.y()) << ", "
          << CGAL::to_double(normal.z()) << "], "
          << "\"box_normal\": ["
          << CGAL::to_double(box_normal.x()) << ", "
          << CGAL::to_double(box_normal.y()) << ", "
          << CGAL::to_double(box_normal.z()) << "], "
          << "\"cross_product_normal\": ["
          << CGAL::to_double(cross_product_normal.x()) << ", "
          << CGAL::to_double(cross_product_normal.y()) << ", "
          << CGAL::to_double(cross_product_normal.z()) << "]}";
    }

    out << "\n  ],\n";

    // --------------------------------------------------
    // Faces: ordered vertex IDs around each face
    // --------------------------------------------------
    out << "  \"faces\": [\n";

    first = true;
    for (const auto f : mesh.faces()) {
      if (!first) out << ",\n";
      first = false;

      out << "    {\"id\": " << f.idx() << ", \"vertices\": [";

      const auto h0 = halfedge(f, mesh);
      auto h = h0;
      bool first_vertex = true;

      do {
        if (!first_vertex) out << ", ";
        first_vertex = false;

        out << source(h, mesh).idx();
        h = next(h, mesh);
      } while (h != h0);

      out << "]}";
    }

    out << "\n  ],\n";

    // --------------------------------------------------
    // Splats
    // --------------------------------------------------
    // out << "  \"splats\": [\n";

    // const std::vector<FT> splat_sizes = grid_.splat_sizes();
    // const std::vector<Vector_3> splat_normals = grid_.normals();
    // const std::vector<Point> splat_positions = grid_.points();

    // for (std::size_t i = 0; i < splat_sizes.size(); ++i) {
    //   if (i > 0) out << ",\n";

    //   out << "    {\"size\": " << CGAL::to_double(splat_sizes[i])
    //       << ", \"normal\": ["
    //       << CGAL::to_double(splat_normals[i].x()) << ", "
    //       << CGAL::to_double(splat_normals[i].y()) << ", "
    //       << CGAL::to_double(splat_normals[i].z()) << "], "
    //       << "\"position\": ["
    //       << CGAL::to_double(splat_positions[i].x()) << ", "
    //       << CGAL::to_double(splat_positions[i].y()) << ", "
    //       << CGAL::to_double(splat_positions[i].z()) << "]}";
    // }
    // out << "\n  ],\n";

    // --------------------------------------------------
    // Half-edges: complete directed connectivity
    // --------------------------------------------------
    out << "  \"halfedges\": [\n";

    first = true;
    for (const auto h : mesh.halfedges()) {
      if (!first) out << ",\n";
      first = false;

      const auto opp = opposite(h, mesh);
      const auto nxt = next(h, mesh);
      const auto f = face(h, mesh);

      // -1 represents the null face (a boundary half-edge).
      const long long face_id =
          (f == Mesh::null_face())
              ? -1LL
              : static_cast<long long>(f.idx());

      out << "    {\"id\": " << h.idx()
          << ", \"source\": " << source(h, mesh).idx()
          << ", \"target\": " << target(h, mesh).idx()
          << ", \"opposite\": " << opp.idx()
          << ", \"next\": " << nxt.idx()
          << ", \"face\": " << face_id
          << "}";
    }

    out << "\n  ]\n";
    out << "}\n";

    if (!out) {
      std::cerr << "Failed while writing " << filename << '\n';
      return false;
    }

    std::cout << "Exported mesh to " << filename << '\n';
    return true;
  }

};

} // namespace Splat_surface_reconstruction_3
} // namespace internal
} // namespace CGAL

#endif // CGAL_INTERNAL_SPLAT_SURFACE_RECONSTRUCTION_3_TRIANGULATION_H
