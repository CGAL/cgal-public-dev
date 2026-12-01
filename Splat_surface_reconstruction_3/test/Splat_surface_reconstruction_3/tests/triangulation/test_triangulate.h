#pragma once

#include "../common.h"
#include "../splat_surface_approximation/test_support.h"

using Triangulation =
  CGAL::internal::Splat_surface_reconstruction_3::Triangulation<Kernel, Polyhedron>;

inline void make_boundary_polygon(Polyhedron& mesh, const std::vector<Point_3>& points) {
  std::vector<Polyhedron::Vertex_index> vertices;
  vertices.reserve(points.size());

  for (const Point_3& point : points) {
    vertices.push_back(mesh.add_vertex(point));
  }

  const auto face = mesh.add_face(vertices);
  TEST_ASSERT(face != Polyhedron::null_face(), "Could not create polygon fixture");
}

inline bool test_triangulate_fills_quadrilateral_cycle() {
  Polyhedron mesh;
  make_boundary_polygon(mesh, {
    Point_3(0, 0, 0),
    Point_3(1, 0, 0),
    Point_3(1, 1, 0),
    Point_3(0, 1, 0)
  });
  CGAL::Polygon_mesh_processing::triangulate_faces(mesh);

  auto [normals, created] =
    mesh.add_property_map<Polyhedron::Vertex_index, Vector_3>("v:normal", Vector_3(0, 0, 1));
  TEST_ASSERT(created, "Could not create vertex normal map");

  CGAL::Box_grid<Kernel> grid(1, -1, -1, -1, 2, 2, 1);
  const std::vector<std::vector<Polyhedron::Vertex_index>> vertices_per_cell(grid.number_of_cells());
  Triangulation triangulation(mesh, grid, nullptr, vertices_per_cell, normals);
  triangulation.triangulate();

  TEST_ASSERT(mesh.number_of_faces() == 4, "Quadrilateral boundary was not filled with two triangles");
  TEST_ASSERT(CGAL::is_triangle_mesh(mesh), "Quadrilateral result is not a triangle mesh");
  TEST_ASSERT(CGAL::is_valid_polygon_mesh(mesh), "Quadrilateral result is not a valid polygon mesh");
  return true;
}

inline bool test_triangulate_fills_triangle_cycle() {
  Polyhedron mesh;
  make_boundary_polygon(mesh, {
    Point_3(0, 0, 0),
    Point_3(1, 0, 0),
    Point_3(0, 1, 0)
  });

  auto [normals, created] =
    mesh.add_property_map<Polyhedron::Vertex_index, Vector_3>("v:normal", Vector_3(0, 0, 1));
  TEST_ASSERT(created, "Could not create vertex normal map");

  CGAL::Box_grid<Kernel> grid(1, -1, -1, -1, 2, 2, 1);
  const std::vector<std::vector<Polyhedron::Vertex_index>> vertices_per_cell(grid.number_of_cells());
  Triangulation triangulation(mesh, grid, nullptr, vertices_per_cell, normals);
  triangulation.triangulate();

  TEST_ASSERT(mesh.number_of_faces() == 2, "Triangle boundary was not filled");
  TEST_ASSERT(CGAL::is_triangle_mesh(mesh), "Triangle result is not a triangle mesh");
  TEST_ASSERT(CGAL::is_valid_polygon_mesh(mesh), "Triangle result is not a valid polygon mesh");
  return true;
}

inline bool test_ear_clipping_fills_quadrilateral_cycle() {
  const std::vector<Point_3> points{
    Point_3(0, 0, 0),
    Point_3(1, 0, 0),
    Point_3(1, 1, 0),
    Point_3(0, 1, 0)
  };
  const std::vector<Vector_3> point_normals(points.size(), Vector_3(0, 0, -1));
  Splat_fixture surface(points, point_normals);

  Polyhedron mesh;
  const std::vector<Point_3> reversed_points(points.rbegin(), points.rend());
  make_boundary_polygon(mesh, reversed_points);
  CGAL::Polygon_mesh_processing::triangulate_faces(mesh);

  auto [normals, created] =
    mesh.add_property_map<Polyhedron::Vertex_index, Vector_3>("v:normal", Vector_3(0, 0, -1));
  TEST_ASSERT(created, "Could not create vertex normal map");

  const std::vector<std::vector<Polyhedron::Vertex_index>> vertices_per_cell(surface.grid.number_of_cells());
  Triangulation triangulation(mesh, surface.grid, &surface.approximation, vertices_per_cell, normals, false);
  triangulation.triangulate();

  TEST_ASSERT(mesh.number_of_faces() == 4, "Ear clipping did not fill the quadrilateral boundary");
  TEST_ASSERT(CGAL::is_triangle_mesh(mesh), "Ear-clipped result is not a triangle mesh");
  TEST_ASSERT(CGAL::is_valid_polygon_mesh(mesh), "Ear-clipped result is not a valid polygon mesh");
  return true;
}

inline void run_triangulation_tests(TestData& data) {
  test(test_triangulate_fills_triangle_cycle, "test_triangulate_fills_triangle_cycle", data);
  test(test_triangulate_fills_quadrilateral_cycle, "test_triangulate_fills_quadrilateral_cycle", data);
  test(test_ear_clipping_fills_quadrilateral_cycle, "test_ear_clipping_fills_quadrilateral_cycle", data);
}
