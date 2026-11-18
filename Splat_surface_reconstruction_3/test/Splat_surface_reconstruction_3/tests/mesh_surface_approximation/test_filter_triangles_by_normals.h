#pragma once
#include "test_support.h"
inline bool test_mesh_filter_opposing_normal() {
  Polyhedron mesh = make_single_triangle_mesh();
  for (int i = 0; i < 2; ++i) {
    const auto a = mesh.add_vertex(Point_3(.2,.2,.5));
    const auto b = mesh.add_vertex(Point_3(.8,.2,.5));
    const auto c = mesh.add_vertex(Point_3(.2,.8,.5));
    TEST_ASSERT((i == 0 ? mesh.add_face(a,b,c) : mesh.add_face(a,c,b)) != Polyhedron::null_face(), "Could not create face");
  }
  Mesh_fixture f(std::move(mesh));
  MeshTestAccess::filter_triangles_by_normals(f.approximation);
  return MeshTestAccess::triangle_ids_within_distance_d_of_box(f.approximation, 2,2,2) == (std::vector<Index>{0,1}) &&
         MeshTestAccess::triangle_ids_in_box(f.approximation, 2,2,2).size() == 3;
}
inline bool test_mesh_filter_empty_cells() {
  Mesh_fixture f{Polyhedron{}};
  MeshTestAccess::filter_triangles_by_normals(f.approximation);
  return MeshTestAccess::triangle_ids_within_distance_d_of_box(f.approximation, 2,2,2).empty();
}
inline void run_mesh_filter_triangles_by_normals_tests(TestData& data) {
  test(test_mesh_filter_opposing_normal, "test_mesh_filter_opposing_normal", data);
  test(test_mesh_filter_empty_cells, "test_mesh_filter_empty_cells", data);
}
