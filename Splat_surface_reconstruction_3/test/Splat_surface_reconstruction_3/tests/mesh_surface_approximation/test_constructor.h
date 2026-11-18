#pragma once
#include "test_support.h"
inline bool test_mesh_constructor_indexes_triangle() {
  Mesh_fixture f;
  return MeshTestAccess::triangles(f.approximation).size() == 1 &&
         MeshTestAccess::cells(f.approximation).size() == f.grid.number_of_cells() &&
         MeshTestAccess::triangle_ids_in_box(f.approximation, 2,2,2) == std::vector<Index>{0};
}
inline bool test_mesh_constructor_empty_mesh() {
  Mesh_fixture f{Polyhedron{}};
  return MeshTestAccess::triangles(f.approximation).empty() &&
         MeshTestAccess::cells(f.approximation).size() == f.grid.number_of_cells();
}
inline bool test_mesh_constructor_rejects_outside_triangle() {
  Polyhedron mesh;
  const auto a = mesh.add_vertex(Point_3(3,0,0));
  const auto b = mesh.add_vertex(Point_3(3,1,0));
  const auto c = mesh.add_vertex(Point_3(3,0,1));
  TEST_ASSERT(mesh.add_face(a,b,c) != Polyhedron::null_face(), "Could not create face");
  try {
    Mesh_fixture f(std::move(mesh));
  }
  catch (const std::out_of_range&) {
    return true;
  }
  return false;
}
inline void run_mesh_constructor_tests(TestData& data) {
  test(test_mesh_constructor_indexes_triangle, "test_mesh_constructor_indexes_triangle", data);
  test(test_mesh_constructor_empty_mesh, "test_mesh_constructor_empty_mesh", data);
  test(test_mesh_constructor_rejects_outside_triangle, "test_mesh_constructor_rejects_outside_triangle", data);
}
