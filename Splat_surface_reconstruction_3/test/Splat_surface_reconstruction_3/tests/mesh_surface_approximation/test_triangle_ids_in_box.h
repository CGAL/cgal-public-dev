#pragma once
#include "test_support.h"
inline bool test_mesh_triangle_ids_containing_cell() {
  Mesh_fixture f;
  return MeshTestAccess::triangle_ids_in_box(f.approximation, 2,2,2) == std::vector<Index>{0};
}
inline bool test_mesh_triangle_ids_empty_cell() {
  Mesh_fixture f;
  return MeshTestAccess::triangle_ids_in_box(f.approximation, 3,2,2).empty();
}
inline void run_mesh_triangle_ids_in_box_tests(TestData& data) {
  test(test_mesh_triangle_ids_containing_cell, "test_mesh_triangle_ids_containing_cell", data);
  test(test_mesh_triangle_ids_empty_cell, "test_mesh_triangle_ids_empty_cell", data);
}
