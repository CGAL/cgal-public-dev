#pragma once
#include "test_support.h"
inline bool test_mesh_block_normals_align_with_triangle() {
  Mesh_fixture f;
  const auto normals = MeshTestAccess::compute_block_normals(f.approximation);
  return normals.size() == f.grid.number_of_cells() && normals[f.grid.flat_index(2,2,2)] * Vector_3(0,0,1) > .99;
}
inline bool test_mesh_block_normals_empty_cell() {
  Mesh_fixture f;
  const auto normals = MeshTestAccess::compute_block_normals(f.approximation);
  return normals[f.grid.flat_index(0,0,0)] == CGAL::NULL_VECTOR;
}
inline void run_mesh_compute_block_normals_tests(TestData& data) {
  test(test_mesh_block_normals_align_with_triangle, "test_mesh_block_normals_align_with_triangle", data);
  test(test_mesh_block_normals_empty_cell, "test_mesh_block_normals_empty_cell", data);
}
