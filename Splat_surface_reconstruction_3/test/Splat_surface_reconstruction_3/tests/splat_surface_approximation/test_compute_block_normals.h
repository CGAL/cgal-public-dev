#pragma once
#include "test_support.h"
inline bool test_splat_block_normals_align_with_samples() {
  Splat_fixture f;
  const auto normals = SplatTestAccess::compute_block_normals(f.approximation);
  return normals.size() == f.grid.number_of_cells() &&
         normals[f.grid.flat_index(2,2,2)] * Vector_3(0,0,1) > .99;
}
inline bool test_splat_block_normals_empty_cell() {
  Splat_fixture f;
  const auto normals = SplatTestAccess::compute_block_normals(f.approximation);
  return normals[f.grid.flat_index(0,0,0)] == CGAL::NULL_VECTOR;
}

inline void run_splat_compute_block_normals_tests(TestData& data) {
  test(test_splat_block_normals_align_with_samples, "test_splat_block_normals_align_with_samples", data);
  test(test_splat_block_normals_empty_cell, "test_splat_block_normals_empty_cell", data);
}
