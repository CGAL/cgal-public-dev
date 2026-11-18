#pragma once
#include "test_support.h"
inline bool test_splat_point_ids_in_box_containing_cell() {
  Splat_fixture f;
  return SplatTestAccess::point_ids_in_box(f.approximation, 2,2,2) == std::vector<Index>{0};
}
inline bool test_splat_point_ids_in_box_neighbor_cell() {
  Splat_fixture f;
  return SplatTestAccess::point_ids_in_box(f.approximation, 3,2,2).empty();
}
inline void run_splat_point_ids_in_box_tests(TestData& data) {
  test(test_splat_point_ids_in_box_containing_cell, "test_splat_point_ids_in_box_containing_cell", data);
  test(test_splat_point_ids_in_box_neighbor_cell, "test_splat_point_ids_in_box_neighbor_cell", data);
}
