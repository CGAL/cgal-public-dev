#pragma once
#include "test_support.h"
inline bool test_splat_point_ids_within_distance_neighbor() {
  Splat_fixture f;
  return SplatTestAccess::point_ids_within_distance_d_of_box(f.approximation, 3,2,2) == std::vector<Index>{0};
}
inline bool test_splat_point_ids_within_distance_far() {
  Splat_fixture f;
  return SplatTestAccess::point_ids_within_distance_d_of_box(f.approximation, 0,0,0).empty();
}
inline void run_splat_point_ids_within_distance_d_of_box_tests(TestData& data) {
  test(test_splat_point_ids_within_distance_neighbor, "test_splat_point_ids_within_distance_neighbor", data);
  test(test_splat_point_ids_within_distance_far, "test_splat_point_ids_within_distance_far", data);
}
