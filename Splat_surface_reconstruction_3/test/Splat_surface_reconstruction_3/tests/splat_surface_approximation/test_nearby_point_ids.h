#pragma once
#include "test_support.h"
inline bool test_splat_nearby_points_sorted_unique() {
  Splat_fixture f({Point_3(.5,.5,.5), Point_3(1.5,.5,.5)}, {Vector_3(0,0,1), Vector_3(0,0,1)});
  return SplatTestAccess::nearby_point_ids(f.approximation, Point_3(.5,.5,.5), 1) == (std::vector<Index>{0,1});
}
inline bool test_splat_nearby_points_outside_grid() {
  Splat_fixture f;
  return SplatTestAccess::nearby_point_ids(f.approximation, Point_3(3,0,0), 1).empty();
}
inline void run_splat_nearby_point_ids_tests(TestData& data) {
  test(test_splat_nearby_points_sorted_unique, "test_splat_nearby_points_sorted_unique", data);
  test(test_splat_nearby_points_outside_grid, "test_splat_nearby_points_outside_grid", data);
}
