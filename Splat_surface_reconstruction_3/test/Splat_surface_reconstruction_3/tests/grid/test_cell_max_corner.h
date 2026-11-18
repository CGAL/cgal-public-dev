#pragma once
#include "test_support.h"
inline bool test_cell_max_corner_negative_origin() {
  return approxEq(make_geometry_test_grid().cell_max_corner(1, 2, 3), Point_3(0, -0.5, -1));
}
inline void run_cell_max_corner_tests(TestData& data) { test(test_cell_max_corner_negative_origin, "test_cell_max_corner_negative_origin", data); }
