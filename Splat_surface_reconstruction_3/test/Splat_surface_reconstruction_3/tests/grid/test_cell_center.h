#pragma once
#include "test_support.h"
inline bool test_cell_center_negative_origin() {
  return approxEq(make_geometry_test_grid().cell_center(1, 2, 3), Point_3(-0.25, -0.75, -1.25));
}
inline void run_cell_center_tests(TestData& data) { test(test_cell_center_negative_origin, "test_cell_center_negative_origin", data); }
