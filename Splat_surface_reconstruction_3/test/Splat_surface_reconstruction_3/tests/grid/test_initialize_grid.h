#pragma once
#include "test_support.h"

inline bool test_initialize_grid_rounded_dimensions() {
  const TestGrid grid = make_geometry_test_grid();
  return GridTestAccess::nx(grid) == 4 && GridTestAccess::ny(grid) == 6 && GridTestAccess::nz(grid) == 9;
}
inline bool test_initialize_grid_zero_extent() {
  const TestGrid grid = GridTestAccess::make_grid(1, 0, 0, 0, 0, 0, 0);
  return GridTestAccess::nx(grid) == 1 && GridTestAccess::ny(grid) == 1 && GridTestAccess::nz(grid) == 1;
}
inline void run_initialize_grid_tests(TestData& data) {
  test(test_initialize_grid_rounded_dimensions, "test_initialize_grid_rounded_dimensions", data);
  test(test_initialize_grid_zero_extent, "test_initialize_grid_zero_extent", data);
}
