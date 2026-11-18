#pragma once
#include "test_support.h"

inline bool test_inside_grid_maximum_boundary() {
  const TestGrid grid = GridTestAccess::make_grid(1, -2, -3, -4, 1, 1, 1.5);
  return grid.is_point_inside_grid(Point_3(1, 1, 1.5));
}
inline bool test_inside_grid_partial_cell_outside_bounds() {
  const TestGrid grid = GridTestAccess::make_grid(1, -2, -3, -4, 1, 1, 1.5);
  return !grid.is_point_inside_grid(Point_3(0, 0, 1.75));
}
inline bool test_inside_grid_outside_each_boundary() {
  const TestGrid grid = GridTestAccess::make_grid(1, -2, -3, -4, 1, 1, 1.5);
  for (const Point_3 p : {Point_3(-2.01, 0, 0), Point_3(1.01, 0, 0), Point_3(0, -3.01, 0),
                           Point_3(0, 1.01, 0), Point_3(0, 0, -4.01), Point_3(0, 0, 1.51)})
    if (grid.is_point_inside_grid(p)) return false;
  return true;
}
inline void run_is_point_inside_grid_tests(TestData& data) {
  test(test_inside_grid_maximum_boundary, "test_inside_grid_maximum_boundary", data);
  test(test_inside_grid_partial_cell_outside_bounds, "test_inside_grid_partial_cell_outside_bounds", data);
  test(test_inside_grid_outside_each_boundary, "test_inside_grid_outside_each_boundary", data);
}
