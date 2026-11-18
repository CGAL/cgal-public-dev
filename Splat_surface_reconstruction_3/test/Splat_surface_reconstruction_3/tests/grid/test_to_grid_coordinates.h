#pragma once
#include "test_support.h"

inline TestGrid coordinates_test_grid() { return GridTestAccess::make_grid(1, -2, -3, -4, 1, 1, 1.5); }
inline bool coordinates_equal(const TestGrid& grid, const Point_3& p, int ex, int ey, int ez) {
  int x = -1, y = -1, z = -1;
  return grid.to_grid_coordinates(p, x, y, z) && x == ex && y == ey && z == ez;
}
inline bool test_to_grid_coordinates_minimum() {
  return coordinates_equal(coordinates_test_grid(), Point_3(-2, -3, -4), 0, 0, 0);
}
inline bool test_to_grid_coordinates_interior_boundary() {
  return coordinates_equal(coordinates_test_grid(), Point_3(-1, -1, -1), 1, 2, 3);
}
inline bool test_to_grid_coordinates_maximum() {
  return coordinates_equal(coordinates_test_grid(), Point_3(1, 1, 1.5), 2, 3, 5);
}
inline bool test_to_grid_coordinates_zero_extent() {
  return coordinates_equal(GridTestAccess::make_grid(1, 0, 0, 0, 0, 0, 0), Point_3(0, 0, 0), 0, 0, 0);
}
inline bool test_to_grid_coordinates_outside_bounds() {
  const TestGrid grid = coordinates_test_grid();
  for (const Point_3 p : {Point_3(-2.01, 0, 0), Point_3(1.01, 0, 0), Point_3(0, -3.01, 0),
                           Point_3(0, 1.01, 0), Point_3(0, 0, -4.01), Point_3(0, 0, 1.51)}) {
    int x = -7, y = -7, z = -7;
    if (grid.to_grid_coordinates(p, x, y, z) || x != -7 || y != -7 || z != -7)
      return false;
  }
  return true;
}
inline void run_to_grid_coordinates_tests(TestData& data) {
  test(test_to_grid_coordinates_minimum, "test_to_grid_coordinates_minimum", data);
  test(test_to_grid_coordinates_interior_boundary, "test_to_grid_coordinates_interior_boundary", data);
  test(test_to_grid_coordinates_maximum, "test_to_grid_coordinates_maximum", data);
  test(test_to_grid_coordinates_zero_extent, "test_to_grid_coordinates_zero_extent", data);
  test(test_to_grid_coordinates_outside_bounds, "test_to_grid_coordinates_outside_bounds", data);
}
