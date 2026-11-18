#pragma once
#include "test_support.h"

inline bool test_valid_coordinates_inside() {
  const TestGrid grid = GridTestAccess::make_grid(1, 0, 0, 0, 2, 3, 4);
  for (int x = 0; x < 2; ++x)
    for (int y = 0; y < 3; ++y)
      for (int z = 0; z < 4; ++z)
        if (!grid.valid_coordinates(x, y, z)) return false;
  return true;
}
inline bool test_valid_coordinates_outside() {
  const TestGrid grid = GridTestAccess::make_grid(1, 0, 0, 0, 2, 3, 4);
  return !grid.valid_coordinates(-1, 0, 0) && !grid.valid_coordinates(0, -1, 0) &&
         !grid.valid_coordinates(0, 0, -1) && !grid.valid_coordinates(2, 0, 0) &&
         !grid.valid_coordinates(0, 3, 0) && !grid.valid_coordinates(0, 0, 4);
}
inline void run_valid_coordinates_tests(TestData& data) {
  test(test_valid_coordinates_inside, "test_valid_coordinates_inside", data);
  test(test_valid_coordinates_outside, "test_valid_coordinates_outside", data);
}
