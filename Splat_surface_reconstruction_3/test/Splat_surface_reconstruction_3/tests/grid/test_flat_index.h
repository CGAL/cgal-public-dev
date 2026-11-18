#pragma once
#include "test_support.h"

inline bool test_flat_index_consecutive() {
  const TestGrid grid = GridTestAccess::make_grid(1, 0, 0, 0, 2, 3, 4);
  std::size_t next = 0;
  for (int x = 0; x < 2; ++x)
    for (int y = 0; y < 3; ++y)
      for (int z = 0; z < 4; ++z)
        if (grid.flat_index(x, y, z) != next++) return false;
  return next == grid.number_of_cells();
}
inline void run_flat_index_tests(TestData& data) { test(test_flat_index_consecutive, "test_flat_index_consecutive", data); }
