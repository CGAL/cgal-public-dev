#pragma once
#include "test_support.h"
inline bool test_number_of_cells_rounded() { return make_geometry_test_grid().number_of_cells() == 216; }
inline bool test_number_of_cells_zero_extent() {
  return GridTestAccess::make_grid(1, 0, 0, 0, 0, 0, 0).number_of_cells() == 1;
}
inline void run_number_of_cells_tests(TestData& data) {
  test(test_number_of_cells_rounded, "test_number_of_cells_rounded", data);
  test(test_number_of_cells_zero_extent, "test_number_of_cells_zero_extent", data);
}
