#pragma once
#include "test_support.h"
inline bool test_splat_constructor_indexes_points() {
  Splat_fixture f;
  return SplatTestAccess::cells(f.approximation).size() == f.grid.number_of_cells() &&
         SplatTestAccess::point_ids_in_box(f.approximation, 2, 2, 2) == std::vector<Index>{0};
}
inline void run_splat_constructor_tests(TestData& data) {
  test(test_splat_constructor_indexes_points, "test_splat_constructor_indexes_points", data);
}
