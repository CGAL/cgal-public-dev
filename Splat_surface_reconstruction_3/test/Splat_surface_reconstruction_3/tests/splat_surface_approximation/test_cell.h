#pragma once
#include "test_support.h"
inline bool test_splat_cell_valid() {
  Splat_fixture f;
  const auto* cell = SplatTestAccess::cell(f.approximation, 2, 2, 2);
  return cell && cell->point_ids_contained == std::vector<Index>{0};
}
inline bool test_splat_cell_outside() {
  Splat_fixture f;
  return SplatTestAccess::cell(f.approximation, -1, 0, 0) == nullptr;
}
inline void run_splat_cell_tests(TestData& data) {
  test(test_splat_cell_valid, "test_splat_cell_valid", data);
  test(test_splat_cell_outside, "test_splat_cell_outside", data);
}
