#pragma once
#include "test_support.h"
inline bool test_splat_clear_removes_associations() {
  Splat_fixture f;
  SplatTestAccess::clear(f.approximation);
  return std::all_of(SplatTestAccess::cells(f.approximation).begin(), SplatTestAccess::cells(f.approximation).end(),
                     [](const auto& cell) { return cell.point_ids_contained.empty() && cell.point_ids_within_distance_d.empty(); });
}
inline void run_splat_clear_tests(TestData& data) {
  test(test_splat_clear_removes_associations, "test_splat_clear_removes_associations", data);
}
