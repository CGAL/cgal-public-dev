#pragma once
#include "test_support.h"
inline bool test_splat_insert_contained_and_nearby() {
  Splat_fixture f;
  SplatTestAccess::clear(f.approximation);
  SplatTestAccess::insert(f.approximation, 0, Point_3(.5, .5, .5));
  return SplatTestAccess::point_ids_in_box(f.approximation, 2, 2, 2) == std::vector<Index>{0} &&
         SplatTestAccess::point_ids_within_distance_d_of_box(f.approximation, 3, 2, 2) == std::vector<Index>{0};
}
inline bool test_splat_insert_outside_grid() {
  Splat_fixture f;
  SplatTestAccess::clear(f.approximation);
  SplatTestAccess::insert(f.approximation, 0, Point_3(3, 0, 0));
  return std::all_of(SplatTestAccess::cells(f.approximation).begin(), SplatTestAccess::cells(f.approximation).end(),
                     [](const auto& cell) { return cell.point_ids_contained.empty() && cell.point_ids_within_distance_d.empty(); });
}
inline void run_splat_insert_tests(TestData& data) {
  test(test_splat_insert_contained_and_nearby, "test_splat_insert_contained_and_nearby", data);
  test(test_splat_insert_outside_grid, "test_splat_insert_outside_grid", data);
}
