#pragma once
#include "test_support.h"
inline bool test_splat_filter_opposing_normal() {
  Splat_fixture f({Point_3(.5,.5,.5), Point_3(.5,.5,.5), Point_3(.5,.5,.5)},
                  {Vector_3(0,0,1), Vector_3(0,0,1), Vector_3(0,0,1)});
  SplatTestAccess::set_splat_normal(f.approximation, 2, Vector_3(0,0,-1));
  SplatTestAccess::filter_points_by_normals(f.approximation);
  return SplatTestAccess::point_ids_within_distance_d_of_box(f.approximation, 2, 2, 2) == (std::vector<Index>{0,1}) &&
         SplatTestAccess::point_ids_in_box(f.approximation, 2, 2, 2).size() == 3;
}
inline bool test_splat_filter_balanced_normals() {
  Splat_fixture f({Point_3(.5,.5,.5), Point_3(.5,.5,.5)}, {Vector_3(0,0,1), Vector_3(0,0,1)});
  SplatTestAccess::set_splat_normal(f.approximation, 1, Vector_3(0,0,-1));
  SplatTestAccess::filter_points_by_normals(f.approximation);
  return SplatTestAccess::point_ids_within_distance_d_of_box(f.approximation, 2, 2, 2) == (std::vector<Index>{0,1});
}
inline void run_splat_filter_points_by_normals_tests(TestData& data) {
  test(test_splat_filter_opposing_normal, "test_splat_filter_opposing_normal", data);
  test(test_splat_filter_balanced_normals, "test_splat_filter_balanced_normals", data);
}
