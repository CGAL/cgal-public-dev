#pragma once
#include "test_support.h"
inline bool test_splat_intersect_circle_two_hits() {
  Splat_fixture f;
  const auto hits = f.approximation.intersect_circle(Point_3(.5, .5, .5), Vector_3(1, 0, 0), .3);
  return hits.size() == 2 && approx_contains_point(hits, Point_3(.5, .2, .5), Vector_3(0, 0, 1)) &&
         approx_contains_point(hits, Point_3(.5, .8, .5), Vector_3(0, 0, 1));
}
inline bool test_splat_intersect_circle_outside_grid() {
  Splat_fixture f;
  return f.approximation.intersect_circle(Point_3(3, 0, 0), Vector_3(1, 0, 0), 1).empty();
}
inline bool test_splat_intersect_circle_parallel_planes() {
  Splat_fixture f;
  return f.approximation.intersect_circle(Point_3(.5, .5, .5), Vector_3(0, 0, 1), .3).empty();
}
inline void run_splat_intersect_circle_tests(TestData& data) {
  test(test_splat_intersect_circle_two_hits, "test_splat_intersect_circle_two_hits", data);
  test(test_splat_intersect_circle_outside_grid, "test_splat_intersect_circle_outside_grid", data);
  test(test_splat_intersect_circle_parallel_planes, "test_splat_intersect_circle_parallel_planes", data);
}
