#pragma once
#include "test_support.h"

inline bool line_hits_box(Point_3 a, Point_3 b) {
  return geometry::line_intersects_aabb<Point_3, Vector_3, FT>(a, b, Point_3(0, 0, 0), Point_3(1, 1, 1));
}
inline bool test_line_aabb_infinite_line_crosses() { return line_hits_box(Point_3(-2, .5, .5), Point_3(-1, .5, .5)); }
inline bool test_line_aabb_touching() { return line_hits_box(Point_3(-1, 0, 0), Point_3(0, 0, 0)); }
inline bool test_line_aabb_disjoint() { return !line_hits_box(Point_3(-1, 2, 0), Point_3(2, 2, 0)); }
inline void run_line_intersects_aabb_tests(TestData& data) {
  test(test_line_aabb_infinite_line_crosses, "test_line_aabb_infinite_line_crosses", data);
  test(test_line_aabb_touching, "test_line_aabb_touching", data);
  test(test_line_aabb_disjoint, "test_line_aabb_disjoint", data);
}
