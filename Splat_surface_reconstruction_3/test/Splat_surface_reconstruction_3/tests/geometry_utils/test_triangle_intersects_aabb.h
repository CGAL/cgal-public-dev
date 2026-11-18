#pragma once
#include "test_support.h"

inline bool triangle_hits_box(Point_3 a, Point_3 b, Point_3 c) {
  return geometry::triangle_intersects_aabb<Point_3, Vector_3, FT>(a, b, c, Point_3(0, 0, 0), Point_3(1, 1, 1));
}
inline bool test_triangle_aabb_inside() {
  return triangle_hits_box(Point_3(.2, .2, .2), Point_3(.8, .2, .2), Point_3(.2, .8, .2));
}
inline bool test_triangle_aabb_crossing() {
  return triangle_hits_box(Point_3(-1, .5, .5), Point_3(2, .5, .5), Point_3(.5, 2, .5));
}
inline bool test_triangle_aabb_touching() {
  return triangle_hits_box(Point_3(1, 0, 0), Point_3(2, 0, 0), Point_3(1, 1, 0));
}
inline bool test_triangle_aabb_disjoint() {
  return !triangle_hits_box(Point_3(2, 2, 2), Point_3(3, 2, 2), Point_3(2, 3, 2));
}
inline void run_triangle_intersects_aabb_tests(TestData& data) {
  test(test_triangle_aabb_inside, "test_triangle_aabb_inside", data);
  test(test_triangle_aabb_crossing, "test_triangle_aabb_crossing", data);
  test(test_triangle_aabb_touching, "test_triangle_aabb_touching", data);
  test(test_triangle_aabb_disjoint, "test_triangle_aabb_disjoint", data);
}
