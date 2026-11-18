#pragma once
#include "test_support.h"

inline std::vector<Point_3> segment_sphere_hits(Point_3 a, Point_3 b) {
  return geometry::line_intersects_sphere<Point_3, Vector_3, FT>(a, b, Point_3(0, 0, 0), 1);
}
inline bool test_line_sphere_secant() {
  const auto hits = segment_sphere_hits(Point_3(-2, 0, 0), Point_3(2, 0, 0));
  return hits.size() == 2 && contains_point(hits, Point_3(-1, 0, 0)) && contains_point(hits, Point_3(1, 0, 0));
}
inline bool test_line_sphere_tangent() {
  const auto hits = segment_sphere_hits(Point_3(-2, 1, 0), Point_3(2, 1, 0));
  return hits.size() == 1 && contains_point(hits, Point_3(0, 1, 0));
}
inline bool test_line_sphere_endpoint() {
  const auto hits = segment_sphere_hits(Point_3(0, 0, 0), Point_3(1, 0, 0));
  return hits.size() == 1 && contains_point(hits, Point_3(1, 0, 0));
}
inline bool test_line_sphere_outside_segment() { return segment_sphere_hits(Point_3(2, 0, 0), Point_3(3, 0, 0)).empty(); }
inline bool test_line_sphere_degenerate() { return segment_sphere_hits(Point_3(0, 0, 0), Point_3(0, 0, 0)).empty(); }
inline bool test_line_sphere_miss() { return segment_sphere_hits(Point_3(-2, 2, 0), Point_3(2, 2, 0)).empty(); }
inline void run_line_intersects_sphere_tests(TestData& data) {
  test(test_line_sphere_secant, "test_line_sphere_secant", data);
  test(test_line_sphere_tangent, "test_line_sphere_tangent", data);
  test(test_line_sphere_endpoint, "test_line_sphere_endpoint", data);
  test(test_line_sphere_outside_segment, "test_line_sphere_outside_segment", data);
  test(test_line_sphere_degenerate, "test_line_sphere_degenerate", data);
  test(test_line_sphere_miss, "test_line_sphere_miss", data);
}
