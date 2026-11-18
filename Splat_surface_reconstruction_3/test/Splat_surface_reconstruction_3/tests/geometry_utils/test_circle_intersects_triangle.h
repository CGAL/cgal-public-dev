#pragma once
#include "test_support.h"

inline std::vector<Point_3> circle_triangle_hits(Point_3 a, Point_3 b, Point_3 c) {
  return geometry::circle_intersects_triangle<Point_3, Vector_3, FT>(
    Point_3(0, 0, 0), Vector_3(0, 0, 1), 1, a, b, c);
}
inline bool test_circle_triangle_secant() {
  const auto hits = circle_triangle_hits(Point_3(-2, 0, -1), Point_3(2, 0, -1), Point_3(0, 0, 1));
  return hits.size() == 2 && contains_point(hits, Point_3(-1, 0, 0)) && contains_point(hits, Point_3(1, 0, 0));
}
inline bool test_circle_triangle_tangent() {
  const auto hits = circle_triangle_hits(Point_3(-2, 1, -1), Point_3(2, 1, -1), Point_3(0, 1, 1));
  return hits.size() == 1 && contains_point(hits, Point_3(0, 1, 0));
}
inline bool test_circle_triangle_vertex_on_circle() {
  const auto hits = circle_triangle_hits(Point_3(1, 0, 0), Point_3(1, 1, 1), Point_3(1, -1, 1));
  return hits.size() == 1 && contains_point(hits, Point_3(1, 0, 0));
}
inline bool test_circle_triangle_vertex_inside_circle() {
  return circle_triangle_hits(Point_3(0, 0, 0), Point_3(1, 1, 1), Point_3(1, -1, 1)).empty();
}
inline bool test_circle_triangle_contained_circle() {
  return circle_triangle_hits(Point_3(-3, -3, 0), Point_3(3, -3, 0), Point_3(0, 3, 0)).empty();
}
inline bool test_circle_triangle_separated() {
  return circle_triangle_hits(Point_3(0, 0, 2), Point_3(1, 0, 2), Point_3(0, 1, 2)).empty();
}
inline bool test_circle_triangle_coplanar_secant() {
  const auto hits = circle_triangle_hits(Point_3(-2, 0, 0), Point_3(2, 0, 0), Point_3(0, 2, 0));
  return hits.size() == 2 && contains_point(hits, Point_3(-1, 0, 0)) && contains_point(hits, Point_3(1, 0, 0));
}
inline void run_circle_intersects_triangle_tests(TestData& data) {
  test(test_circle_triangle_secant, "test_circle_triangle_secant", data);
  test(test_circle_triangle_tangent, "test_circle_triangle_tangent", data);
  test(test_circle_triangle_vertex_on_circle, "test_circle_triangle_vertex_on_circle", data);
  test(test_circle_triangle_vertex_inside_circle, "test_circle_triangle_vertex_inside_circle", data);
  test(test_circle_triangle_contained_circle, "test_circle_triangle_contained_circle", data);
  test(test_circle_triangle_separated, "test_circle_triangle_separated", data);
  test(test_circle_triangle_coplanar_secant, "test_circle_triangle_coplanar_secant", data);
}
