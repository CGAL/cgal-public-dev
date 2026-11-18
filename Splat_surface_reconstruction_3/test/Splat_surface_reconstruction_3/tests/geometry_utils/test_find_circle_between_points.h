#pragma once
#include "test_support.h"

inline bool test_find_circle_between_points_secant() {
  Point_3 center; Vector_3 normal; FT radius;
  const bool found = geometry::find_circle_between_points<Point_3, Vector_3, FT>(
    Point_3(-1, 0, 0), Point_3(1, 0, 0), 2, center, normal, radius);
  return found && approxEq(center, Point_3(0, 0, 0)) &&
         approxEq(normal, Vector_3(1, 0, 0)) && approxEq(radius, std::sqrt(3.0));
}
inline bool rejected_circle_preserves_outputs(const Point_3& b) {
  Point_3 center(9, 9, 9); Vector_3 normal(0, 1, 0); FT radius = -1;
  return !geometry::find_circle_between_points<Point_3, Vector_3, FT>(
           Point_3(0, 0, 0), b, 2, center, normal, radius) &&
         center == Point_3(9, 9, 9) && normal == Vector_3(0, 1, 0) && radius == -1;
}
inline bool test_find_circle_between_points_coincident() { return rejected_circle_preserves_outputs(Point_3(0, 0, 0)); }
inline bool test_find_circle_between_points_tangent() { return rejected_circle_preserves_outputs(Point_3(4, 0, 0)); }
inline bool test_find_circle_between_points_separated() { return rejected_circle_preserves_outputs(Point_3(5, 0, 0)); }
inline void run_find_circle_between_points_tests(TestData& data) {
  test(test_find_circle_between_points_secant, "test_find_circle_between_points_secant", data);
  test(test_find_circle_between_points_coincident, "test_find_circle_between_points_coincident", data);
  test(test_find_circle_between_points_tangent, "test_find_circle_between_points_tangent", data);
  test(test_find_circle_between_points_separated, "test_find_circle_between_points_separated", data);
}
