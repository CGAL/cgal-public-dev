#pragma once
#include "test_support.h"

inline bool test_triangle_angle_right() {
  using P = Kernel::Point_2;
  return approxEq(geometry::triangle_angle(P(1, 0), P(0, 0), P(0, 1)), CGAL_PI / 2);
}
inline bool test_triangle_angle_straight() {
  using P = Kernel::Point_2;
  return approxEq(geometry::triangle_angle(P(1, 0), P(0, 0), P(-1, 0)), CGAL_PI);
}
inline bool test_triangle_angle_degenerate() {
  using P = Kernel::Point_2;
  return geometry::triangle_angle(P(0, 0), P(0, 0), P(1, 0)) == 0;
}
inline void run_triangle_angle_tests(TestData& data) {
  test(test_triangle_angle_right, "test_triangle_angle_right", data);
  test(test_triangle_angle_straight, "test_triangle_angle_straight", data);
  test(test_triangle_angle_degenerate, "test_triangle_angle_degenerate", data);
}
