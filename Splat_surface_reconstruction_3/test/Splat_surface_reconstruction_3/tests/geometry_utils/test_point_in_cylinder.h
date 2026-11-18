#pragma once
#include "test_support.h"

inline bool cylinder_contains(const Point_3& p) {
  return geometry::point_in_cylinder<Point_3, Vector_3, FT>(p, Point_3(1, 2, 3), Vector_3(0, 0, 1), 2, 1);
}
inline bool test_point_in_cylinder_center() { return cylinder_contains(Point_3(1, 2, 3)); }
inline bool test_point_in_cylinder_radial_and_upper_boundary() { return cylinder_contains(Point_3(3, 2, 4)); }
inline bool test_point_in_cylinder_lower_boundary() { return cylinder_contains(Point_3(1, 2, 2)); }
inline bool test_point_in_cylinder_outside_radius() { return !cylinder_contains(Point_3(3.01, 2, 3)); }
inline bool test_point_in_cylinder_above() { return !cylinder_contains(Point_3(1, 2, 4.01)); }
inline bool test_point_in_cylinder_below() { return !cylinder_contains(Point_3(1, 2, 1.99)); }
inline void run_point_in_cylinder_tests(TestData& data) {
  test(test_point_in_cylinder_center, "test_point_in_cylinder_center", data);
  test(test_point_in_cylinder_radial_and_upper_boundary, "test_point_in_cylinder_radial_and_upper_boundary", data);
  test(test_point_in_cylinder_lower_boundary, "test_point_in_cylinder_lower_boundary", data);
  test(test_point_in_cylinder_outside_radius, "test_point_in_cylinder_outside_radius", data);
  test(test_point_in_cylinder_above, "test_point_in_cylinder_above", data);
  test(test_point_in_cylinder_below, "test_point_in_cylinder_below", data);
}
