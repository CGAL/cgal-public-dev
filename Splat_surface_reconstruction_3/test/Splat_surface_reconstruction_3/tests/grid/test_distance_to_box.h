#pragma once
#include "test_support.h"
inline bool test_distance_to_box_inside() {
  return approxEq(make_geometry_test_grid().distance_to_box_squared(Point_3(-0.25, -0.75, -1.25), 1, 2, 3), 0);
}
inline bool test_distance_to_box_boundary() {
  return approxEq(make_geometry_test_grid().distance_to_box_squared(Point_3(-0.5, -1, -1.5), 1, 2, 3), 0);
}
inline bool test_distance_to_box_face() {
  return approxEq(make_geometry_test_grid().distance_to_box_squared(Point_3(1, -0.75, -1.25), 1, 2, 3), 2);
}
inline bool test_distance_to_box_corner() {
  return approxEq(make_geometry_test_grid().distance_to_box_squared(Point_3(1, 0.5, 0), 1, 2, 3), 3.0);
}
inline void run_distance_to_box_tests(TestData& data) {
  test(test_distance_to_box_inside, "test_distance_to_box_inside", data);
  test(test_distance_to_box_boundary, "test_distance_to_box_boundary", data);
  test(test_distance_to_box_face, "test_distance_to_box_face", data);
  test(test_distance_to_box_corner, "test_distance_to_box_corner", data);
}
