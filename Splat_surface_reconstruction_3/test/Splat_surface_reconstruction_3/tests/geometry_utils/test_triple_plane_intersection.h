#pragma once
#include "test_support.h"

inline bool triple_plane_hit(Point_3 p1, Vector_3 n1, Point_3 p2, Vector_3 n2,
                             Point_3 p3, Vector_3 n3, FT angle, Point_3& output) {
  return geometry::triple_plane_intersection<Point_3, Vector_3, FT, Kernel>(
    p1, n1, FT(1), p2, n2, FT(1), p3, n3, FT(1), angle, output);
}
inline bool test_triple_plane_orthogonal() {
  Point_3 output(9, 9, 9), origin(0, 0, 0);
  return triple_plane_hit(origin, Vector_3(1, 0, 0), origin, Vector_3(0, 1, 0),
                          origin, Vector_3(0, 0, 1), 30, output) && output == origin;
}
inline bool rejected_triple_plane_preserves_output(Point_3 p1, Vector_3 n1, Point_3 p2, Vector_3 n2,
                                                    Point_3 p3, Vector_3 n3, FT angle) {
  Point_3 output(9, 9, 9);
  return !triple_plane_hit(p1, n1, p2, n2, p3, n3, angle, output) && output == Point_3(9, 9, 9);
}
inline bool test_triple_plane_zero_normal() {
  const Point_3 o(0, 0, 0);
  return rejected_triple_plane_preserves_output(o, CGAL::NULL_VECTOR, o, Vector_3(0, 1, 0), o, Vector_3(0, 0, 1), 30);
}
inline bool test_triple_plane_minimum_angle() {
  const Point_3 o(0, 0, 0); const Vector_3 x(1, 0, 0);
  return rejected_triple_plane_preserves_output(o, x, o, x, o, Vector_3(0, 0, 1), 30);
}
inline bool test_triple_plane_non_unique() {
  const Point_3 o(0, 0, 0); const Vector_3 x(1, 0, 0);
  return rejected_triple_plane_preserves_output(o, x, o, x, o, Vector_3(0, 0, 1), 0);
}
inline bool test_triple_plane_outside_first_disk() {
  const Point_3 o(0, 0, 0);
  return rejected_triple_plane_preserves_output(Point_3(0, 2, 0), Vector_3(1, 0, 0),
                                                o, Vector_3(0, 1, 0), o, Vector_3(0, 0, 1), 30);
}
inline bool test_triple_plane_outside_second_disk() {
  const Point_3 o(0, 0, 0);
  return rejected_triple_plane_preserves_output(o, Vector_3(1, 0, 0), Point_3(2, 0, 0),
                                                Vector_3(0, 1, 0), o, Vector_3(0, 0, 1), 30);
}
inline bool test_triple_plane_outside_third_disk() {
  const Point_3 o(0, 0, 0);
  return rejected_triple_plane_preserves_output(o, Vector_3(1, 0, 0), o, Vector_3(0, 1, 0),
                                                Point_3(2, 0, 0), Vector_3(0, 0, 1), 30);
}
inline void run_triple_plane_intersection_tests(TestData& data) {
  test(test_triple_plane_orthogonal, "test_triple_plane_orthogonal", data);
  test(test_triple_plane_zero_normal, "test_triple_plane_zero_normal", data);
  test(test_triple_plane_minimum_angle, "test_triple_plane_minimum_angle", data);
  test(test_triple_plane_non_unique, "test_triple_plane_non_unique", data);
  test(test_triple_plane_outside_first_disk, "test_triple_plane_outside_first_disk", data);
  test(test_triple_plane_outside_second_disk, "test_triple_plane_outside_second_disk", data);
  test(test_triple_plane_outside_third_disk, "test_triple_plane_outside_third_disk", data);
}
