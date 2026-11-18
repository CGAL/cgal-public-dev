#pragma once
#include "test_support.h"

inline std::vector<Point_3> circle_splat_hits(Point_3 center, Vector_3 normal, FT radius) {
  return geometry::circle_intersects_splat<Point_3, Vector_3, FT>(
    Point_3(0, 0, 0), Vector_3(0, 0, 1), 1, center, normal, radius);
}
inline bool test_circle_splat_two_intersections() {
  const auto hits = circle_splat_hits(Point_3(0, 0, 0), Vector_3(1, 0, 0), 2);
  return hits.size() == 2 && contains_point(hits, Point_3(0, 1, 0)) && contains_point(hits, Point_3(0, -1, 0));
}
inline bool test_circle_splat_tangent() {
  const auto hits = circle_splat_hits(Point_3(1, 0, 0), Vector_3(1, 0, 0), 1);
  return hits.size() == 1 && contains_point(hits, Point_3(1, 0, 0));
}
inline bool test_circle_splat_one_hit_in_disk() {
  const auto hits = circle_splat_hits(Point_3(0, 1, 0), Vector_3(1, 0, 0), 0.5);
  return hits.size() == 1 && contains_point(hits, Point_3(0, 1, 0));
}
inline bool test_circle_splat_separated() { return circle_splat_hits(Point_3(2, 0, 0), Vector_3(1, 0, 0), 3).empty(); }
inline bool test_circle_splat_disk_too_small() { return circle_splat_hits(Point_3(0, 0, 0), Vector_3(1, 0, 0), .5).empty(); }
inline bool test_circle_splat_coplanar() { return circle_splat_hits(Point_3(0, 0, 0), Vector_3(0, 0, 1), 2).empty(); }
inline bool test_circle_splat_parallel() { return circle_splat_hits(Point_3(0, 0, 1), Vector_3(0, 0, 1), 2).empty(); }
inline bool test_circle_splat_zero_normal() { return circle_splat_hits(Point_3(0, 0, 0), CGAL::NULL_VECTOR, 2).empty(); }
inline void run_circle_intersects_splat_tests(TestData& data) {
  test(test_circle_splat_two_intersections, "test_circle_splat_two_intersections", data);
  test(test_circle_splat_tangent, "test_circle_splat_tangent", data);
  test(test_circle_splat_one_hit_in_disk, "test_circle_splat_one_hit_in_disk", data);
  test(test_circle_splat_separated, "test_circle_splat_separated", data);
  test(test_circle_splat_disk_too_small, "test_circle_splat_disk_too_small", data);
  test(test_circle_splat_coplanar, "test_circle_splat_coplanar", data);
  test(test_circle_splat_parallel, "test_circle_splat_parallel", data);
  test(test_circle_splat_zero_normal, "test_circle_splat_zero_normal", data);
}
