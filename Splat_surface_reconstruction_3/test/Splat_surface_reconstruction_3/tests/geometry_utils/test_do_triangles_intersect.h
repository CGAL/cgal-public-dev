#pragma once
#include "test_support.h"

inline bool triangles_intersect(Point_3 a, Point_3 b, Point_3 c,
                                Point_3 d, Point_3 e, Point_3 f) {
  return geometry::do_triangles_intersect<Point_3, Kernel::Triangle_3, Kernel::Segment_3>(
    a, b, c, d, e, f);
}

inline bool test_triangles_intersect_disjoint() {
  return !triangles_intersect(Point_3(0, 0, 0), Point_3(2, 0, 0), Point_3(0, 2, 0),
                              Point_3(3, 0, 0), Point_3(5, 0, 0), Point_3(3, 2, 0));
}

inline bool test_triangles_intersect_non_coplanar() {
  return triangles_intersect(Point_3(0, 0, 0), Point_3(2, 0, 0), Point_3(0, 2, 0),
                              Point_3(1, 1, -1), Point_3(1, 1, 1), Point_3(2, 1, 0));
}

inline bool test_triangles_intersect_coplanar_overlap() {
  return triangles_intersect(Point_3(0, 0, 0), Point_3(4, 0, 0), Point_3(0, 4, 0),
                              Point_3(1, 1, 0), Point_3(2, 1, 0), Point_3(1, 2, 0));
}

inline bool test_triangles_intersect_shared_edge_only() {
  return !triangles_intersect(Point_3(0, 0, 0), Point_3(2, 0, 0), Point_3(0, 2, 0),
                              Point_3(2, 0, 0), Point_3(0, 2, 0), Point_3(2, 2, 0));
}

inline void run_do_triangles_intersect_tests(TestData& data) {
  test(test_triangles_intersect_disjoint, "test_triangles_intersect_disjoint", data);
  test(test_triangles_intersect_non_coplanar, "test_triangles_intersect_non_coplanar", data);
  test(test_triangles_intersect_coplanar_overlap, "test_triangles_intersect_coplanar_overlap", data);
  test(test_triangles_intersect_shared_edge_only, "test_triangles_intersect_shared_edge_only", data);
}
