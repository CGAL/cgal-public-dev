#pragma once
#include "test_support.h"

inline bool test_intersect_2d_crossing() {
  using P = Kernel::Point_2;
  return geometry::intersect_2d<P, Kernel>(P(0, 0), P(2, 2), P(0, 2), P(2, 0));
}
inline bool test_intersect_2d_disjoint() {
  using P = Kernel::Point_2;
  return !geometry::intersect_2d<P, Kernel>(P(0, 0), P(1, 0), P(2, 0), P(3, 0));
}
inline bool test_intersect_2d_shared_endpoint() {
  using P = Kernel::Point_2;
  return !geometry::intersect_2d<P, Kernel>(P(0, 0), P(1, 0), P(1, 0), P(1, 1));
}
inline bool test_intersect_2d_endpoint_on_segment() {
  using P = Kernel::Point_2;
  return !geometry::intersect_2d<P, Kernel>(P(0, 0), P(2, 0), P(1, 0), P(1, 1));
}
inline bool test_intersect_2d_overlap() {
  using P = Kernel::Point_2;
  return geometry::intersect_2d<P, Kernel>(P(0, 0), P(2, 0), P(1, 0), P(3, 0));
}
inline bool test_intersect_2d_allowed_overlap() {
  using P = Kernel::Point_2;
  return !geometry::intersect_2d<P, Kernel>(P(0, 0), P(2, 0), P(1, 0), P(3, 0), true);
}
inline void run_intersect_2d_tests(TestData& data) {
  test(test_intersect_2d_crossing, "test_intersect_2d_crossing", data);
  test(test_intersect_2d_disjoint, "test_intersect_2d_disjoint", data);
  test(test_intersect_2d_shared_endpoint, "test_intersect_2d_shared_endpoint", data);
  test(test_intersect_2d_endpoint_on_segment, "test_intersect_2d_endpoint_on_segment", data);
  test(test_intersect_2d_overlap, "test_intersect_2d_overlap", data);
  test(test_intersect_2d_allowed_overlap, "test_intersect_2d_allowed_overlap", data);
}
