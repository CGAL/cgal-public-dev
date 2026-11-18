#pragma once
#include "test_support.h"
inline bool test_splat_box_normal_near_point() {
  Splat_fixture f;
  return f.approximation.box_normal(Point_3(.5, .5, .5)) * Vector_3(0, 0, 1) > .99;
}
inline bool test_splat_box_normal_empty_cell() {
  Splat_fixture f;
  return f.approximation.box_normal(Point_3(-1.5, -1.5, -1.5)) == CGAL::NULL_VECTOR;
}
inline void run_splat_box_normal_tests(TestData& data) {
  test(test_splat_box_normal_near_point, "test_splat_box_normal_near_point", data);
  test(test_splat_box_normal_empty_cell, "test_splat_box_normal_empty_cell", data);
}
