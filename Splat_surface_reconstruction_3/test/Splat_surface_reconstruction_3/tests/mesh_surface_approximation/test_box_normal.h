#pragma once
#include "test_support.h"
inline bool test_mesh_box_normal_near_triangle() {
  Mesh_fixture f;
  return f.approximation.box_normal(Point_3(.5,.5,.5)) * Vector_3(0,0,1) > .99;
}
inline bool test_mesh_box_normal_empty_cell() {
  Mesh_fixture f;
  return f.approximation.box_normal(Point_3(-1.5,-1.5,-1.5)) == CGAL::NULL_VECTOR;
}
inline void run_mesh_box_normal_tests(TestData& data) {
  test(test_mesh_box_normal_near_triangle, "test_mesh_box_normal_near_triangle", data);
  test(test_mesh_box_normal_empty_cell, "test_mesh_box_normal_empty_cell", data);
}
