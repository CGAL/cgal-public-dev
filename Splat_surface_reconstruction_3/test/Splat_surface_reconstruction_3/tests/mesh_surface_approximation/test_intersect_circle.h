#pragma once
#include "test_support.h"
inline bool test_mesh_intersect_circle_secant() {
  Mesh_fixture f;
  const auto hits = f.approximation.intersect_circle(Point_3(.5,.5,.5), Vector_3(0,0,1), .1);
  const double offset = .1 / std::sqrt(2.);
  return hits.size() == 2 &&
         approx_contains_point(hits, Point_3(.5-offset,.5+offset,.5), Vector_3(0,0,1)) &&
         approx_contains_point(hits, Point_3(.5+offset,.5-offset,.5), Vector_3(0,0,1));
}
inline bool test_mesh_intersect_circle_outside_grid() {
  Mesh_fixture f;
  return f.approximation.intersect_circle(Point_3(3,0,0), Vector_3(0,0,1), 1).empty();
}
inline bool test_mesh_intersect_circle_misses_triangle() {
  Mesh_fixture f;
  return f.approximation.intersect_circle(Point_3(.5,.5,1.5), Vector_3(0,0,1), .1).empty();
}
inline void run_mesh_intersect_circle_tests(TestData& data) {
  test(test_mesh_intersect_circle_secant, "test_mesh_intersect_circle_secant", data);
  test(test_mesh_intersect_circle_outside_grid, "test_mesh_intersect_circle_outside_grid", data);
  test(test_mesh_intersect_circle_misses_triangle, "test_mesh_intersect_circle_misses_triangle", data);
}
