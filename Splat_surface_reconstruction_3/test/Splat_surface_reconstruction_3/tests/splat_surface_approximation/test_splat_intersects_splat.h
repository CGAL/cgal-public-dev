#pragma once
#include "test_support.h"
inline bool test_splat_intersection_orthogonal() {
  Splat_fixture f({Point_3(.5,.5,.5), Point_3(.5,.5,.5)}, {Vector_3(1,0,0), Vector_3(0,1,0)});
  Point_3 p, q;
  return SplatTestAccess::splat_intersects_splat(f.approximation, 0, 1, p, q, 30) &&
         ((approxEq(p, Point_3(.5,.5,1.5)) && approxEq(q, Point_3(.5,.5,-.5))) ||
          (approxEq(q, Point_3(.5,.5,1.5)) && approxEq(p, Point_3(.5,.5,-.5))));
}
inline bool test_splat_intersection_angle_rejection() {
  Splat_fixture f({Point_3(.5,.5,.5), Point_3(.5,.5,.5)}, {Vector_3(1,0,0), Vector_3(0,1,0)});
  Point_3 p(9,9,9), q(9,9,9);
  return !SplatTestAccess::splat_intersects_splat(f.approximation, 0, 1, p, q, 100) &&
         p == Point_3(9,9,9) && q == Point_3(9,9,9);
}
inline bool test_splat_intersection_separated() {
  Splat_fixture f({Point_3(-1.5,0,0), Point_3(1.5,0,0)}, {Vector_3(1,0,0), Vector_3(0,1,0)});
  Point_3 p, q;
  return !SplatTestAccess::splat_intersects_splat(f.approximation, 0, 1, p, q, 30);
}
inline void run_splat_intersects_splat_tests(TestData& data) {
  test(test_splat_intersection_orthogonal, "test_splat_intersection_orthogonal", data);
  test(test_splat_intersection_angle_rejection, "test_splat_intersection_angle_rejection", data);
  test(test_splat_intersection_separated, "test_splat_intersection_separated", data);
}
