#pragma once
#include "test_support.h"

inline bool test_orient3_positive() {
  return geometry::orient3<Point_3, Vector_3>(Point_3(0, 0, 0), Point_3(1, 0, 0), Point_3(0, 1, 0),
                                              Vector_3(0, 0, 1)) == CGAL::LEFT_TURN;
}
inline bool test_orient3_negative() {
  return geometry::orient3<Point_3, Vector_3>(Point_3(0, 0, 0), Point_3(1, 0, 0), Point_3(0, 1, 0),
                                              Vector_3(0, 0, -1)) == CGAL::RIGHT_TURN;
}
inline bool test_orient3_degenerate() {
  return geometry::orient3<Point_3, Vector_3>(Point_3(0, 0, 0), Point_3(1, 0, 0), Point_3(0, 0, 0),
                                              Vector_3(0, 0, 1)) == CGAL::RIGHT_TURN;
}
inline void run_orient3_tests(TestData& data) {
  test(test_orient3_positive, "test_orient3_positive", data);
  test(test_orient3_negative, "test_orient3_negative", data);
  test(test_orient3_degenerate, "test_orient3_degenerate", data);
}
