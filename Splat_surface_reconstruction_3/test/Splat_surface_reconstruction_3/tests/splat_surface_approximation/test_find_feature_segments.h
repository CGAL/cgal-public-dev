#pragma once
#include "test_support.h"
inline bool test_splat_feature_segments_orthogonal() {
  Splat_fixture f({Point_3(.5, .5, .5), Point_3(.5, .5, .5)},
                  {Vector_3(1, 0, 0), Vector_3(0, 1, 0)});
  const auto segments = f.approximation.find_feature_segments(30);
  return segments.size() == 1 &&
         approxEq(segments[0].normal, Vector_3(1/std::sqrt(2.), 1/std::sqrt(2.), 0)) &&
         approxEq(CGAL::squared_distance(segments[0].point_1, segments[0].point_2), 4);
}
inline bool test_splat_feature_segments_parallel() {
  Splat_fixture f({Point_3(.5, .5, .5), Point_3(.5, .5, .5)},
                  {Vector_3(0, 0, 1), Vector_3(0, 0, 1)});
  return f.approximation.find_feature_segments(30).empty();
}
inline void run_splat_find_feature_segments_tests(TestData& data) {
  test(test_splat_feature_segments_orthogonal, "test_splat_feature_segments_orthogonal", data);
  test(test_splat_feature_segments_parallel, "test_splat_feature_segments_parallel", data);
}
