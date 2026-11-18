#pragma once
#include "test_support.h"
inline bool test_mesh_feature_segments_three_sharp_edges() {
  Mesh_fixture f(make_feature_mesh());
  const auto segments = f.approximation.find_feature_segments(30);
  return segments.size() == 3 && std::all_of(segments.begin(), segments.end(), [](const auto& segment) {
    return approxEq(segment.normal.squared_length(), 1);
  });
}
inline bool test_mesh_feature_segments_ignore_boundary() {
  Mesh_fixture f;
  return f.approximation.find_feature_segments(30).empty();
}
inline bool test_mesh_feature_segments_angle_threshold() {
  Mesh_fixture f(make_feature_mesh());
  return f.approximation.find_feature_segments(100).empty();
}
inline void run_mesh_find_feature_segments_tests(TestData& data) {
  test(test_mesh_feature_segments_three_sharp_edges, "test_mesh_feature_segments_three_sharp_edges", data);
  test(test_mesh_feature_segments_ignore_boundary, "test_mesh_feature_segments_ignore_boundary", data);
  test(test_mesh_feature_segments_angle_threshold, "test_mesh_feature_segments_angle_threshold", data);
}
