#pragma once
#include "test_support.h"
inline bool test_mesh_feature_candidates_sharp_corner() {
  Mesh_fixture f(make_feature_mesh());
  f.approximation.find_feature_segments(30);
  const auto candidates = f.approximation.find_initial_feature_vertex_candidates(30);
  return candidates.size() == 1 && approxEq(candidates[0].first, Point_3(0,0,0)) &&
         approxEq(candidates[0].second.squared_length(), 1);
}
inline bool test_mesh_feature_candidates_consumed_once() {
  Mesh_fixture f(make_feature_mesh());
  f.approximation.find_feature_segments(30);
  f.approximation.find_initial_feature_vertex_candidates(30);
  return f.approximation.find_initial_feature_vertex_candidates(30).empty();
}
inline bool test_mesh_feature_candidates_before_feature_search() {
  Mesh_fixture f(make_feature_mesh());
  return f.approximation.find_initial_feature_vertex_candidates(30).empty();
}
inline void run_mesh_find_initial_feature_vertex_candidates_tests(TestData& data) {
  test(test_mesh_feature_candidates_sharp_corner, "test_mesh_feature_candidates_sharp_corner", data);
  test(test_mesh_feature_candidates_consumed_once, "test_mesh_feature_candidates_consumed_once", data);
  test(test_mesh_feature_candidates_before_feature_search, "test_mesh_feature_candidates_before_feature_search", data);
}
