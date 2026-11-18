#pragma once
#include "test_support.h"
inline bool test_splat_feature_candidates_orthogonal_planes() {
  Splat_fixture f({Point_3(.5, .5, .5), Point_3(.5, .5, .5), Point_3(.5, .5, .5)},
                  {Vector_3(1, 0, 0), Vector_3(0, 1, 0), Vector_3(0, 0, 1)});
  const auto hits = f.approximation.find_initial_feature_vertex_candidates(30);
  return hits.size() == 6 && std::all_of(hits.begin(), hits.end(), [](const auto& hit) {
    return approxEq(hit.first, Point_3(.5, .5, .5)) &&
           approxEq(hit.second, Vector_3(1/std::sqrt(3.), 1/std::sqrt(3.), 1/std::sqrt(3.)));
  });
}
inline bool test_splat_feature_candidates_too_few_splats() {
  Splat_fixture f;
  return f.approximation.find_initial_feature_vertex_candidates(30).empty();
}
inline void run_splat_find_initial_feature_vertex_candidates_tests(TestData& data) {
  test(test_splat_feature_candidates_orthogonal_planes, "test_splat_feature_candidates_orthogonal_planes", data);
  test(test_splat_feature_candidates_too_few_splats, "test_splat_feature_candidates_too_few_splats", data);
}
