#pragma once
#include "test_support.h"
inline bool test_mesh_initial_seed_uses_longest_edge() {
  Mesh_fixture f(make_feature_mesh());
  const auto seed = f.approximation.get_initial_seed();
  return approxEq(CGAL::squared_distance(seed.first, seed.second), 1) &&
         approxEq(seed.first.x() + seed.first.y(), 1) && approxEq(seed.second.x() + seed.second.y(), 1) &&
         approxEq(seed.first.z(), 0) && approxEq(seed.second.z(), 0) &&
         approxEq(seed.normal, Vector_3(0,0,-1));
}
inline void run_mesh_get_initial_seed_tests(TestData& data) {
  test(test_mesh_initial_seed_uses_longest_edge, "test_mesh_initial_seed_uses_longest_edge", data);
}
