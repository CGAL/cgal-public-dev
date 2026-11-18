#pragma once
#include "test_support.h"
inline bool test_splat_initial_seed_centered_and_spaced() {
  Splat_fixture f;
  const auto seed = f.approximation.get_initial_seed();
  return approxEq(seed.first + (seed.second - seed.first) / 2, Point_3(.5, .5, .5)) &&
         approxEq(CGAL::squared_distance(seed.first, seed.second), 1) &&
         seed.normal == Vector_3(0, 0, 1);
}
inline void run_splat_get_initial_seed_tests(TestData& data) {
  test(test_splat_initial_seed_centered_and_spaced, "test_splat_initial_seed_centered_and_spaced", data);
}
