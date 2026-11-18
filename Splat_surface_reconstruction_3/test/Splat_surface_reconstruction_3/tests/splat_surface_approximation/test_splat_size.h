#pragma once
#include "test_support.h"
inline bool test_splat_size_returns_estimated_radius() {
  Splat_fixture f;
  return approxEq(SplatTestAccess::splat_size(f.approximation, 0), 1);
}
inline void run_splat_size_tests(TestData& data) {
  test(test_splat_size_returns_estimated_radius, "test_splat_size_returns_estimated_radius", data);
}
