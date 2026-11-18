#pragma once
#include "test_support.h"
inline bool test_splat_position_returns_input_point() {
  Splat_fixture f;
  return SplatTestAccess::splat_position(f.approximation, 0) == Point_3(.5,.5,.5);
}
inline void run_splat_position_tests(TestData& data) {
  test(test_splat_position_returns_input_point, "test_splat_position_returns_input_point", data);
}
