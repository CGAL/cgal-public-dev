#pragma once
#include "test_support.h"
inline bool test_splat_normal_returns_input_normal() {
  Splat_fixture f;
  return SplatTestAccess::splat_normal(f.approximation, 0) == Vector_3(0,0,1);
}
inline void run_splat_normal_tests(TestData& data) {
  test(test_splat_normal_returns_input_normal, "test_splat_normal_returns_input_normal", data);
}
