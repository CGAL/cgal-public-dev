#pragma once
#include "test_support.h"
inline bool test_set_all_splat_sizes_updates_all() {
  Splat_fixture f({Point_3(0,0,0), Point_3(1,0,0)}, {Vector_3(0,0,1), Vector_3(0,0,1)});
  SplatTestAccess::set_all_splat_sizes(f.approximation, .25);
  return SplatTestAccess::splat_sizes(f.approximation) == (std::vector<FT>{.25,.25});
}
inline void run_splat_set_all_splat_sizes_tests(TestData& data) {
  test(test_set_all_splat_sizes_updates_all, "test_set_all_splat_sizes_updates_all", data);
}
