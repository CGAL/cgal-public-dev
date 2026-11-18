#pragma once
#include "test_support.h"
inline bool test_splat_size_sparse_point_uses_spacing() {
  Splat_fixture f;
  return SplatTestAccess::estimate_individual_splat_sizes(f.approximation) == std::vector<FT>{1};
}
inline bool test_splat_size_triangle_circumradius() {
  Splat_fixture f({Point_3(0,0,0), Point_3(1,0,0), Point_3(0,1,0)},
                  {Vector_3(0,0,1), Vector_3(0,0,1), Vector_3(0,0,1)});
  const auto sizes = SplatTestAccess::estimate_individual_splat_sizes(f.approximation);
  return sizes.size() == 3 && std::all_of(sizes.begin(), sizes.end(),
                                         [](FT r) { return approxEq(r, std::sqrt(.5)); });
}
inline bool test_splat_size_clamped_to_spacing() {
  Splat_fixture f({Point_3(-1,0,0), Point_3(1,0,0), Point_3(0,.1,0)},
                  {Vector_3(0,0,1), Vector_3(0,0,1), Vector_3(0,0,1)});
  const auto sizes = SplatTestAccess::estimate_individual_splat_sizes(f.approximation);
  return sizes.size() == 3 && std::all_of(sizes.begin(), sizes.end(),
                                         [](FT r) { return r >= 0 && r <= 1; });
}
inline void run_splat_estimate_individual_splat_sizes_tests(TestData& data) {
  test(test_splat_size_sparse_point_uses_spacing, "test_splat_size_sparse_point_uses_spacing", data);
  test(test_splat_size_triangle_circumradius, "test_splat_size_triangle_circumradius", data);
  test(test_splat_size_clamped_to_spacing, "test_splat_size_clamped_to_spacing", data);
}
