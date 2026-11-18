#pragma once
#include "../common.h"

#include <CGAL/internal/Splat_surface_reconstruction_3/geometry_utils.h>

inline bool test_normalize_vec_random_vector() {
  Vector_3 vec(1.0, 2.0, 3.0);
  Vector_3 normalized_vec = CGAL::internal::Splat_surface_reconstruction_3::normalize_vec<Vector_3, FT>(vec);
  double length = std::sqrt(normalized_vec.x()*normalized_vec.x() +
                            normalized_vec.y()*normalized_vec.y() +
                            normalized_vec.z()*normalized_vec.z());
  return std::abs(length - 1.0) < 1e-9;
}

inline bool test_normalize_vec_zero() {
  using namespace CGAL::internal::Splat_surface_reconstruction_3;
  return normalize_vec<Vector_3, FT>(CGAL::NULL_VECTOR) == CGAL::NULL_VECTOR;
}

inline bool test_normalize_vec_unit() {
  using namespace CGAL::internal::Splat_surface_reconstruction_3;
  return approxEq(normalize_vec<Vector_3, FT>(Vector_3(0, -1, 0)), Vector_3(0, -1, 0));
}

inline void run_normalize_vec_tests(TestData& test_data) {
  test(test_normalize_vec_random_vector, "test_normalize_vec_random_vector", test_data);
  test(test_normalize_vec_zero, "test_normalize_vec_zero", test_data);
  test(test_normalize_vec_unit, "test_normalize_vec_unit", test_data);
}