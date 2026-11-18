#pragma once
#include "test_support.h"

inline bool tangent_frame_is_orthonormal(const Vector_3& n) {
  const auto frame = geometry::compute_local_tangent_frame<Point_3, Vector_3, FT>(n);
  return frame.size() == 2 && approxEq(frame[0].squared_length(), 1) &&
         approxEq(frame[1].squared_length(), 1) && approxEq(frame[0] * frame[1], 0) &&
         approxEq(frame[0] * n, 0) && approxEq(frame[1] * n, 0);
}
inline bool test_tangent_frame_x_axis() { return tangent_frame_is_orthonormal(Vector_3(1, 0, 0)); }
inline bool test_tangent_frame_z_axis() { return tangent_frame_is_orthonormal(Vector_3(0, 0, 1)); }
inline bool test_tangent_frame_non_unit_normal() { return tangent_frame_is_orthonormal(Vector_3(2, 3, 4)); }
inline void run_compute_local_tangent_frame_tests(TestData& data) {
  test(test_tangent_frame_x_axis, "test_tangent_frame_x_axis", data);
  test(test_tangent_frame_z_axis, "test_tangent_frame_z_axis", data);
  test(test_tangent_frame_non_unit_normal, "test_tangent_frame_non_unit_normal", data);
}
