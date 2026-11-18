#pragma once
#include "test_support.h"
inline bool test_mesh_triangle_normal_returns_face_normal() {
  Mesh_fixture f;
  return approxEq(MeshTestAccess::triangle_normal(f.approximation, 0), Vector_3(0,0,1));
}
inline void run_mesh_triangle_normal_tests(TestData& data) {
  test(test_mesh_triangle_normal_returns_face_normal, "test_mesh_triangle_normal_returns_face_normal", data);
}
