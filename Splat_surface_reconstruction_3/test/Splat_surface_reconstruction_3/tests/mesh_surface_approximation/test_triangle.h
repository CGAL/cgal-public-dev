#pragma once
#include "test_support.h"
inline bool test_mesh_triangle_returns_indexed_face() {
  Mesh_fixture f;
  const auto& tri = MeshTestAccess::triangle(f.approximation, 0);
  const std::vector<Point_3> points{tri.a, tri.b, tri.c};
  return std::find(points.begin(), points.end(), Point_3(.2,.2,.5)) != points.end() &&
         std::find(points.begin(), points.end(), Point_3(.8,.2,.5)) != points.end() &&
         std::find(points.begin(), points.end(), Point_3(.2,.8,.5)) != points.end();
}
inline void run_mesh_triangle_tests(TestData& data) {
  test(test_mesh_triangle_returns_indexed_face, "test_mesh_triangle_returns_indexed_face", data);
}
