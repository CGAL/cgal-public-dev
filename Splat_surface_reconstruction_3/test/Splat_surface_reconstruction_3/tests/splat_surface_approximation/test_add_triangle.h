#pragma once
#include "test_support.h"
inline bool test_splat_add_triangle_builds_face() {
  Splat_fixture f;
  Polyhedron mesh;
  SplatTestAccess::add_triangle(f.approximation, mesh, Point_3(0,0,0), Point_3(1,0,0), Point_3(0,1,0));
  return mesh.number_of_vertices() == 3 && mesh.number_of_faces() == 1;
}
inline void run_splat_add_triangle_tests(TestData& data) { test(test_splat_add_triangle_builds_face, "test_splat_add_triangle_builds_face", data); }
