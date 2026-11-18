#pragma once
#include "test_support.h"
inline bool test_add_splat_builds_disk() {
  Splat_fixture f;
  Polyhedron mesh;
  SplatTestAccess::add_splat(f.approximation, mesh, Point_3(0,0,0), Vector_3(0,0,1), 2);
  if (mesh.number_of_vertices() != 11 || mesh.number_of_faces() != 10) return false;
  for (const auto v : mesh.vertices()) {
    const Point_3 p = mesh.point(v);
    if (!approxEq(p.z(), 0) || (!approxEq(p, Point_3(0,0,0)) && !approxEq(CGAL::squared_distance(p, Point_3(0,0,0)), 4)))
      return false;
  }
  return true;
}
inline void run_splat_add_splat_tests(TestData& data) { test(test_add_splat_builds_disk, "test_add_splat_builds_disk", data); }
