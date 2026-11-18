#pragma once
#include "test_support.h"
inline bool test_splat_write_to_obj_roundtrip() {
  Splat_fixture f;
  Approximation_test_directory dir;
  f.approximation.write_to_obj(dir.file("output.obj").c_str());
  Polyhedron mesh;
  return CGAL::IO::read_polygon_mesh(dir.file("output.obj"), mesh) &&
         mesh.number_of_vertices() == 11 && mesh.number_of_faces() == 10;
}
inline void run_splat_write_to_obj_tests(TestData& data) {
  test(test_splat_write_to_obj_roundtrip, "test_splat_write_to_obj_roundtrip", data);
}
