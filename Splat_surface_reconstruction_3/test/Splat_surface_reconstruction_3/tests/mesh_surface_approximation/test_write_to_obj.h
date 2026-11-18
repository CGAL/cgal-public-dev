#pragma once
#include "test_support.h"
inline bool test_mesh_write_to_obj_roundtrip() {
  Mesh_fixture f;
  Approximation_test_directory dir;
  f.approximation.write_to_obj(dir.file("output.obj").c_str());
  Polyhedron mesh;
  return CGAL::IO::read_polygon_mesh(dir.file("output.obj"), mesh) &&
         mesh.number_of_vertices() == 3 && mesh.number_of_faces() == 1;
}
inline void run_mesh_write_to_obj_tests(TestData& data) {
  test(test_mesh_write_to_obj_roundtrip, "test_mesh_write_to_obj_roundtrip", data);
}
