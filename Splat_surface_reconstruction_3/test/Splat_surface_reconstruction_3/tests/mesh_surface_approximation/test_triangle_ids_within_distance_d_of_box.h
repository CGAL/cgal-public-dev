#pragma once
#include "test_support.h"
inline bool test_mesh_triangle_ids_within_distance_neighbor() {
  Mesh_fixture f;
  return MeshTestAccess::triangle_ids_within_distance_d_of_box(f.approximation, 3,2,2) == std::vector<Index>{0};
}
inline bool test_mesh_triangle_ids_within_distance_far() {
  Mesh_fixture f;
  return MeshTestAccess::triangle_ids_within_distance_d_of_box(f.approximation, 0,0,0).empty();
}
inline void run_mesh_triangle_ids_within_distance_d_of_box_tests(TestData& data) {
  test(test_mesh_triangle_ids_within_distance_neighbor, "test_mesh_triangle_ids_within_distance_neighbor", data);
  test(test_mesh_triangle_ids_within_distance_far, "test_mesh_triangle_ids_within_distance_far", data);
}
