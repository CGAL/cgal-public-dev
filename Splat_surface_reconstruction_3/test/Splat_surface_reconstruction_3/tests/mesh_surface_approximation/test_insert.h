#pragma once
#include "test_support.h"
inline bool test_mesh_insert_triangle() {
  Mesh_fixture f;
  MeshTestAccess::clear(f.approximation);
  MeshTestAccess::insert(f.approximation, 0);
  return MeshTestAccess::triangle_ids_in_box(f.approximation, 2,2,2) == std::vector<Index>{0} &&
         MeshTestAccess::triangle_ids_within_distance_d_of_box(f.approximation, 3,2,2) == std::vector<Index>{0};
}
inline bool test_mesh_insert_deduplicates_triangle() {
  Mesh_fixture f;
  MeshTestAccess::insert(f.approximation, 0);
  return MeshTestAccess::triangle_ids_in_box(f.approximation, 2,2,2) == std::vector<Index>{0} &&
         MeshTestAccess::triangle_ids_within_distance_d_of_box(f.approximation, 3,2,2) == std::vector<Index>{0};
}
inline void run_mesh_insert_tests(TestData& data) {
  test(test_mesh_insert_triangle, "test_mesh_insert_triangle", data);
  test(test_mesh_insert_deduplicates_triangle, "test_mesh_insert_deduplicates_triangle", data);
}
