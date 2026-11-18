#pragma once
#include "test_support.h"
inline bool test_mesh_nearby_triangle_ids() {
  Mesh_fixture f;
  return MeshTestAccess::nearby_triangle_ids(f.approximation, Point_3(.5,.5,.5), 1) == std::vector<Index>{0};
}
inline bool test_mesh_nearby_triangle_ids_outside_grid() {
  Mesh_fixture f;
  return MeshTestAccess::nearby_triangle_ids(f.approximation, Point_3(3,0,0), 1).empty();
}
inline bool test_mesh_nearby_triangle_ids_deduplicates_spanning_triangle() {
  Mesh_fixture f(make_feature_mesh());
  const auto ids = MeshTestAccess::nearby_triangle_ids(f.approximation, Point_3(.5,.5,.5), 1);
  return ids == (std::vector<Index>{0,1,2});
}
inline void run_mesh_nearby_triangle_ids_tests(TestData& data) {
  test(test_mesh_nearby_triangle_ids, "test_mesh_nearby_triangle_ids", data);
  test(test_mesh_nearby_triangle_ids_outside_grid, "test_mesh_nearby_triangle_ids_outside_grid", data);
  test(test_mesh_nearby_triangle_ids_deduplicates_spanning_triangle, "test_mesh_nearby_triangle_ids_deduplicates_spanning_triangle", data);
}
