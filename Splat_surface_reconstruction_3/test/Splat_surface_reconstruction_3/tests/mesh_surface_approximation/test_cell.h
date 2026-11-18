#pragma once
#include "test_support.h"
inline bool test_mesh_cell_valid() {
  Mesh_fixture f;
  const auto* cell = MeshTestAccess::cell(f.approximation, 2,2,2);
  return cell && cell->triangle_ids_contained == std::vector<Index>{0};
}
inline bool test_mesh_cell_outside() {
  Mesh_fixture f;
  return MeshTestAccess::cell(f.approximation, -1,0,0) == nullptr;
}
inline void run_mesh_cell_tests(TestData& data) {
  test(test_mesh_cell_valid, "test_mesh_cell_valid", data);
  test(test_mesh_cell_outside, "test_mesh_cell_outside", data);
}
