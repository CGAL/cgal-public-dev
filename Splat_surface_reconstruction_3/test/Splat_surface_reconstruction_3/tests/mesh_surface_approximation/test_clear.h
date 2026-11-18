#pragma once
#include "test_support.h"
inline bool test_mesh_clear_removes_associations() {
  Mesh_fixture f;
  MeshTestAccess::clear(f.approximation);
  return std::all_of(MeshTestAccess::cells(f.approximation).begin(), MeshTestAccess::cells(f.approximation).end(),
                     [](const auto& cell) { return cell.triangle_ids_contained.empty() && cell.triangle_ids_within_distance_d.empty(); });
}
inline void run_mesh_clear_tests(TestData& data) { test(test_mesh_clear_removes_associations, "test_mesh_clear_removes_associations", data); }
