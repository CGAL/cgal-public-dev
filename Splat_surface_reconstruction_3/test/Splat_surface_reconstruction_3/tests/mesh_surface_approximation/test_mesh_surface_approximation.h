#pragma once
#include "test_constructor.h"
#include "test_get_initial_seed.h"
#include "test_box_normal.h"
#include "test_intersect_circle.h"
#include "test_find_feature_segments.h"
#include "test_find_initial_feature_vertex_candidates.h"
#include "test_write_to_obj.h"
#include "test_filter_triangles_by_normals.h"
#include "test_compute_block_normals.h"
#include "test_clear.h"
#include "test_insert.h"
#include "test_nearby_triangle_ids.h"
#include "test_triangle_ids_within_distance_d_of_box.h"
#include "test_triangle_ids_in_box.h"
#include "test_cell.h"
#include "test_triangle.h"
#include "test_triangle_normal.h"

inline void run_mesh_surface_approximation_tests(TestData& data) {
  run_mesh_constructor_tests(data);
  run_mesh_get_initial_seed_tests(data);
  run_mesh_box_normal_tests(data);
  run_mesh_intersect_circle_tests(data);
  run_mesh_find_feature_segments_tests(data);
  run_mesh_find_initial_feature_vertex_candidates_tests(data);
  run_mesh_write_to_obj_tests(data);
  run_mesh_filter_triangles_by_normals_tests(data);
  run_mesh_compute_block_normals_tests(data);
  run_mesh_clear_tests(data);
  run_mesh_insert_tests(data);
  run_mesh_nearby_triangle_ids_tests(data);
  run_mesh_triangle_ids_within_distance_d_of_box_tests(data);
  run_mesh_triangle_ids_in_box_tests(data);
  run_mesh_cell_tests(data);
  run_mesh_triangle_tests(data);
  run_mesh_triangle_normal_tests(data);
}
