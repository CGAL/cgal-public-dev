#pragma once
#include "test_constructor.h"
#include "test_get_initial_seed.h"
#include "test_box_normal.h"
#include "test_intersect_circle.h"
#include "test_find_feature_segments.h"
#include "test_find_initial_feature_vertex_candidates.h"
#include "test_write_to_obj.h"
#include "test_filter_points_by_normals.h"
#include "test_compute_block_normals.h"
#include "test_estimate_individual_splat_sizes.h"
#include "test_clear.h"
#include "test_insert.h"
#include "test_nearby_point_ids.h"
#include "test_point_ids_within_distance_d_of_box.h"
#include "test_point_ids_in_box.h"
#include "test_splat_intersects_splat.h"
#include "test_set_all_splat_sizes.h"
#include "test_add_splat.h"
#include "test_add_triangle.h"
#include "test_write_splat_sizes_to_file.h"
#include "test_cell.h"
#include "test_splat_position.h"
#include "test_splat_normal.h"
#include "test_splat_size.h"

inline void run_splat_surface_approximation_tests(TestData& data) {
  run_splat_constructor_tests(data);
  run_splat_get_initial_seed_tests(data);
  run_splat_box_normal_tests(data);
  run_splat_intersect_circle_tests(data);
  run_splat_find_feature_segments_tests(data);
  run_splat_find_initial_feature_vertex_candidates_tests(data);
  run_splat_write_to_obj_tests(data);
  run_splat_filter_points_by_normals_tests(data);
  run_splat_compute_block_normals_tests(data);
  run_splat_estimate_individual_splat_sizes_tests(data);
  run_splat_clear_tests(data);
  run_splat_insert_tests(data);
  run_splat_nearby_point_ids_tests(data);
  run_splat_point_ids_within_distance_d_of_box_tests(data);
  run_splat_point_ids_in_box_tests(data);
  run_splat_intersects_splat_tests(data);
  run_splat_set_all_splat_sizes_tests(data);
  run_splat_add_splat_tests(data);
  run_splat_add_triangle_tests(data);
  run_splat_write_splat_sizes_to_file_tests(data);
  run_splat_cell_tests(data);
  run_splat_position_tests(data);
  run_splat_normal_tests(data);
  run_splat_size_tests(data);
}
