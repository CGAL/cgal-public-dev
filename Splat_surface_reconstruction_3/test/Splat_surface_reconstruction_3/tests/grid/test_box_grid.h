#pragma once
#include "test_initialize_grid.h"
#include "test_get_box_size.h"
#include "test_get_min_x.h"
#include "test_get_min_y.h"
#include "test_get_min_z.h"
#include "test_get_max_x.h"
#include "test_get_max_y.h"
#include "test_get_max_z.h"
#include "test_to_grid_coordinates.h"
#include "test_flat_index.h"
#include "test_valid_coordinates.h"
#include "test_is_point_inside_grid.h"
#include "test_number_of_cells.h"
#include "test_distance_to_box.h"
#include "test_cell_center.h"
#include "test_cell_min_corner.h"
#include "test_cell_max_corner.h"

inline void run_box_grid_tests(TestData& data) {
  run_initialize_grid_tests(data);
  run_get_box_size_tests(data);
  run_get_min_x_tests(data);
  run_get_min_y_tests(data);
  run_get_min_z_tests(data);
  run_get_max_x_tests(data);
  run_get_max_y_tests(data);
  run_get_max_z_tests(data);
  run_to_grid_coordinates_tests(data);
  run_flat_index_tests(data);
  run_valid_coordinates_tests(data);
  run_is_point_inside_grid_tests(data);
  run_number_of_cells_tests(data);
  run_distance_to_box_tests(data);
  run_cell_center_tests(data);
  run_cell_min_corner_tests(data);
  run_cell_max_corner_tests(data);
}
