#pragma once
#include "test_normalize_vec.h"
#include "test_intersect_2d.h"
#include "test_point_in_cylinder.h"
#include "test_find_circle_between_points.h"
#include "test_compute_local_tangent_frame.h"
#include "test_triangle_angle.h"
#include "test_orient3.h"
#include "test_circle_intersects_splat.h"
#include "test_triangle_intersects_aabb.h"
#include "test_do_triangles_intersect.h"
#include "test_line_intersects_aabb.h"
#include "test_circle_intersects_triangle.h"
#include "test_line_intersects_sphere.h"
#include "test_triple_plane_intersection.h"
#include "test_find_most_aligned_normal.h"

inline void run_geometry_utils_tests(TestData& test_data) {
  run_normalize_vec_tests(test_data);
  run_intersect_2d_tests(test_data);
  run_point_in_cylinder_tests(test_data);
  run_find_circle_between_points_tests(test_data);
  run_compute_local_tangent_frame_tests(test_data);
  run_triangle_angle_tests(test_data);
  run_orient3_tests(test_data);
  run_circle_intersects_splat_tests(test_data);
  run_triangle_intersects_aabb_tests(test_data);
  run_do_triangles_intersect_tests(test_data);
  run_line_intersects_aabb_tests(test_data);
  run_circle_intersects_triangle_tests(test_data);
  run_line_intersects_sphere_tests(test_data);
  run_triple_plane_intersection_tests(test_data);
  run_find_most_aligned_normal_tests(test_data);
}
