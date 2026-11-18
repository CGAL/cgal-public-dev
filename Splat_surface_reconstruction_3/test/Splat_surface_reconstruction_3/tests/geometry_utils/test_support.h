#pragma once
#include "../common.h"

namespace geometry = CGAL::internal::Splat_surface_reconstruction_3;

inline bool contains_point(const std::vector<Point_3>& points, const Point_3& expected) {
  return std::any_of(points.begin(), points.end(), [&](const Point_3& p) { return approxEq(p, expected); });
}
