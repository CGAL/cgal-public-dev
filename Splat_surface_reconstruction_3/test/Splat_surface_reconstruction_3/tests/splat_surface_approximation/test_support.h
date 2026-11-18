#pragma once
#include "../approximation_test_support.h"

struct Splat_fixture {
  TestGrid grid;
  SplatTestAccess::TestApproximation approximation;

  Splat_fixture(const std::vector<Point_3>& points = {Point_3(.5, .5, .5)},
                const std::vector<Vector_3>& normals = {Vector_3(0, 0, 1)})
    : grid(1, -2, -2, -2, 2, 2, 2), approximation(points, normals, grid) {}
};
