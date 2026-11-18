#pragma once
#include "../common.h"

inline TestGrid make_geometry_test_grid() {
  return GridTestAccess::make_grid(0.5, -1, -2, -3, 1, 1, 1.2);
}
