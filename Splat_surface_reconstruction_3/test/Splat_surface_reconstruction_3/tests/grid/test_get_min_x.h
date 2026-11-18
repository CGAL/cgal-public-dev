#pragma once
#include "test_support.h"
inline bool test_get_min_x() { return make_geometry_test_grid().get_min_x() == -1; }
inline void run_get_min_x_tests(TestData& data) { test(test_get_min_x, "test_get_min_x", data); }
