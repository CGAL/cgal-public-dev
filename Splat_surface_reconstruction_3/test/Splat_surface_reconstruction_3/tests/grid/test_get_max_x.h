#pragma once
#include "test_support.h"
inline bool test_get_max_x() { return make_geometry_test_grid().get_max_x() == 1; }
inline void run_get_max_x_tests(TestData& data) { test(test_get_max_x, "test_get_max_x", data); }
