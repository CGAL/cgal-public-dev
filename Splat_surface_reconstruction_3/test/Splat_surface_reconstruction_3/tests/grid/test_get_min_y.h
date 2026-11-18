#pragma once
#include "test_support.h"
inline bool test_get_min_y() { return make_geometry_test_grid().get_min_y() == -2; }
inline void run_get_min_y_tests(TestData& data) { test(test_get_min_y, "test_get_min_y", data); }
