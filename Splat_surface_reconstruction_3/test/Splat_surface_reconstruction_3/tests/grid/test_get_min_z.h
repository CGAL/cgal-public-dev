#pragma once
#include "test_support.h"
inline bool test_get_min_z() { return make_geometry_test_grid().get_min_z() == -3; }
inline void run_get_min_z_tests(TestData& data) { test(test_get_min_z, "test_get_min_z", data); }
