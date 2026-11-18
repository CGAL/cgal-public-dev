#pragma once
#include "test_support.h"
inline bool test_get_max_z() { return make_geometry_test_grid().get_max_z() == 1.2; }
inline void run_get_max_z_tests(TestData& data) { test(test_get_max_z, "test_get_max_z", data); }
