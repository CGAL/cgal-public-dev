#pragma once
#include "test_support.h"
inline bool test_get_box_size() { return make_geometry_test_grid().get_box_size() == 0.5; }
inline void run_get_box_size_tests(TestData& data) { test(test_get_box_size, "test_get_box_size", data); }
