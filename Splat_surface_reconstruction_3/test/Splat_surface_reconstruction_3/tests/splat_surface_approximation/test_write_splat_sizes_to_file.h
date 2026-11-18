#pragma once
#include "test_support.h"
inline bool test_splat_sizes_file_content() {
  Splat_fixture f;
  Approximation_test_directory dir;
  SplatTestAccess::set_all_splat_sizes(f.approximation, .25);
  if (!SplatTestAccess::write_splat_sizes_to_file(f.approximation, dir.file("sizes.txt"))) return false;
  std::ifstream in(dir.file("sizes.txt"));
  double value; std::string extra;
  return bool(in >> value) && approxEq(value, .25) && !(in >> extra);
}
inline bool test_splat_sizes_file_invalid_path() {
  Splat_fixture f;
  Approximation_test_directory dir;
  return !SplatTestAccess::write_splat_sizes_to_file(f.approximation, dir.file("missing/sizes.txt"));
}
inline void run_splat_write_splat_sizes_to_file_tests(TestData& data) {
  test(test_splat_sizes_file_content, "test_splat_sizes_file_content", data);
  test(test_splat_sizes_file_invalid_path, "test_splat_sizes_file_invalid_path", data);
}
