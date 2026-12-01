#include "tests/geometry_utils/test_geometry_utils.h"
#include "tests/grid/test_box_grid.h"
#include "tests/mesh_surface_approximation/test_mesh_surface_approximation.h"
#include "tests/splat_surface_approximation/test_splat_surface_approximation.h"
#include "tests/triangulation/test_triangulate.h"

int main() {
  TestData test_data;

  run_geometry_utils_tests(test_data);
  run_box_grid_tests(test_data);
  run_mesh_surface_approximation_tests(test_data);
  run_splat_surface_approximation_tests(test_data);
  run_triangulation_tests(test_data);

  std::cout << "\n========== Test Summary ==========\n";
  std::cout << "Passed " << test_data.passed_tests << " out of " << test_data.total_tests << " tests\n";

  if (!test_data.failed_test_names.empty()) {
    std::cout << "\nFailed tests:\n";
    for (const auto& name : test_data.failed_test_names) {
      std::cout << "  " << name << "\n";
    }
  }

  std::cout << std::endl;

  return test_data.failed_tests == 0 ? EXIT_SUCCESS : EXIT_FAILURE;
}
