#pragma once
#include "common.h"
#include <chrono>

class Approximation_test_directory {
  std::filesystem::path path_;

public:
  Approximation_test_directory() {
    const auto stamp = std::chrono::steady_clock::now().time_since_epoch().count();
    for (unsigned int i = 0; i < 1000; ++i) {
      auto candidate = std::filesystem::temp_directory_path() /
        ("cgal-surface-approximation-" + std::to_string(stamp) + "-" + std::to_string(i));
      if (std::filesystem::create_directory(candidate)) {
        path_ = candidate;
        return;
      }
    }
    throw std::runtime_error("Could not create temporary test directory");
  }
  ~Approximation_test_directory() {
    std::error_code error;
    std::filesystem::remove(path_ / "output.obj", error);
    std::filesystem::remove(path_ / "sizes.txt", error);
    std::filesystem::remove(path_, error);
  }
  std::string file(const char* name) const { return (path_ / name).string(); }
};

inline bool approx_contains_point(const std::vector<std::pair<Point_3, Vector_3>>& hits,
                                  const Point_3& point, const Vector_3& normal) {
  return std::any_of(hits.begin(), hits.end(), [&](const auto& hit) {
    return approxEq(hit.first, point) && approxEq(hit.second, normal);
  });
}
