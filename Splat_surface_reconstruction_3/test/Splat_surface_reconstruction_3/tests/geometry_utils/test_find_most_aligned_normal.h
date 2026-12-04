#pragma once
#include "test_support.h"

Vector_3 find_best_normal_for_cell_brute_force(std::vector<Vector_3> cell_vectors, const std::vector<Vector_3>& sphere_samples)
{
  // Add the mean normal vector as a candidate direction.
  Vector_3 candidate = CGAL::NULL_VECTOR;
  for (const Vector_3& vec : cell_vectors) {
    candidate = candidate + vec;
  }
  if (candidate != CGAL::NULL_VECTOR) {
    candidate = candidate / static_cast<double>(cell_vectors.size());
    candidate = CGAL::internal::Splat_surface_reconstruction_3::normalize_vec<Vector_3, FT>(candidate);
  }

  // Find the sampled direction with the largest minimum dot product.
  double best_score = -std::numeric_limits<double>::infinity();
  Vector_3 best_normal = CGAL::NULL_VECTOR;

  for (const Vector_3& candidate : sphere_samples) {
    double min_dot = std::numeric_limits<double>::infinity();

    if (candidate == CGAL::NULL_VECTOR) {
      continue;
    }

    for (Vector_3 cell_vec : cell_vectors) {
      const double dot = CGAL::to_double(cell_vec * candidate);

      min_dot = (std::min)(min_dot, dot);
    }

    if (min_dot > best_score) {
      best_score = min_dot;
      best_normal = candidate;
    }
  }

  return best_normal;
}

Vector_3 random_vec() {
  const double theta = 2.0 * CGAL_PI * (static_cast<double>(std::rand()) / RAND_MAX);
  const double phi = std::acos(1.0 - 2.0 * (static_cast<double>(std::rand()) / RAND_MAX));
  const double x = std::sin(phi) * std::cos(theta);
  const double y = std::sin(phi) * std::sin(theta);
  const double z = std::cos(phi);
  return Vector_3(x, y, z);
}

std::vector<Vector_3> random_vectors(std::size_t sample_count) {
  std::vector<Vector_3> sphere_samples;
  sphere_samples.reserve(sample_count);

  for (std::size_t i = 0; i < sample_count; ++i) {
    sphere_samples.push_back(random_vec());
  }

  return sphere_samples;
}

bool test_find_most_aligned_normal_random() {
  // Number of directions in the finite sampling of S^2.
  constexpr std::size_t sample_count = 10000;

  // Construct a deterministic, approximately uniform sampling of S^2.
  std::vector<Vector_3> sphere_samples;
  sphere_samples.reserve(sample_count);

  const double golden_angle =
    CGAL_PI * (3.0 - std::sqrt(5.0));

  for (std::size_t i = 0; i < sample_count; ++i) {
    const double z =
      1.0 - 2.0 * (static_cast<double>(i) + 0.5)
                  / static_cast<double>(sample_count);

    const double radius = std::sqrt(1.0 - z * z);
    const double theta = golden_angle * static_cast<double>(i);

    sphere_samples.emplace_back(
      radius * std::cos(theta),
      radius * std::sin(theta),
      z);
  }


  // Number of directions in the finite sampling of S^2.
  constexpr std::size_t sample_count_low = 1000;

  // Construct a deterministic, approximately uniform sampling of S^2.
  std::vector<Vector_3> sphere_samples_low;
  sphere_samples_low.reserve(sample_count_low);

  for (std::size_t i = 0; i < sample_count_low; ++i) {
    const double z =
      1.0 - 2.0 * (static_cast<double>(i) + 0.5)
                  / static_cast<double>(sample_count_low);

    const double radius = std::sqrt(1.0 - z * z);
    const double theta = golden_angle * static_cast<double>(i);

    sphere_samples_low.emplace_back(
      radius * std::cos(theta),
      radius * std::sin(theta),
      z);
  }

  // Run the test 1000 times
  for (std::size_t i = 0; i < 10; ++i) {
    for (std::size_t num_cell_vectors = 1; num_cell_vectors < 20; ++num_cell_vectors) {
      std::vector<Vector_3> cell_vectors = random_vectors(num_cell_vectors);

      Vector_3 brute_force_normal = find_best_normal_for_cell_brute_force(cell_vectors, sphere_samples);
      Vector_3 computed_normal = geometry::find_most_aligned_normal<FT, Vector_2, Vector_3>(cell_vectors, sphere_samples_low);

      FT min_dot_brute = geometry::compute_min_dot_product<Vector_3>(cell_vectors, brute_force_normal);
      FT min_dot_computed = geometry::compute_min_dot_product<Vector_3>(cell_vectors, computed_normal);

      if (min_dot_computed < min_dot_brute - 0.02) {
        std::cerr << "Mismatch found for cell vectors: ";
        for (const auto& vec : cell_vectors) {
          std::cerr << "(" << CGAL::to_double(vec.x()) << ", " << CGAL::to_double(vec.y()) << ", " << CGAL::to_double(vec.z()) << ") ";
        }
        std::cerr << "Brute force normal: (" << CGAL::to_double(brute_force_normal.x()) << ", " << CGAL::to_double(brute_force_normal.y()) << ", " << CGAL::to_double(brute_force_normal.z()) << ")\n";
        std::cerr << "Computed normal: (" << CGAL::to_double(computed_normal.x()) << ", " << CGAL::to_double(computed_normal.y()) << ", " << CGAL::to_double(computed_normal.z()) << ")\n";
        std::cerr << "Min dot brute: " << CGAL::to_double(min_dot_brute) << ", Min dot computed: " << CGAL::to_double(min_dot_computed) << "\n";
        std::cerr << "\n";
      }

      TEST_ASSERT(min_dot_computed >= min_dot_brute - 0.02, "normal did not align with brute force result");
    }
  }
  return true;
}

inline void run_find_most_aligned_normal_tests(TestData& data) {
  test(test_find_most_aligned_normal_random, "test_find_most_aligned_normal_random", data);
}