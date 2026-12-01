#ifndef SPLAT_RECONSTRUCTION_METHODS_H
#define SPLAT_RECONSTRUCTION_METHODS_H

#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>
#include <CGAL/Surface_mesh.h>

#include <vector>

namespace reconstruction_methods {

using Kernel = CGAL::Exact_predicates_inexact_constructions_kernel;
using Point = Kernel::Point_3;
using Vector_3 = Kernel::Vector_3;
using Mesh = CGAL::Surface_mesh<Point>;

void isotropic_remesh(
  Mesh& mesh,
  double target_edge_length,
  unsigned int iterations = 3);

bool poisson_reconstruction(
  const std::vector<Point>& points,
  const std::vector<Vector_3>& normals,
  Mesh& mesh,
  double spacing);

bool advancing_front_reconstruction(
  const std::vector<Point>& points,
  Mesh& mesh);

bool scale_space_reconstruction(
  const std::vector<Point>& points,
  Mesh& mesh);

} // namespace reconstruction_methods

#endif
