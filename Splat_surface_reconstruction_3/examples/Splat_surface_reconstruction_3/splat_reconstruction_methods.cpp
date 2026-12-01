#include "splat_reconstruction_methods.h"

#include <CGAL/Advancing_front_surface_reconstruction.h>
#include <CGAL/Polygon_mesh_processing/remesh.h>
#include <CGAL/Scale_space_surface_reconstruction_3.h>
#include <CGAL/poisson_surface_reconstruction.h>

#include <array>
#include <iostream>
#include <iterator>
#include <utility>
#include <vector>

namespace reconstruction_methods {

namespace PMP = CGAL::Polygon_mesh_processing;

using Point_with_normal = std::pair<Point, Vector_3>;
using Point_map = CGAL::First_of_pair_property_map<Point_with_normal>;
using Normal_map = CGAL::Second_of_pair_property_map<Point_with_normal>;
using Scale_space = CGAL::Scale_space_surface_reconstruction_3<Kernel>;

void isotropic_remesh(
  Mesh& mesh,
  double target_edge_length,
  unsigned int iterations)
{
  if (mesh.is_empty())
  {
    std::cerr << "Cannot remesh empty mesh!\n";
    return;
  }

  std::cout << "Remeshing: "
            << num_vertices(mesh) << " vertices, "
            << num_faces(mesh) << " faces\n";

  PMP::isotropic_remeshing(
    faces(mesh),
    target_edge_length,
    mesh,
    CGAL::parameters::number_of_iterations(iterations)
  );

  std::cout << "After remeshing: "
            << num_vertices(mesh) << " vertices, "
            << num_faces(mesh) << " faces\n";
}

bool poisson_reconstruction(
  const std::vector<Point>& points,
  const std::vector<Vector_3>& normals,
  Mesh& mesh,
  double spacing)
{
  std::cout << "\n=== Poisson reconstruction ===\n";

  std::vector<Point_with_normal> points_with_normals(points.size());
  for (std::size_t i = 0; i < points.size(); ++i)
    points_with_normals[i] = std::make_pair(points[i], normals[i]);

  return CGAL::poisson_surface_reconstruction_delaunay(
    points_with_normals.begin(),
    points_with_normals.end(),
    Point_map(),
    Normal_map(),
    mesh,
    spacing
  );
}

bool advancing_front_reconstruction(
  const std::vector<Point>& points,
  Mesh& mesh)
{
  std::cout << "\n=== Advancing front reconstruction ===\n";

  using Facet = std::array<std::size_t, 3>;

  std::vector<Facet> facets;

  CGAL::advancing_front_surface_reconstruction(
    points.begin(),
    points.end(),
    std::back_inserter(facets)
  );

  std::cout << "Generated " << facets.size() << " facets\n";

  std::vector<Mesh::Vertex_index> vertices;
  vertices.reserve(points.size());

  for (const Point& point : points)
    vertices.push_back(mesh.add_vertex(point));

  std::size_t failed_faces = 0;

  for (const Facet& facet : facets)
  {
    auto face = mesh.add_face(
      vertices[facet[0]],
      vertices[facet[1]],
      vertices[facet[2]]
    );

    if (face == Mesh::null_face())
      ++failed_faces;
  }

  std::cout << "Failed faces: " << failed_faces << '\n';

  return !mesh.is_empty();
}

bool scale_space_reconstruction(
  const std::vector<Point>& points,
  Mesh& mesh)
{
  std::cout << "\n=== Scale-space reconstruction ===\n";

  Scale_space reconstruct(points.begin(), points.end());
  reconstruct.increase_scale(4);
  reconstruct.reconstruct_surface();

  std::vector<Mesh::Vertex_index> vertices;
  vertices.reserve(reconstruct.points().size());

  for (const Point& point : reconstruct.points())
    vertices.push_back(mesh.add_vertex(point));

  std::size_t failed_faces = 0;

  for (auto it = reconstruct.facets_begin();
       it != reconstruct.facets_end(); ++it)
  {
    const auto& facet = *it;

    auto face = mesh.add_face(
      vertices[facet[0]],
      vertices[facet[1]],
      vertices[facet[2]]
    );

    if (face == Mesh::null_face())
      ++failed_faces;
  }

  std::cout << "Generated " << reconstruct.number_of_facets()
            << " facets\n";
  std::cout << "Failed faces: " << failed_faces << '\n';

  return !mesh.is_empty();
}

} // namespace reconstruction_methods
