#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>
#include <CGAL/Surface_mesh.h>
#include <CGAL/IO/read_points.h>
#include <CGAL/IO/polygon_mesh_io.h>
#include <CGAL/compute_average_spacing.h>
#include <CGAL/jet_estimate_normals.h>
#include <CGAL/mst_orient_normals.h>
#include <CGAL/splat_surface_reconstruction.h>
#include <CGAL/Point_set_3.h>
#include <CGAL/bounding_box.h>
#include <CGAL/IO/polygon_mesh_io.h>
#include <CGAL/AABB_tree.h>
#include <CGAL/AABB_traits_3.h>
#include <CGAL/AABB_face_graph_triangle_primitive.h>

#include <CGAL/boost/graph/iterator.h>

#include "splat_reconstruction_methods.h"

#include <vector>
#include <fstream>
#include <string>
#include <filesystem>
#include <iomanip>

// Types

typedef CGAL::Exact_predicates_inexact_constructions_kernel Kernel;
typedef Kernel::Point_3 Point;
typedef Kernel::Vector_3 Vector_3;
typedef std::pair<Point, Vector_3> Pwn;
typedef CGAL::Surface_mesh<Point> Polyhedron;
typedef Kernel::FT FT;
typedef boost::graph_traits<Polyhedron>::vertex_descriptor vertex_descriptor;

typedef CGAL::Splat_surface_reconstruction_3<std::vector<Point>, std::vector<Vector_3>, Polyhedron> Splat_surface_reconstruction;

// analysis

template <typename Point>
void compute_output_quality(
  const std::vector<Point>& points,
  const CGAL::Surface_mesh<Point>& mesh,
  std::string output_file)
{
  using Mesh = CGAL::Surface_mesh<Point>;
  using Kernel = typename CGAL::Kernel_traits<Point>::Kernel;
  using FT = typename Kernel::FT;

  using Primitive = CGAL::AABB_face_graph_triangle_primitive<Mesh>;
  using Traits = CGAL::AABB_traits_3<Kernel, Primitive>;
  using Tree = CGAL::AABB_tree<Traits>;

  Tree tree(faces(mesh).first, faces(mesh).second, mesh);
  tree.accelerate_distance_queries();

  // --------------------------------------------------
  // Distance statistics
  // --------------------------------------------------

  std::vector<double> distances;
  distances.reserve(points.size());

  double d_max = 0.0;
  double d_sum = 0.0;

  for (const Point& p : points)
  {
    const double distance =
      std::sqrt(CGAL::to_double(tree.squared_distance(p)));

    distances.push_back(distance);
    d_max = (std::max)(d_max, distance);
    d_sum += distance;
  }

  const double d_avg = d_sum / points.size();

  double d_rms = 0.0;
  for (const double distance : distances)
  {
    const double diff = distance - d_avg;
    d_rms += diff * diff;
  }

  d_rms = std::sqrt(d_rms / points.size());
  d_rms = 100.0 / d_avg * d_rms;

  // --------------------------------------------------
  // Triangle quality statistics
  // --------------------------------------------------

  std::vector<double> qualities;
  qualities.reserve(mesh.number_of_faces());

  double quality_sum = 0.0;

  for (const auto f : mesh.faces())
  {
    const auto h = halfedge(f, mesh);
    const auto h1 = next(h, mesh);
    const auto h2 = next(h1, mesh);

    const Point& p0 = mesh.point(source(h, mesh));
    const Point& p1 = mesh.point(target(h, mesh));
    const Point& p2 = mesh.point(target(h1, mesh));

    const double a = std::sqrt(CGAL::to_double(CGAL::squared_distance(p0, p1)));
    const double b = std::sqrt(CGAL::to_double(CGAL::squared_distance(p1, p2)));
    const double c = std::sqrt(CGAL::to_double(CGAL::squared_distance(p2, p0)));

    const double s = (a + b + c) / 2.0;

    const double area = std::sqrt(
      (std::max)(0.0, s * (s - a) * (s - b) * (s - c)));

    const double quality =
      4.0 * std::sqrt(3.0) * area /
      (a * a + b * b + c * c);

    qualities.push_back(quality);
    quality_sum += quality;
  }

  const double avg_quality = quality_sum / qualities.size();

  double rms_quality = 0.0;
  for (const double quality : qualities)
  {
    const double diff = quality - avg_quality;
    rms_quality += diff * diff;
  }

  rms_quality = std::sqrt(rms_quality / qualities.size());
  rms_quality = 100.0 / avg_quality * rms_quality;

  // --------------------------------------------------
  // Edge length statistics
  // --------------------------------------------------

  std::vector<double> edge_lengths;
  edge_lengths.reserve(mesh.number_of_edges());

  double edge_sum = 0.0;
  double min_edge_length = (std::numeric_limits<double>::max)();

  for (const auto e : mesh.edges())
  {
    const auto h = halfedge(e, mesh);

    const Point& p0 = mesh.point(source(h, mesh));
    const Point& p1 = mesh.point(target(h, mesh));

    const double length =
      std::sqrt(CGAL::to_double(CGAL::squared_distance(p0, p1)));

    edge_lengths.push_back(length);
    edge_sum += length;
    min_edge_length = (std::min)(min_edge_length, length);
  }

  const double avg_edge_length = edge_sum / edge_lengths.size();

  // Same definition as your Python implementation:
  // RMS deviation from the minimum edge length.
  double rms_edge_length_deviation = 0.0;

  for (const double length : edge_lengths)
  {
    const double diff = length - min_edge_length;
    rms_edge_length_deviation += diff * diff;
  }

  rms_edge_length_deviation =
    std::sqrt(rms_edge_length_deviation / edge_lengths.size());

  // --------------------------------------------------
  // Write results
  // --------------------------------------------------
  std::cout << "Writing to: " << output_file << std::endl;

  std::ofstream file(output_file);

  if (!file.is_open()) {
    throw std::runtime_error("Could not open output file: " + output_file);
  }

  file << std::setprecision(17); // Preserve double precision

  file << "{\n";

  file << "  \"distances\": [";
  for (size_t i = 0; i < distances.size(); ++i) {
    if (i > 0) file << ", ";
    file << distances[i];
  }
  file << "],\n";

  file << "  \"d_max\": " << d_max << ",\n";
  file << "  \"d_avg\": " << d_avg << ",\n";
  file << "  \"d_rms\": " << d_rms << ",\n";

  file << "  \"qualities\": [";
  for (size_t i = 0; i < qualities.size(); ++i) {
    if (i > 0) file << ", ";
    file << qualities[i];
  }
  file << "],\n";

  file << "  \"avg_quality\": " << avg_quality << ",\n";
  file << "  \"rms_quality\": " << rms_quality << ",\n";

  file << "  \"edge_lengths\": [";
  for (size_t i = 0; i < edge_lengths.size(); ++i) {
    if (i > 0) file << ", ";
    file << edge_lengths[i];
  }
  file << "],\n";

  file << "  \"avg_edge_length\": " << avg_edge_length << ",\n";
  file << "  \"min_edge_length\": " << min_edge_length << ",\n";
  file << "  \"rms_edge_length_deviation\": " << rms_edge_length_deviation << "\n";

  file << "}\n";
}







// ------------------------------------------------------------
// Read points + normals from file
// ------------------------------------------------------------

bool read_xyz_file(const std::string& filename,
                    std::vector<Point>& points,
                    std::vector<Vector_3>& normals) {

  points.clear();
  normals.clear();

  struct Appender {
    std::vector<Point>& points;
    std::vector<Vector_3>& normals;

    Appender(std::vector<Point>& points, std::vector<Vector_3>& normals)
      : points(points), normals(normals) {}

    void operator()(const Pwn& pwn) {
      points.push_back(pwn.first);
      normals.push_back(pwn.second);
    }
  };

  return CGAL::IO::read_points<Pwn>(
    filename,
    boost::make_function_output_iterator(Appender(points, normals)),
    CGAL::parameters::point_map(CGAL::First_of_pair_property_map<Pwn>()).normal_map(CGAL::Second_of_pair_property_map<Pwn>())
  );
}

bool read_off_file(const std::string& filename,
                   std::vector<Point>& points,
                   std::vector<Vector_3>& normals) {
  points.clear();
  normals.clear();

  CGAL::Surface_mesh<Point> mesh;

  if (!CGAL::IO::read_polygon_mesh(filename, mesh)) {
    std::cerr << "Error: cannot read OFF file " << filename << std::endl;
    return false;
  }

  auto normal_map_opt =
    mesh.property_map<CGAL::Surface_mesh<Point>::Vertex_index, Vector_3>("v:normal");

  const bool has_normals = normal_map_opt.has_value();

  if (!has_normals) {
    std::cerr << "Warning: OFF file " << filename << " does not contain vertex normals." << std::endl;
  }

  for (auto vd : mesh.vertices()) {
    points.push_back(mesh.point(vd));

    if (has_normals) {
      normals.push_back((*normal_map_opt)[vd]);
    } else {
      normals.push_back(CGAL::NULL_VECTOR);
    }
  }

  return true;
}

// ------------------------------------------------------------
// Center and scale into [-1,1]^3
// ------------------------------------------------------------
double center_and_scale_point_cloud(std::vector<Point>& points) {
  if (points.empty()) {
    return 1.0;
  }

  const auto bbox = CGAL::bounding_box(points.begin(), points.end());

  const double center_x = 0.5 * (bbox.xmin() + bbox.xmax());
  const double center_y = 0.5 * (bbox.ymin() + bbox.ymax());
  const double center_z = 0.5 * (bbox.zmin() + bbox.zmax());

  const double extent_x = bbox.xmax() - bbox.xmin();
  const double extent_y = bbox.ymax() - bbox.ymin();
  const double extent_z = bbox.zmax() - bbox.zmin();

  const double max_extent = (std::max)({extent_x, extent_y, extent_z});
  if (max_extent <= 0.0) {
    return 1.0;
  }

  // Scale so the largest side fits exactly in [-1,1].
  const double scale = 2.0 / max_extent;

  for (Point& p : points) {
    const double x = (CGAL::to_double(p.x()) - center_x) * scale;
    const double y = (CGAL::to_double(p.y()) - center_y) * scale;
    const double z = (CGAL::to_double(p.z()) - center_z) * scale;
    p = Point(x, y, z);
  }
  return scale;
}

// ------------------------------------------------------------
// Compute normals if needed
// ------------------------------------------------------------
void compute_normals_if_missing(std::vector<Point>& points,
                                std::vector<Vector_3>& normals,
                                std::size_t k = 6) {
  if (points.empty()) {
    return;
  }

  const bool has_normals = !normals.empty() && normals[0] != CGAL::NULL_VECTOR;

  if (has_normals) {
    std::cout<<"Input file already contains normals, skipping normal estimation." << std::endl;

    for (std::size_t i = 0; i < normals.size(); ++i) {
      CGAL_assertion(normals[i] != CGAL::NULL_VECTOR);
      const double len2 = CGAL::to_double(normals[i].squared_length());
      CGAL_assertion(len2 > 0.0);
      normals[i] = normals[i] / std::sqrt(len2);
    }
    return;
  }

  std::cout << "Estimating normals..." << std::endl;
  normals.assign(points.size(), CGAL::NULL_VECTOR);

  std::vector<std::size_t> indices(points.size());
  std::iota(indices.begin(), indices.end(), 0);

  CGAL::jet_estimate_normals<CGAL::Sequential_tag>(
    indices, k,
    CGAL::parameters::point_map(CGAL::make_random_access_property_map(points)).normal_map(CGAL::make_random_access_property_map(normals)));

  CGAL::mst_orient_normals(
    indices, k,
    CGAL::parameters::point_map(CGAL::make_random_access_property_map(points)).normal_map(CGAL::make_random_access_property_map(normals)));
}







bool affirms(const std::string& value)
{
  return value == "true"
      || value == "1"
      || value == "True"
      || value == "TRUE"
      || value == "Yes"
      || value == "yes";
}

int main(int argc, char* argv[])
{
  std::string filename;
  std::string input_type;
  std::string output_filename = "mesh.obj";
  double d = 0.05;
  double feature_angle_minimum = 30.0;
  bool compute_normals = false;
  bool compute_qualities = false;
  bool use_cgal_triangulation = false;
  std::string algorithm = "splat";
  bool perform_candidate_ordering = false;
  bool perform_splat_cutting = false;

  using Reconstruction =
    CGAL::Splat_surface_reconstruction_3<
      std::vector<Point>,
      std::vector<Vector_3>,
      Polyhedron>;

  Reconstruction::Initialization_method init_method =
    Reconstruction::Initialization_method::FEATURE_AWARE;


  #ifdef CGAL_LINKED_WITH_TBB
  std::cout << "TBB is linked, using parallel algorithms." << std::endl;
  #endif

  // Parse arguments.
  for (int i = 1; i < argc; ++i)
  {
    const std::string arg = argv[i];

    auto next_value = [&]() -> std::string
    {
      if (i + 1 >= argc)
      {
        std::cerr << "Missing value for " << arg << std::endl;
        std::exit(EXIT_FAILURE);
      }
      return argv[++i];
    };

    if (arg == "--input")
      filename = next_value();

    else if (arg == "--algorithm")
      algorithm = next_value();

    else if (arg == "--type")
      input_type = next_value();

    else if (arg == "--output")
      output_filename = next_value();

    else if (arg == "--d")
      d = std::stod(next_value());

    else if (arg == "--feature-angle")
      feature_angle_minimum = std::stod(next_value());

    else if (arg == "--compute-normals") {
      std::string next_val = next_value();
      compute_normals = affirms(next_val);
      std::cout << "compute normals is " << next_val << " so " << compute_normals << std::endl;
    }

    else if (arg == "--compute-qualities")
      compute_qualities = affirms(next_value());

    else if (arg == "--perform-candidate-ordering")
      perform_candidate_ordering = affirms(next_value());

    else if (arg == "--perform-splat-cutting")
      perform_splat_cutting = affirms(next_value());

    else if (arg == "--init")
    {
      const std::string method = next_value();

      if (method == "feature_aware")
        init_method = Reconstruction::Initialization_method::FEATURE_AWARE;
      else if (method == "default")
        init_method = Reconstruction::Initialization_method::DEFAULT;
      else
      {
        std::cerr << "Unknown initialization method: "
                  << method << std::endl;
        return EXIT_FAILURE;
      }
    }
    else if (arg == "--use-cgal-triangulation")
      use_cgal_triangulation = affirms(next_value());
    else
    {
      std::cerr << "Unknown argument: " << arg << std::endl;
      return EXIT_FAILURE;
    }
  }

  // Validate arguments.
  if (filename.empty() ||
    (input_type != "mesh" && input_type != "point-cloud") ||
    (algorithm != "splat" && algorithm != "poisson" && algorithm != "advancing-front" && algorithm != "scale-space"))
  {
    std::cerr
      << "Usage: " << argv[0]
      << " --input <file> --type <mesh|point-cloud>"
      << " [--algorithm <splat|poisson|advancing-front|scale-space>]"
      << " [--d <value>]"
      << " [--init <default|feature_aware>]"
      << " [--feature-angle <degrees>]"
      << " [--output <file>]"
      << " [--compute-normals <true|false>]"
      << " [--compute-qualities <true|false>]"
      << " [--use-cgal-triangulation <true|false>]"
      << " [--perform-candidate-ordering <true|false>]"
      << std::endl;
    return EXIT_FAILURE;
  }

  Polyhedron output_mesh;
  double average_spacing = 0.0;
  std::vector<Point> points;

  if (algorithm == "poisson" || algorithm == "advancing-front" || algorithm == "scale-space")
  {
    if (input_type != "point-cloud") {
      std::cerr << "Error: algorithm " << algorithm << " requires a point cloud as input."
                << std::endl;
      return EXIT_FAILURE;
    }


    // Read point cloud.
    std::vector<Vector_3> normals;

    const std::string extension =
      std::filesystem::path(filename).extension().string();

    if (extension == ".off")
    {
      if (!read_off_file(filename, points, normals))
      {
        std::cerr << "Error: cannot read point cloud!"
                  << std::endl;
        return EXIT_FAILURE;
      }
    }
    else if (extension == ".xyz")
    {
      if (!read_xyz_file(filename, points, normals))
      {
        std::cerr << "Error: cannot read point cloud!"
                  << std::endl;
        return EXIT_FAILURE;
      }
    }
    else
    {
      std::cerr << "Unsupported point-cloud format: "
                << extension << std::endl;
      return EXIT_FAILURE;
    }

    // Normalize geometry.
    std::cout << "Centering and scaling point cloud..."
              << std::endl;

    center_and_scale_point_cloud(points);

    average_spacing =
      CGAL::compute_average_spacing<
        CGAL::Parallel_if_available_tag>(points, 2);

    if (compute_normals) {
      normals.clear();
    }

    // Compute normals if missing.
    compute_normals_if_missing(points, normals, 6);

    std::cout << "Average spacing: " << average_spacing << std::endl;

    if (algorithm == "poisson") {
      reconstruction_methods::poisson_reconstruction(points, normals, output_mesh, d);
    }
    else if (algorithm == "advancing-front") {
      reconstruction_methods::advancing_front_reconstruction(points, output_mesh);
    }
    else if (algorithm == "scale-space") {
      reconstruction_methods::scale_space_reconstruction(points, output_mesh);
    }
    else {
      std::cerr << "Error: unknown algorithm " << algorithm << std::endl;
      return EXIT_FAILURE;
    }

    // Perform isotropic remeshing
    reconstruction_methods::isotropic_remesh(output_mesh, d);
  }
  else
  {
    if (input_type == "point-cloud")
    {
      // Read point cloud.
      std::vector<Vector_3> normals;

      const std::string extension =
        std::filesystem::path(filename).extension().string();

      if (extension == ".off")
      {
        if (!read_off_file(filename, points, normals))
        {
          std::cerr << "Error: cannot read point cloud!"
                    << std::endl;
          return EXIT_FAILURE;
        }
      }
      else if (extension == ".xyz")
      {
        if (!read_xyz_file(filename, points, normals))
        {
          std::cerr << "Error: cannot read point cloud!"
                    << std::endl;
          return EXIT_FAILURE;
        }
      }
      else
      {
        std::cerr << "Unsupported point-cloud format: "
                  << extension << std::endl;
        return EXIT_FAILURE;
      }

      // Normalize geometry.
      std::cout << "Centering and scaling point cloud..."
                << std::endl;

      center_and_scale_point_cloud(points);

      average_spacing =
        CGAL::compute_average_spacing<
          CGAL::Parallel_if_available_tag>(points, 2);

      if (compute_normals) {
        normals.clear();
      }

      // Compute normals if missing.
      compute_normals_if_missing(points, normals, 6);

      std::cout << "Average spacing: " << average_spacing << std::endl;
      std::cout << "d: " << d << std::endl;

      // Construct point-cloud reconstruction.
      Reconstruction reconstruction(
        points,
        normals,
        d,
        output_mesh,
        init_method,
        FT(feature_angle_minimum),
        use_cgal_triangulation,
        perform_candidate_ordering,
        perform_splat_cutting
      );

      reconstruction.run();
    }
    else // input_type == "mesh"
    {
      // Read input mesh.
      Polyhedron input_mesh;

      if (!CGAL::IO::read_polygon_mesh(filename, input_mesh) ||
          input_mesh.is_empty() ||
          !CGAL::is_triangle_mesh(input_mesh))
      {
        std::cerr << "Error: cannot read a valid triangle mesh!"
                  << std::endl;
        return EXIT_FAILURE;
      }

      // Collect input mesh vertices.
      points.reserve(num_vertices(input_mesh));

      for (vertex_descriptor v : vertices(input_mesh))
        points.push_back(input_mesh.point(v));

      // Normalize geometry using the same normalization as
      // the point-cloud implementation.
      std::cout << "Centering and scaling input mesh..."
                << std::endl;

      center_and_scale_point_cloud(points);

      // Apply the same transformation to the input mesh.
      auto vertex_it = vertices(input_mesh).begin();

      for (std::size_t i = 0; i < points.size(); ++i, ++vertex_it)
        input_mesh.point(*vertex_it) = points[i];

      // Estimate spacing from the mesh vertices.
      average_spacing =
        CGAL::compute_average_spacing<
          CGAL::Parallel_if_available_tag>(points, 2);

      std::cout << "Average spacing: " << average_spacing << std::endl;
      std::cout << "d: " << d << std::endl;

      // Construct mesh-input reconstruction.
      Reconstruction reconstruction(
        input_mesh,
        d,
        output_mesh,
        init_method,
        FT(feature_angle_minimum),
        use_cgal_triangulation
      );

      reconstruction.run();
    }
  }

  // Write output.
  if (!CGAL::IO::write_polygon_mesh(output_filename, output_mesh))
  {
    std::cerr << "Error: could not write output mesh!"
              << std::endl;
    return EXIT_FAILURE;
  }

  std::string output_file_without_extension = output_filename.substr(0, output_filename.find_last_of('.'));
  std::string distances_file = output_file_without_extension + "_quality.json";

  if (compute_qualities) {
    compute_output_quality(points, output_mesh, distances_file);
  }

  std::cout << "Reconstructed mesh written to "
            << output_filename << std::endl;

  return EXIT_SUCCESS;
}
