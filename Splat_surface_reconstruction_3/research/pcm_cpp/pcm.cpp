#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <random>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <vector>

namespace {

using Point = std::array<double, 3>;
using Cell = std::array<std::int64_t, 3>;

struct Triangle
{
  std::array<std::size_t, 3> vertices;
  Point normal;
};

struct Cell_hash
{
  std::size_t operator()(const Cell& cell) const
  {
    std::size_t hash = 0;
    for (const auto coordinate : cell)
      hash ^= std::hash<std::int64_t>{}(coordinate) + 0x9e3779b9U + (hash << 6) + (hash >> 2);
    return hash;
  }
};

double parse_spacing(const char* argument)
{
  std::size_t parsed = 0;
  const std::string text(argument);
  const double value = std::stod(text, &parsed);
  if (parsed != text.size() || !std::isfinite(value) || value <= 0)
    throw std::invalid_argument("relative spacing must be positive and finite");
  return value;
}

std::uint64_t parse_seed(const char* argument)
{
  const std::string text(argument);
  if (text.empty() || !std::all_of(text.begin(), text.end(),
                                    [](char c) { return c >= '0' && c <= '9'; }))
    throw std::invalid_argument("seed must be a non-negative 64-bit integer");
  std::size_t parsed = 0;
  const auto value = std::stoull(text, &parsed);
  if (parsed != text.size() || value > (std::numeric_limits<std::uint64_t>::max)())
    throw std::invalid_argument("seed must be a non-negative 64-bit integer");
  return static_cast<std::uint64_t>(value);
}

Point subtract(const Point& a, const Point& b)
{
  return {a[0] - b[0], a[1] - b[1], a[2] - b[2]};
}

double length(const Point& point)
{
  return std::hypot(point[0], point[1], point[2]);
}

void sample(const char* input_name, const char* output_name, double relative_spacing,
            std::uint64_t seed)
{
  std::ifstream input(input_name);
  if (!input)
    throw std::runtime_error("cannot open input mesh");

  std::size_t vertex_count, triangle_count;
  double extent;
  if (!(input >> vertex_count >> triangle_count >> extent) ||
      vertex_count == 0 || !std::isfinite(extent) || extent <= 0)
    throw std::runtime_error("invalid input mesh header");

  std::vector<Point> vertices(vertex_count);
  Point origin = {(std::numeric_limits<double>::max)(),
                  (std::numeric_limits<double>::max)(),
                  (std::numeric_limits<double>::max)()};
  for (Point& vertex : vertices)
  {
    if (!(input >> vertex[0] >> vertex[1] >> vertex[2]))
      throw std::runtime_error("invalid input vertex");
    for (std::size_t i = 0; i < 3; ++i)
    {
      if (!std::isfinite(vertex[i]))
        throw std::runtime_error("input vertices must be finite");
      origin[i] = (std::min)(origin[i], vertex[i]);
    }
  }

  std::vector<Triangle> triangles;
  std::vector<double> areas;
  double total_area = 0;
  triangles.reserve(triangle_count);
  areas.reserve(triangle_count);
  for (std::size_t i = 0; i < triangle_count; ++i)
  {
    Triangle triangle;
    if (!(input >> triangle.vertices[0] >> triangle.vertices[1] >> triangle.vertices[2]))
      throw std::runtime_error("invalid input triangle");
    for (const auto index : triangle.vertices)
      if (index >= vertices.size())
        throw std::runtime_error("triangle vertex index out of range");

    const Point a = subtract(vertices[triangle.vertices[1]], vertices[triangle.vertices[0]]);
    const Point b = subtract(vertices[triangle.vertices[2]], vertices[triangle.vertices[0]]);
    triangle.normal = {a[1] * b[2] - a[2] * b[1],
                       a[2] * b[0] - a[0] * b[2],
                       a[0] * b[1] - a[1] * b[0]};
    const double normal_length = length(triangle.normal);
    if (!std::isfinite(normal_length))
      throw std::runtime_error("triangle area is not finite");
    const double area = normal_length * 0.5;
    if (area <= 1e-15)
      continue;
    for (double& component : triangle.normal)
      component /= normal_length;
    triangles.push_back(triangle);
    areas.push_back(area);
    total_area += area;
  }
  if (triangles.empty())
    throw std::runtime_error("Mesh contains no non-degenerate triangles");
  if (!std::isfinite(total_area))
    throw std::runtime_error("total triangle area is not finite");

  const double spacing = relative_spacing * extent;
  const double cell_size = spacing / std::sqrt(3.0);
  if (!std::isfinite(spacing) || !std::isfinite(cell_size) || cell_size <= 0)
    throw std::runtime_error("scaled spacing must be positive and finite");
  if (vertex_count > (std::numeric_limits<std::size_t>::max)() / 10)
    throw std::runtime_error("too many vertices");

  const std::size_t max_samples = (std::max)(std::size_t(1000000), vertex_count * 10);
  const std::size_t max_failures = (std::max)(std::size_t(5000), vertex_count * 10);
  std::mt19937_64 random(seed);
  std::discrete_distribution<std::size_t> select_triangle(areas.begin(), areas.end());
  std::uniform_real_distribution<double> uniform(0.0, 1.0);
  std::unordered_map<Cell, std::vector<std::size_t>, Cell_hash> grid;
  std::vector<Point> samples;
  std::vector<Point> normals;

  std::size_t failures = 0;
  while (failures < max_failures && samples.size() < max_samples)
  {
    const Triangle& triangle = triangles[select_triangle(random)];
    const double u = std::sqrt(uniform(random));
    const double v = uniform(random);
    const std::array<double, 3> weights = {1 - u, u * (1 - v), u * v};
    Point point = {0, 0, 0};
    for (std::size_t i = 0; i < 3; ++i)
      for (std::size_t j = 0; j < 3; ++j)
        point[j] += weights[i] * vertices[triangle.vertices[i]][j];

    Cell cell;
    for (std::size_t i = 0; i < 3; ++i)
    {
      const double coordinate = std::floor((point[i] - origin[i]) / cell_size);
      // Leave space for neighboring cell offsets and avoid out-of-range conversion.
      if (!std::isfinite(coordinate) ||
          coordinate <= static_cast<double>((std::numeric_limits<std::int64_t>::min)()) + 2048 ||
          coordinate >= static_cast<double>((std::numeric_limits<std::int64_t>::max)()) - 2048)
        throw std::runtime_error("spacing is too small for the mesh extent");
      cell[i] = static_cast<std::int64_t>(coordinate);
    }

    bool accepted = true;
    for (int x = -2; x <= 2 && accepted; ++x)
      for (int y = -2; y <= 2 && accepted; ++y)
        for (int z = -2; z <= 2 && accepted; ++z)
        {
          const auto bucket = grid.find({cell[0] + x, cell[1] + y, cell[2] + z});
          if (bucket == grid.end())
            continue;
          for (const std::size_t index : bucket->second)
            if (length(subtract(samples[index], point)) < spacing)
            {
              accepted = false;
              break;
            }
        }

    if (accepted)
    {
      grid[cell].push_back(samples.size());
      samples.push_back(point);
      normals.push_back(triangle.normal);
      failures = 0;
    }
    else
      ++failures;
  }

  std::ofstream output(output_name);
  if (!output)
    throw std::runtime_error("cannot open output file");
  output << std::setprecision(17) << "NOFF\n" << samples.size() << " 0 0\n";
  for (std::size_t i = 0; i < samples.size(); ++i)
    output << samples[i][0] << ' ' << samples[i][1] << ' ' << samples[i][2] << ' '
           << normals[i][0] << ' ' << normals[i][1] << ' ' << normals[i][2] << '\n';
  if (!output)
    throw std::runtime_error("failed to write output file");
  output.close();
  if (!output)
    throw std::runtime_error("failed to close output file");
}

} // namespace

int main(int argc, char* argv[])
{
  if (argc != 5)
  {
    std::cerr << "Usage: " << argv[0]
              << " input.txt output.off relative_spacing seed\n";
    return 1;
  }
  try
  {
    sample(argv[1], argv[2], parse_spacing(argv[3]), parse_seed(argv[4]));
  }
  catch (const std::exception& error)
  {
    std::cerr << "Point-cloud sampling error: " << error.what() << '\n';
    return 1;
  }
  return 0;
}