
#ifndef CGAL_INTERNAL_SPLAT_SURFACE_RECONSTRUCTION_GEOMETRY_UTILS_H
#define CGAL_INTERNAL_SPLAT_SURFACE_RECONSTRUCTION_GEOMETRY_UTILS_H

#include <CGAL/number_utils.h>
#include <CGAL/squared_distance_3.h>
#include <CGAL/Kernel_traits.h>
#include <CGAL/Kernel/global_functions_3.h>
#include <CGAL/intersections.h>

#include <algorithm>
#include <cmath>
#include <type_traits>
#include <variant>
#include <vector>

namespace CGAL {
namespace internal {
namespace Splat_surface_reconstruction_3 {

/**
 * @brief Returns a unit vector in the direction of a vector.
 *
 * A zero-length input produces `CGAL::NULL_VECTOR`.
 *
 * @tparam Vector_3 A 3D vector type.
 * @tparam FT The vector's scalar type.
 * @param n The vector to normalize.
 *
 * @return The normalized vector, or `CGAL::NULL_VECTOR` if `n` is zero.
 */
template <typename Vector_3, typename FT>
Vector_3 normalize_vec(const Vector_3& n) {
  const double len2 = CGAL::to_double(n.squared_length());
  if (len2 <= 0.0) {
    return CGAL::NULL_VECTOR;
  }
  const Vector_3 normalized = n / std::sqrt(len2);
  CGAL_assertion(std::abs(normalized.squared_length() - FT(1.0)) < 1e-8);
  return normalized;
}



/**
 * @brief Tests whether two 2D segments have a disallowed intersection.
 *
 * Intersections consisting only of a shared endpoint are ignored. If the
 * segments overlap along a non-zero-length portion, the result is `true`
 * unless `allow_overlap` is set.
 *
 * @tparam Point_2 A 2D point type.
 * @tparam Kernel A CGAL kernel whose 2D segment type is compatible with
 * `Point_2`.
 *
 * @param a First endpoint of the first segment.
 * @param b Second endpoint of the first segment.
 * @param c First endpoint of the second segment.
 * @param d Second endpoint of the second segment.
 * @param allow_overlap If `true`, an overlapping-segment intersection is
 * ignored.
 *
 * @return `true` if the segments intersect at a point other than their
 * endpoints, or overlap while `allow_overlap` is `false`.
 */
template <typename Point_2, typename Kernel>
bool intersect_2d(const Point_2& a,
                  const Point_2& b,
                  const Point_2& c,
                  const Point_2& d,
                  bool allow_overlap = false) {
  const CGAL::Segment_2<Kernel> s1(a, b);
  const CGAL::Segment_2<Kernel> s2(c, d);

  auto inter = CGAL::intersection(s1, s2);
  if (!inter) {
    return false;
  }

  Point_2 ip;
  if (CGAL::assign(ip, *inter)) {
    // Allow touching at endpoints.
    return !(ip == a || ip == b || ip == c || ip == d);
  }

  // If the intersection is not a point, it is an overlapping segment.
  if (!allow_overlap) {
    return true;
  }
  return false;
};

/**
 * @brief Tests whether a point lies inside a finite right circular cylinder.
 *
 * The cylinder is centered at `c`, extends by `height` in both directions
 * along `n`, and has cross-sectional radius `radius`. `radius` and `height`
 * are expected to be non-negative, and `n` must be unit length for `height`
 * to represent the cylinder's half-length.
 *
 * @tparam Point_3 A 3D point type.
 * @tparam Vector_3 A compatible 3D vector type.
 * @tparam FT A scalar type compatible with the point and vector operations.
 *
 * @param p Point to test.
 * @param c Center of the cylinder.
 * @param n Unit vector along the cylinder axis.
 * @param radius Cylinder radius.
 * @param height Half the cylinder's length.
 *
 * @return `true` if `p` is within the cylinder's axial bounds and radius;
 * otherwise `false`.
 */
template <typename Point_3, typename Vector_3, typename FT>
bool point_in_cylinder(const Point_3& p, const Point_3& c, const Vector_3& n, FT radius, FT height) {
  Vector_3 pc = p - c;
  FT dist_along_normal = pc * n;
  if (dist_along_normal < -height || dist_along_normal > height) {
    return false;
  }
  Vector_3 proj = pc - dist_along_normal * n;
  return std::sqrt(proj.squared_length()) <= radius;
}

/**
 * @brief Computes the intersection circle of two equal-radius spheres.
 *
 * The spheres are centered at `parent_a` and `parent_b`, with both radii
 * equal to `radius`. No circle is reported when the centers coincide or when
 * the spheres do not intersect in a circle.
 *
 * @tparam Point_3 A 3D point type.
 * @tparam Vector_3 A compatible 3D vector type.
 * @tparam FT A scalar type compatible with the point and vector operations.
 *
 * @param parent_a Center of the first sphere.
 * @param parent_b Center of the second sphere.
 * @param radius Sphere radius.
 * @param circle_center Output location of the circle center.
 * @param circle_normal Output unit normal of the circle's plane, directed
 * from `parent_a` to `parent_b`.
 * @param circle_radius Output radius of the intersection circle.
 *
 * @return `true` if a valid intersection circle is found and the outputs are
 * assigned; otherwise `false`.
 */
template <typename Point_3, typename Vector_3, typename FT>
bool find_circle_between_points(
  const Point_3& parent_a,
  const Point_3& parent_b,
  const FT radius,
  Point_3& circle_center,
  Vector_3& circle_normal,
  FT& circle_radius) {

  const Vector_3 ab = parent_b - parent_a;
  const FT d2 = ab.squared_length();
  if (d2 <= FT(0)) {
    return false;
  }

  // Circle radius from the two-parent construction.
  const FT circle_r2 = radius * radius - d2 / FT(4);
  if (circle_r2 <= FT(0)) {
    return false;
  }

  circle_radius = CGAL::sqrt(circle_r2);

  // Circle center = midpoint of the two parents.
  circle_center = Point_3(
    (parent_a.x() + parent_b.x()) / FT(2),
    (parent_a.y() + parent_b.y()) / FT(2),
    (parent_a.z() + parent_b.z()) / FT(2)
  );

  // Normal of the circle plane: along the parent-parent direction.
  const double ab_len2 = CGAL::to_double(d2);
  if (ab_len2 <= 0.0) {
    return false;
  }
  circle_normal = ab * (1.0 / std::sqrt(ab_len2));

  return true;
}

/**
 * @brief Computes an orthonormal tangent frame for a normal.
 *
 * The returned vectors span the plane orthogonal to the input normal and are
 * normalized. The input normal must be non-zero.
 *
 * @tparam Point_3 Unused template parameter retained by this helper's
 * interface.
 * @tparam Vector_3 A 3D vector type.
 * @tparam FT Unused template parameter retained by this helper's interface.
 *
 * @param n Non-zero vector normal to the plane.
 *
 * @return A two-element vector containing perpendicular unit tangent
 * vectors.
 */
template <typename Point_3, typename Vector_3, typename FT>
std::vector<Vector_3> compute_local_tangent_frame(const Vector_3& n) {
  // Find a vector that is not parallel to n to construct the tangent frame.
  Vector_3 temp;
  if (std::abs(CGAL::to_double(n.x())) < 0.9)
  temp = Vector_3(1,0,0);
  else
  temp = Vector_3(0,1,0);

  Vector_3 u = CGAL::cross_product(n, temp);
  Vector_3 v = CGAL::cross_product(n, u);

  // Each vector should be orthogonal to the others.
  CGAL_assertion(u*v < 1e-8);
  CGAL_assertion(n*u < 1e-8);
  CGAL_assertion(n*v < 1e-8);

  // None should be the zero vector.
  CGAL_assertion(u.squared_length() > 0);
  CGAL_assertion(v.squared_length() > 0);
  CGAL_assertion(n.squared_length() > 0);

  // Normalize u and v to have unit length.
  const double len_u = std::sqrt(CGAL::to_double(u.squared_length()));
  const double len_v = std::sqrt(CGAL::to_double(v.squared_length()));
  if (len_u > 0) u = u / len_u;
  if (len_v > 0) v = v / len_v;

  return {u, v};
}


/**
 * @brief Computes the interior angle at the middle point of a 2D triangle.
 *
 * The angle is measured in radians. A zero-length incident edge produces
 * `0.0`.
 *
 * @tparam Point_2 A 2D point type with `x()` and `y()` coordinates.
 * @param a First endpoint of the angle.
 * @param b Vertex at which the angle is measured.
 * @param c Second endpoint of the angle.
 *
 * @return The angle between vectors `a - b` and `c - b`, in radians.
 */
template <typename Point_2>
double triangle_angle(const Point_2& a, const Point_2& b, const Point_2& c) {
  const double ux = CGAL::to_double(a.x() - b.x());
  const double uy = CGAL::to_double(a.y() - b.y());
  const double vx = CGAL::to_double(c.x() - b.x());
  const double vy = CGAL::to_double(c.y() - b.y());

  const double dot = ux * vx + uy * vy;
  const double nu = std::sqrt(ux * ux + uy * uy);
  const double nv = std::sqrt(vx * vx + vy * vy);
  if (nu <= 0.0 || nv <= 0.0)
    return 0.0;

  double cs = dot / (nu * nv);
  // cs = (std::max)(-1.0, (std::min)(1.0, cs));
  return std::acos(cs);
}

/**
 * @brief Determines the orientation of a triangle relative to a reference
 * normal.
 *
 * The sign of `cross(b - a, c - a) * n` determines the result. A positive
 * value yields `CGAL::LEFT_TURN`; zero or a negative value yields
 * `CGAL::RIGHT_TURN`.
 *
 * @tparam Point_3 A 3D point type.
 * @tparam Vector_3 A compatible 3D vector type.
 * @param a First triangle vertex.
 * @param b Second triangle vertex.
 * @param c Third triangle vertex.
 * @param n Reference normal.
 *
 * @return `CGAL::LEFT_TURN` or `CGAL::RIGHT_TURN` according to the signed
 * cross product.
 */
template <typename Point_3, typename Vector_3>
CGAL::Orientation orient3(const Point_3& a, const Point_3& b, const Point_3& c, const Vector_3& n) {
  const Vector_3 ab = b - a;
  const Vector_3 ac = c - a;
  const Vector_3 cross = CGAL::cross_product(ab, ac);
  return (cross * n > 0) ? CGAL::LEFT_TURN : CGAL::RIGHT_TURN;
}

/**
 * @brief Finds intersections of a circle with a splat disk.
 *
 * Intersects the circle in the plane defined by `circle_center` and
 * `circle_normal` with the plane defined by `splat_center` and `splat_normal`,
 * then retains intersection points whose distance from `splat_center` is at
 * most `splat_radius`. The result contains at most two points. A zero-length
 * splat normal, parallel circle and splat planes (including coincident
 * planes), or no qualifying intersection produces an empty result.
 *
 * @tparam Point_3 A 3D point type.
 * @tparam Vector_3 A compatible 3D vector type.
 * @tparam FT A scalar type compatible with the point and vector operations.
 *
 * @param circle_center Center of the circle.
 * @param circle_normal Normal of the circle's plane; it must be non-zero.
 * @param circle_radius Radius of the circle.
 * @param splat_center Center of the splat disk.
 * @param splat_normal Normal of the splat disk's plane.
 * @param splat_radius Radius of the splat disk.
 *
 * @return The distinct circle-plane intersection points lying within the
 * splat disk, possibly empty.
 */
template <typename Point_3, typename Vector_3, typename FT>
std::vector<Point_3> circle_intersects_splat(
  const Point_3& circle_center,
  const Vector_3& circle_normal,
  const FT circle_radius,
  const Point_3& splat_center,
  const Vector_3& splat_normal,
  const FT splat_radius)
{
  std::vector<Point_3> result;

  // Check whether the two overlap as spheres first (quick rejection)
  const FT distance_centers_sq = CGAL::squared_distance(circle_center, splat_center);
  FT max_distance_sq = circle_radius + splat_radius;
  max_distance_sq = max_distance_sq * max_distance_sq;
  if (distance_centers_sq > max_distance_sq)
    return result;

  // Build an orthonormal basis (u, v) for the circle plane.
  std::vector<Vector_3> frame = compute_local_tangent_frame<Point_3, Vector_3, FT>(circle_normal);
  const Vector_3& u = frame[0];
  const Vector_3& v = frame[1];

  // Normalize the splat normal.
  Vector_3 ns = splat_normal;
  const double ns_len2 = CGAL::to_double(ns.squared_length());
  if (ns_len2 <= 0.0)
    return result;

  ns = ns * (1.0 / std::sqrt(ns_len2));

  // Circle points:
  //   x(t) = circle_center + circle_radius * (cos(t) * u + sin(t) * v)
  //
  // Splat plane equation:
  //   dot(ns, x - splat_center) = 0
  //
  // This becomes:
  //   A cos(t) + B sin(t) = C
  const FT A = circle_radius * (u * ns);
  const FT B = circle_radius * (v * ns);
  const FT C = (splat_center - circle_center) * ns;

  const FT R2 = A * A + B * B;
  if (R2 <= FT(0))
    return result;

  const FT R = CGAL::sqrt(R2);

  if (std::abs(CGAL::to_double(C)) > CGAL::to_double(R))
    return result;

  const FT phi = std::atan2(CGAL::to_double(B), CGAL::to_double(A));
  const FT delta = std::acos(CGAL::to_double(C / R));

  const FT t1 = phi + delta;
  const FT t2 = phi - delta;

  const auto make_point = [&](FT t) -> Point_3
  {
    const FT ct = std::cos(CGAL::to_double(t));
    const FT st = std::sin(CGAL::to_double(t));

    return Point_3(
      circle_center.x() + circle_radius * (ct * u.x() + st * v.x()),
      circle_center.y() + circle_radius * (ct * u.y() + st * v.y()),
      circle_center.z() + circle_radius * (ct * u.z() + st * v.z()));
  };

  const FT splat_r2 = splat_radius * splat_radius;

  const Point_3 p1 = make_point(t1);
  const Point_3 p2 = make_point(t2);

  // Keep only points that lie inside the splat disk.
  if (CGAL::squared_distance(p1, splat_center) <= splat_r2)
    result.push_back(p1);

  // Avoid duplicate if the two solutions coincide numerically.
  if (CGAL::squared_distance(p2, splat_center) <= splat_r2 &&
      CGAL::squared_distance(p2, p1) > FT(1e-12))
    result.push_back(p2);

  return result;
}

/**
 * @brief Tests whether a triangle intersects an axis-aligned bounding box.
 *
 * @tparam Point_3 A 3D point type whose kernel provides triangle and
 * iso-cuboid intersection predicates.
 * @tparam Vector_3 Unused template parameter retained by this helper's
 * interface.
 * @tparam FT Unused template parameter retained by this helper's interface.
 *
 * @param t1 First triangle vertex.
 * @param t2 Second triangle vertex.
 * @param t3 Third triangle vertex.
 * @param aabb_min Minimum-coordinate corner of the box.
 * @param aabb_max Maximum-coordinate corner of the box.
 *
 * @return `true` if the triangle intersects the box; otherwise `false`.
 */
template <typename Point_3, typename Vector_3, typename FT>
bool triangle_intersects_aabb(
  const Point_3& t1,
  const Point_3& t2,
  const Point_3& t3,
  const Point_3& aabb_min,
  const Point_3& aabb_max)
{
  using Kernel = typename CGAL::Kernel_traits<Point_3>::Kernel;
  using Triangle_3 = typename Kernel::Triangle_3;
  using Iso_cuboid_3 = typename Kernel::Iso_cuboid_3;

  const Triangle_3 triangle(t1, t2, t3);
  const Iso_cuboid_3 box(aabb_min, aabb_max);

  return CGAL::do_intersect(triangle, box);
}

/**
 * @brief Tests whether the infinite line through two points intersects an
 * axis-aligned bounding box.
 *
 * This tests the full line, not just the segment between `l1` and `l2`.
 *
 * @tparam Point_3 A 3D point type whose kernel provides line and iso-cuboid
 * intersection predicates.
 * @tparam Vector_3 Unused template parameter retained by this helper's
 * interface.
 * @tparam FT Unused template parameter retained by this helper's interface.
 *
 * @param l1 First point defining the line.
 * @param l2 Second point defining the line; it must differ from `l1`.
 * @param aabb_min Minimum-coordinate corner of the box.
 * @param aabb_max Maximum-coordinate corner of the box.
 *
 * @return `true` if the infinite line intersects the box; otherwise `false`.
 */
template <typename Point_3, typename Vector_3, typename FT>
bool line_intersects_aabb(
  const Point_3& l1,
  const Point_3& l2,
  const Point_3& aabb_min,
  const Point_3& aabb_max)
{
  using Kernel = typename CGAL::Kernel_traits<Point_3>::Kernel;
  using Line_3 = typename Kernel::Line_3;
  using Iso_cuboid_3 = typename Kernel::Iso_cuboid_3;

  return CGAL::do_intersect(
    Line_3(l1, l2),
    Iso_cuboid_3(aabb_min, aabb_max));
}

/**
 * @brief Finds points where a triangle boundary intersects a circle
 * circumference.
 *
 * The circle is represented by its center, plane normal, and radius. The
 * result contains distinct points where the triangle boundary meets the
 * circle circumference. If the triangle is coplanar with the circle, only
 * intersections with its edges are considered; a circle contained entirely
 * inside the triangle therefore produces no points.
 *
 * @tparam Point_3 A 3D point type whose kernel provides plane, triangle, and
 * segment intersection operations.
 * @tparam Vector_3 A compatible 3D vector type.
 * @tparam FT A scalar type compatible with the point and vector operations.
 *
 * @param circle_center Center of the circle.
 * @param circle_normal Non-zero normal of the circle's plane.
 * @param circle_radius Circle radius.
 * @param t1 First triangle vertex.
 * @param t2 Second triangle vertex.
 * @param t3 Third triangle vertex.
 *
 * @return Distinct intersection points, possibly empty.
 */
template <typename Point_3, typename Vector_3, typename FT>
std::vector<Point_3> circle_intersects_triangle(
  const Point_3& circle_center,
  const Vector_3& circle_normal,
  const FT circle_radius,
  const Point_3& t1,
  const Point_3& t2,
  const Point_3& t3)
{
  using Kernel = typename CGAL::Kernel_traits<Point_3>::Kernel;

  using Segment_3 = typename Kernel::Segment_3;
  using Triangle_3 = typename Kernel::Triangle_3;
  using Plane_3 = typename Kernel::Plane_3;

  std::vector<Point_3> result;

  const Plane_3 circle_plane(circle_center, circle_normal);
  const Triangle_3 triangle(t1, t2, t3);

  const auto intersection = CGAL::intersection(circle_plane, triangle);

  if (!intersection)
    return result;

  const FT radius_squared = circle_radius * circle_radius;

  auto add_point = [&](const Point_3& p)
  {
    if (std::find(result.begin(), result.end(), p) == result.end())
      result.push_back(p);
  };

  // Check whether a point lies on the circle circumference.
  auto check_point = [&](const Point_3& p)
  {
    if ((p - circle_center).squared_length() == radius_squared)
      add_point(p);
  };

  // Intersect a segment with the circle circumference.
  auto check_segment = [&](const Segment_3& segment)
  {
    const Point_3& a = segment.source();
    const Vector_3 direction = segment.target() - a;
    const Vector_3 offset = a - circle_center;

    const FT A = direction.squared_length();
    const FT B = FT(2) * (offset * direction);
    const FT C = offset.squared_length() - radius_squared;

    const FT discriminant = B * B - FT(4) * A * C;

    if (discriminant < FT(0))
      return;

    const FT sqrt_discriminant = CGAL::sqrt(discriminant);
    const FT denominator = FT(2) * A;

    const FT t1 = (-B - sqrt_discriminant) / denominator;
    const FT t2 = (-B + sqrt_discriminant) / denominator;

    if (t1 >= FT(0) && t1 <= FT(1))
      add_point(a + direction * t1);

    if (t2 >= FT(0) && t2 <= FT(1))
      add_point(a + direction * t2);
  };

  std::visit([&](const auto& geometry)
  {
    using T = std::decay_t<decltype(geometry)>;

    if constexpr (std::is_same_v<T, Point_3>)
    {
      check_point(geometry);
    }
    else if constexpr (std::is_same_v<T, Segment_3>)
    {
      check_segment(geometry);
    }
    else if constexpr (std::is_same_v<T, Triangle_3>)
    {
      check_segment(Segment_3(geometry.vertex(0), geometry.vertex(1)));
      check_segment(Segment_3(geometry.vertex(1), geometry.vertex(2)));
      check_segment(Segment_3(geometry.vertex(2), geometry.vertex(0)));
    }
  }, *intersection);

  return result;
}


/**
 * @brief Finds where a segment intersects a sphere.
 *
 * Despite the parameter names, the two line points define a finite segment:
 * only intersections with segment parameter in the closed interval `[0, 1]`
 * are returned. A degenerate segment produces an empty result. The sphere
 * radius is expected to be non-negative.
 *
 * @tparam Point_3 A 3D point type.
 * @tparam Vector_3 A compatible 3D vector type.
 * @tparam FT A scalar type compatible with the point and vector operations.
 *
 * @param line_point_1 First endpoint of the segment.
 * @param line_point_2 Second endpoint of the segment.
 * @param sphere_center Center of the sphere.
 * @param sphere_radius Sphere radius.
 *
 * @return Zero, one, or two segment-sphere intersection points.
 */
template <typename Point_3, typename Vector_3, typename FT>
std::vector<Point_3> line_intersects_sphere(
  const Point_3& line_point_1,
  const Point_3& line_point_2,
  const Point_3& sphere_center,
  FT sphere_radius)
{
  std::vector<Point_3> intersections;

  const Vector_3 direction = line_point_2 - line_point_1;
  const Vector_3 offset = line_point_1 - sphere_center;

  const FT a = direction.squared_length();

  // Degenerate segment.
  if (a == FT(0))
    return intersections;

  const FT b = FT(2) * (offset * direction);
  const FT c = offset.squared_length() - sphere_radius * sphere_radius;

  const FT discriminant = b * b - FT(4) * a * c;

  if (discriminant < FT(0))
    return intersections;

  const FT sqrt_discriminant = CGAL::sqrt(discriminant);
  const FT denominator = FT(2) * a;

  const FT t1 = (-b - sqrt_discriminant) / denominator;
  const FT t2 = (-b + sqrt_discriminant) / denominator;

  // Keep intersections lying on the segment.
  if (t1 >= FT(0) && t1 <= FT(1))
    intersections.push_back(line_point_1 + t1 * direction);

  // Avoid adding the same point twice for tangential intersections.
  if (t2 >= FT(0) && t2 <= FT(1) && t2 != t1)
    intersections.push_back(line_point_1 + t2 * direction);

  return intersections;
}


/**
 * @brief Finds the common intersection point of three splat-supporting planes.
 *
 * The planes are defined by each point and its corresponding normal. The
 * function rejects zero normals, pairs of normals whose approximate angle is
 * below `minimum_angle`, non-unique or absent plane intersections, and points
 * outside any of the three disks centered at `p1`, `p2`, and `p3` with radii
 * `r1`, `r2`, and `r3`. `intersection_point` is assigned only on success.
 *
 * @tparam Point_3 A 3D point type.
 * @tparam Vector_3 A compatible 3D vector type.
 * @tparam FT A scalar type compatible with the point and vector operations.
 * @tparam Kernel A CGAL kernel providing 3D planes and their intersection.
 *
 * @param p1 Point on the first plane and center of its disk.
 * @param n1 Normal of the first plane.
 * @param r1 Radius of the first disk.
 * @param p2 Point on the second plane and center of its disk.
 * @param n2 Normal of the second plane.
 * @param r2 Radius of the second disk.
 * @param p3 Point on the third plane and center of its disk.
 * @param n3 Normal of the third plane.
 * @param r3 Radius of the third disk.
 * @param minimum_angle Minimum accepted approximate angle between each pair
 * of normals.
 * @param intersection_point Output location for the common point, assigned
 * only if the function returns `true`.
 *
 * @return `true` if the three planes have a unique common point inside all
 * three disks; otherwise `false`.
 */
template <typename Point_3, typename Vector_3, typename FT, typename Kernel>
bool triple_plane_intersection(
  const Point_3& p1, const Vector_3& n1, const FT& r1,
  const Point_3& p2, const Vector_3& n2, const FT& r2,
  const Point_3& p3, const Vector_3& n3, const FT& r3,
  FT minimum_angle,
  Point_3& intersection_point)
{
  // Reject invalid normals.
  if (n1 == CGAL::NULL_VECTOR ||
      n2 == CGAL::NULL_VECTOR ||
      n3 == CGAL::NULL_VECTOR)
  {
    return false;
  }

  // Reject intersections where the angle between any pair of normals is too small.
  if (std::abs(CGAL::approximate_angle(n1, n2)) < minimum_angle ||
      std::abs(CGAL::approximate_angle(n1, n3)) < minimum_angle ||
      std::abs(CGAL::approximate_angle(n2, n3)) < minimum_angle)
  {
    return false;
  }

  // Construct the three supporting planes.
  const typename Kernel::Plane_3 plane1(p1, n1);
  const typename Kernel::Plane_3 plane2(p2, n2);
  const typename Kernel::Plane_3 plane3(p3, n3);

  // Calculate their common intersection.
  const auto result = CGAL::intersection(plane1, plane2, plane3);

  if (!result) {
    return false;
  }

  // We only accept a unique intersection point.
  const Point_3* point = std::get_if<Point_3>(&*result);

  if (point == nullptr) {
    return false;
  }

  // Check whether the intersection lies inside all three splat disks.
  if (CGAL::squared_distance(*point, p1) > r1 * r1 ||
      CGAL::squared_distance(*point, p2) > r2 * r2 ||
      CGAL::squared_distance(*point, p3) > r3 * r3)
  {
    return false;
  }

  intersection_point = *point;
  return true;
}


/**
 * @brief Checks if two triangles intersect in 3D space.
 * 
 * @tparam Point_3 The type of the 3D point.
 * @tparam Triangle_3 The type of the 3D triangle.
 * @tparam Segment_3 The type of the 3D segment.
 * @param a The first vertex of the first triangle.
 * @param b The second vertex of the first triangle.
 * @param c The third vertex of the first triangle.
 * @param d The first vertex of the second triangle.
 * @param e The second vertex of the second triangle.
 * @param f The third vertex of the second triangle.
 * @return true if the triangles intersect, false otherwise.
 */
template <typename Point_3, typename Triangle_3, typename Segment_3>
bool do_triangles_intersect(
  const Point_3& a, const Point_3& b, const Point_3& c,
  const Point_3& d, const Point_3& e, const Point_3& f)
{
  const Triangle_3 t1(a, b, c);
  const Triangle_3 t2(d, e, f);

  auto intersection = CGAL::intersection(t1, t2);

  if (!intersection)
    return false;

  // Determine the shared vertices.
  std::vector<Point_3> shared_vertices;

  const std::array<Point_3, 3> t1_points = { a, b, c };
  const std::array<Point_3, 3> t2_points = { d, e, f };

  for (const Point_3& p : t1_points)
    for (const Point_3& q : t2_points)
      if (p == q)
        shared_vertices.push_back(p);

  // No shared vertices: any intersection is invalid.
  if (shared_vertices.empty())
    return true;

  // A single shared vertex is allowed, but only if
  // the intersection is exactly that point.
  if (shared_vertices.size() == 1)
  {
    const Point_3* intersection_point = std::get_if<Point_3>(&*intersection);
    return !(intersection_point != nullptr && *intersection_point == shared_vertices[0]);
  }

  // Two shared vertices: the intersection must be exactly
  // the edge connecting those vertices.
  if (shared_vertices.size() == 2)
  {
    const Segment_3 shared_edge(shared_vertices[0], shared_vertices[1]);

    const Segment_3* intersection_segment =
      std::get_if<Segment_3>(&*intersection);

    return !(intersection_segment &&
          (*intersection_segment == shared_edge ||
            *intersection_segment == shared_edge.opposite()));
  }

  // Three shared vertices means the triangles are identical.
  return true;
}

/**
 * @brief Checks if two triangles conflict with each other based on shared vertices and coplanarity.
 * 
 * @tparam K The kernel type.
 * @param a The first vertex of the first triangle.
 * @param b The second vertex of the first triangle.
 * @param c The third vertex of the first triangle.
 * @param d The first vertex of the second triangle.
 * @param e The second vertex of the second triangle.
 * @param f The third vertex of the second triangle.
 * @return true if the triangles conflict, false otherwise.
 */
template <class K>
bool triangles_conflict(const typename K::Point_3& a, const typename K::Point_3& b, const typename K::Point_3& c,
                        const typename K::Point_3& d, const typename K::Point_3& e, const typename K::Point_3& f)
{
  using P = typename K::Point_3;
  using T = typename K::Triangle_3;
  using S = typename K::Segment_3;

  const std::array<P,3> A{a,b,c}, B{d,e,f};
  const T t1(a,b,c), t2(d,e,f);

  // shared vertex indices
  std::vector<std::pair<int,int>> sh;
  for (int i=0;i<3;++i) for (int j=0;j<3;++j) if (A[i]==B[j]) sh.push_back({i,j});

  if (sh.empty()) return CGAL::do_intersect(t1,t2);
  if (sh.size()==3) return true;

  if (sh.size()==1) {
    // Triangles touch only at the shared vertex iff neither opposite edge hits the other triangle.
    auto [i,j] = sh[0];
    const S opp1(A[(i+1)%3], A[(i+2)%3]);
    const S opp2(B[(j+1)%3], B[(j+2)%3]);
    return CGAL::do_intersect(opp1, t2) || CGAL::do_intersect(opp2, t1);
  }

  // two shared vertices: shared edge (v,w), opposite vertices x (in t1) and y (in t2)
  int i0=sh[0].first, i1=sh[1].first, j0=sh[0].second, j1=sh[1].second;
  const P& v=A[i0]; const P& w=A[i1];
  const P& x=A[3-i0-i1]; const P& y=B[3-j0-j1];
  if (!CGAL::coplanar(v,w,x,y)) return false;               // non-coplanar: they meet only along the edge
  return CGAL::coplanar_orientation(v,w,x,y) == CGAL::POSITIVE; // same side => overlapping fold-over
}

/**
 * @brief Checks if two 3D points are approximately equal within a given tolerance.
 * 
 * @param p1 The first 3D point.
 * @param p2 The second 3D point.
 * @param epsilon The tolerance for comparison.
 * @return true if the points are approximately equal, false otherwise.
 */
template <typename Point>
bool approximately_equal(const Point& p1, const Point& p2, const double epsilon = 1e-6) {
  return CGAL::squared_distance(p1, p2) < epsilon * epsilon;
}

/**
 * @brief Checks if two vectors are approximately equal within a given tolerance.
 * 
 * @param v1 The first vector.
 * @param v2 The second vector.
 * @param epsilon The tolerance for comparison.
 * @return true if the vectors are approximately equal, false otherwise.
 */
template <typename Vector>
bool approximately_equal_vector(const Vector& v1, const Vector& v2, const double epsilon = 1e-6) {
  return (v1 - v2).squared_length() <= epsilon * epsilon;
}


/**
 * @brief Projects a 3D point onto a 2D plane defined by an origin and two basis vectors.
 * 
 * @param p The 3D point to project.
 * @param origin The origin of the projection plane.
 * @param u The first basis vector of the projection plane.
 * @param v The second basis vector of the projection plane.
 * @return The projected 2D point.
 */
template <typename Point_3, typename Vector_3, typename Point_2>
Point_2 project(const Point_3& p, const Point_3& origin, const Vector_3& u, const Vector_3& v) {
  return Point_2(CGAL::to_double((p - origin) * u),
                  CGAL::to_double((p - origin) * v));
}

/**
 * @brief Checks if the halfedges around a vertex are ordered correctly in a clockwise manner when projected onto a plane orthogonal to the vertex normal.
 * 
 * @tparam vertex_descriptor The type of the vertex descriptor.
 * @tparam halfedge_descriptor The type of the halfedge descriptor.
 * @tparam Point_3 The type of the 3D point.
 * @tparam Vector_3 The type of the 3D vector.
 * @tparam FT The type of the floating-point number.
 * @tparam Point_2 The type of the 2D point.
 * @tparam TriangleMesh The type of the triangle mesh.
 * @param v The vertex to check.
 * @param mesh_ The triangle mesh containing the vertex.
 * @param vertex_normal The normal vector at the vertex.
 * @return true if the halfedges are ordered correctly, false otherwise.
 */
template <typename vertex_descriptor, typename halfedge_descriptor, typename Point_3, typename Vector_3, typename FT, typename Point_2, typename TriangleMesh>
bool are_vertex_connections_ordered_correctly(vertex_descriptor v, const TriangleMesh& mesh_, const Vector_3& vertex_normal) {
  // first find all halfedges around the vertex
  std::vector<halfedge_descriptor> halfedges_around_v;
  for (halfedge_descriptor h : halfedges_around_target(v, mesh_)) {
    halfedges_around_v.push_back(h);
  }
  
  // When projected onto a plane orthogonal to the vertex normal, 
  const Point_3 projection_origin = mesh_.point(v);
  auto local_frame = CGAL::internal::Splat_surface_reconstruction_3::compute_local_tangent_frame<Point_3, Vector_3, FT>(vertex_normal);
  const Vector_3 frame_u = local_frame[0];
  const Vector_3 frame_v = local_frame[1];

  // we can order the halfedges clockwise around the vertex.
  std::vector<std::pair<FT, halfedge_descriptor>> halfedges_with_angles;

  for (const halfedge_descriptor h : halfedges_around_v) {
    const auto other_v = source(h, mesh_); // other vertex
    const auto h_target = target(h, mesh_);
    CGAL_assertion(h_target == v);

    const Point_2 projected_edge = 
      CGAL::internal::Splat_surface_reconstruction_3::project<Point_3, Vector_3, Point_2>
      (mesh_.point(other_v), projection_origin, frame_u, frame_v);

    const FT angle = std::atan2(projected_edge.y(), projected_edge.x());
    halfedges_with_angles.emplace_back(angle, h);
  }

  // Sort the halfedges by their angles (clockwise around the vertex, so larger angles come first)
  std::sort(halfedges_with_angles.begin(), halfedges_with_angles.end(),
            [](const std::pair<FT, halfedge_descriptor>& a, const std::pair<FT, halfedge_descriptor>& b) {
              return a.first > b.first;
            });

  // Check if the halfedges are ordered correctly
  for (size_t i = 0; i < halfedges_with_angles.size(); ++i) {
    const halfedge_descriptor h_curr = halfedges_with_angles[i].second;
    // Next halfedge in clockwise order around the vertex (but the opposite since it should go out of the vertex)
    const halfedge_descriptor h_next = opposite(halfedges_with_angles[(i + 1) % halfedges_with_angles.size()].second, mesh_);
    if (next(h_curr, mesh_) != h_next) {
      return false;
    }
  }

  return true;
}


template <typename Vector_3>
double compute_min_dot_product(const std::vector<Vector_3>& vectors, const Vector_3& reference) {
  double min_dot = std::numeric_limits<double>::infinity();

  if (reference == CGAL::NULL_VECTOR) {
    return min_dot;
  }

  for (Vector_3 vec : vectors) {
    const double dot = CGAL::to_double(vec * reference);

    min_dot = (std::min)(min_dot, dot);
  }

  return min_dot;
}

template <typename FT, typename Vector_2, typename Vector_3>
Vector_3 angles_to_vector(const Vector_2& angles) {
  const FT theta = angles.x();
  const FT phi = angles.y();
  const double x = std::sin(phi) * std::cos(theta);
  const double y = std::sin(phi) * std::sin(theta);
  const double z = std::cos(phi);
  return Vector_3(x, y, z);
}

template <typename FT, typename Vector_2, typename Vector_3>
Vector_2 vector_to_angles(const Vector_3& vec) {
  const FT theta = std::atan2(vec.y(), vec.x());
  const FT phi = std::acos(vec.z() / std::sqrt(vec.x() * vec.x() + vec.y() * vec.y() + vec.z() * vec.z()));
  return Vector_2(theta, phi);
}


#include <CGAL/number_utils.h>

#include <vector>
#include <limits>
#include <cmath>
#include <algorithm>

struct DVec3 {
  double x, y, z;

  DVec3 operator+(const DVec3& b) const {
    return {x + b.x, y + b.y, z + b.z};
  }

  DVec3 operator-(const DVec3& b) const {
    return {x - b.x, y - b.y, z - b.z};
  }

  DVec3 operator*(double s) const {
    return {x * s, y * s, z * s};
  }

  double dot(const DVec3& b) const {
    return x*b.x + y*b.y + z*b.z;
  }

  double squared_length() const {
    return dot(*this);
  }

  double length() const {
    return std::sqrt(squared_length());
  }

  DVec3 normalized() const {
    return *this * (1.0 / length());
  }
};

DVec3 cross(const DVec3& a, const DVec3& b) {
  return {
    a.y*b.z - a.z*b.y,
    a.z*b.x - a.x*b.z,
    a.x*b.y - a.y*b.x
  };
}

template <typename Vector_3>
Vector_3 find_most_aligned_normal(
    const std::vector<Vector_3>& vectors)
{
  if (vectors.empty())
    return CGAL::NULL_VECTOR;

  const int n = static_cast<int>(vectors.size());

  std::vector<DVec3> v;
  v.reserve(n);

  for (const auto& vec : vectors) {
    v.push_back({
      CGAL::to_double(vec.x()),
      CGAL::to_double(vec.y()),
      CGAL::to_double(vec.z())
    });
  }

  double best_score = -std::numeric_limits<double>::infinity();
  DVec3 best_normal{0, 0, 0};

  constexpr double EPS = 1e-12;

  // Evaluate a candidate normal and its opposite.
  auto evaluate = [&](const DVec3& candidate) {
    const double len = candidate.length();

    if (len < EPS)
      return;

    const DVec3 normal = candidate * (1.0 / len);

    double score = std::numeric_limits<double>::infinity();

    for (const auto& vec : v)
      score = (std::min)(score, vec.dot(normal));

    if (score > best_score) {
      best_score = score;
      best_normal = normal;
    }
  };

  auto evaluate_both = [&](const DVec3& candidate) {
    evaluate(candidate);
    evaluate(candidate * -1.0);
  };

  // --------------------------------------------------
  // 1. One active vector.
  // --------------------------------------------------

  for (const auto& a : v)
    evaluate_both(a);

  // --------------------------------------------------
  // 2. Two active vectors.
  // --------------------------------------------------

  for (int i = 0; i < n; ++i) {
    for (int j = i + 1; j < n; ++j) {
      const DVec3& a = v[i];
      const DVec3& b = v[j];

      const DVec3 d = a - b;
      const DVec3 c = cross(a, b);

      // Direction in span(a,b), perpendicular to (a-b).
      const DVec3 candidate = cross(d, c);

      evaluate_both(candidate);

      // Special case: antiparallel vectors.
      // Every normal perpendicular to a has equal dot
      // products with a and b (both zero).
      if (c.length() < EPS && a.dot(b) < 0.0) {
        // Choose an axis least aligned with a.
        DVec3 axis;

        const double ax = std::abs(a.x);
        const double ay = std::abs(a.y);
        const double az = std::abs(a.z);

        if (ax <= ay && ax <= az)
          axis = {1, 0, 0};
        else if (ay <= az)
          axis = {0, 1, 0};
        else
          axis = {0, 0, 1};

        evaluate_both(cross(a, axis));
      }
    }
  }

  // --------------------------------------------------
  // 3. Three active vectors.
  // --------------------------------------------------

  for (int i = 0; i < n; ++i) {
    for (int j = i + 1; j < n; ++j) {
      for (int k = j + 1; k < n; ++k) {
        const DVec3& a = v[i];
        const DVec3& b = v[j];
        const DVec3& c = v[k];

        // Perpendicular to both differences.
        const DVec3 candidate =
          cross(b - a, c - a);

        evaluate_both(candidate);
      }
    }
  }

  if (best_score == -std::numeric_limits<double>::infinity())
    return CGAL::NULL_VECTOR;

  return Vector_3(
    best_normal.x,
    best_normal.y,
    best_normal.z
  );
}


template <typename Vector_3>
double soft_min_gradient(
    const std::vector<Vector_3>& vectors,
    const Vector_3& normal,
    double tau,
    Vector_3& gradient)
{
  std::vector<double> weights;
  weights.reserve(vectors.size());

  // Calculate dot products.
  double min_dot = std::numeric_limits<double>::infinity();

  for (const auto& v : vectors)
    min_dot = (std::min)(min_dot, CGAL::to_double(v * normal));

  // Numerically stable softmax weights.
  double weight_sum = 0.0;

  for (const auto& v : vectors) {
    double dot = CGAL::to_double(v * normal);

    double w = std::exp(-(dot - min_dot) / tau);

    weights.push_back(w);
    weight_sum += w;
  }

  // Weighted average of input vectors.
  gradient = CGAL::NULL_VECTOR;

  for (std::size_t i = 0; i < vectors.size(); ++i)
    gradient = gradient + vectors[i] * (weights[i] / weight_sum);

  // Project onto tangent plane of the sphere.
  gradient = gradient - normal * (gradient * normal);

  return min_dot - tau * std::log(weight_sum / vectors.size());
}


template <typename FT, typename Vector_2, typename Vector_3>
Vector_3 find_most_aligned_normal(
  const std::vector<Vector_3>& vectors,
  const std::vector<Vector_3>& sphere_samples)
{
  if (vectors.empty()) {
    return CGAL::NULL_VECTOR;
  }
  if (vectors.size() == 1) {
    return vectors.front();
  }

  // Vector_3 normal = normalize_vec<Vector_3, FT>(vectors.front());

  // double tau = 0.1;
  // double learning_rate = 0.1;

  // for (int iter = 0; iter < 200; ++iter) {
  //   Vector_3 gradient;

  //   double score = soft_min_gradient<Vector_3>(
  //     vectors, normal, tau, gradient);

  //   //std::cout << "Iteration " << iter << ", score: " << score << ", normal: (" << normal.x() << ", " << normal.y() << ", " << normal.z() << "), gradient: (" << gradient.x() << ", " << gradient.y() << ", " << gradient.z() << "), learning rate: " << learning_rate << std::endl;

  //   Vector_3 candidate = normalize_vec<Vector_3, FT>(
  //     normal + gradient * learning_rate);

  //   normal = candidate;
  //   tau *= 0.99;
  //   learning_rate *= 0.99;
  // }

  // return normal;

  // return find_most_aligned_normal<Vector_3>(vectors);

  // auto compute_gradient = [&](const Vector_2& candidate, const FT theta_delta, const FT phi_delta) {
  //   const FT theta = candidate.x();
  //   const FT phi = candidate.y();
  //   const Vector_3 vec = angles_to_vector<FT, Vector_2, Vector_3>(candidate);
  //   const double score = compute_min_dot_product<Vector_3>(vectors, vec);
  //   const double score_theta_plus = compute_min_dot_product<Vector_3>(vectors, angles_to_vector<FT, Vector_2, Vector_3>(Vector_2(theta + theta_delta, phi)));
  //   const double score_phi_plus = compute_min_dot_product<Vector_3>(vectors, angles_to_vector<FT, Vector_2, Vector_3>(Vector_2(theta, phi + phi_delta)));
  //   return Vector_2((score_theta_plus - score) / theta_delta, (score_phi_plus - score) / phi_delta);
  // };

  // constexpr FT theta_delta = 1e-5;
  // constexpr FT phi_delta = 1e-5;

  // Vector_2 candidate_angles = vector_to_angles<FT, Vector_2, Vector_3>(vectors.front());

  // constexpr FT gradient_epsilon = 1e-12;

  // //FT learning_rate = 2.0;

  // // Perform a simple gradient ascent to refine the candidate angles.
  // for (int iter = 0; iter < 100; ++iter) {
  //   Vector_2 gradient = compute_gradient(candidate_angles, theta_delta, phi_delta) * learning_rate;
  //   std::cout << "Iteration " << iter << ", angles: " << candidate_angles << ", gradient: (" << gradient.x() << ", " << gradient.y() << "), learning rate: " << learning_rate << std::endl;

  //   if (std::abs(gradient.x()) < gradient_epsilon && std::abs(gradient.y()) < gradient_epsilon) {
  //     std::cout << "Gradient below threshold, stopping at iteration " << iter << std::endl;
  //     break;
  //   }

  //   candidate_angles = candidate_angles + gradient;

  //   if (iter > 10)
  //     learning_rate *= 0.9;
  // }
  
  // // Convert the refined candidate angles to a vector.
  // Vector_3 best_normal = angles_to_vector<FT, Vector_2, Vector_3>(candidate_angles);
  // best_normal = normalize_vec<Vector_3, FT>(best_normal);

  // return best_normal;
  
  // Add the mean normal vector as a candidate direction.
  Vector_3 candidate = CGAL::NULL_VECTOR;
  for (Vector_3 vec : vectors) {
    candidate = candidate + vec;
  }
  if (candidate != CGAL::NULL_VECTOR) {
    candidate = candidate / static_cast<double>(vectors.size());
    candidate = normalize_vec<Vector_3, FT>(candidate);
  }

  // Find the sampled direction with the largest minimum dot product.
  double best_score = -std::numeric_limits<double>::infinity();
  Vector_3 best_normal = CGAL::NULL_VECTOR;

  for (const Vector_3& candidate : sphere_samples) {
    double min_dot = compute_min_dot_product<Vector_3>(vectors, candidate);

    if (min_dot > best_score) {
      best_score = min_dot;
      best_normal = candidate;
    }
  }

  // Check the additional candidate
  double min_dot = compute_min_dot_product<Vector_3>(vectors, candidate);

  if (min_dot > best_score) {
    best_score = min_dot;
    best_normal = candidate;
  }

  return best_normal;
}

} // namespace Splat_surface_reconstruction_3
} // namespace internal
} // namespace CGAL

#endif // CGAL_INTERNAL_SPLAT_SURFACE_RECONSTRUCTION_GEOMETRY_UTILS_H
