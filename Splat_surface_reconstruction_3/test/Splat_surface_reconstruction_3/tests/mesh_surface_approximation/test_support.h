#pragma once
#include "../approximation_test_support.h"

inline Polyhedron make_single_triangle_mesh() {
  Polyhedron mesh;
  const auto a = mesh.add_vertex(Point_3(.2, .2, .5));
  const auto b = mesh.add_vertex(Point_3(.8, .2, .5));
  const auto c = mesh.add_vertex(Point_3(.2, .8, .5));
  TEST_ASSERT(mesh.add_face(a, b, c) != Polyhedron::null_face(), "Could not create triangle");
  return mesh;
}

inline Polyhedron make_feature_mesh() {
  Polyhedron mesh;
  const auto o = mesh.add_vertex(Point_3(0, 0, 0));
  const auto a = mesh.add_vertex(Point_3(1, 0, 0));
  const auto b = mesh.add_vertex(Point_3(0, 1, 0));
  const auto c = mesh.add_vertex(Point_3(0, 0, 1));
  TEST_ASSERT(mesh.add_face(o, b, a) != Polyhedron::null_face(), "Could not create face");
  TEST_ASSERT(mesh.add_face(o, a, c) != Polyhedron::null_face(), "Could not create face");
  TEST_ASSERT(mesh.add_face(o, c, b) != Polyhedron::null_face(), "Could not create face");
  return mesh;
}

struct Mesh_fixture {
  TestGrid grid;
  Polyhedron mesh;
  MeshTestAccess::TestApproximation approximation;

  explicit Mesh_fixture(Polyhedron input = make_single_triangle_mesh())
    : grid(1, -2, -2, -2, 2, 2, 2), mesh(std::move(input)), approximation(mesh, grid) {}
};
