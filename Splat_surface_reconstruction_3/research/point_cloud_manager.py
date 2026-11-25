import meshio
import pyvista as pv
import vtk
import numpy as np
import os

mesh_source_paths = [
    "../../../Data/data/meshes/",
    "../"
]

point_cloud_data_path = "../data/point_clouds/"


# outward facing functions
def get_point_cloud_path_absolute(mesh_name, sample_d):
    point_cloud_file_path = get_point_cloud_path(mesh_name, sample_d)

    print(f"Point cloud file path: {point_cloud_file_path}")

    if not point_cloud_exists(mesh_name, sample_d):
        # generate it
        print(f"Point cloud for mesh {mesh_name} with sample distance {sample_d} does not exist.")

        mesh_path = find_mesh_source_path(mesh_name)

        points, normals = poisson_sample_surface(pv.read(mesh_path), sample_d)

        write_samples_off(points, normals, point_cloud_file_path)
    else:
        print(f"Point cloud for mesh {mesh_name} with sample distance {sample_d} already exists.")

    return os.path.abspath(point_cloud_file_path)


def read_samples(mesh_name, sample_d):
    point_cloud_file_path = get_point_cloud_path(mesh_name, sample_d)
    
    with open(point_cloud_file_path, "r") as f:
        assert f.readline().strip() == "NOFF"

        n_points, n_faces, n_edges = map(int, f.readline().split())
        assert n_faces == 0

        data = np.loadtxt(f, max_rows=n_points)

    points = data[:, :3]
    normals = data[:, 3:6]

    return points, normals



def find_mesh_source_path(filename):
    print(f"we are in folder {os.getcwd()}")
    for folder in mesh_source_paths:
        path = os.path.join(folder, filename)
        if os.path.exists(path):
            return path

    for folder in mesh_source_paths:
        path = os.path.join(folder, filename)
        # print the absolute path we are checking
        print(f"Checked path: {os.path.abspath(path)}")
    
    raise FileNotFoundError(f"File {filename} not found in any mesh source path")





def get_point_cloud_path(mesh_name, sample_d):
    file_name = mesh_name.split(".")[0] + f"_point_cloud{sample_d}.off"
    return os.path.join(point_cloud_data_path, file_name)

def point_cloud_exists(mesh_name, sample_d):
    path = get_point_cloud_path(mesh_name, sample_d)
    return os.path.exists(path)

def poisson_sample_surface(mesh, d: float, seed=42):
    """
    Approximately Poisson-disk sample a triangle mesh surface.

    Samples lie on triangle faces, with minimum spacing approximately d.
    Returns sampled points and interpolated vertex normals.
    """
    if d <= 0:
        raise ValueError("d must be positive")

    mesh_min_x = np.min(np.asarray(mesh.points)[:, 0])
    mesh_min_y = np.min(np.asarray(mesh.points)[:, 1])
    mesh_min_z = np.min(np.asarray(mesh.points)[:, 2])

    mesh_max_x = np.max(np.asarray(mesh.points)[:, 0])
    mesh_max_y = np.max(np.asarray(mesh.points)[:, 1])
    mesh_max_z = np.max(np.asarray(mesh.points)[:, 2])

    max_diff = max(
        mesh_max_x - mesh_min_x,
        mesh_max_y - mesh_min_y,
        mesh_max_z - mesh_min_z
    )

    d = d * max_diff

    mesh = mesh.extract_surface().triangulate()
    mesh = mesh.compute_normals(
        point_normals=True,
        cell_normals=False,
        consistent_normals=True,
        auto_orient_normals=True,
    )

    vertices = np.asarray(mesh.points)
    print("Number of vertices:", len(vertices))
    vertex_normals = np.asarray(mesh.point_data["Normals"])

    # Extract triangle vertex indices.
    faces = np.asarray(mesh.faces).reshape(-1, 4)
    if not np.all(faces[:, 0] == 3):
        raise ValueError("Expected a triangulated mesh")
    triangles = faces[:, 1:]

    tri = vertices[triangles]
    cross = np.cross(tri[:, 1] - tri[:, 0],
                     tri[:, 2] - tri[:, 0])
    areas = 0.5 * np.linalg.norm(cross, axis=1)

    valid = areas > 1e-15
    triangles = triangles[valid]
    areas = areas[valid]

    if len(areas) == 0:
        raise ValueError("Mesh contains no non-degenerate triangles")

    # Triangle selection probabilities proportional to area.
    probabilities = areas / areas.sum()
    rng = np.random.default_rng(seed)

    # Spatial hash: cells have side length d / sqrt(3).
    # Neighboring cells within the minimum-distance radius are checked.
    cell_size = d / np.sqrt(3.0)
    neighbor_range = int(np.ceil(d / cell_size))
    grid = {}
    samples = []
    sample_normals = []

    def cell_key(p):
        return tuple(np.floor(p / cell_size).astype(int))

    def accept(p):
        key = cell_key(p)

        for dx in range(-neighbor_range, neighbor_range + 1):
            for dy in range(-neighbor_range, neighbor_range + 1):
                for dz in range(-neighbor_range, neighbor_range + 1):
                    bucket = grid.get(
                        (key[0] + dx, key[1] + dy, key[2] + dz), []
                    )
                    for idx in bucket:
                        if np.linalg.norm(samples[idx] - p) < d:
                            return False

        idx = len(samples)
        samples.append(p)
        grid.setdefault(key, []).append(idx)
        return True

    # Generate candidates uniformly over triangle areas.
    # Stop after a long run of rejected candidates.
    max_attempts = max(10000, len(vertices) * 10)
    failures = 0
    max_failures = max(5000, len(vertices) * 5)

    while failures < max_failures and len(samples) < max_attempts:
        ti = rng.choice(len(triangles), p=probabilities)
        ids = triangles[ti]
        a, b, c = vertices[ids]

        # Uniform random point in a triangle.
        u, v = rng.random(2)
        su = np.sqrt(u)
        bary = np.array([1 - su, su * (1 - v), su * v])
        p = bary @ np.array([a, b, c])

        if accept(p):
            # Interpolate the vertex normals using barycentric coordinates.
            n = bary @ vertex_normals[ids]

            sample_normals.append(
                cross[valid][ti] / np.linalg.norm(cross[valid][ti])
            )
            failures = 0
        else:
            failures += 1

    return np.asarray(samples), np.asarray(sample_normals)

def write_samples_off(points, normals, file_path):
    points = np.asarray(points)
    normals = np.asarray(normals)

    assert points.shape == normals.shape
    assert points.ndim == 2 and points.shape[1] == 3

    with open(file_path, "w") as f:
        f.write("NOFF\n")
        f.write(f"{len(points)} 0 0\n")

        for p, n in zip(points, normals):
            f.write(
                f"{p[0]:.17g} {p[1]:.17g} {p[2]:.17g} "
                f"{n[0]:.17g} {n[1]:.17g} {n[2]:.17g}\n"
            )
