from __future__ import annotations

import meshio
import pyvista as pv
import vtk
import numpy as np
import os
from pathlib import Path
import subprocess
import tempfile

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

def poisson_sample_surface(
    mesh,
    d: float,
    seed: (
        int | np.integer | list[int] | tuple[int, ...] | np.ndarray
        | np.random.SeedSequence | np.random.BitGenerator | np.random.Generator
        | np.random.RandomState | None
    ) = 42,
):
    """
    Approximately Poisson-disk sample a triangle mesh surface.

    d is relative to the largest extent of the original mesh. Returns points
    and their oriented face normals as NumPy arrays. Build pcm_cpp first as
    described in pcm_cpp/README.md. A given seed is reproducible, but does not
    produce the same samples as the former NumPy implementation.
    """
    if not np.isfinite(d) or d <= 0:
        raise ValueError("d must be positive and finite")

    cpp_seed = int(np.random.default_rng(seed).integers(0, 2**64, dtype=np.uint64))

    original_points = np.asarray(mesh.points)
    if len(original_points) == 0 or not np.all(np.isfinite(original_points)):
        raise ValueError("Mesh must contain finite points")
    max_diff = float(np.max(np.ptp(original_points, axis=0)))
    if not np.isfinite(max_diff) or max_diff <= 0:
        raise ValueError("Mesh must have a positive, finite extent")

    executable = Path(__file__).resolve().parent / "pcm_cpp" / "build" / "pcm"
    if not executable.is_file():
        raise FileNotFoundError(
            f"Point-cloud sampler not found at {executable}. "
            "Build it using the instructions in research/pcm_cpp/README.md."
        )

    mesh = mesh.extract_surface().triangulate()
    mesh = mesh.compute_normals(
        point_normals=True,
        cell_normals=False,
        consistent_normals=True,
        auto_orient_normals=True,
    )

    vertices = np.asarray(mesh.points)
    print("Number of vertices:", len(vertices))
    faces = np.asarray(mesh.faces).reshape(-1, 4)
    if not np.all(faces[:, 0] == 3):
        raise ValueError("Expected a triangulated mesh")
    triangles = faces[:, 1:]

    with tempfile.TemporaryDirectory(prefix="pcm-") as directory:
        input_path = Path(directory) / "mesh.txt"
        output_path = Path(directory) / "samples.off"
        with input_path.open("w", encoding="ascii") as input_file:
            input_file.write(f"{len(vertices)} {len(triangles)} {max_diff:.17g}\n")
            np.savetxt(input_file, vertices, fmt="%.17g")
            np.savetxt(input_file, triangles, fmt="%d")

        result = subprocess.run(
            [str(executable), str(input_path), str(output_path), str(d), str(cpp_seed)],
            capture_output=True,
            text=True,
            check=False,
        )
        if result.returncode:
            raise RuntimeError(
                f"Point-cloud sampling failed (exit {result.returncode}): "
                f"{result.stderr.strip()}"
            )

        with output_path.open("r", encoding="ascii") as output_file:
            if output_file.readline().strip() != "NOFF":
                raise ValueError("Point-cloud sampler returned an invalid NOFF file")
            counts = output_file.readline().split()
            if len(counts) != 3 or counts[1:] != ["0", "0"]:
                raise ValueError("Point-cloud sampler returned invalid NOFF counts")
            count = int(counts[0])
            samples = np.loadtxt(output_file, ndmin=2)
        if samples.shape != (count, 6):
            raise ValueError("Point-cloud sampler returned an invalid number of samples")
        return samples[:, :3], samples[:, 3:]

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
