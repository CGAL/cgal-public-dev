import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
from unittest import mock

import numpy as np
import pyvista as pv

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import point_cloud_manager as pcm


class PoissonSampleSurfaceTests(unittest.TestCase):
    def test_spacing_normals_and_seed(self):
        mesh = pv.Plane(i_size=2, j_size=1, i_resolution=1, j_resolution=1)
        points, normals = pcm.poisson_sample_surface(mesh, 0.1, seed=42)
        repeated_points, repeated_normals = pcm.poisson_sample_surface(mesh, 0.1, seed=42)
        other_points, _ = pcm.poisson_sample_surface(mesh, 0.1, seed=43)

        self.assertGreater(len(points), 1)
        np.testing.assert_array_equal(points, repeated_points)
        np.testing.assert_array_equal(normals, repeated_normals)
        self.assertFalse(np.array_equal(points, other_points))
        self.assertEqual(points.shape, normals.shape)
        np.testing.assert_allclose(points[:, 2], 0, atol=1e-12)
        np.testing.assert_allclose(np.linalg.norm(normals, axis=1), 1, atol=1e-12)
        np.testing.assert_allclose(normals[:, :2], 0, atol=1e-12)
        self.assertTrue(np.all(normals[:, 2] == normals[0, 2]))
        distances = np.linalg.norm(points[:, None] - points[None, :], axis=2)
        np.fill_diagonal(distances, np.inf)
        self.assertGreaterEqual(distances.min(), 0.2 - 1e-12)

    def test_original_extent_and_current_directory(self):
        vertices = np.array([
            [0, 0, 0], [1, 0, 0], [0, 1, 0], [10, 0, 0]
        ], dtype=float)
        mesh = pv.PolyData(vertices, np.array([3, 0, 1, 2]))
        old_directory = os.getcwd()
        try:
            with tempfile.TemporaryDirectory() as directory:
                os.chdir(directory)
                points, _ = pcm.poisson_sample_surface(mesh, 0.05)
        finally:
            os.chdir(old_directory)
        self.assertGreater(len(points), 1)
        distances = np.linalg.norm(points[:, None] - points[None, :], axis=2)
        np.fill_diagonal(distances, np.inf)
        self.assertGreaterEqual(distances.min(), 0.5 - 1e-12)

    def test_candidate_distribution_is_area_weighted(self):
        vertices = np.array([
            [0, 0, 0], [1, 0, 0], [0, 1, 0],
            [3, 0, 0], [5, 0, 0], [3, 2, 0],
        ], dtype=float)
        mesh = pv.PolyData(vertices, np.array([3, 0, 1, 2, 3, 3, 4, 5]))
        points, _ = pcm.poisson_sample_surface(mesh, 1e-5)
        self.assertEqual(len(points), 10000)
        self.assertGreater(np.mean(points[:, 0] > 2), 0.78)
        self.assertLess(np.mean(points[:, 0] > 2), 0.82)

    def test_invalid_inputs(self):
        mesh = pv.Plane()
        for spacing in (0, -1, float("nan"), float("inf")):
            with self.subTest(spacing=spacing), self.assertRaises(ValueError):
                pcm.poisson_sample_surface(mesh, spacing)
        with self.assertRaises(ValueError):
            pcm.poisson_sample_surface(mesh, 0.1, -1)

    def test_numpy_seed_inputs(self):
        mesh = pv.Plane(i_resolution=1, j_resolution=1)
        points, _ = pcm.poisson_sample_surface(mesh, 0.2, 2**100)
        repeated_points, _ = pcm.poisson_sample_surface(mesh, 0.2, 2**100)
        np.testing.assert_array_equal(points, repeated_points)
        points, _ = pcm.poisson_sample_surface(mesh, 0.2, None)
        self.assertGreater(len(points), 0)

    def test_mesh_file_and_noff_round_trip(self):
        with tempfile.TemporaryDirectory() as directory:
            mesh_path = Path(directory) / "mesh.obj"
            pv.Sphere().save(mesh_path)
            points, normals = pcm.poisson_sample_surface(pv.read(mesh_path), 0.1)
            self.assertGreater(len(points), 1)
            path = Path(directory) / "samples.off"
            pcm.write_samples_off(points, normals, path)
            with path.open() as file:
                self.assertEqual(file.readline().strip(), "NOFF")
                self.assertEqual(file.readline().split(), [str(len(points)), "0", "0"])
                samples = np.loadtxt(file, ndmin=2)
        np.testing.assert_array_equal(samples[:, :3], points)
        np.testing.assert_array_equal(samples[:, 3:], normals)

    def test_cli_reports_degenerate_mesh(self):
        executable = Path(pcm.__file__).resolve().parent / "pcm_cpp" / "build" / "pcm"
        with tempfile.TemporaryDirectory() as directory:
            input_path = Path(directory) / "mesh.txt"
            input_path.write_text("3 1 1\n0 0 0\n1 0 0\n2 0 0\n0 1 2\n")
            result = subprocess.run(
                [str(executable), str(input_path), str(Path(directory) / "out.off"), "0.1", "42"],
                capture_output=True, text=True, check=False,
            )
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("no non-degenerate triangles", result.stderr)

    def test_python_reports_sampler_failure(self):
        result = subprocess.CompletedProcess(args=[], returncode=1, stderr="sampler error")
        with mock.patch.object(pcm.subprocess, "run", return_value=result):
            with self.assertRaisesRegex(RuntimeError, "sampler error"):
                pcm.poisson_sample_surface(pv.Plane(), 0.1)


if __name__ == "__main__":
    unittest.main()
