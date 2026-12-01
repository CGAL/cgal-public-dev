# Point-cloud sampler

Build the sampler once before calling `poisson_sample_surface`:

```sh
cmake -S research/pcm_cpp -B research/pcm_cpp/build -DCMAKE_BUILD_TYPE=Release
cmake --build research/pcm_cpp/build
```

Run these commands from the `Splat_surface_reconstruction_3` directory. Python
locates the executable relative to `point_cloud_manager.py`, independently of
the current working directory. Rebuild after changing `pcm.cpp`.

The function keeps PyVista's surface extraction, triangulation, and orientation.
The C++ program selects candidates by triangle area, enforces minimum spacing,
and returns oriented face normals. The spacing parameter is relative to the
largest extent of the original input mesh. The Python function accepts the same
seed inputs as `numpy.random.default_rng`, and derives a 64-bit seed for C++.
Results are reproducible for a given seed and build, but differ from the former
NumPy random-number sequence.

The executable may also be run directly:

```sh
research/pcm_cpp/build/pcm input.txt output.off relative_spacing seed
```

The input is whitespace-separated: a header containing the number of vertices,
number of triangles, and largest extent of the original mesh; one `x y z` row
per surface vertex; and one row of three zero-based vertex indices per
triangle. Triangle orientation determines the output normals. Output is NOFF
with point coordinates and face normals, and no faces. The command-line seed
must be a non-negative 64-bit integer.
