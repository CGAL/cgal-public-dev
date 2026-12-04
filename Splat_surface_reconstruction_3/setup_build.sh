cmake -S examples/Splat_surface_reconstruction_3 \
      -B build/Splat_surface_reconstruction_3
cmake -S test/Splat_surface_reconstruction_3 \
      -B build_test/Splat_surface_reconstruction_3 \
      -DCGAL_DIR="$(pwd)/../Installation/lib/cmake/CGAL" \
      -DCGAL_ACTIVATE_CONCURRENT_MESH_3=ON \
      -DTBB_ROOT=/tmp/cgal-tbb-local/prefix/usr \
      -DCMAKE_PREFIX_PATH=/tmp/cgal-tbb-local/prefix/usr

cmake -S examples/Splat_surface_reconstruction_3 \
      -B build_prof/Splat_surface_reconstruction_3 \
      -DCGAL_DIR="$(pwd)/../Installation/lib/cmake/CGAL" \
      -DCMAKE_BUILD_TYPE=RelWithDebInfo
cmake -S examples/Splat_surface_reconstruction_3 \
      -B build_release_parallel/Splat_surface_reconstruction_3 \
      -DCMAKE_BUILD_TYPE=Release \
      -DCMAKE_CXX_FLAGS_RELEASE="-O3 -DNDEBUG -fno-omit-frame-pointer" \
      -DCGAL_ACTIVATE_CONCURRENT_MESH_3=ON \
      -DCGAL_DIR="$(pwd)/../Installation/lib/cmake/CGAL" \
      -DTBB_ROOT=/tmp/cgal-tbb-local/prefix/usr \
      -DCMAKE_PREFIX_PATH=/tmp/cgal-tbb-local/prefix/usr
cmake -S examples/Splat_surface_reconstruction_3 \
      -B build_release_non_parallel/Splat_surface_reconstruction_3 \
      -DCMAKE_BUILD_TYPE=Release \
      -DCMAKE_CXX_FLAGS_RELEASE="-O3 -DNDEBUG -fno-omit-frame-pointer" \
      -DCGAL_ACTIVATE_CONCURRENT_MESH_3=OFF \
      -DCGAL_DIR="$(pwd)/../Installation/lib/cmake/CGAL" \
      -DTBB_ROOT=/tmp/cgal-tbb-local/prefix/usr \
      -DCMAKE_PREFIX_PATH=/tmp/cgal-tbb-local/prefix/usr