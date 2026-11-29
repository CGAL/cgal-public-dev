cmake -S examples/Splat_surface_reconstruction_3 \
      -B build/Splat_surface_reconstruction_3
cmake -S test/Splat_surface_reconstruction_3 \
      -B build_test/Splat_surface_reconstruction_3 \
      -DCGAL_DIR="$(pwd)/../Installation/lib/cmake/CGAL"
cmake -S examples/Splat_surface_reconstruction_3 \
      -B build_prof/Splat_surface_reconstruction_3 \
      -DCGAL_DIR="$(pwd)/../Installation/lib/cmake/CGAL" \
      -DCMAKE_BUILD_TYPE=RelWithDebInfo