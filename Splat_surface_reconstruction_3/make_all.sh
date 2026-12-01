cmake --build build_release_parallel/Splat_surface_reconstruction_3 \
      --parallel "$(nproc)"
cmake --build build_release_non_parallel/Splat_surface_reconstruction_3 \
      --parallel "$(nproc)"