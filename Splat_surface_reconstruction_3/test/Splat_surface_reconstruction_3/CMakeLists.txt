# Created by the script cgal_create_cmake_script
# This is the CMake script for compiling a CGAL application.

cmake_minimum_required(VERSION 3.12...3.31)
project( Splat_surface_reconstruction_3_Tests )

find_package(CGAL REQUIRED)

create_single_source_cgal_program( "test.cpp" )


# Use TBB for parallelism
if(CGAL_ACTIVATE_CONCURRENT_MESH_3)
  find_package(TBB REQUIRED)
  include(CGAL_TBB_support)
  if(TARGET CGAL::TBB_support)
    target_link_libraries(test_ PRIVATE CGAL::TBB_support)
  endif()#Find TBB
endif()
