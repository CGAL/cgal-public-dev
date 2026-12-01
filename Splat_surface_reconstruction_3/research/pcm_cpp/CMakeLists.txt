cmake_minimum_required(VERSION 3.12)
project(point_cloud_manager LANGUAGES CXX)

add_executable(pcm pcm.cpp)
target_compile_features(pcm PRIVATE cxx_std_17)
