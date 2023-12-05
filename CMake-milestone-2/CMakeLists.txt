cmake_minimum_required(VERSION 3.10)
# set the project name
project(heattransfer VERSION 1.0)
# add the executable
add_executable(final main.cpp create_matrices_1d.cpp create_matrices_2d.cpp iterative_methods.cpp create_matrices_1d.h create_matrices_2d.h iterative_methods.h)
