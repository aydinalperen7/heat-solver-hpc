cmake_minimum_required(VERSION 3.10)
# set the project name
project(heattransfer VERSION 1.0)
# Enable code coverage
set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} --coverage")
# add the executable
add_executable(final.exe src/hdf-main.cpp src/create_matrices_1d.cpp src/create_matrices_2d.cpp src/iterative_methods.cpp src/create_matrices_1d.h src/create_matrices_2d.h src/iterative_methods.h)
# use HDF5 macro
#include(MyFindHDF5)
# define include directories
find_package(HDF5)
include_directories(${HDF5_INCLUDE_DIRS})


# enable GSl library linkage
target_link_libraries(final.exe ${HDF5_LIBRARIES} ${PETSC_LIBRARIES} HDF5::HDF5)
