project(tests)
set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} --coverage")

add_executable(test_create_matrices_1d test_create_matrices_1d.cpp ../src/create_matrices_1d.cpp)
# target_link_libraries(test_iterative_solver PRIVATE your_project_library)

add_executable(test_create_matrices_2d test_create_matrices_2d.cpp ../src/create_matrices_2d.cpp)
# target_link_libraries(test_write_to_hdf5_1d PRIVATE your_project_library)
add_executable(test_2d test_2d.cpp)
 

find_package(HDF5)
include_directories(${HDF5_INCLUDE_DIRS})
# Enable code coverage

# enable GSl library linkage
target_link_libraries(test_2d ${HDF5_LIBRARIES} ${PETSC_LIBRARIES} HDF5::HDF5)
#add_executable(test_write_to_hdf5_2d test_write_to_hdf5_2d.cpp)
#target_link_libraries(test_write_to_hdf5_2d PRIVATE your_project_library)

# Add more test executables as needed

enable_testing()
add_test(NAME 1d_matrix COMMAND test_create_matrices_1d)
add_test(NAME 2d_matrix COMMAND test_create_matrices_2d)
add_test(NAME 2d_output COMMAND test_2d)


# Add more tests as needed

