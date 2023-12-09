#include <iostream>
#include <cassert>
#include <cmath>  // Include your main program file here
#include "hdf5.h"
int main() {
    // Run the main program with the specified input
    // Modify the input parameters as needed
    system("../src/final.exe 6 1 1 1 2 2 JACOBI 1E-12 1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1");

    // Open the HDF5 file and check its values
    // Modify the file name as needed
    // This assumes your HDF5 write function is correct
    hid_t file = H5Fopen("../final.h5", H5F_ACC_RDONLY, H5P_DEFAULT);
    assert(file >= 0 && "Failed to open HDF5 file.");

    // Assume your dataset is named "numerical_field"
    hid_t dataset = H5Dopen2(file, "numerical_field", H5P_DEFAULT);
    assert(dataset >= 0 && "Failed to open dataset.");

    // Get dataspace and datatype
    hid_t dataspace = H5Dget_space(dataset);
    hid_t datatype = H5Dget_type(dataset);

    // Get the dimensions of the dataset
    hsize_t dims[2];
    H5Sget_simple_extent_dims(dataspace, dims, nullptr);

    // Read data into a buffer
    double* data = new double[dims[0] * dims[1]];
    H5Dread(dataset, datatype, H5S_ALL, H5S_ALL, H5P_DEFAULT, data);

    // Check if all values are in the range of 1 to 10
    for (hsize_t i = 0; i < dims[0] * dims[1]; ++i) {
        assert(data[i] >= 1.0 && data[i] <= 10.0 && "Value out of range.");
    }

    // Clean up
    delete[] data;
    H5Sclose(dataspace);
    H5Tclose(datatype);
    H5Dclose(dataset);
    H5Fclose(file);

    std::cout << "Test passed." << std::endl;

    return 0;
}

