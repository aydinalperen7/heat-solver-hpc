#include <iostream>
#include <vector>
#include "../src/create_matrices_1d.h"

// Define a type alias for matrices
using Matrix = std::vector<std::vector<double>>;

void assertEqual(const Matrix& actual, const Matrix& expected) {
    if (actual.size() != expected.size() || 
        (actual.size() > 0 && actual[0].size() != expected[0].size())) {
        std::cout << "FAIL: Matrices have different dimensions." << std::endl;
        return;
    }

    for (size_t i = 0; i < actual.size(); ++i) {
        for (size_t j = 0; j < actual[0].size(); ++j) {
            if (actual[i][j] != expected[i][j]) {
                std::cout << "FAIL: Matrices are not equal." << std::endl;
                return;
            }
        }
    }

    std::cout << "PASS: Matrices are equal." << std::endl;
}

void testcreatematrix_1d(){
    
    int grid_size = 2;
    int scheme_order = 2;

    // Call the function to be tested
    double** result_raw = create_A_matrix_1D(grid_size, scheme_order);

    // Convert the raw array to the Matrix type
    Matrix result(grid_size, std::vector<double>(grid_size, 0.0));
    for (int i = 0; i < grid_size; ++i) {
        for (int j = 0; j < grid_size; ++j) {
            result[i][j] = result_raw[i][j];
        }
    }

    // Declare the expected matrix
    Matrix actual = {{1.0, 0.0}, {0.0, 1.0}};

    // Assert the result against the expected matrix
    assertEqual(result, actual);
}


int main() {
    // Example matrices
    testcreatematrix_1d();

    return 0;
}

