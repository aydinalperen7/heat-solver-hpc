#include <iostream>
#include <vector>
#include "../src/create_matrices_2d.h"

// Define a type alias for matrices
using Matrix = std::vector<std::vector<double>>;

void assertEqual(const Matrix& actual, const Matrix& expected) {
    if (actual.size() != expected.size() || (actual.size() > 0 && actual[0].size() != expected[0].size())) {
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

void testcreatematrix_2d() {
    
    int grid_size = 2;
    int scheme_order = 2;

    // Assuming Laplacian2d returns a Matrix
    Matrix result = Laplacian2d(grid_size, grid_size);

    Matrix actual = {{1.0, 0.0, 0.0, 0.0},
                     {0.0, 1.0, 0.0, 0.0},
                     {0.0, 0.0, 1.0, 0.0},
                     {0.0, 0.0, 0.0, 1.0}};

    assertEqual(result, actual);
}

int main() {
    // Example matrices
    testcreatematrix_2d();

    return 0;
}

