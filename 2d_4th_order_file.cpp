#include <iostream>
#include <vector>
#include <cstdlib>  // for std::atoi, std::strtod

std::pair<std::vector<std::vector<double>>, std::vector<double>> create_matrix(int n, double grid_size, double T_b, const std::vector<double>& q) {
    std::vector<std::vector<double>> A(n * n, std::vector<double>(n * n, 0.0));
    std::vector<double> B(n * n, 0.0);

    for (int x = 0; x < n * n; ++x) {
        int i = x / n;
        int j = x % n;

        // Put boundary conditions first
        if (i == 0 || i == n - 1 || j == 0 || j == n - 1) {
            A[x][x] = 1;
            B[x] = T_b;
        } else {
            // Put the inside nodes
            double a = (grid_size * grid_size) / (30 * (grid_size * grid_size + grid_size * grid_size));
            double b = (grid_size * grid_size) / (30 * (grid_size * grid_size + grid_size * grid_size));
            A[x][x] = -1;

            if ((i + 2) * n + j <= n - 1)
                A[x][(i + 2) * n + j] = -a;

            A[x][(i + 1) * n + j] = 16 * a;
            A[x][(i - 1) * n + j] = 16 * a;

            if ((i - 2) * n + j >= 0)
                A[x][(i - 2) * n + j] = -a;

            if (i * n + j + 2 <= n - 1)
                A[x][i * n + j + 2] = -b;

            A[x][i * n + j + 1] = 16 * b;
            A[x][i * n + j - 1] = 16 * b;

            if (i * n + j - 2 >= 0)
                A[x][i * n + j - 2] = -b;

            B[x] = (12 * grid_size * grid_size * grid_size * grid_size * q[i * n + j]) / (30 * (grid_size * grid_size + grid_size * grid_size));
        }
    }

    return {A, B};
}

int main(int argc, char* argv[]) {
    // Check if the correct number of arguments is provided
    if (argc != 5) {
        std::cerr << "Usage: " << argv[0] << " <n> <grid_size> <T_b> <q_values>" << std::endl;
        return 1;  // Return an error code
    }

    // Parse command-line arguments
    int n = std::atoi(argv[1]);
    double grid_size = std::strtod(argv[2], nullptr);
    double T_b = std::strtod(argv[3], nullptr);

    // Parse q values
    std::vector<double> q_values;
    for (int i = 0; i < n * n; ++i) {
        q_values.push_back(std::strtod(argv[4 + i], nullptr));
    }

    // Call the function to create matrices A and B
    auto result = create_matrix(n, grid_size, T_b, q_values);

    // Print matrices A and B (for debugging purposes)
    std::cout << "Matrix A:" << std::endl;
    for (const auto &row : result.first) {
        for (double val : row) {
            std::cout << val << " ";
        }
        std::cout << std::endl;
    }

    std::cout << "Vector B:" << std::endl;
    for (double val : result.second) {
        std::cout << val << " ";
    }
    std::cout << std::endl;

    return 0;
}
