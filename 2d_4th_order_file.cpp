#include <iostream>
#include <vector>
#include <cstdlib>  // for std::atoi, std::strtod

std::pair<std::vector<std::vector<double>>, std::vector<double>> create_matrix(int n, double grid_size, double T_b, double q_value) {
    std::vector<std::vector<double>> A(n * n, std::vector<double>(n * n, 0.0));
    std::vector<double> B(n * n, 0.0);
    double dx = grid_size / n;

    // Calculate the q matrix as a constant matrix with the size of n*n and with q_value as their values
    std::vector<std::vector<double>> q(n, std::vector<double>(n, q_value));

    for (int x = 0; x < n * n; ++x) {
        int i = x / n;
        int j = x % n;

        // Put boundary conditions first
        if (i == 0 || i == n - 1 || j == 0 || j == n - 1) {
            A[x][x] = 1;
            B[x] = T_b;
        } else {
            // Put the inside nodes
            double a = (dx * dx) / (30 * (dx * dx + dx * dx));
            double b = (dx * dx) / (30 * (dx * dx + dx * dx));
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

            B[x] = (12 * dx * dx * dx * dx * q[i][j]) / (30 * (dx * dx + dx * dx));
        }
    }

    return {A, B};
}

int main(int argc, char* argv[]) {
    // Check if the correct number of arguments is provided
    if (argc != 5) {
        std::cerr << "Usage: " << argv[0] << " <n> <grid_size> <T_b> <q_value>" << std::endl;
        return 1;  // Return an error code
    }

    // Parse command-line arguments
    int n = std::atoi(argv[1]);
    double grid_size = std::strtod(argv[2], nullptr);
    double T_b = std::strtod(argv[3], nullptr);
    double q_value = std::strtod(argv[4], nullptr);

    // Call the function to create matrices A and B
    auto result = create_matrix(n, grid_size, T_b, q_value);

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
