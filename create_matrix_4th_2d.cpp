#include <iostream>
#include <vector>

// Function to create matrix A and vector B
void create_matrix(int n, double dx, double dy, const std::vector<std::vector<double>> &q, double T_b,
                   std::vector<std::vector<double>> &A, std::vector<double> &B) {
    // Initialize matrices A and B with zeros
    A = std::vector<std::vector<double>>(n * n, std::vector<double>(n * n, 0.0));
    B = std::vector<double>(n * n, 0.0);

    for (int x = 0; x < n * n; ++x) {
        // Calculate i and j from x
        int i = x / n;
        int j = x % n;

        // Put boundary conditions first
        if (i == 0 || i == n - 1 || j == 0 || j == n - 1) {
            A[x][x] = 1;
            B[x] = T_b;
        } else {
            // Put the inside nodes
            double a = (dy * dy) / (30 * (dx * dx + dy * dy));
            double b = (dx * dx) / (30 * (dx * dx + dy * dy));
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

            B[x] = (12 * dx * dx * dy * dy * q[i][j]) / (30 * (dx * dx + dy * dy));
        }
    }
}

int main() {
    // Example usage
    int n = 5;                   // Matrix size
    double dx = 0.1;             // Delta x
    double dy = 0.2;             // Delta y
    std::vector<std::vector<double>> q = {{1.0, 2.0, 3.0, 4.0, 5.0},
                                         {6.0, 7.0, 8.0, 9.0, 10.0},
                                         {11.0, 12.0, 13.0, 14.0, 15.0},
                                         {16.0, 17.0, 18.0, 19.0, 20.0},
                                         {21.0, 22.0, 23.0, 24.0, 25.0}}; // Example q matrix
    double T_b = 10.0;           // Boundary condition value

    // Declare matrices A and B
    std::vector<std::vector<double>> A;
    std::vector<double> B;

    // Call the function to create matrices A and B
    create_matrix(n, dx, dy, q, T_b, A, B);

    // Print matrices A and B (for debugging purposes)
    std::cout << "Matrix A:" << std::endl;
    for (const auto &row : A) {
        for (double val : row) {
            std::cout << val << " ";
        }
        std::cout << std::endl;
    }

    std::cout << "Vector B:" << std::endl;
    for (double val : B) {
        std::cout << val << " ";
    }
    std::cout << std::endl;

    return 0;
}
