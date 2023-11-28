#include <iostream>
#include <vector>

// Function to convert 1D index to 2D indices
std::pair<int, int> G2L_2D(int idxx, int nx, int ny) {
    int j = idxx / nx;
    int i = idxx - j * nx;
    return std::make_pair(i, j);
}

// Function to convert 2D indices to 1D index
int L2G_2D(int i, int j, int nx, int ny) {
    return j * nx + i;
}

// Function to reshape a 1D array into a 2D array
std::vector<std::vector<double>> shape_back_2d(const std::vector<double>& u, int nx, int ny) {
    std::vector<std::vector<double>> result(nx, std::vector<double>(ny, 0.0));

    for (int idx = 0; idx < nx * ny; ++idx) {
        auto [i, j] = G2L_2D(idx, nx, ny);
        result[i][j] = u[idx];
    }

    return result;
}

// Function to create the Laplacian matrix for a 2D grid
std::vector<std::vector<double>> Laplacian2d(int nx, int ny) {
    std::vector<std::vector<double>> A(nx * ny, std::vector<double>(nx * ny, 0.0));

    for (int idx = 0; idx < nx * ny; ++idx) {
        auto [i, j] = G2L_2D(idx, nx, ny);
        int loc0 = L2G_2D(i, j, nx, ny);
        int loc1 = L2G_2D(i + 1, j, nx, ny);
        int loc2 = L2G_2D(i - 1, j, nx, ny);
        int loc3 = L2G_2D(i, j + 1, nx, ny);
        int loc4 = L2G_2D(i, j - 1, nx, ny);

        if (i != 0 && i != nx - 1 && j != 0 && j != ny - 1) {
            A[idx][loc0] = -4;
            A[idx][loc1] = 1;
            A[idx][loc2] = 1;
            A[idx][loc3] = 1;
            A[idx][loc4] = 1;
        } else {
            A[idx][idx] = 1;
        }
    }

    return A;
}

// Function to build the right-hand side vector
std::vector<double> build_rhs(std::vector<double>& b, const std::vector<double>& x, const std::vector<double>& y,
                              double q, double k, double Tb, double h, int nx, int ny) {
    for (int idx = 0; idx < nx * ny; ++idx) {
        auto [i, j] = G2L_2D(idx, nx, ny);
        if (i != 0 && i != nx - 1 && j != 0 && j != ny - 1) {
            b[idx] = (-1 / k) * h * h;
        } else {
            b[idx] = Tb;
        }
    }

    return b;
}

// Function to perform Gauss-Seidel iteration
std::vector<double> gauss_seidel(const std::vector<std::vector<double>>& A, const std::vector<double>& b,
                                 const std::vector<double>& x0, double epsilon, int max_iterations) {
    int n = A.size();
    std::vector<double> x = x0;

    for (int i = 0; i < max_iterations; ++i) {
        std::vector<double> x_new(n, 0.0);
        for (int j = 0; j < n; ++j) {
            double s1 = 0.0;
            double s2 = 0.0;
            for (int k = 0; k < j; ++k) {
                s1 += A[j][k] * x_new[k];
            }
            for (int k = j + 1; k < n; ++k) {
                s2 += A[j][k] * x[k];
            }
            x_new[j] = (b[j] - s1 - s2) / A[j][j];
        }
        bool close_enough = true;
        for (int j = 0; j < n; ++j) {
            if (std::abs(x[j] - x_new[j]) > epsilon) {
                close_enough = false;
                break;
            }
        }
        if (close_enough) {
            return x_new;
        }
        x = x_new;
    }

    return x;
}

int main() {
    int nx = 5, ny = 5;
    auto A = Laplacian2d(nx, ny);

    // Example usage:
    // int nx = 5, ny = 5;  // Number of grid points in x and y directions
    double dx = 1.0, dy = 1.0;  // Grid spacing in x and y directions
    double h = dx;
    double k = 1.0;  // Thermal conductivity
    double Tb = 100.0;  // Boundary temperature
    double epsilon = 1e-6;  // Stopping criteria
    int max_iterations = 1000;  // Maximum number of iterations

    std::vector<double> x(nx);
    for (int i = 0; i < nx; ++i) {
        x[i] = i * dx;
    }
    std::vector<double> y(ny);
    for (int i = 0; i < ny; ++i) {
        y[i] = i * dy;
    }

    std::vector<double> q(1, 1.0);
    std::vector<double> b(nx * ny, 0.0);
    build_rhs(b, x, y, q[0], k, Tb, h, nx, ny);

    std::vector<double> x0(nx * ny, 0.0);
    double eps = 1e-5;
    int max_iter = 100;
    std::vector<double> Temp_Field = gauss_seidel(A, b, x0, eps, max_iter);

    // Print the resulting temperature field
    std::cout << "Temperature Field:\n";
    auto Temp_Field_2d = shape_back_2d(Temp_Field, nx, ny);
    for (int i = 0; i < nx; ++i) {
        for (int j = 0; j < ny; ++j) {
            std::cout << Temp_Field_2d[i][j] << " ";
        }
        std::cout << "\n";
    }

    return 0;
}

