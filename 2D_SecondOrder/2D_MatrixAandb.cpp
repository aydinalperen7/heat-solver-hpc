#include <iostream>
#include <vector>

typedef std::pair<int, int> IntPair;

IntPair G2L_2D(int idxx, int nx, int ny) {
    int j = idxx / nx;
    int i = idxx - j * nx;
    return std::make_pair(i, j);
}

int L2G_2D(int i, int j, int nx, int ny) {
    return j * nx + i;
}

std::vector<std::vector<double>> shape_back_2d(const std::vector<double>& u, int nx, int ny) {
    std::vector<std::vector<double>> result(nx, std::vector<double>(ny, 0.0));

    for (int idx = 0; idx < nx * ny; ++idx) {
        IntPair indices = G2L_2D(idx, nx, ny);
        int i = indices.first;
        int j = indices.second;
        result[i][j] = u[idx];
    }

    return result;
}

std::vector<std::vector<double>> Laplacian2d(int nx, int ny) {
    std::vector<std::vector<double>> A(nx * ny, std::vector<double>(nx * ny, 0.0));

    for (int idx = 0; idx < nx * ny; ++idx) {
        IntPair indices = G2L_2D(idx, nx, ny);
        int i = indices.first;
        int j = indices.second;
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

std::vector<double> build_rhs(int nx, int ny, double k, double T_b, double h, double q) {
    std::vector<double> b(nx * ny, 0.0);

    for (int idx = 0; idx < nx * ny; ++idx) {
        IntPair indices = G2L_2D(idx, nx, ny);
        int i = indices.first;
        int j = indices.second;
        if (i != 0 && i != nx - 1 && j != 0 && j != ny - 1) {
            b[idx] = (-q / k) * h * h;
        } else {
            b[idx] = T_b * h * h;
        }
    }

    return b;
}

int main() {
    int nx = 3;
    int ny = 3;
    std::vector<std::vector<double>> A = Laplacian2d(nx, ny);
    std::vector<double> b = build_rhs(nx, ny, 1.0, 100.0, 0.1, 1);

    // Output A and b for verification
    std::cout << "A matrix:\n";
    for (const auto& row : A) {
        for (const auto& elem : row) {
            std::cout << elem << " ";
        }
        std::cout << '\n';
    }

    std::cout << "\nb vector:\n";
    for (const auto& elem : b) {
        std::cout << elem << " ";
    }

    return 0;
}
