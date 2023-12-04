#include<vector>
std::vector<std::vector<double>> Laplacian2d(int nx, int ny);
std::vector<double> build_rhs_2d(int nx, int ny, double k, double T_b, double h, std::vector<double> q); 
std::pair<std::vector<std::vector<double>>, std::vector<double>> matrices_A_B_4th_order(int n, double grid_size, double T_b, std::vector<double> q_values);
