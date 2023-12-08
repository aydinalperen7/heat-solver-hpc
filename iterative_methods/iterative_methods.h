#include<string>
#include<vector>
double* iterative_solver(std::string solver_type, std::vector<std::vector<double>> A, std::vector<double> B, double* t_old, double eps, int grid_size, int dimension, int order, int debugging_mode, int verification_mode); 
