#include <iostream>
#include <vector>
#include <cmath>
#include <string>
#include <fstream>     
#include<bits/stdc++.h>
using namespace std;

std::pair<std::vector<std::vector<double>>, std::vector<double>> matrices_A_B_4th_order(int n, double grid_size, double T_b, double q_value) {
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

std::vector<double> build_rhs_2d(int nx, int ny, double k, double T_b, double h, double q) {
    std::vector<double> b(nx * ny, 0.0);

    for (int idx = 0; idx < nx * ny; ++idx) {
	IntPair indices = G2L_2D(idx, nx, ny);
        int i = indices.first;
        int j = indices.second;
        if (i != 0 && i != nx - 1 && j != 0 && j != ny - 1) {
            b[idx] = (-q / k) * h * h;
        } else {
            b[idx] = T_b;
        }
    }

    return b;
}

int print_arr_1d(double arr[], int len){
        for (int i(0); i < len; i++){
                std::cout << arr[i] << " ";
        }
	std::cout << "\n";
        return 0;
}

double arithmetic_mean(double data[], int size) {
   double sum = 0;
   for(int i = 0; i<size; i++) {
      sum += data[i];
   }
   return sum/size;
}



int main(int argc, char *argv[]){
    

    int nx;
    nx = stoi(argv[1]);
    std:: cout << "Nx: " << nx << "\n"; 
    
    int ny;
    ny = stoi(argv[1]); 
    std:: cout << "Ny: " << ny << "\n";

    double tb; 
    tb = std::stod(argv[2]); 
    std:: cout << "Tb: " << tb << "\n";


    double k; 
    k = std::stod(argv[4]); 
    std::cout << "K: " << k << "\n"; 

    double dx; 
    dx = 1.0/(nx-1); 

    std::string iterative_method;
    std::string scheme_order; 

    iterative_method = argv[7];
    scheme_order = argv[6];

    std:: cout << "Iterative Method: " << iterative_method << "\n";
    std:: cout << "Scheme order: " << scheme_order << "\n";


    double eps; 
    eps = std::stod(argv[8]); 
    std:: cout << "Tolerance: " << eps << "\n";

    double q_in; 
    q_in = std::stod(argv[9]);
    std:: cout << "Q(x): " << q_in << "\n";



     std::vector<std::vector<double>> A_mat;
     std::vector<double> B_mat;
    


     //creating the A, B matrices of appropriate order 
 
    if (scheme_order == "SECOND"){
	    std::cout << "Creating the 2nd order A and B matrices. \n"; 
	    A_mat = Laplacian2d(nx, ny);
	    B_mat = build_rhs_2d(nx, ny, k, tb, dx, q_in);
    }
    else if (scheme_order == "FOURTH"){
	    std:: cout << "Creating the 4th order A and B matrices. \n"; 
	    auto results = matrices_A_B_4th_order(nx, 1, tb, q_in);
	    A_mat = results.first; 
	    B_mat = results.second;   
    }

    //Using the appropriate iterative scheme for solving Ax=b.


    double t_av(1.0); 
    double t_old[nx*ny], t_new[nx*ny]; 
    int grid_size; 
    grid_size = nx*ny;  

    int while_counter = 0;
    float row_accum = 0;


    // Initializing the intial values of T using boundary values 
    for (int i(0); i < grid_size; i++){
        t_old[i] = 0;
        }

    if (iterative_method == "JACOBI"){
		std:: cout << "Using the jacobi iterative method for solving the heat equation. \n";

	while (std::abs(t_av - arithmetic_mean(t_old, grid_size)) > eps)
	{

	t_av = arithmetic_mean(t_old, grid_size); 

	// Jacobi Iterative Method 
	
	for (int i(0); i<grid_size; i++){
	
		//get the new row accum 
		row_accum = 0; 
		for (int j(0); j < grid_size; j++){
			if (i != j){
			row_accum += A_mat[i][j]*t_old[j];
			}
		}
		
		t_new[i] = 1.0/A_mat[i][i]*(B_mat[i] - row_accum); 
	}	

	// replace t_old with t_new 
	
	for (int k(0); k < grid_size; k++){
		t_old[k] = t_new[k]; 
	}
	

	while_counter++; 
	}
	}

	else if (iterative_method == "GAUSS-SEIDEL"){
	
		std:: cout << "Using the gauss-seidel iterative method for solving the heat equation. \n"; 

	while (fabs(t_av - arithmetic_mean(t_old, grid_size)) > eps)
        {

        t_av = arithmetic_mean(t_old, grid_size);

        // Gauss-Seidel Iterative Method
	// only the t_old is updated by using the latest values 
        for (int i(0); i<grid_size; i++){

                //get the new row accum
                row_accum = 0;
                for (int j(0); j < grid_size; j++){
                        if (i != j){
                        row_accum += A_mat[i][j]*t_old[j];
                        }
                }

                t_old[i] = 1.0/A_mat[i][i]*(B_mat[i] - row_accum);
        }
        while_counter++;
        }
	}
	else{
		std::cout << iterative_method << " is undefined; use 'JACOBI' or 'GAUSS-SEIDEL'. \n"; 
	}




	std::cout << "Final T: \n"; 
        print_arr_1d(t_old, grid_size);
	std::cout << "\n"; 	
	std::cout << "It took " << while_counter << " iterations to converge :) \n"; 


    return 0;
}
