#include"creating_matrices/create_matrices_1d.h"
#include"creating_matrices/create_matrices_2d.h"
#include"iterative_methods/iterative_methods.h"
#include<iostream>
#include <cmath>
#include <string>
#include <fstream>     
#include<bits/stdc++.h>
using namespace std;

int main(int argc, char *argv[]){

	//load the input arguments 
	
	std::cout << "number of args: " << argc;
	clock_t start_time, break_1_time, break_2_time, break_3_time, end_time;

        start_time = clock();

	int grid_size = stoi(argv[1]);
	std::cout << "grid size: " << grid_size << "\n";

	//input variables
	//number of points in the grid
	// int grid_size = 100;
	// thermal conductivity
	double k;
        k = std::stod(argv[4]);
	std::cout << "k: " << k << "\n";

	//init temp profile
	double t0, t1;

	t0 = std::stod(argv[2]);
	t1 = std::stod(argv[3]);

	std::cout << "t0: " << t0 << "\n";
	std::cout << "t1: " << t1 << "\n";
	// choice of iterative method
	//std::string iterative_method = "jacobi";

	int dimension; 
	dimension = std::stoi(argv[5]); 
	std::cout << "Dimension: " << dimension << "\n";

	std::string iterative_method;
	iterative_method = argv[7];
        std::cout << "iterative method: " << iterative_method << "\n";


	// std::string scheme_order = "second";
        int scheme_order;
	scheme_order = std::stoi(argv[6]);
	std::cout << "schme_order: " << scheme_order << "\n";


	//eps-tolerance for convergence
	double eps;
	eps = std::stod(argv[8]);
	std::cout << "tolerance: " << eps << "\n";

	std::string q_string;
	q_string = argv[9];


	std::istringstream iss(q_string);
	std::vector<double> q_values;
	double num;
	while (iss >> num){
	q_values.push_back(num);
	iss.ignore();
	}


	int debugging_mode = std::stoi(argv[10]); 
	std::cout << "Debugging Mode: " << debugging_mode << "\n"; 
	
	int verification_mode = std::stoi(argv[11]);
	std::cout << "Verification Mode: " << verification_mode << "\n";

	double q_in(q_values[0]);
	int while_counter = 0;
        double row_accum = 0;
        double t_av(0.0);

	double dx;
	double* t_init= 0; 
	
	dx = 1.0/(grid_size-1);

	t_init = new double[grid_size]; 
	t_init[0] = t0;
        t_init[grid_size-1] = t1;

	


	//Loading the A, B matrices based on the scheme and the dimension.  
	

	std::vector<std::vector<double>> A; 
	std::vector<double> B; 

	clock_t t2, t3, t4, t5; 

	t2 = clock(); 

	if (dimension == 1){
		
		double** A_mat  = create_A_matrix_1D(grid_size, scheme_order); 
	      	double* B_mat = create_B_matrix_1D(grid_size, t0, t1, q_values, scheme_order, k);
		//convert to vectors 

		for (int i(0); i<grid_size; i++){
		A.push_back(std::vector<double>()); 
			for(int j(0); j<grid_size; j++){
			A[i].push_back(A_mat[i][j]);
		}
		B.push_back(B_mat[i]); 
		}
		
	}
	else if (dimension == 2 and scheme_order == 2){

	A = Laplacian2d(grid_size, grid_size); 
	B = build_rhs_2d(grid_size, grid_size, k, t1, dx, q_values); 
	}
	else if (dimension == 2 and scheme_order == 4){
	auto results = matrices_A_B_4th_order(grid_size, 1, t1, q_values);
	A = results.first; 
	B = results.second; 
	}

	
	int dim_factor = 1; 

	if (dimension == 2){dim_factor = grid_size;}

	if (debugging_mode){
		std::cout << "A Matrix: " << "\n"; 
		for (int i(0); i<grid_size*dim_factor; i++){
		for (int j(0); j < grid_size*dim_factor; j++){
			std::cout << A[i][j] << " "; 
		}
		std::cout << "\n"; 

		}

		std::cout << "B Matrix: " << "\n"; 
		for (int i(0); i<grid_size*dim_factor; i++){
			std:: cout << B[i] << " "; 
		}

		std:: cout << "\n"; 
	
	}

	t3 = clock(); 
	//iterative solver 
	
	double* t_sol = iterative_solver(iterative_method, A, B, t_init, eps, grid_size, dimension, scheme_order, debugging_mode, verification_mode);

	std::cout << "iter complete \n"; 

	for (int i(0); i< grid_size*dim_factor; i++){
		std::cout << t_sol[i] << " "; 
	}
	std::cout << "\n"; 


	t4 = clock(); 


	double mat_time = double(t3 - t2) / double(CLOCKS_PER_SEC);
	double iter_time = double(t4-t3)/double(CLOCKS_PER_SEC); 

	if (debugging_mode){
		std::cout << "It took " << mat_time << " secs to create the matrices. \n"; 
		std::cout << "It took " << iter_time << " secs to converge in the iterative scheme. \n"; 
	}


	return 0; 
	}

