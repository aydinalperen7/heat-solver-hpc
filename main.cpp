#include<iostream>
#include"creating_matrices/create_matrices_1d.h"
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


	int debug = std::stoi(argv[10]); 
	std::cout << "Debugging Mode: " << debug << "\n"; 
	
	double q_in(q_values[0]);
	int while_counter = 0;
        double row_accum = 0;
        double t_av(0.0);

	double dx;
	double t[grid_size];
	double t_old[grid_size], t_new[grid_size];

	dx = 1.0/(grid_size-1);

	t_old[0] = t0;
        t_old[grid_size-1] = t1;



	//print the A matrix 
	
	double** A =0; 

	double* B = 0;
	if (dimension == 1){
		A = create_A_matrix_1D(grid_size, scheme_order); 
	        B = create_B_matrix_1D(grid_size, t0, t1, q_values, scheme_order, k);
	}



	if (debug){
		std::cout << "A Matrix: " << "\n"; 
		for (int i(0); i<grid_size; i++){
		for (int j(0); j < grid_size; j++){
			std::cout << A[i][j] << " "; 
		}
		std::cout << "\n"; 

		}

		std::cout << "B Matrix: " << "\n"; 
		for (int i(0); i<grid_size; i++){
			std:: cout << B[i] << " "; 
		}

		std:: cout << "\n"; 
	
	}

	return 0; 
	}

