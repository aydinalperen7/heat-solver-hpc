#include"create_matrices_1d.h"
#include"create_matrices_2d.h"
#include"iterative_methods.h"
#include<iostream>
#include <cmath>
#include <string>
#include <fstream>     
#include<bits/stdc++.h>
#include "hdf5.h"
using namespace std;
void write_to_hdf5_2d(double* t_sol, int grid_size, int dimension) {
    std::cout<<"entering right";
    hid_t file, dataset, dataspace;
    hsize_t dimsf[2];
    herr_t status;

    // Initialize data buffer
    double* data = new double[grid_size*grid_size];
    std::fill(data, data + grid_size * grid_size, 0.0);
    // Fill data buffer
    for (int j = 0; j < grid_size; j++) {
        for (int i = 0; i < grid_size; i++) {
            data[j*grid_size+i] = t_sol[j * grid_size + i];
        }
    }
    for (int j = 0; j < grid_size; j++) {
        for (int i = 0; i < grid_size; i++) {
            std::cout<< data[j*grid_size+i]<<" ";
        }
std::cout << "\n"; 
    }

    // Create a new HDF5 file with default properties
    file = H5Fcreate("final.h5", H5F_ACC_TRUNC, H5P_DEFAULT, H5P_DEFAULT);

    dimsf[0] = grid_size;
    dimsf[1] = grid_size;
    dataspace = H5Screate_simple(2, dimsf,NULL);

    // Create dataset using defined dataspace and default properties
    dataset = H5Dcreate(file, "numerical_field", H5T_NATIVE_DOUBLE, dataspace, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);

    // Write the data to the dataset using default transfer properties
    H5Dwrite(dataset,H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, data);

    // Close resources
    H5Sclose(dataspace);
    H5Dclose(dataset);
    H5Fclose(file);

    // Cleanup
    
}
void write_to_hdf5_1d(double* t_sol, int grid_size, int dimension) {
    hid_t file, dataset, dataspace;
    hsize_t dimsf[1];
    herr_t status;

    // Initialize data buffer
    double* data = new double[grid_size];

    
    // Fill data buffer
    for (int j = 0; j < grid_size; j++) {
        data[j] = t_sol[j];
        
        
        }
    

    // Create a new HDF5 file with default properties
    file = H5Fcreate("data.h5", H5F_ACC_TRUNC, H5P_DEFAULT, H5P_DEFAULT);

    dimsf[1] = grid_size;
    dataspace = H5Screate_simple(1, dimsf, NULL);

    // Create dataset using defined dataspace and default properties
    dataset = H5Dcreate2(file, "my_variable", H5T_NATIVE_DOUBLE, dataspace, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);

    // Write the data to the dataset using default transfer properties
    status = H5Dwrite(dataset, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, data);

    // Close resources
    H5Sclose(dataspace);
    H5Dclose(dataset);
    H5Fclose(file);

    // Cleanup
}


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
	double* t_init= 0; 
	
	dx = 1.0/(grid_size-1);

	t_init = new double[grid_size]; 
	t_init[0] = t0;
        t_init[grid_size-1] = t1;

	


	//Loading the A, B matrices based on the scheme and the dimension.  
	

	std::vector<std::vector<double>> A; 
	std::vector<double> B; 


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

	if (debug){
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

	//iterative solver 
	
	double* t_sol = iterative_solver(iterative_method, A, B, t_init, eps, grid_size, dimension, scheme_order);
	if (dimension == 1){
	    write_to_hdf5_1d(t_sol, grid_size, dimension);
	}
	if (dimension == 2){
	    write_to_hdf5_2d(t_sol, grid_size, dimension);
	}
	
	std::cout << "iter complete \n"; 

	for (int i(0); i< grid_size*dim_factor; i++){
		std::cout << t_sol[i] << " "; 
	}
	std::cout << "\n"; 

	return 0; 
	}
	

