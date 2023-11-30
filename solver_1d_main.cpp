#include <iostream>
#include <cmath>
#include <string>
#include <fstream>     
#include<bits/stdc++.h>
using namespace std;

int print_arr_1d(double arr[], int len){
        for (int i(0); i < len; i++){
                std::cout << arr[i] << " ";
        }
	std::cout << "\n"; 
        return 0;
}

int print_arr_2d(double arr[][16], int len1, int len2){
	for (int i(0); i < len1; i++){
		for (int j(0); j < len2; j++){
                std::cout << arr[i][j] << " ";
        }
		std::cout << "\n"; 
	} 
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
	
	std::string iterative_method;
	iterative_method = argv[7];
        std::cout << "iterative method: " << iterative_method << "\n";	

        
	// std::string scheme_order = "second"; 
        std::string scheme_order;
	scheme_order = argv[6]; 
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
	
	
	//double q_in[grid_size];
        //for (int i(0); i<grid_size; i++){		
	//	q_in[i] = std::stod(q_string[i]);
	//}
	
	//double q_in = 1; 	

	//std::cout << "printing the q array: \n"; 
	
	//for (int j(0); j<grid_size; j++){
	//	std::cout << q_values[j] << " "; 
	//}

	//std::cout << "q printed. \n"; 
	
	double q_in(q_values[0]); 
	int while_counter = 0;
        double row_accum = 0;
        double t_av(0.0);

	double dx; 
	double t[grid_size]; 
	double t_old[grid_size], t_new[grid_size]; 
	double A_mat[grid_size][grid_size], B_mat[grid_size]; 
	
	dx = 1.0/(grid_size-1); 

	t_old[0] = t0;
        t_old[grid_size-1] = t1;

        // initialize the t_old

        for (int i(1); i < grid_size-1; i++){
        t_old[i] = 0;
        }


	std::fill_n(t, grid_size, 1); 
        std::fill_n(B_mat, grid_size, 0); 

	for (int i(0); i < grid_size; i++){
		for (int j(0); j < grid_size; j++){
		A_mat[i][j] = 0.0; 
		}}
	
	//create the matrix A and B


	break_1_time = clock(); 

	if (scheme_order == "SECOND"){


	std::cout << "Using a second-order scheme. \n"; 

	A_mat[0][0] = 1.0; 
	A_mat[grid_size-1][grid_size-1] = 1.0; 

	for (int i(1); i<grid_size-1; i++){
	A_mat[i][i-1] = 1.0; 
	A_mat[i][i] = -2.0; 
	A_mat[i][i+1] = 1.0; 
	}	


	break_2_time = clock(); 

	// filling matrix B 
	for (int i(0); i< grid_size; i++){
		B_mat[i] = -q_values[i]*dx*dx/k; 
	}

	B_mat[0] = t0;
	B_mat[grid_size-1] = t1; 

	break_3_time = clock(); 
	}
	else if (scheme_order == "FOURTH")
	{
	
	// A matrix 

	std::cout << "Using a fourth-order scheme. \n";

        A_mat[0][0] = 1.0;
        A_mat[grid_size-1][grid_size-1] = 1.0;

	for (int i(1); i<grid_size-1; i++){
        if (i==1){
                A_mat[i][i-1] = 16.0;
                A_mat[i][i] = -30.0;
                A_mat[i][i+1] = 16.0;
                A_mat[i][i+2] = -1;
        }
        else if (i == grid_size-2){
                A_mat[i][i-2] = -1.0;
                A_mat[i][i-1] = 16.0;
                A_mat[i][i] = -30.0;
                A_mat[i][i+1] = 16;
        }
        else{
                A_mat[i][i-2] = -1;
                A_mat[i][i-1] = 16.0;
                A_mat[i][i] = -30.0;
                A_mat[i][i+1] = 16.0;
                A_mat[i][i+2] = -1;
        }}

	break_2_time = clock(); 
	// B matrix 

	// filling matrix B
        for (int i(0); i< grid_size; i++){
                B_mat[i] = -q_values[i]*dx*dx*12/k;
        }

        B_mat[0] = t0;
        B_mat[grid_size-1] = t1;	
        // Accomodate ghost nodes
	B_mat[1] += t0;
	B_mat[grid_size-2] += t1;
	}	

	break_3_time = clock(); 

	if (iterative_method == "JACOBI"){
		std:: cout << "Using the jacobi iterative method for solving the heat equation. \n";

	while (fabs(t_av - arithmetic_mean(t_old, grid_size)) > eps)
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
	

	//i=0, N-1 we dont update 
	
	//i=1
	int i(1);
	row_accum = 0;
	for(int j(0); j< grid_size; j++){
	if(i!=j){
	row_accum += A_mat[i][j]*t_old[j];}
	}
	t_old[i] = 1.0/A_mat[i][i]*(B_mat[i]-row_accum); 

	//i=N-2
	i = grid_size-2; 
	row_accum=0;
	for(int j(0); j<grid_size; j++){
	if(i!=j){
	row_accum+=A_mat[i][j]*t_old[j];
	}
	}
	t_old[i]=1.0/A_mat[i][i]*(B_mat[i]-row_accum); 


	//i=2:N-2
        for (int i(2); i<grid_size-2; i++){

                //get the new row accum
                row_accum = 0;
                for (int j(i-2); j < i+3; j++){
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

 
	end_time = clock();

        double time_taken = double(end_time - start_time)/double(CLOCKS_PER_SEC);

        double time_taken_A = double(break_2_time-break_1_time)/double(CLOCKS_PER_SEC); 
	double time_taken_B = double(break_3_time-break_2_time)/double(CLOCKS_PER_SEC);
        double time_taken_iterative_scheme = double(end_time - break_3_time)/double(CLOCKS_PER_SEC); 


	cout << "Time taken by program is : " << fixed << time_taken << setprecision(5) << " secs. \n"; 
	cout << "Time taken to create A : " << fixed << time_taken_A << setprecision(5) << "secs. \n";
	cout << "Time taken to create B : " << fixed << time_taken_B << setprecision(5) << "secs. \n";
	cout << "Time taken for the iterative scheme to converge : " << fixed << time_taken_iterative_scheme << setprecision(5) << "secs. \n";

	// delete t_old, t_new, A_mat, B_mat, row_accum, t_av, eps, while_counter, t0, t1, t, dx, grid_size, k; 

	// delete[] t_old; 

        return 0;
}
