#include <iostream>
#include <vector>
#include <cmath>
#include <string>
#include <fstream>     
#include<bits/stdc++.h>
using namespace std;

std::pair<std::vector<std::vector<double>>, std::vector<double>> matrices_A_B_4th_order(int n, double grid_size, double T_b, vector<double> q_values) {
    std::vector<std::vector<double>> A(n * n, std::vector<double>(n * n, 0.0));
    std::vector<double> B(n * n, 0.0);
    double dx = grid_size / n;

    // Calculate the q matrix as a constant matrix with the size of n*n and with q_value as their values
std::vector<std::vector<double>> q(n, q_values);

    for (int x = 0; x < n * n; ++x) {
        int j = x / n;
        int i = x - j*n;
        int loc0 = (j) * n + (i-2);
        int loc1 = (j) * n + (i-1);
	int loc2 = (j) * n + (i);
        int loc3 = (j) * n + (i+1);
        int loc4 = (j) * n + (i+2);
        int loc5 = (j-2) * n + (i);
	int loc6 = (j-1) * n + (i);
        int loc7 = (j+1) * n + (i);
        int loc8 = (j+2) * n + (i);
	    
	// Put boundary conditions first
	if (i == 0 || i == n - 1 || j == 0 || j == n - 1) {
     
	    //std::cout << "j: " << j << "\n"; 
	    //std::cout << "i: " << i << "\n";
	    A[loc2][loc2] = 1;
            B[loc2] = T_b;
	  
        } else if (i != 1 && i != n - 2 && j != 1 && j != n - 2) {
            // Put the inside nodes
	      
            A[loc2][loc0] = -1;
            A[loc2][loc1] = 16;
            A[loc2][loc2] = -60;
            A[loc2][loc3] = 16;
            A[loc2][loc4] = -1;
            A[loc2][loc5] = -1;
            A[loc2][loc6] = 16;
            A[loc2][loc7] = 16;
            A[loc2][loc8] = -1;


            B[loc2] = (-q[i][j] * dx * dx*12) / 1; // replace this one with k ;
        }

	else if (i == 1 || i == n - 2 || j == 1 || j == n - 2) {
           
	    if (i == 1 && j==1){
            //A[loc2][loc0] = -1;
            A[loc2][loc1] = 16;
            A[loc2][loc2] = -60;
            A[loc2][loc3] = 16;
            A[loc2][loc4] = -1;
            //A[loc2][loc5] = -1;
            A[loc2][loc6] = 16;
            A[loc2][loc7] = 16;
            A[loc2][loc8] = -1;
	    B[loc2] = ((-q[i][j] * dx * dx*12) / 1) + 2*T_b; // replace this one with k ;   
	    }
	    else if (i == 1 && j == n-2){
	    //A[loc2][loc0] = -1;
            A[loc2][loc1] = 16;
            A[loc2][loc2] = -60;
            A[loc2][loc3] = 16;
            A[loc2][loc4] = -1;
            A[loc2][loc5] = -1;
            A[loc2][loc6] = 16;
            A[loc2][loc7] = 16;
	    B[loc2] = ((-q[i][j] * dx * dx*12) / 1) + 2*T_b; // replace this one with k ;
            //A[loc2][loc8] = -1;
	    }
	    else if (i == n-2 && j == n-2){
	    A[loc2][loc0] = -1;
            A[loc2][loc1] = 16;
            A[loc2][loc2] = -60;
            A[loc2][loc3] = 16;
            
            A[loc2][loc5] = -1;
            A[loc2][loc6] = 16;
	    
            A[loc2][loc7] = 16;
	    B[loc2] = ((-q[i][j] * dx * dx*12) / 1) + 2*T_b; // replace this one with k ;
            //A[loc2][loc8] = -1;
	    }
	    else if (i == n-2 && j == 1){
	    A[loc2][loc0] = -1;
            A[loc2][loc1] = 16;
            A[loc2][loc2] = -60;
            A[loc2][loc3] = 16;
            //A[loc2][loc4] = -1;
            //A[loc2][loc5] = -1;
            A[loc2][loc6] = 16;
            A[loc2][loc7] = 16;
            A[loc2][loc8] = -1;
	    B[loc2] = ((-q[i][j] * dx * dx*12) / 1) + 2*T_b; // replace this one with k ;
	    }
	    else if (i ==1) {           
            A[loc2][loc1] = 16;
            A[loc2][loc2] = -60;
            A[loc2][loc3] = 16;
            A[loc2][loc4] = -1;
            A[loc2][loc5] = -1;
            A[loc2][loc6] = 16;
            A[loc2][loc7] = 16;
            A[loc2][loc8] = -1;
            B[loc2] = ((-q[i][j] * dx * dx*12) / 1) + T_b; // replace this one with k ;
	    }
	    else if (i== n-2){
	    A[loc2][loc0] = -1;
            A[loc2][loc1] = 16;
            A[loc2][loc2] = -60;
            A[loc2][loc3] = 16;
            //A[loc2][loc4] = -1;
            A[loc2][loc5] = -1;
            A[loc2][loc6] = 16;
            A[loc2][loc7] = 16;
            A[loc2][loc8] = -1;
	    B[loc2] = ((-q[i][j] * dx * dx *12) / 1) + T_b;
	    }
	    else if (j == 1){
	    A[loc2][loc0] = -1;
            A[loc2][loc1] = 16;
            A[loc2][loc2] = -60;
            A[loc2][loc3] = 16;
            A[loc2][loc4] = -1;
            //A[loc2][loc5] = -1;
            A[loc2][loc6] = 16;
            A[loc2][loc7] = 16;
            A[loc2][loc8] = -1;


	    B[loc2] = ((-q[i][j] * dx * dx * 12) / 1) + T_b;
	    }
	    else if (j == n-2){
	    A[loc2][loc0] = -1;
            A[loc2][loc1] = 16;
            A[loc2][loc2] = -60;
            A[loc2][loc3] = 16;
            A[loc2][loc4] = -1;
            A[loc2][loc5] = -1;
            A[loc2][loc6] = 16;
            A[loc2][loc7] = 16;
            //A[loc2][loc8] = -1;
	    B[loc2] = ((-q[i][j] * dx * dx *12) / 1) + T_b;
	    }

	
	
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

std::vector<double> build_rhs_2d(int nx, int ny, double k, double T_b, double h, vector<double> q) {
    std::vector<double> b(nx * ny, 0.0);

    for (int idx = 0; idx < nx * ny; ++idx) {
	IntPair indices = G2L_2D(idx, nx, ny);
        int i = indices.first;
        int j = indices.second;
        if (i != 0 && i != nx - 1 && j != 0 && j != ny - 1) {
            b[idx] = (-q[idx] / k) * h * h;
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
    clock_t start_time, break_1_time, break_2_time, break_3_time, end_time;

    start_time = clock(); 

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

    std::string q_string; 
    q_string = argv[9];
        	
    std::istringstream iss(q_string);  
    std::vector<double> q_values; 
    double num; 
    while (iss >> num){
	q_values.push_back(num);
	iss.ignore();
    }

     std::vector<std::vector<double>> A_mat;
     std::vector<double> B_mat;
    


     //creating the A, B matrices of appropriate order 
 
    if (scheme_order == "SECOND"){
	    std::cout << "Creating the 2nd order A and B matrices. \n"; 

	    break_1_time = clock(); 
	    A_mat = Laplacian2d(nx, ny);
	    break_2_time = clock(); 
	    B_mat = build_rhs_2d(nx, ny, k, tb, dx, q_values);
	    break_3_time = clock(); 
    }
    else if (scheme_order == "FOURTH"){
	    std:: cout << "Creating the 4th order A and B matrices. \n";
	    break_1_time = clock();  
	    auto results = matrices_A_B_4th_order(nx, 1, tb, q_values);
	    A_mat = results.first; 
	    B_mat = results.second; 
	    break_2_time = clock(); 
	    break_3_time = clock();  
    }


    //std::cout << "printing A: \n"; 

    //for (int i(0); i < nx*ny; i++){
    //for (int j(0); j<nx*ny; j++){
    	    //std::cout << A_mat[i][j] << " "; 
     //}
    //std::cout << "\n"; 
     //}

    //collect the non-zero elements in a vec of vec for A 
    vector<vector<int>> non_zero_rows{}; 
    for (int i(0); i<nx*ny; i++){
    vector<int> non_zero_temp_col{}; 
	for (int j(0); j<nx*ny; j++){
	if (A_mat[i][j] != 0){
	non_zero_temp_col.push_back(j); 
	}
	}
	non_zero_rows.push_back(non_zero_temp_col); 
    }


    //std::cout << "printing the non - zero indices now: \n"; 
    //for (int i(0); i<non_zero_rows.size(); i++){
    //
//	     std::cout << "num in row: " << non_zero_rows[i].size() << "\n"; 
//	  for (int j(0); j<non_zero_rows[i].size(); j++){
//	    std::cout << non_zero_rows[i][j] << " ";
 //   }
  //  std::cout << "\n"; 
   // }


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
		for (int _j(0); _j < non_zero_rows[i].size(); _j++){
			//non_zero_rows[i][_j]; 
			if (i != non_zero_rows[i][_j]){
			row_accum += A_mat[i][non_zero_rows[i][_j]]*t_old[non_zero_rows[i][_j]];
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
                for (int j(0); j < non_zero_rows[i].size(); j++){
                        if (i != non_zero_rows[i][j]){
                        row_accum += A_mat[i][non_zero_rows[i][j]]*t_old[non_zero_rows[i][j]];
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


	end_time = clock(); 

	std::cout << "Final T: \n"; 
        print_arr_1d(t_old, grid_size);
	std::cout << "\n"; 	
	std::cout <<"It took " << while_counter << " iterations to converge :) \n"; 

	double time_taken = double(end_time - start_time)/double(CLOCKS_PER_SEC);

        double time_taken_A = double(break_2_time-break_1_time)/double(CLOCKS_PER_SEC);
	double time_taken_B = double(break_3_time-break_2_time)/double(CLOCKS_PER_SEC);
        double time_taken_iterative_scheme = double(end_time - break_3_time)/double(CLOCKS_PER_SEC);


	cout << "Time taken by program is : " << fixed << time_taken << setprecision(5) << " secs. \n";
	cout << "Time taken to create A : " << fixed << time_taken_A << setprecision(5) << "secs. \n";
	cout << "Time taken to create B : " << fixed << time_taken_B << setprecision(5) << "secs. \n";
	cout << "Time taken for the iterative scheme to converge : " << fixed << time_taken_iterative_scheme << setprecision(5) << "secs. \n";


    return 0;
}
