#include <iostream>
#include <cmath>

int print_arr_1d(float arr[], int len){
        for (int i(0); i < len; i++){
                std::cout << arr[i] << " ";
        }
	std::cout << "\n"; 
        return 0;
}

int print_arr_2d(float arr[][16], int len1, int len2){
	for (int i(0); i < len1; i++){
		for (int j(0); j < len2; j++){
                std::cout << arr[i][j] << " ";
        }
		std::cout << "\n"; 
	} 
        return 0;
}

float arithmetic_mean(float data[], int size) {
   float sum = 0;
   for(int i = 0; i<size; i++) {
      sum += data[i];
   }
   return sum/size;
}

int main(){
	
	//input variables 
	//number of points in the grid 
	int grid_size = 16; 
	// thermal conductivity 
	float k = 1.0; 
	//init temp profile 
	float t0(1.0), t1(1.0);
       

	float dx; 
	float t[grid_size]; 
	float t_old[grid_size], t_new[grid_size]; 
	float A_mat[grid_size][grid_size], B_mat[grid_size]; 
	
	dx = 1.0/grid_size; 


	std::fill_n(t, grid_size, 1); 
        std::fill_n(B_mat, grid_size, 0); 

	for (int i(0); i < grid_size; i++){
		for (int j(0); j < grid_size; j++){
		A_mat[i][j] = 0.0; 
		}}
	
	//create the matrix A and B

	A_mat[0][0] = 1.0; 
	A_mat[grid_size-1][grid_size-1] = 1.0; 

	for (int i(1); i<grid_size-1; i++){
	A_mat[i][i-1] = 1.0; 
	A_mat[i][i] = -2.0; 
	A_mat[i][i+1] = 1.0; 
	}	

	// filling matrix B 
	//TODO: add a separate q(x) that 
	//could be added from the input file. 
	for (int i(0); i< grid_size; i++){
		B_mat[i] = -0.1*dx*dx/(k); 
	}

	B_mat[0] = t0;
	B_mat[grid_size-1] = t1; 

	t_old[0] = t0; 
	t_old[grid_size-1] = t1; 

	// initialize the t_old 
	
	for (int i(1); i < grid_size-1; i++){
	t_old[i] = 0; 
	}


	int while_counter = 0; 
	float row_accum = 0; 
	float t_av(0.0), eps(1e-4); 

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


	std::cout << "Final T: \n"; 
        print_arr_1d(t_old, grid_size);
	std::cout << "\n"; 	
	std::cout << "It took " << while_counter << " iterations to converge :) \n"; 

        return 0;
}
