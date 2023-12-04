#include<iostream>
#include<cmath>
#include<string>
#include<vector>

double arithmetic_mean(double data[], int size) {
   double sum = 0;
   for(int i = 0; i<size; i++) {
      sum += data[i];
   }
   return sum/size;
}

double* jac_1d(std::vector<std::vector<double>> A_mat, std::vector<double> B_mat, double* t_old, double eps, int grid_size){

	double t_av(1.0); 
	double* t_new = new double[grid_size]; 

	int while_counter(0); 
	double row_accum; 

while (fabs(t_av - arithmetic_mean(t_old, grid_size)) > eps)
	{

	t_av = arithmetic_mean(t_old, grid_size); 

	// Jacobi Iterative Method 
	
	for (int i(0); i<grid_size; i++){
	
		//get the new row accum 
		row_accum = 0.0; 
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
std::cout << "It took " << while_counter << " iterations to converge :) \n"; 

return t_new; 

}

double* gauss_seidel_1d(std::vector<std::vector<double>> A_mat, std::vector<double> B_mat, double* t_old, double eps, int grid_size){

	double t_av(0.0); 
	double row_accum; 

	int while_counter(0); 

	while (fabs(t_av - arithmetic_mean(t_old, grid_size)) > eps)
        {

        t_av = arithmetic_mean(t_old, grid_size);

        // Gauss-Seidel Iterative Method
	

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
	std::cout << "It took " << while_counter << " iterations to converge. \n"; 
        return t_old; 
	}


double* iterative_solver(std::string solver_type, std::vector<std::vector<double>> A, std::vector<double> B, double* t_old, double eps, int grid_size, int dimension, int order){

double* t_sol = 0; 

t_sol = new double[grid_size]; 

if (solver_type == "JACOBI" and dimension == 1){
t_sol = jac_1d(A, B, t_old, eps, grid_size); 
}
else if (solver_type == "GAUSS-SEIDEL" and dimension == 1){
t_sol = gauss_seidel_1d(A, B, t_old, eps, grid_size); 
}
return t_sol; 

}
