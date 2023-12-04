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


double* jac_2d(std::vector<std::vector<double>> A_mat, std::vector<double> B_mat, double* t_old, double eps, int grid_size, std::vector<std::vector<int>>non_zero_rows){
double t_av(1.0); 
double row_accum(0.0);
double* t_new; 
int while_counter(0);
t_new = new double[grid_size]; 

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
std::cout << "2D JC: solved in " << while_counter << " iterations. \n";
return t_new; 

}


double* solver_2d(std::vector<std::vector<double>> A_mat, std::vector<double> B_mat, double* t_init, double eps, int nx, std::string solver_name){

	int ny(nx); 
	
	std::vector<std::vector<int>> non_zero_rows{};
    for (int i(0); i<nx*ny; i++){
	    std::vector<int> non_zero_temp_col{};
	for (int j(0); j<nx*ny; j++){
	if (A_mat[i][j] != 0){
	non_zero_temp_col.push_back(j);
	}
	}
	non_zero_rows.push_back(non_zero_temp_col);
    }

    double t_av(1.0); 
    
    double* t_old = new double [nx*ny];
   double* t_new = new double [nx*ny];  
    
    int grid_size; 
    grid_size= nx*ny; 

    int while_counter = 0;
    float row_accum = 0;


    std::string iterative_method = solver_name; 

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


std::cout << "2D GS: solved in " << while_counter << " iterations. \n"; 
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
else if (dimension == 2)

{

	std::cout << "2 dimensinoal  case in iterative method entered. \n"; 
	if (solver_type == "JACOBI"){
		std::cout << "working with 2d jacobi \n"; 
		t_sol = solver_2d(A, B, t_old, eps, grid_size, solver_type);}
        else if (solver_type == "GAUSS-SEIDEL"){
		std::cout << "working with 2d gauss -seidel \n"; 
		t_sol = solver_2d(A, B, t_old, eps, grid_size, solver_type);
	}	
}

return t_sol; 

}
