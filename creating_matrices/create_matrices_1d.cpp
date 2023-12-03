#include<iostream>
#include<vector>
double** create_A_1d_2nd_order(int grid_size){

double** A = 0; 
A=new double*[grid_size]; 

//init A 
for (int i(0); i<grid_size; i++){
	A[i] = new double[grid_size]; 
	for (int j(0); j<grid_size; j++){
	A[i][j] =0; 
	}
}

//fill A 
A[0][0]=1.0; 
A[grid_size-1][grid_size-1]=1.0; 

for (int i(1); i<grid_size-1; i++){
A[i][i-1]=1.0;
A[i][i] = -2.0;
A[i][i+1]=1.0; 
}

return A; 
}


double** create_A_1d_4th_order(int grid_size){
double** A = 0;
A=new double*[grid_size];

//init A
for (int i(0); i<grid_size; i++){
        A[i] = new double[grid_size];
        for (int j(0); j<grid_size; j++){
        A[i][j] =0;
        }
}

//fill A
A[0][0]=1.0;
A[grid_size-1][grid_size-1]=1.0;


for (int i(1); i<grid_size-1; i++){
        if (i==1){
                A[i][i-1] = 16.0;
                A[i][i] = -30.0;
                A[i][i+1] = 16.0;
                A[i][i+2] = -1;
        }
        else if (i == grid_size-2){
                A[i][i-2] = -1.0;
                A[i][i-1] = 16.0;
                A[i][i] = -30.0;
                A[i][i+1] = 16;
        }
        else{
                A[i][i-2] = -1;
                A[i][i-1] = 16.0;
                A[i][i] = -30.0;
                A[i][i+1] = 16.0;
                A[i][i+2] = -1;
        }}

return A; 
}

double** create_A_matrix_1D(int grid_size, int order){ 

if (order == 2){
return create_A_1d_2nd_order(grid_size);
}
return create_A_1d_4th_order(grid_size);
}

double* create_B_1d_2nd_order(int grid_size, double t0, double t1, std::vector<double> q_values, double k){

	double dx = 1.0/grid_size; 

	double* B_mat = new double[grid_size];

	for (int i(0); i< grid_size; i++){
                B_mat[i] = -q_values[i]*dx*dx/k;
        }

        B_mat[0] = t0;
        B_mat[grid_size-1] = t1;	

	return B_mat; 

}



double* create_B_1d_4th_order(int grid_size, double t0, double t1, std::vector<double> q_values, double k){


        double dx = 1.0/grid_size;

        double* B_mat = new double[grid_size];

        for (int i(0); i< grid_size; i++){
                B_mat[i] = -q_values[i]*dx*dx*12/k;
        }

        B_mat[0] = t0;
        B_mat[grid_size-1] = t1;
        // Accomodate ghost nodes
        B_mat[1] += t0;
        B_mat[grid_size-2] += t1;

        return B_mat;

}


double* create_B_matrix_1D(int grid_size, double t0, double t1, std::vector<double> q_vals, int order, double k){
if (order ==2){
return create_B_1d_2nd_order(grid_size, t0, t1, q_vals, k);
}
return create_B_1d_4th_order(grid_size, t0, t1, q_vals, k);

}





