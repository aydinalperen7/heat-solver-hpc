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

