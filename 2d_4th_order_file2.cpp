#include <iostream>
#include <vector>
#include <cstdlib>  // for std::atoi, std::strtod

std::pair<std::vector<std::vector<double>>, std::vector<double>> create_matrix(int n, double grid_size, double T_b, double q_value) {
    std::vector<std::vector<double>> A(n * n, std::vector<double>(n * n, 0.0));
    std::vector<double> B(n * n, 0.0);
    double dx = grid_size / n;

    // Calculate the q matrix as a constant matrix with the size of n*n and with q_value as their values
    std::vector<std::vector<double>> q(n, std::vector<double>(n, q_value));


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


            B[loc2] = (-q[i][j] * dx * dx ) / 1; // replace this one with k ;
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
	    B[loc2] = ((-q[i][j] * dx * dx ) / 1) + 2*T_b; // replace this one with k ;   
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
	    B[loc2] = ((-q[i][j] * dx * dx ) / 1) + 2*T_b; // replace this one with k ;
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
	    B[loc2] = ((-q[i][j] * dx * dx ) / 1) + 2*T_b; // replace this one with k ;
            //A[loc2][loc8] = -1;
	    }
	    else if (i == n-2 && j == 1){
	    //A[loc2][loc0] = -1222;
            A[loc2][loc1] = 16;
            A[loc2][loc2] = -60;
            A[loc2][loc3] = 16;
            //A[loc2][loc4] = -1;
            //A[loc2][loc5] = -1;
            A[loc2][loc6] = 16;
            A[loc2][loc7] = 16;
            A[loc2][loc8] = -1;
	    B[loc2] = ((-q[i][j] * dx * dx ) / 1) + 2*T_b; // replace this one with k ;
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
            B[loc2] = ((-q[i][j] * dx * dx ) / 1) + T_b; // replace this one with k ;
	    }
	    else if (i != n-2){
	    A[loc2][loc0] = -1;
            A[loc2][loc1] = 16;
            A[loc2][loc2] = -60;
            A[loc2][loc3] = 16;
            //A[loc2][loc4] = -1;
            A[loc2][loc5] = -1;
            A[loc2][loc6] = 16;
            A[loc2][loc7] = 16;
            A[loc2][loc8] = -1;
	    B[loc2] = ((-q[i][j] * dx * dx ) / 1) + T_b;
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


	    B[loc2] = ((-q[i][j] * dx * dx ) / 1) + T_b;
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
	    B[loc2] = ((-q[i][j] * dx * dx ) / 1) + T_b;
	    }

	
	
	}
    }

    return {A, B};
}

int main(int argc, char* argv[]) {
    // Check if the correct number of arguments is provided
    if (argc != 5) {
        std::cerr << "Usage: " << argv[0] << " <n> <grid_size> <T_b> <q_value>" << std::endl;
        return 1;  // Return an error code
    }

    // Parse command-line arguments
    int n = std::atoi(argv[1]);
    double grid_size = std::strtod(argv[2], nullptr);
    double T_b = std::strtod(argv[3], nullptr);
    double q_value = std::strtod(argv[4], nullptr);

    // Call the function to create matrices A and B
    auto result = create_matrix(n, grid_size, T_b, q_value);

    // Print matrices A and B (for debugging purposes)
    std::cout << "Matrix A:" << std::endl;
    for (const auto &row : result.first) {
        for (double val : row) {
            std::cout << val << " ";
        }
        std::cout << std::endl;
    }

    std::cout << "Vector B:" << std::endl;
    for (double val : result.second) {
        std::cout << val << " ";
    }
    std::cout << std::endl;

    return 0;
}
