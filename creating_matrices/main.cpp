#include "create_matrices.h"
#include<iostream>

using namespace std; 

int main(){
	double** A = create_A_matrix(5, 1, 2); 
	std::cout << "hello!"; 

	for (int i(0); i<5; i++){
for (int j(0); j<5;j++){
        std::cout<<A[i][j] << " ";
}
std::cout<<"\n";
}

}
