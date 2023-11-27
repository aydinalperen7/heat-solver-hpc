// ifstream constructor.
#include <iostream>     // std::cout
#include <fstream>      // std::ifstream
#include <string>
#include<bits/stdc++.h>
using namespace std;
 
vector < string > strings;
// Create custom split() function.  
void customSplit(string str, char separator) {
    int startIndex = 0, endIndex = 0;
    for (int i = 0; i <= str.size(); i++) {
        
        // If we reached the end of the word or the end of the input.
        if (str[i] == separator || i == str.size()) {
            endIndex = i;
            string temp;
            temp.append(str, startIndex, endIndex - startIndex);
            strings.push_back(temp);
            startIndex = endIndex + 1;
        }
    }
}

int main () {

  std::ifstream ifs ("input.txt", std::ifstream::in);

  char c = ifs.get();
  char separator = '='; 
  bool swch = 0;

  //SIMULATION SET UP 
  float t0, t1, eps, k; 
  int grid_size, dimension;
  std::string scheme_order, iterative_method;  


  std::string temp = ""; 

  temp+=c; 

  std::string key = ""; 
  std::string value = ""; 

  while (ifs.good()) {
	  c = ifs.get();
	  if (c!='\n'){
	  temp+=c; 
	  }
	  else{
	 
	  for (int i(0); i<temp.size();i++){
	  if (temp[i]=='='){swch = 1; continue;}
		
	  if (swch){
	  value+=temp[i]; 
	  }
	  else{
		  key+=temp[i]; 
	  }

	  }
	  
	  // std::cout << key << ": " << value << "\n";  
	  
	  if (key == "T0"){
          t0 = std::stof(value);
	  std::cout << "setting t0 at: " << t0 << "\n"; 
	  }
	  else if (key == "T1"){
	  t1 = std::stof(value); 
	  std::cout << "setting t1 at: " << t1 << "\n"; 
	  }
	  else if (key == "K"){
	  k = std::stof(value); 
	  std::cout << "setting k at: " << k << "\n"; 
	  }else if (key == "TOLERANCE"){
          eps = std::stof(value);
          std::cout << "setting eps at: " << eps << "\n";
          }else if (key == "GRID_SIZE"){
          grid_size = std::stof(value);
          std::cout << "setting grid_size at: " << grid_size << "\n";
          }else if (key == "DIMENSION"){
          dimension = std::stof(value);
          std::cout << "setting dimension at: " << dimension << "\n";
          }else if (key == "SCHEME_ORDER"){
          scheme_order = value;
          std::cout << "setting scheme_order at: " << scheme_order << "\n";
          }else if (key == "ITERATIVE_METHOD"){
          iterative_method = value;
          std::cout << "setting iterative_method at: " << iterative_method << "\n";
          }
	  else{
		  std::cout << "error, keyword : " << key << " not found."; 
	  }

	  
	  
	  key = ""; 
	  value = ""; 
		
	  swch = 0; 
	  temp = ""; 
	  }
  }

  ifs.close();

  return 0;
}
