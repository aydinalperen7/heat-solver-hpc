#!/bin/bash
input="inputs/input.txt"
inp_str=""
while IFS== read -r f1 f2
do
inp_str+=" ${f2}"
done < "$input"
echo "${inp_str}"
gcc -o heat_solver main.cpp ./creating_matrices/create_matrices_1d.cpp ./creating_matrices/create_matrices_2d.cpp ./iterative_methods/iterative_methods.cpp -lstdc++ -lm
./heat_solver ${inp_str}
