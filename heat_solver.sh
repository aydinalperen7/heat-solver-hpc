#!/bin/bash
input="inputs/input.txt"
inp_str=""
while IFS== read -r f1 f2
do
inp_str+=" ${f2}"
done < "$input"
# echo "${inp_str}"
dim_=$(sed '5q;d' $input )
dim=${dim_: -1}
if [ $dim -eq "1" ]
then
echo "Working on 1D case."
echo "${inp_str}"
gcc -o main1d main.cpp ./creating_matrices/create_matrices_1d.cpp ./iterative_methods/iterative_methods.cpp -lstdc++
./main1d ${inp_str}
elif [ $dim -eq 2 ]
then 
echo "Working on 2D case."
gcc -o main2d solver_2d_main.cpp -lstdc++
./main2d ${inp_str}
fi 
