#!/bin/bash
input="input.txt"
inp_str=""
while IFS== read -r f1 f2
do
inp_str+=" ${f2}"
done < "$input"
# echo "${inp_str}"

gcc -o main1d main.cpp -lstdc++
./main1d ${inp_str}
