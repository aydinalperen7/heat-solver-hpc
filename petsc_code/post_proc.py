import numpy as np

import numpy as np

# Open the file in read mode
file_path = 'x.dat'  # replace with the actual path to your file
with open(file_path, 'r') as file:
    # Read lines from the file
    lines = file.read().splitlines() 
# Convert the lines to a NumPy array)
data_array = np.array([float(line.strip()) for line in lines[2:]])

# Print or use the array as needed
print(data_array.shape)
np.save('data100.npy', data_array)

