#!/usr/bin/env python3
import numpy as np
import scipy.sparse
from scipy.sparse import diags
# from kmc_project import Project
from scipy.special import erfc
import scipy as sp
import random
import json
import copy
import logging
import matplotlib.pyplot as plt
import math
import pprint
from scipy.sparse import lil_matrix, csr_matrix
import os
import math





###################################################################################### DATA FROM USERS ###########################################################################################
'''
REACTION:

How to define a chemical equation:
- We need a matrix for left-side and a matrix for the right-side of the equation.
- The number of columns in both metrices is equal to the whole spcies in the equations.
- The number of rows in both also are equal to the number of equation.
- For instance: for such a equations we have:
1. A + 2B --> C
2. B + 2C --> B + C
3. D + 2A --> 4D

left-side matrix or reacts:
[1 2 0 0
 0 1 2 0
 2 0 0 -3]

Right-side matrix or products:
[0 0 1 0
 0 1 1 0
 0 0 0 4]

 
 DIFFUSION:

Also, we need to define how different parts related together:
For instance, if we have 4 parts, we need a (0, 1) 4*4 matrix, in which every 1 element emply to connection and each 0 elements, 
emply to disconnection between parts.

1 ---- 2
.      | 
  .    | 
    .  | 
4     .3

The corresponding matrix for such a graph, would be(In this stage, we consider non-direction connection, later make it directional):
[0 1 1 0
 1 0 1 0
 1 1 0 0
 0 0 0 0]


 REACTION-DIFFUSION:

 In this part, we need to define that in each node, which equation is activate. So we have a matrix:
 - number of column: number of nodes(parts)
 - number of rows: number of spices
Each 1, element in the matrix imply active equation in each node, and zero element non-active ones
    1 2 3 4
R_1 1 1 1 0
R_2 1 1 1 0
R_3 0 1 0 1

Here we define these number to claify the strucute of matrices

N : number of spieces
M : number of conpartment
K : number of reactions
    

'''

#Reacts
'''
The reacts matrix should be a k*N matrix, in each row define the number of reacts
'''
# reacts = np.array([[2, 16, 0, 0], [1, 2, 0, 0], [0, 1, 2, 0], [2, 0, 0, 3] ])

# reacts = np.array([[1, 1, 0], [0, 1, 0]]) #SIR
reacts = np.array([[1, 1], [0, 1], [1, 0]])
reacts = csr_matrix(reacts)

#Product
'''
The products matrix should be a k*N matrix, in each row define the number of products
'''
# products = np.array([[0, 3, 0, 2], [0, 0, 1, 0], [0, 1, 1, 0], [0, 0, 0, 4]] )

# products = np.array([[2, 0, 0], [0, 0, 1]]) #SIR
products = np.array([[2, 0], [0, 2], [0, 0]])
products = csr_matrix(products)
print(type(products))
#compartment
'''
The compartment matrix should be a M*M boolian matrix to set connection between each nodes, make it with rate inside
'''


def grid_graph_csr(M, N):
    edges = []

    def node(i, j):
        return i * N + j

    for i in range(M):
        for j in range(N):
            u = node(i, j)

            # Up
            if i > 0:
                edges.append((u, node(i - 1, j)))
            # Down
            if i < M - 1:
                edges.append((u, node(i + 1, j)))
            # Left
            if j > 0:
                edges.append((u, node(i, j - 1)))
            # Right
            if j < N - 1:
                edges.append((u, node(i, j + 1)))

    # Convert edge list to CSR
    row = np.array([u for (u, v) in edges])
    col = np.array([v for (u, v) in edges])
    data = np.full(len(edges), 0.00001)

    A = csr_matrix((data, (row, col)), shape=(M*N, M*N))
    return A



compartment = grid_graph_csr(10, 10)



# Read from environment variables (or use defaults)
# num_of_compartment = int(os.getenv("N_COMPARTMENTS", "4"))
# output_filename = os.getenv("OUTPUT_FILENAME", f"comp_{num_of_compartment}")




# compartment = np.array([ [0, 1 , 1, 0], [1, 0, 1, 0], [1, 1, 0, 0], [0, 0, 0, 0]])
# compartment = np.array([[0, 10, 1], [1, 0, 1], [1, 1, 0]])
# compartment = np.array([[0, 1 , 1, 0], [1, 0, 1, 0], [1, 1, 0, 0], [0, 0, 0, 0]])
# compartment = [[ 1]]
num_of_compartment = 5

# csr = diags([0.0001, 0.0001], offsets=[-1, 1], shape=(5, 5), format='csr')
# print(csr.toarray())
# compartment = csr_matrix((num_of_compartment,num_of_compartment), dtype=float)
# compartment[:] = 0.5
# compartment.setdiag(0)
# compartment = diags([0.0001, 0.0001], offsets=[-1, 1], shape=(num_of_compartment, num_of_compartment), format='csr')
# print("compartment", compartment.toarray())



###If we need sparse matrix #######

num_of_spicies = reacts.shape[1]
num_of_reactions = reacts.shape[0]


# nume_of_compartment = 5
# compartment = csr_matrix((nume_of_compartment, nume_of_compartment), dtype=int)
# compartment[1:3, 1:] = 1


rd = csr_matrix((reacts.shape[0], compartment.shape[0]), dtype=float)
i = num_of_compartment
# rd[0, 0:i] = 1
# rd[1, 0:i] = 0.1


rd[0, 0:i] = 0.001 #A+B -> 2A 
rd[1, 0:i] = 0.1 #B -> 2B
rd[2, 0:i] = 0.1 # A -> 0
# print("RD",rd.toarray())
# rd[2,4] = 0.8
# print("rd", rd.toarray()) 
# rd = np.array([[0.1, 2, 3, 4], [1, 1, 1, 0], [1, 1, 1, 0], [0, 1, 0, 1]])
# rd = np.array([[100, 100, 10], [10, 10, 10], [10, 10, 10]])
# rd[:] = 10
# rd = csr_matrix(rd)
interval_step = 100
step = 250
max_number = 100
output_filename = "animation_1"

# init_values = [20, 200] * num_of_compartment
# init_values = [5000, 5000, 3000] * num_of_compartment

init_values = [10000, 0, 10000, 0] + [0] * 92 + [0, 10000, 0, 10000] 

# reaction_rate = [[x] for x in randomize_ones(rd[i])]
# diffusion_rate = np.random.rand(reacts.shape[1]*compartment.shape[1], 1) #number of spices * number of edges
# diffusion_rate = np.array([100, 1, 1, 1, 1, 1])
# def get_time(time):
#     return time


# def get_timescale(timescale):
#     return timescale


# def get_step(step):
#     return step

# def get_reaction_rate(matrix):
#     return matrix

# def get_diffusion_rate(matrix):
#     return matrix


if __name__ == "__main__":
  # print("SPIECES", num_of_spicies)
  print("init_values", init_values)
  print("COMPATMRNT:\n", compartment.toarray())
  print("RD:\n", rd.toarray())
  print("INIT_VALUE", len(init_values))

  # indices = [rd.nonzero()[0].tolist()]
  # print(indices)


