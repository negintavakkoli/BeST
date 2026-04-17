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
# from Interface_overhaul import reacts, products, compartment, rd, diffusion_rate
from scipy.sparse import lil_matrix, save_npz, csr_matrix,  vstack, hstack
from jinja2 import Environment, FileSystemLoader
from scipy.sparse import load_npz
import Interface_overhaul_2 as face
from scipy import sparse
import jinja2


data_directory = "Data/"
result_directory = "Results/"


class KMCCompiler:
    def __init__(self, reacts, products, compartment, rd, init_values):
        self.reacts = reacts
        self.products = products
        self.compartment = compartment
        self.rd = rd
        self.init_values = init_values
        self.reactions = products - reacts


###################################################################################### DATA FROM USERS ###########################################################################################
reacts = face.reacts
products = face.products
compartment = face.compartment
rd = face.rd
reactions = products -reacts
step = face.step
max_number = face.max_number
interval_step = face.interval_step
size = reacts.shape[1] * compartment.shape[1]
init_values = face.init_values
num_of_compartment = face.num_of_compartment
############################################################################################ REACTION PART #########################################################################################
# print("reactions numpy", reactions)

#for each reactions should make a process, then for each reactions should have seperate matrix
#R_1, ..., R_n


#It should be for each reactions: one matrix #of coulmn = #of particles* # of compartment, row = # of corresponding compartment 
# rate_react = np.random.rand(reacts.shape[1],1)


#Define the transition matrix
def react_transitions(reactions_vector, rd_vector):
    cols = len(reactions_vector) * len(rd_vector)
    rows = int(np.sum(rd_vector))
    matrix = np.zeros((rows, cols), dtype =int)
    row_idx = 0
    for j,p in enumerate(rd_vector):
        if p == 1:
            start_col = j*len(reactions_vector)
            matrix[row_idx, start_col: start_col + len(reactions_vector)] = np.array(reactions_vector)
            row_idx += 1
    return matrix




#######################################################SPARS


def build_block_row(react_row, rd_row):
    # Non-zeros in the diffusion row
    nz_comps = rd_row.indices           # compartments where reaction exists
    k = react_row.shape[1]             # number of species per block
    ncols = rd_row.shape[1] * k
    nrows = len(nz_comps)

    # Reaction row sparse structure
    react_cols = react_row.indices     # active species indices (0..k)
    react_vals = react_row.data        # stoichiometric values at those columns

    # Data containers for final CSR matrix
    data = []
    cols = []
    rows = []

    for r, comp in enumerate(nz_comps):
        block_start = comp * k
        # Append block entries
        for c, val in zip(react_cols, react_vals):
            rows.append(r)
            cols.append(block_start + c)
            data.append(val)

    # Construct sparse CSR matrix
    output = csr_matrix((data, (rows, cols)), shape=(nrows, ncols))
    # print("MATRIX\n",output.toarray())
    return output


def csr_nonzero_indices_per_row(mat):
    return [mat.indices[mat.indptr[i]:mat.indptr[i+1]].tolist()
            for i in range(mat.shape[0])]

def csr_negative_indices_per_row(mat):
    """
    Return list of lists of column indices where entries are < 0 for each row.
    """
    result = []
    for i in range(mat.shape[0]):
        start = mat.indptr[i]
        end = mat.indptr[i+1]
        row_cols = mat.indices[start:end]
        row_data = mat.data[start:end]
        neg_cols = [int(c) for c, val in zip(row_cols, row_data) if val < 0]
        result.append(neg_cols)
    # print("DEPEMDENSITY", result)
    return result













#Define a dictionary to store reaction names and transition matrxi
reactions_dic = {}
for i in range(rd.shape[0]):
    reaction = build_block_row(reactions[i], rd[i])
    react_matrix = - build_block_row(reacts[i], rd[i])
    number_of_transitions = reaction.shape[0]
    rate_reaction_matrix = rd[i].toarray()[0],
    rate_reaction_sparsity = [[x] for x in rd[i].indices.tolist()]
    factor_matrix = reacts[i].toarray()[0]
    factor_sparsity = [reacts[i].indices.tolist()for _ in range(number_of_transitions)]
   

    reactions_dic[f"Reaction_{i+1}"] =  {
        "transition_matrix" : reaction.toarray().tolist(),
        "transition_sparsity" : csr_negative_indices_per_row(react_matrix),
        "rate_reaction_matrix" : rate_reaction_matrix,
        "rate_reaction_sparsity" : [ rd[i].indices.tolist()],
        "factor_matrix": factor_matrix,
        "factor_sparsity" : factor_sparsity,
    }

# print("--------------------------------------------------------------------------------------------")
# print("reactions_dic = ", reactions_dic)
# print("--------------------------------------------------------------------------------------------")


formatted_reactions_dic = pprint.pformat(reactions_dic, indent=4, sort_dicts=False, compact=False, width=120, depth=20)

# print(formatted_reactions_dic)

############################################################################################ DIFFUSIN PART #########################################################################################


# For each edge should have a seperate process, so for each edge should have different matrix
def edge_tensors(compartment, reactions):
    edges = {}
    M = scipy.sparse.eye(reactions.shape[1], format='csr', dtype=int)  # ensure sparse
    # diffusion_rate = np.array(1, reaction.shape[1])
    for i in range(compartment.shape[0]):
        for j in range(compartment.shape[0]):  # full matrix (not only upper triangular)
            if i == j:
                continue
            if compartment[i, j] != 0:
                var_name = f"edge_{i+1}_to_{j+1}"
                # Build block columns
                blocks = []
                for col in range(compartment.shape[0]):
                    if col == i:
                        blocks.append(-M)
                    elif col == j:
                        blocks.append(M)
                    else:
                        blocks.append(csr_matrix((reactions.shape[1], reactions.shape[1])))  # empty block
                tensor = hstack(blocks, format="csr")
                edges[var_name] = tensor
    return edges


def get_diffusion_rate(compartment):
    diffusion_rate_dic = {}
    for i in range(compartment.shape[0]):
        for j in range(compartment.shape[0]):
            if compartment[i, j] != 0:
                var_name = f"edge_{i+1}_to_{j+1}" 
                diffusion_rate = compartment[i, j].tolist()
                diffusion_rate_dic[var_name] = diffusion_rate
    return diffusion_rate_dic






def get_state_spars_matrix(csr_matrix):
    if not sparse.isspmatrix_csr(csr_matrix):
        csr_matrix = csr_matrix.tocsr()
    mask = (csr_matrix.data == -1)
    result_indices = csr_matrix.indices[mask]
    return result_indices.reshape(-1, 1)

# diffusion_dic = edge_tensors(compartment, reactions)



# 1. Run your functions to get the separate dictionaries
tensors_dict = edge_tensors(compartment, reactions)
rates_dict = get_diffusion_rate(compartment)

diffusion_dic = {}
for key in tensors_dict:
    diffusion_dic[key] = {
        "transition_matrix": tensors_dict[key],
        "transition_sparsity": get_state_spars_matrix(tensors_dict[key]).tolist(),
        "rate_diffusion_matrix": [rates_dict.get(key) for _ in range(reactions.shape[1])],
        "rate_diffusion_sparsity": [[i] for i in range(reactions.shape[1])]
    }


formatted_diffusion_dic = pprint.pformat(diffusion_dic, indent=4, sort_dicts=False, compact=True, width=120, depth=20)

print("Diffusion_DIC", formatted_diffusion_dic)

##################################### Save Dictionary in json file, this part is added to debug the code more clearly



data = {
    "formatted_reaction_dic": formatted_reactions_dic,
    "formatted_diffusion_dic": formatted_diffusion_dic
}



with open("transition_compile.json", "w") as f:
    json.dump(data, f, indent=4)


##################### Define Process for the reactions

#Needs to define separate process for diffusion and reactions
def generate_reaction_processes(reaction_name):
    template = f"""


### The main problem is related to field.size, even though we define the field size as len(eaction/-dic...), it overwrite with the size of system

{reaction_name}_rate_reaction_matrix_field = Field(
            "{reaction_name}_rate_reaction_matrix_field", 
            "double", 
            size = len(reactions_dic["{reaction_name}"]["rate_reaction_matrix"]), 
            initial_value = reactions_dic["{reaction_name}"]["rate_reaction_matrix"])
pr.add_field({reaction_name}_rate_reaction_matrix_field)

{reaction_name}_factor_matrix_field = Field(
            "{reaction_name}_factor_matrix_field", 
            "double", 
            size = len(reactions_dic["{reaction_name}"]["factor_matrix"]), 
            initial_value = reactions_dic["{reaction_name}"]["factor_matrix"])

pr.add_field({reaction_name}_factor_matrix_field)
    
{reaction_name}_prop = Field(
        name = '{reaction_name}_prop',
        size = reactions_dic["{reaction_name}"]["transition_matrix"].shape[0],
        type = 'double',
        update = UpdateRule(
            rule_name = "{reaction_name}_update",
            state_dependency = reactions_dic["{reaction_name}"]["transition_sparsity"],
            field_dependencies = {{'{reaction_name}_rate_reaction_matrix_field': reactions_dic["{reaction_name}"]["rate_reaction_sparsity"],
                                   '{reaction_name}_factor_matrix_field': reactions_dic["{reaction_name}"]["factor_sparsity"]
                                   }},
            scheme="sparse"
            ),
            
        initialization = InitRule(
            rule_name = "{reaction_name}_init",
            state_dependency = reactions_dic["{reaction_name}"]["transition_sparsity"],
            field_dependencies = {{'{reaction_name}_rate_reaction_matrix_field': reactions_dic["{reaction_name}"]["rate_reaction_sparsity"],
                                   '{reaction_name}_factor_matrix_field': reactions_dic["{reaction_name}"]["factor_sparsity"]
                                   }},
            ),

        )
pr.create_process(reactions_dic["{reaction_name}"]["transition_matrix"], {reaction_name}_prop)
""" 
    
    return template


# reactions_process = generate_reaction_processes(diffusion_dic)
reactions_process_create = "\n".join(generate_reaction_processes(n) for n, m in reactions_dic.items())

##################### Define Process for the diffusion

def generate_diffusion_processes(diffusion_name):
    template = f"""
{diffusion_name}_rate_diffusion_matrix_field = Field(
            "{diffusion_name}_rate_diffusion_matrix_field", 
            "double", 
            size = len(diffusion_dic["{diffusion_name}"]["rate_diffusion_matrix"]), 
            initial_value = diffusion_dic["{diffusion_name}"]["rate_diffusion_matrix"])
pr.add_field({diffusion_name}_rate_diffusion_matrix_field)

{diffusion_name}_prop = Field(
        name = '{diffusion_name}_prop',
        size = diffusion_dic["{diffusion_name}"]["transition_matrix"].shape[0],
        type = 'double',
        update = UpdateRule(
            rule_name = "{diffusion_name}_update",
            state_dependency = diffusion_dic["{diffusion_name}"]["transition_sparsity"],
            field_dependencies = {{'{diffusion_name}_rate_diffusion_matrix_field' : diffusion_dic["{diffusion_name}"]["rate_diffusion_sparsity"],
            }},
            scheme="sparse"
            ),
            
        initialization = InitRule(
            rule_name = "{diffusion_name}_init",
            state_dependency = diffusion_dic["{diffusion_name}"]["transition_sparsity"],
            field_dependencies = {{'{diffusion_name}_rate_diffusion_matrix_field' : diffusion_dic["{diffusion_name}"]["rate_diffusion_sparsity"],
            }}
            

        ),
    )


pr.create_process(diffusion_dic["{diffusion_name}"]["transition_matrix"], {diffusion_name}_prop)
"""
    return template

# diffusion_process = generate_diffusion_processes(diffusion_dic)
diffusion_process_create = "\n".join(generate_diffusion_processes(n) for n, m in diffusion_dic.items())

###############################COLLECT THE RULE LIST TO CREATE KMC_RULES.CPP FILE##################################
kmc_rules = [] 

# 2. Iterate and append a dictionary to the list
for n, m in reactions_dic.items():
    kmc_rules.append({
        "type": "reaction",
        "name": n  
    })

for n, m in diffusion_dic.items():
    kmc_rules.append({
        "type": "diffusion",
        "name": n
    })


# print(kmc_rules)


if __name__ == "__main__":

############## GENERATE kmc_model_rules file


    print("Transiton", reactions_dic["Reaction_1"]["transition_matrix"])
    print("\nSparsity", reactions_dic["Reaction_1"]["transition_sparsity"])
    
    
    
    
    env = jinja2.Environment(loader=jinja2.FileSystemLoader('.'), trim_blocks=True, lstrip_blocks=True)
    template = env.get_template('kmc_model_rules.cpp.j2')
    output = template.render(rules=kmc_rules)
    with open("kmc_model_rules.cpp", "w") as f:
        f.write(output)   
    


    # Generate code_generator.py file
    file_loader = FileSystemLoader('.') 
    env = Environment(loader=file_loader)
    template_generaotr = env.get_template("code_generator.py.j2")
    generator_content = template_generaotr.render(
        size = size,
        formatted_reactions_dic = formatted_reactions_dic,
        formatted_diffusion_dic = formatted_diffusion_dic,
        reactions_process_create = reactions_process_create,
        diffusion_process_create = diffusion_process_create
    )

    with open("code_generator.py", "w") as f:
        f.write(generator_content)


    ############################ Main CPP GENERATOR ##############################################
    file_loader = FileSystemLoader('.') 
    env = Environment(loader=file_loader)
    output_filename = face.output_filename
    template_main = env.get_template("mainRD.cpp.j2")
    main_content = template_main.render(
        size = size,
        max_number = max_number,
        step = step,
        interval_step = face.interval_step,
        output_filename = output_filename,
        init_values = init_values,
        num_of_compartment = num_of_compartment,
     
    )
    with open("mainRD.cpp", "w") as f:
        f.write(main_content)










