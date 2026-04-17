import json
import numpy as np
from scipy.sparse import csr_matrix

# --- 1. PROCESS network_setup.json ---
with open('../App/network_setup.json', 'r') as f:
    # If the file content is a string-encoded JSON, use json.load
    network_data = json.load(f)



# If network_data is still a string (double-encoded), parse it again
if isinstance(network_data, str):
    network_data = json.loads(network_data)

# Extract nodes and create a mapping for matrix indices
nodes = network_data['nodes']
node_id_map = {str(node['id']): i for i, node in enumerate(nodes)}
num_nodes = len(nodes)

# Build the compartment adjacency matrix using link weights
rows, cols, weights = [], [], []
for link in network_data['links']:
    rows.append(node_id_map[str(link['source'])])
    cols.append(node_id_map[str(link['target'])])
    weights.append(link['weight'])

compartment = csr_matrix((weights, (rows, cols)), shape=(num_nodes, num_nodes))

# --- 2. PROCESS reactions.json ---
with open('../App/reactions.json', 'r') as f:
    reactions_list = json.load(f)

# Identify all unique species to define matrix columns
species_set = set()
for rxn in reactions_list:
    for item in rxn['reactants'] + rxn['products']:
        species_set.add(item['species'].strip())

# Create a consistent mapping (e.g., S=0, I=1, R=2)
species_to_idx = {name: i for i, name in enumerate(sorted(list(species_set)))}
num_species = len(species_to_idx)
num_reactions = len(reactions_list)

# Initialize reactant and product arrays
reacts_array = np.zeros((num_reactions, num_species))
products_array = np.zeros((num_reactions, num_species))

for i, rxn in enumerate(reactions_list):
    # Fill Reactants
    for r in rxn['reactants']:
        idx = species_to_idx[r['species'].strip()]
        reacts_array[i, idx] = r['coef']
    # Fill Products
    for p in rxn['products']:
        idx = species_to_idx[p['species'].strip()]
        products_array[i, idx] = p['coef']

reacts = csr_matrix(reacts_array)
products = csr_matrix(products_array)

# --- 3. UPDATE GLOBAL VARIABLES ---
num_of_spicies = num_species
num_of_compartment = num_nodes
num_of_reactions = num_reactions


print("compartment \n", compartment.toarray())
print("\n react \n", reacts.toarray())
print("\n products \n", products.toarray())