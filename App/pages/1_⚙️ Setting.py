import streamlit as st
import subprocess
import json
import matplotlib.pyplot as plt
import networkx as nx
import plotly.graph_objects as go
import numpy as np
import networkx as nx
from pyvis.network import Network
import tempfile
import random
import pandas as pd



st.set_page_config(page_title=" Setting", layout="wide")




# # Let the user set widths
# st.sidebar.header("Set Column Widths (relative ratio)")
# width1 = st.sidebar.slider("Width of Column 1", 1, 10, 3)
# width2 = st.sidebar.slider("Width of Column 2", 1, 10, 2)
# width3 = st.sidebar.slider("Width of Column 3", 1, 10, 1)

# # Create columns with user-defined widths
# col1, col2, col3 = st.columns([width1, width2, width3])


# --- Helper: random hex color ---
def random_color():
    return "#{:06x}".format(random.randint(0, 0xFFFFFF))



maincol1, maincol2, maincol3 = st.columns([1,1,1])


# --- Initialize session state ---
if "reactions" not in st.session_state:
    st.session_state.reactions = []
if "species_info" not in st.session_state:
    # Dict: species → {color, diff_rate}
    st.session_state.species_info = {}



with maincol1:



    if "reactions" not in st.session_state:
        st.session_state.reactions = []

    # --- Sidebar for reaction builder ---
    st.header("⚙️ Equation Builder")

    # Add new reaction
    if st.button("➕ Add Equation"):
        st.session_state.reactions.append({
            "reactants": [{"coef": 1, "species": "A", "color": random_color()}],
            "products": [{"coef": 1, "species": "B", "color": random_color()}],
        })
        st.rerun()


    # Show each reaction editor
    for i, reaction in enumerate(st.session_state.reactions):
        with st.expander(f"Equation {i+1}", expanded=True):
            # Reaction name
            reaction_name = st.text_input(
                f"Name (Equation {i+1})",
                value=reaction.get("name", f"Reaction {i+1}"),
                placeholder=f"Reaction {i+1}",
                key=f"reaction_name_{i}"
            )
            st.session_state.reactions[i]["name"] = reaction_name

            # Reactants
            st.markdown("**Reactants:**")
            for j, r in enumerate(reaction["reactants"]):
                reactcol1, reactcol2, reactcol3, reactcol4 = st.columns([1, 1, 1, 1])
                coef = reactcol1.number_input(
                    f"Coef (R{i}{j})", value=r["coef"], step=1, key=f"react_coef_{i}_{j}"
                )
                species = reactcol2.text_input(
                    f"Species (R{i}{j})", value=r["species"], key=f"react_species_{i}_{j}"
                )
                color = reactcol3.color_picker(
                    f"Color (R{i}{j})",
                    value=r.get("color", random_color()),  # Assign random if not set
                    key=f"react_color_{i}_{j}"
                )
                # diff_rate = reactcol4.number_input(
                #     f"Diffusion rate (R{i}{j})", value=r["diff_rate"], step=1, key=f"dif_rate_{i}_{j}"
                # )
                st.session_state.reactions[i]["reactants"][j] = {"coef": coef, "species": species, "color": color}


            if st.button(f"➕ Add Reactant {i+1}", key=f"add_react_{i}"):
                st.session_state.reactions[i]["reactants"].append({"coef": 1, "species": "", "color": random_color()})
                st.rerun()

            # Products
            st.markdown("**Products:**")
            for j, p in enumerate(reaction["products"]):
                productcol1, productcol2, productcol3, productcol4 = st.columns([1, 1, 1, 1])
                coef = productcol1.number_input(
                    f"Coef (P{i}{j})", value=p["coef"], step=1, key=f"prod_coef_{i}_{j}"
                )
                species = productcol2.text_input(
                    f"Species (P{i}{j})", value=p["species"], key=f"prod_species_{i}_{j}"
                )
                color = productcol3.color_picker(
                    f"Color (P{i}{j})",
                    value=p.get("color", random_color()),
                    key=f"prod_color_{i}_{j}"
                )
                # diff_rate = productcol4.number_input(
                #     f"Diffusion rate (P{i}{j})", value=r["diff_rate"], step=1, key=f"dif_rate_pro{i}_{j}"
                # )
                st.session_state.reactions[i]["products"][j] = {"coef": coef, "species": species, "color": color}


            if st.button(f"➕ Add Product {i+1}", key=f"add_prod_{i}"):
                st.session_state.reactions[i]["products"].append({"coef": 1, "species": "", "color": random_color()})
                st.rerun()

            # Rate constant
            # k = st.number_input(
            #     f"Rate constant (Reaction {i+1})",
            #     value=reaction["rate_constant"],
            #     key=f"k{i}"
            # )
            # st.session_state.reactions[i]["rate_constant"] = k

    # Save to JSON
    if st.button("💾 Save Reactions to JSON"):
        with open("reactions.json", "w") as f:
            json.dump(st.session_state.reactions, f, indent=4)
        st.success("Reactions saved to reactions.json")






# with maincol1:
    # st.header("⚙️ Reaction Builder")

    # # Add new reaction
    # if st.button("➕ Add Reaction"):
    #     st.session_state.reactions.append({
    #         "reactants": [{"species": "A", "diff_rate": 2}],
    #         "products": [{"species": "B", "diff_rate": 3}],
    #         "rate_constant": 1.0
    #     })
    #     # Register species in pool if missing
    #     for s, d in [("A", 2), ("B", 3)]:
    #         if s not in st.session_state.species_info:
    #             st.session_state.species_info[s] = {"color": random_color(), "diff_rate": d}
    #     st.rerun()

    # # Show each reaction editor
    # for i, reaction in enumerate(st.session_state.reactions):
    #     with st.expander(f"Reaction {i+1}", expanded=True):
    #         # Reaction name
    #         reaction_name = st.text_input(
    #             f"Reaction name",
    #             value=reaction.get("name", f"Reaction {i+1}"),
    #             placeholder=f"Reaction {i+1}",
    #             key=f"reaction_name_{i}"
    #         )
    #         st.session_state.reactions[i]["name"] = reaction_name

    #         # Reactants
    #         st.markdown("**Reactants:**")
    #         for j, r in enumerate(reaction["reactants"]):
    #             reactcol1, reactcol2 = st.columns([2, 1])

    #             species_options = list(st.session_state.species_info.keys()) + ["➕ Add new"]
    #             species_choice = reactcol1.selectbox(
    #                 f"Reactant {j+1}", 
    #                 options=species_options,
    #                 index=species_options.index(r["species"]) if r["species"] in st.session_state.species_info else len(species_options)-1,
    #                 key=f"react_species_{i}_{j}"
    #             )
    #             if species_choice == "➕ Add new":
    #                 new_species = reactcol1.text_input(f"New species for Reactant {j+1}", key=f"new_react_species_{i}_{j}")
    #                 if new_species:
    #                     if new_species not in st.session_state.species_info:
    #                         st.session_state.species_info[new_species] = {"color": random_color(), "diff_rate": 1}
    #                     species_choice = new_species

    #             diff_rate = reactcol2.number_input(
    #                 f"Diffusion rate (Reactant {j+1})", 
    #                 value=r.get("diff_rate", st.session_state.species_info.get(species_choice, {}).get("diff_rate", 1)),
    #                 step=1, 
    #                 key=f"dif_rate_{i}_{j}"
    #             )
    #             st.session_state.species_info[species_choice]["diff_rate"] = diff_rate
    #             st.session_state.reactions[i]["reactants"][j] = {"species": species_choice, "diff_rate": diff_rate}

    #         if st.button(f"➕ Add Reactant", key=f"add_react_{i}"):
    #             st.session_state.reactions[i]["reactants"].append({"species": "", "diff_rate": 1})
    #             st.rerun()

    #         # Products
    #         st.markdown("**Products:**")
    #         for j, p in enumerate(reaction["products"]):
    #             productcol1, productcol2 = st.columns([2, 1])

    #             species_options = list(st.session_state.species_info.keys()) + ["➕ Add new"]
    #             species_choice = productcol1.selectbox(
    #                 f"Product {j+1}", 
    #                 options=species_options,
    #                 index=species_options.index(p["species"]) if p["species"] in st.session_state.species_info else len(species_options)-1,
    #                 key=f"prod_species_{i}_{j}"
    #             )
    #             if species_choice == "➕ Add new":
    #                 new_species = productcol1.text_input(f"New species for Product {j+1}", key=f"new_prod_species_{i}_{j}")
    #                 if new_species:
    #                     if new_species not in st.session_state.species_info:
    #                         st.session_state.species_info[new_species] = {"color": random_color(), "diff_rate": 1}
    #                     species_choice = new_species

    #             diff_rate = productcol2.number_input(
    #                 f"Diffusion rate (Product {j+1})", 
    #                 value=p.get("diff_rate", st.session_state.species_info.get(species_choice, {}).get("diff_rate", 1)),
    #                 step=1, 
    #                 key=f"dif_rate_pro_{i}_{j}"
    #             )
    #             st.session_state.species_info[species_choice]["diff_rate"] = diff_rate
    #             st.session_state.reactions[i]["products"][j] = {"species": species_choice, "diff_rate": diff_rate}

    #         if st.button(f"➕ Add Product", key=f"add_prod_{i}"):
    #             st.session_state.reactions[i]["products"].append({"species": "", "diff_rate": 1})
    #             st.rerun()

    #         # Rate constant
    #         k = st.number_input(
    #             f"Rate constant",
    #             value=reaction["rate_constant"],
    #             key=f"k{i}"
    #         )
    #         st.session_state.reactions[i]["rate_constant"] = k

    # # Save to JSON
    # if st.button("💾 Save Reactions to JSON"):
    #     with open("reactions.json", "w") as f:
    #         json.dump(st.session_state.reactions, f, indent=4)
    #     st.success("Reactions saved to reactions.json")


# # --- Show species table on the right ---
# with maincol2:
#     st.header("📋 Species Info")
#     if st.session_state.species_info:
#         species_df = pd.DataFrame.from_dict(st.session_state.species_info, orient="index")
#         species_df.reset_index(inplace=True)
#         species_df.rename(columns={"index": "Species"}, inplace=True)
#         st.dataframe(species_df, use_container_width=True)
#     else:
#         st.info("No species defined yet.")





















with maincol2:


# Initialize session state for graph
    if "graph" not in st.session_state:
        st.session_state.graph = nx.DiGraph()

    st.title("⚙️ Network Builder")

    # --- Add Nodes ---
    st.subheader("Add Nodes and Corresponding Reactions")
    col_node, col_reaction = st.columns(2)
    with col_node:
        new_node = st.text_input("Node name:")
        if st.button("➕ Add Node"): #Add the list of reactions
            if new_node.strip():
                if new_node not in st.session_state.graph.nodes:
                    st.session_state.graph.add_node(new_node.strip())
                    st.success(f"Node '{new_node}' added.")
                else:
                    st.warning("Node already exists.")
            else:
                st.warning("Please enter a valid node name.")

    with col_reaction:
        # st.write("Reactions:",st.session_state.reactions )
        # Dropdown to select a reaction
        reaction_names = [
            reaction.get("name", f"Reaction {i+1}") 
            for i, reaction in enumerate(st.session_state.reactions)
        ]

        selected_reaction = st.selectbox(
            "🔽 Select Corresponding Reaction",
            options=reaction_names,
            index=0 if reaction_names else None
        )




    # --- Add Edges ---
    st.subheader("Add Edge")
    if len(st.session_state.graph.nodes) >= 2:
        col1, col2, col3 = st.columns(3)

        with col1:
            source = st.selectbox("Source", list(st.session_state.graph.nodes))
        with col2:
            target = st.selectbox("Target", list(st.session_state.graph.nodes))
        with col3:
            weight = st.number_input("Weight", value=1.0, step=0.5)

        if st.button("🔗 Add Edge"):
            if source != target:
                st.session_state.graph.add_edge(source, target, weight=weight)
                st.success(f"Edge {source} → {target} with weight {weight} added.")
            else:
                st.warning("Source and Target cannot be the same.")

    # --- Show Graph ---
    st.subheader("Graph Visualization")
    if st.session_state.graph.number_of_nodes() > 0:
        # Create PyVis network
        net = Network(height="500px", width="100%", directed=False)

        for node in st.session_state.graph.nodes:
            net.add_node(node, label=node)


        for u, v, data in st.session_state.graph.edges(data=True):
            net.add_edge(u, v, label=str(data.get("weight", 1)))

        # Save to temporary HTML file
        with tempfile.NamedTemporaryFile(delete=False, suffix=".html") as tmpfile:
            net.save_graph(tmpfile.name)
            html_file = tmpfile.name

        st.components.v1.html(open(html_file, 'r').read(), height=550)

    
    # --- Save & Load Graph ---
    st.subheader("Save / Load Graph")
    graph_data = nx.node_link_data(st.session_state.graph)  # convert to dict
    json_data = json.dumps(graph_data, indent=2)


            # Save JSON
    if st.button("💾 Save Network Setup to JSON"):
        with open("network_setup.json", "w") as f:
            json.dump(json_data, f)
        st.success("Saved to network_setup.json ✅")

    # st.download_button(
    #     "💾 Save Graph as JSON",
    #     data=json.dumps(json_data, indent=4),        
    #     file_name="network_graph.json",
    #     mime="application/json"
    # )

    uploaded_file = st.file_uploader("📂 Import Graph JSON", type=["json"])
    if uploaded_file is not None:
        try:
            imported = json.load(uploaded_file)
            G = nx.node_link_graph(imported)
            st.session_state.graph = G
            st.success("Graph imported successfully!")
        except Exception as e:
            st.error(f"Error importing graph: {e}")








# with maincol3:
  



#     st.title("📄 Current Reaction Setup")

#     if "reactions" not in st.session_state or not st.session_state.reactions:
#         st.info("No reactions added yet. Use the sidebar to add one.")
#     else:
#         reactions = st.session_state.reactions  # list of dicts

#         for rxn in reactions:
#             # Build reactants with MathJax colors
#             reactants_str = " + ".join([
#                 f"{r['coef'] if r['coef'] != 1 else ''}"
#                 # f"\\color[HTML]{{{r['color'][1:]}}}{{{r['species']}}}"
#                 for r in rxn["reactants"]
#             ])

#             # Build products with MathJax colors
#             products_str = " + ".join([
#                 f"{p['coef'] if p['coef'] != 1 else ''}"
#                 # f"\\color[HTML]{{{p['color'][1:]}}}{{{p['species']}}}"
#                 for p in rxn["products"]
#             ])

#             # Use diffusion rate from first reactant (adjust if needed)
#             # diff_rate = rxn["reactants"][0]["diff_rate"]

#             # Build LaTeX equation with diffusion rate inline
#             equation = f"$$ {reactants_str} \\; \\rightarrow \\; {products_str}  $$"

#             # Show reaction name + LaTeX equation
#             st.markdown(f"**{rxn['name']}**")
#             st.markdown(equation)



#     # # Save JSON
#     # if st.button("💾 Save Setup to JSON"):
#     #     with open("reaction_setup.json", "w") as f:
#     #         json.dump(st.session_state.reactions, f, indent=4)
#     #     st.success("Saved to reaction_setup.json ✅")


















# # --- Main page: show preview ---
# st.subheader("📄 Current Reaction Setup")
# if st.session_state.reactions:
#     st.json(st.session_state.reactions)
# else:
#     st.info("No reactions added yet. Use the sidebar to add one.")
