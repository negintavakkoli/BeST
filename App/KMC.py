import streamlit as st
import networkx as nx
from pyvis.network import Network
import tempfile
import json
from code_editor import code_editor

st.set_page_config(page_title="Kinetic Monte Carlo Framework", page_icon='🔢',layout="wide")
st.title("User Interface  of the Kinetic Monte Carlo Framework")



st.title("Interactive Python Editor")

content = """# Try editing this!
import networkx as nx
G = nx.Graph()
G.add_edges_from([("A","B"),("B","C")])
print(nx.to_numpy_matrix(G))
"""

response = code_editor(content, lang="python")

if st.button("Run"):
    try:
        exec(response["text"], {})
    except Exception as e:
        st.error(f"Error: {e}")
