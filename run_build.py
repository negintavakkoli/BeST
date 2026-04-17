from core.Compile import KMCCompiler
from examples.Interface_overhaul_2 import reacts, products, compartment, rd, init_values

# 1. Initialize the compiler with your model data
compiler = KMCCompiler(reacts, products, compartment, rd, init_values)

# 2. Generate the C++ and Python files
compiler.generate_all() 

print("Build complete! You can now compile mainRD.cpp")