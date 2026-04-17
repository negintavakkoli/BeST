cd ../interface
python3 Compile.py 
python3 code_generator.py
h5c++ mainRD.cpp -std=c++20 -O3 -o RD
./RD
python3 plot_generator.py