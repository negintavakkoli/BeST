// #define PROGRAM_NAME "main"

#include "../src/kmc_integrator.hpp"

#include <functional>
#include <utility>
#include <cstdlib>
#include <iostream>
#include <fstream> // Not needed unless you reimplement saving
#include <cmath>
#include <vector>
#include <algorithm>
#include <string>
// #include <jsoncpp/json/json.h> // Assuming this is no longer needed for parameters
#include <ctime>      // For seeding RNG
#include <random>   // For modern C++ RNG
#include <chrono>   // For timing (good practice)
#include <iomanip> // Required for std::setprecision


///////////////////////////////////Save file function //////////////////////////////////////////////////////


void save_field_to_csv(const std::string& filename, const std::vector<std::vector<double>>& field_data, int state_size, const std::vector<double>& sim_dt) {
    std::ofstream file(filename);

    if (file.is_open()) {
        // Write the header row
        file << "Step"<<",";
        file << "time";
        for (int i = 0; i < state_size ; ++i) {
            file << "," << i; 
        }
        file << "\n";

        // Write each step's data
        for (size_t step = 0; step < field_data.size(); ++step) {
            file << step + 1 <<","; 
                    // write dt for this step (guard if sizes differ)
            double dt = (step < sim_dt.size()) ? sim_dt[step] : 0.0;
            file << std::setprecision(5) << dt;
            
            // --- FIX IS HERE ---
            // Use 'double' or 'const auto&' to preserve floating point data
            for (double val : field_data[step]) {
                // setprecision ensures you don't lose small details (e.g. 0.00005)
                file << "," << std::setprecision(10) << val; 
            }
            file << "\n";
        }

        file.close();
        std::cout << "Field data successfully saved to " << filename << std::endl;
    } else {
        std::cerr << "Failed to open file: " << filename << std::endl;
    }
}




///////////////////////////////////Start the main //////////////////////////////////////////////////////


int main(int argc, char *argv[]) {

    BeESSS::integrators::kmc_integrator model_RD;

    std::vector<double> initial_state = { 10000, 0, 10000, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 10000, 0, 10000 };
    int field_size = 200; // 'field_size' is just an alias for state_size
    int max_number = 100;
    int NUM_COMPARTMENTS = 100;
    std::string timing_file = "Results/lattice_timing_file.csv";
 


  
    // double rate = 0.5;

    // 1. Get a direct reference to the internal state
    auto& state = model_RD.container.state;

    // 2. Create the initial state vector locally
    //std::vector<double> initial_state(field_size);

    // Use modern C++ random number generation
    //std::mt19937 gen(static_cast<unsigned int>(std::time(nullptr)));
    //std::uniform_int_distribution<int> dist(0, max_number - 1); 

    //std::cout << "Generating random initial state..." << "\n";
    //for (int i = 0; i < field_size; i++)
    //{
        // Note: Your original code put random *integers* into a *double* vector.
        // I am preserving that logic.
    //    int rand_val = dist(gen); 
    //    std::cout << "Random Value: " << rand_val << "\n"; // Uncomment for debugging
    //    initial_state[i] = static_cast<double>(rand_val); 
    //}   

    // 3. Assign the local vector to the internal state
    state = initial_state;

  
    std::cout<<"initial state:"<<'\n';
    for ( int j=0; j<field_size;j++)
    {
        std::cout << state[j] << '\t'; // Use 'state' directly
    }
    std::cout<<'\n';

  

    std::cout << "Starting KMC equilibrium run..." << '\n';  
    model_RD.eq_kmc_run(1); 




    std::vector<std::vector<double>> field_data; // To store all steps' field states
    field_data.push_back(state);
    int total_step = 250;
    int interval_step = 100;




    double prev_sim_time = model_RD.time;  
    double init_sim_time = model_RD.time;             // or 0.0 if that's correct initially
    std::vector<double> sim_dt; 
    std::vector<double> total_t;
    sim_dt.reserve(total_step);
    total_t.reserve(total_step);
    

    std::cout << "\nStarting KMC production run..." << '\n';
    for (int step = 1; step <= total_step; step ++)
    {
        auto start = std::chrono::high_resolution_clock::now();
        // 7. Use the new 'prod_kmc_run' function name
        model_RD.prod_kmc_run(interval_step);
        double curr_sim_time = model_RD.time;
        double dt = curr_sim_time - prev_sim_time;  
        double total_time = curr_sim_time - init_sim_time;    // time advanced this step
        sim_dt.push_back(dt);
        total_t.push_back(total_time);
        std::cout << "TOTAL TIME\t:" << model_RD.time <<"\n";
        prev_sim_time = curr_sim_time;
        auto stop = std::chrono::high_resolution_clock::now();
        std::chrono::duration<double> duration = stop - start;
        std::cout << "one production sample finished " << duration.count() << " seconds." << '\n';
        
        


               


        std::cout<<"number of steps:"<< (step ) <<'\n';
        for ( int j=0; j<field_size;j++)
        {
            std::cout << state[j] << '\t'; // Use 'state' directly
        }
        std::cout<<'\n';
        field_data.push_back(state);

        {
            std::ofstream csv(timing_file, std::ios::app);
            if (!csv.is_open()) {
                std::cerr << "Could not open " << timing_file << " for writing.\n";
            } else {
                // If you want a header only once, you can check file size beforehand,
                // but for now we just append rows:
                csv << NUM_COMPARTMENTS << ","          // number of compartments
                    << duration.count() << ","          // duration in ms
                    << interval_step << "\n";           // interval_step
            }
        }

    }
    std::cout<<"\nprogram executed successfully!"<<'\n';

    // ... (loop is finished) ...
    std::cout<<"\nprogram executed successfully!"<<'\n';
    std::string file_name = "Results/animation_1";

    save_field_to_csv(file_name + ".csv", field_data, field_size, total_t);

    return 0;
}