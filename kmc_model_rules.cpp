#pragma once

#include <cmath>
#include <vector>
#include <iostream>

// --- Convenience Type Aliases ---
using double_1d = std::vector<double>;
using double_2d = std::vector<std::vector<double>>;
using int_1d = std::vector<int>;
using int_2d = std::vector<std::vector<int>>;

// --- User-Defined KMC Update Rules ---



inline void Reaction_1_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& Reaction_1_prop,
const double_2d& Reaction_1_rate_reaction_matrix_field,
                                    const double_2d& Reaction_1_factor_matrix_field,
const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Reaction Logic ---
  
        int factor = 1;
        double all_comb = 1;
        double numerator = 1;
        double denominator = 1;
        double rate = 1;
        int comb = 1;
        static const double factorial[11] = {1, 1, 2, 6, 24, 120, 720, 5040, 40320, 362880, 3628800};


        for (size_t i = 0; i < n_targets; ++i) {

          rate = Reaction_1_rate_reaction_matrix_field[i][0];
          all_comb = 1;



          for (int j = 0; j < Reaction_1_factor_matrix_field[i].size(); ++j) {
            factor = Reaction_1_factor_matrix_field[i][j];
            if (input_states[i][j] < factor) {
                all_comb = 0;
                break; 
            }
            numerator = 1;

            if (factor <= 10) {          
              for (int k = 0; k < factor ; ++k){
                numerator *= (input_states[i][j] - k);
             }
             comb = numerator / factorial[factor];
            } else {
                // Calculate factorial for large factor
                denominator = 1.0;
                for (int k = 0; k < factor; ++k) {
                    numerator *= (input_states[i][j] - k);
                    denominator *= (factor - k);
                }
                comb = numerator / denominator;
            }
            
            all_comb *= comb;
            }

            Reaction_1_prop[i] = rate * all_comb;
        
        


 
          }
    }


inline void Reaction_1_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& Reaction_1_prop,
const double_2d& Reaction_1_rate_reaction_matrix_field,
                                    const double_2d& Reaction_1_factor_matrix_field,
const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Reaction Logic ---
  
        int factor = 1;
        double all_comb = 1;
        double numerator = 1;
        double denominator = 1;
        double rate = 1;
        int comb = 1;
        static const double factorial[11] = {1, 1, 2, 6, 24, 120, 720, 5040, 40320, 362880, 3628800};


        for (size_t i = 0; i < n_targets; ++i) {

          rate = Reaction_1_rate_reaction_matrix_field[i][0];
          all_comb = 1;



          for (int j = 0; j < Reaction_1_factor_matrix_field[i].size(); ++j) {
            factor = Reaction_1_factor_matrix_field[i][j];
            if (input_states[i][j] < factor) {
                all_comb = 0;
                break; 
            }
            numerator = 1;

            if (factor <= 10) {          
              for (int k = 0; k < factor ; ++k){
                numerator *= (input_states[i][j] - k);
             }
             comb = numerator / factorial[factor];
            } else {
                // Calculate factorial for large factor
                denominator = 1.0;
                for (int k = 0; k < factor; ++k) {
                    numerator *= (input_states[i][j] - k);
                    denominator *= (factor - k);
                }
                comb = numerator / denominator;
            }
            
            all_comb *= comb;
            }

            Reaction_1_prop[i] = rate * all_comb;
        
        


 
          }
    }



inline void Reaction_2_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& Reaction_2_prop,
const double_2d& Reaction_2_rate_reaction_matrix_field,
                                    const double_2d& Reaction_2_factor_matrix_field,
const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Reaction Logic ---
  
        int factor = 1;
        double all_comb = 1;
        double numerator = 1;
        double denominator = 1;
        double rate = 1;
        int comb = 1;
        static const double factorial[11] = {1, 1, 2, 6, 24, 120, 720, 5040, 40320, 362880, 3628800};


        for (size_t i = 0; i < n_targets; ++i) {

          rate = Reaction_2_rate_reaction_matrix_field[i][0];
          all_comb = 1;



          for (int j = 0; j < Reaction_2_factor_matrix_field[i].size(); ++j) {
            factor = Reaction_2_factor_matrix_field[i][j];
            if (input_states[i][j] < factor) {
                all_comb = 0;
                break; 
            }
            numerator = 1;

            if (factor <= 10) {          
              for (int k = 0; k < factor ; ++k){
                numerator *= (input_states[i][j] - k);
             }
             comb = numerator / factorial[factor];
            } else {
                // Calculate factorial for large factor
                denominator = 1.0;
                for (int k = 0; k < factor; ++k) {
                    numerator *= (input_states[i][j] - k);
                    denominator *= (factor - k);
                }
                comb = numerator / denominator;
            }
            
            all_comb *= comb;
            }

            Reaction_2_prop[i] = rate * all_comb;
        
        


 
          }
    }


inline void Reaction_2_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& Reaction_2_prop,
const double_2d& Reaction_2_rate_reaction_matrix_field,
                                    const double_2d& Reaction_2_factor_matrix_field,
const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Reaction Logic ---
  
        int factor = 1;
        double all_comb = 1;
        double numerator = 1;
        double denominator = 1;
        double rate = 1;
        int comb = 1;
        static const double factorial[11] = {1, 1, 2, 6, 24, 120, 720, 5040, 40320, 362880, 3628800};


        for (size_t i = 0; i < n_targets; ++i) {

          rate = Reaction_2_rate_reaction_matrix_field[i][0];
          all_comb = 1;



          for (int j = 0; j < Reaction_2_factor_matrix_field[i].size(); ++j) {
            factor = Reaction_2_factor_matrix_field[i][j];
            if (input_states[i][j] < factor) {
                all_comb = 0;
                break; 
            }
            numerator = 1;

            if (factor <= 10) {          
              for (int k = 0; k < factor ; ++k){
                numerator *= (input_states[i][j] - k);
             }
             comb = numerator / factorial[factor];
            } else {
                // Calculate factorial for large factor
                denominator = 1.0;
                for (int k = 0; k < factor; ++k) {
                    numerator *= (input_states[i][j] - k);
                    denominator *= (factor - k);
                }
                comb = numerator / denominator;
            }
            
            all_comb *= comb;
            }

            Reaction_2_prop[i] = rate * all_comb;
        
        


 
          }
    }



inline void Reaction_3_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& Reaction_3_prop,
const double_2d& Reaction_3_rate_reaction_matrix_field,
                                    const double_2d& Reaction_3_factor_matrix_field,
const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Reaction Logic ---
  
        int factor = 1;
        double all_comb = 1;
        double numerator = 1;
        double denominator = 1;
        double rate = 1;
        int comb = 1;
        static const double factorial[11] = {1, 1, 2, 6, 24, 120, 720, 5040, 40320, 362880, 3628800};


        for (size_t i = 0; i < n_targets; ++i) {

          rate = Reaction_3_rate_reaction_matrix_field[i][0];
          all_comb = 1;



          for (int j = 0; j < Reaction_3_factor_matrix_field[i].size(); ++j) {
            factor = Reaction_3_factor_matrix_field[i][j];
            if (input_states[i][j] < factor) {
                all_comb = 0;
                break; 
            }
            numerator = 1;

            if (factor <= 10) {          
              for (int k = 0; k < factor ; ++k){
                numerator *= (input_states[i][j] - k);
             }
             comb = numerator / factorial[factor];
            } else {
                // Calculate factorial for large factor
                denominator = 1.0;
                for (int k = 0; k < factor; ++k) {
                    numerator *= (input_states[i][j] - k);
                    denominator *= (factor - k);
                }
                comb = numerator / denominator;
            }
            
            all_comb *= comb;
            }

            Reaction_3_prop[i] = rate * all_comb;
        
        


 
          }
    }


inline void Reaction_3_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& Reaction_3_prop,
const double_2d& Reaction_3_rate_reaction_matrix_field,
                                    const double_2d& Reaction_3_factor_matrix_field,
const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Reaction Logic ---
  
        int factor = 1;
        double all_comb = 1;
        double numerator = 1;
        double denominator = 1;
        double rate = 1;
        int comb = 1;
        static const double factorial[11] = {1, 1, 2, 6, 24, 120, 720, 5040, 40320, 362880, 3628800};


        for (size_t i = 0; i < n_targets; ++i) {

          rate = Reaction_3_rate_reaction_matrix_field[i][0];
          all_comb = 1;



          for (int j = 0; j < Reaction_3_factor_matrix_field[i].size(); ++j) {
            factor = Reaction_3_factor_matrix_field[i][j];
            if (input_states[i][j] < factor) {
                all_comb = 0;
                break; 
            }
            numerator = 1;

            if (factor <= 10) {          
              for (int k = 0; k < factor ; ++k){
                numerator *= (input_states[i][j] - k);
             }
             comb = numerator / factorial[factor];
            } else {
                // Calculate factorial for large factor
                denominator = 1.0;
                for (int k = 0; k < factor; ++k) {
                    numerator *= (input_states[i][j] - k);
                    denominator *= (factor - k);
                }
                comb = numerator / denominator;
            }
            
            all_comb *= comb;
            }

            Reaction_3_prop[i] = rate * all_comb;
        
        


 
          }
    }



inline void edge_1_to_2_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_1_to_2_prop,
const double_2d& edge_1_to_2_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_1_to_2_prop[i] = edge_1_to_2_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_1_to_2_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_1_to_2_prop,
const double_2d& edge_1_to_2_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_1_to_2_prop[i] = edge_1_to_2_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_1_to_11_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_1_to_11_prop,
const double_2d& edge_1_to_11_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_1_to_11_prop[i] = edge_1_to_11_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_1_to_11_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_1_to_11_prop,
const double_2d& edge_1_to_11_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_1_to_11_prop[i] = edge_1_to_11_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_2_to_1_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_2_to_1_prop,
const double_2d& edge_2_to_1_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_2_to_1_prop[i] = edge_2_to_1_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_2_to_1_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_2_to_1_prop,
const double_2d& edge_2_to_1_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_2_to_1_prop[i] = edge_2_to_1_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_2_to_3_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_2_to_3_prop,
const double_2d& edge_2_to_3_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_2_to_3_prop[i] = edge_2_to_3_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_2_to_3_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_2_to_3_prop,
const double_2d& edge_2_to_3_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_2_to_3_prop[i] = edge_2_to_3_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_2_to_12_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_2_to_12_prop,
const double_2d& edge_2_to_12_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_2_to_12_prop[i] = edge_2_to_12_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_2_to_12_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_2_to_12_prop,
const double_2d& edge_2_to_12_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_2_to_12_prop[i] = edge_2_to_12_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_3_to_2_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_3_to_2_prop,
const double_2d& edge_3_to_2_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_3_to_2_prop[i] = edge_3_to_2_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_3_to_2_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_3_to_2_prop,
const double_2d& edge_3_to_2_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_3_to_2_prop[i] = edge_3_to_2_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_3_to_4_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_3_to_4_prop,
const double_2d& edge_3_to_4_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_3_to_4_prop[i] = edge_3_to_4_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_3_to_4_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_3_to_4_prop,
const double_2d& edge_3_to_4_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_3_to_4_prop[i] = edge_3_to_4_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_3_to_13_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_3_to_13_prop,
const double_2d& edge_3_to_13_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_3_to_13_prop[i] = edge_3_to_13_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_3_to_13_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_3_to_13_prop,
const double_2d& edge_3_to_13_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_3_to_13_prop[i] = edge_3_to_13_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_4_to_3_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_4_to_3_prop,
const double_2d& edge_4_to_3_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_4_to_3_prop[i] = edge_4_to_3_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_4_to_3_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_4_to_3_prop,
const double_2d& edge_4_to_3_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_4_to_3_prop[i] = edge_4_to_3_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_4_to_5_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_4_to_5_prop,
const double_2d& edge_4_to_5_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_4_to_5_prop[i] = edge_4_to_5_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_4_to_5_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_4_to_5_prop,
const double_2d& edge_4_to_5_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_4_to_5_prop[i] = edge_4_to_5_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_4_to_14_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_4_to_14_prop,
const double_2d& edge_4_to_14_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_4_to_14_prop[i] = edge_4_to_14_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_4_to_14_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_4_to_14_prop,
const double_2d& edge_4_to_14_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_4_to_14_prop[i] = edge_4_to_14_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_5_to_4_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_5_to_4_prop,
const double_2d& edge_5_to_4_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_5_to_4_prop[i] = edge_5_to_4_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_5_to_4_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_5_to_4_prop,
const double_2d& edge_5_to_4_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_5_to_4_prop[i] = edge_5_to_4_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_5_to_6_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_5_to_6_prop,
const double_2d& edge_5_to_6_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_5_to_6_prop[i] = edge_5_to_6_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_5_to_6_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_5_to_6_prop,
const double_2d& edge_5_to_6_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_5_to_6_prop[i] = edge_5_to_6_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_5_to_15_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_5_to_15_prop,
const double_2d& edge_5_to_15_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_5_to_15_prop[i] = edge_5_to_15_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_5_to_15_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_5_to_15_prop,
const double_2d& edge_5_to_15_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_5_to_15_prop[i] = edge_5_to_15_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_6_to_5_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_6_to_5_prop,
const double_2d& edge_6_to_5_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_6_to_5_prop[i] = edge_6_to_5_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_6_to_5_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_6_to_5_prop,
const double_2d& edge_6_to_5_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_6_to_5_prop[i] = edge_6_to_5_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_6_to_7_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_6_to_7_prop,
const double_2d& edge_6_to_7_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_6_to_7_prop[i] = edge_6_to_7_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_6_to_7_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_6_to_7_prop,
const double_2d& edge_6_to_7_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_6_to_7_prop[i] = edge_6_to_7_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_6_to_16_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_6_to_16_prop,
const double_2d& edge_6_to_16_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_6_to_16_prop[i] = edge_6_to_16_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_6_to_16_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_6_to_16_prop,
const double_2d& edge_6_to_16_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_6_to_16_prop[i] = edge_6_to_16_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_7_to_6_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_7_to_6_prop,
const double_2d& edge_7_to_6_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_7_to_6_prop[i] = edge_7_to_6_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_7_to_6_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_7_to_6_prop,
const double_2d& edge_7_to_6_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_7_to_6_prop[i] = edge_7_to_6_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_7_to_8_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_7_to_8_prop,
const double_2d& edge_7_to_8_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_7_to_8_prop[i] = edge_7_to_8_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_7_to_8_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_7_to_8_prop,
const double_2d& edge_7_to_8_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_7_to_8_prop[i] = edge_7_to_8_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_7_to_17_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_7_to_17_prop,
const double_2d& edge_7_to_17_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_7_to_17_prop[i] = edge_7_to_17_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_7_to_17_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_7_to_17_prop,
const double_2d& edge_7_to_17_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_7_to_17_prop[i] = edge_7_to_17_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_8_to_7_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_8_to_7_prop,
const double_2d& edge_8_to_7_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_8_to_7_prop[i] = edge_8_to_7_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_8_to_7_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_8_to_7_prop,
const double_2d& edge_8_to_7_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_8_to_7_prop[i] = edge_8_to_7_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_8_to_9_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_8_to_9_prop,
const double_2d& edge_8_to_9_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_8_to_9_prop[i] = edge_8_to_9_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_8_to_9_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_8_to_9_prop,
const double_2d& edge_8_to_9_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_8_to_9_prop[i] = edge_8_to_9_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_8_to_18_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_8_to_18_prop,
const double_2d& edge_8_to_18_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_8_to_18_prop[i] = edge_8_to_18_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_8_to_18_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_8_to_18_prop,
const double_2d& edge_8_to_18_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_8_to_18_prop[i] = edge_8_to_18_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_9_to_8_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_9_to_8_prop,
const double_2d& edge_9_to_8_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_9_to_8_prop[i] = edge_9_to_8_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_9_to_8_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_9_to_8_prop,
const double_2d& edge_9_to_8_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_9_to_8_prop[i] = edge_9_to_8_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_9_to_10_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_9_to_10_prop,
const double_2d& edge_9_to_10_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_9_to_10_prop[i] = edge_9_to_10_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_9_to_10_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_9_to_10_prop,
const double_2d& edge_9_to_10_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_9_to_10_prop[i] = edge_9_to_10_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_9_to_19_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_9_to_19_prop,
const double_2d& edge_9_to_19_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_9_to_19_prop[i] = edge_9_to_19_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_9_to_19_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_9_to_19_prop,
const double_2d& edge_9_to_19_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_9_to_19_prop[i] = edge_9_to_19_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_10_to_9_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_10_to_9_prop,
const double_2d& edge_10_to_9_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_10_to_9_prop[i] = edge_10_to_9_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_10_to_9_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_10_to_9_prop,
const double_2d& edge_10_to_9_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_10_to_9_prop[i] = edge_10_to_9_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_10_to_20_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_10_to_20_prop,
const double_2d& edge_10_to_20_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_10_to_20_prop[i] = edge_10_to_20_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_10_to_20_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_10_to_20_prop,
const double_2d& edge_10_to_20_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_10_to_20_prop[i] = edge_10_to_20_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_11_to_1_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_11_to_1_prop,
const double_2d& edge_11_to_1_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_11_to_1_prop[i] = edge_11_to_1_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_11_to_1_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_11_to_1_prop,
const double_2d& edge_11_to_1_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_11_to_1_prop[i] = edge_11_to_1_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_11_to_12_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_11_to_12_prop,
const double_2d& edge_11_to_12_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_11_to_12_prop[i] = edge_11_to_12_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_11_to_12_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_11_to_12_prop,
const double_2d& edge_11_to_12_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_11_to_12_prop[i] = edge_11_to_12_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_11_to_21_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_11_to_21_prop,
const double_2d& edge_11_to_21_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_11_to_21_prop[i] = edge_11_to_21_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_11_to_21_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_11_to_21_prop,
const double_2d& edge_11_to_21_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_11_to_21_prop[i] = edge_11_to_21_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_12_to_2_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_12_to_2_prop,
const double_2d& edge_12_to_2_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_12_to_2_prop[i] = edge_12_to_2_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_12_to_2_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_12_to_2_prop,
const double_2d& edge_12_to_2_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_12_to_2_prop[i] = edge_12_to_2_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_12_to_11_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_12_to_11_prop,
const double_2d& edge_12_to_11_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_12_to_11_prop[i] = edge_12_to_11_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_12_to_11_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_12_to_11_prop,
const double_2d& edge_12_to_11_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_12_to_11_prop[i] = edge_12_to_11_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_12_to_13_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_12_to_13_prop,
const double_2d& edge_12_to_13_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_12_to_13_prop[i] = edge_12_to_13_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_12_to_13_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_12_to_13_prop,
const double_2d& edge_12_to_13_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_12_to_13_prop[i] = edge_12_to_13_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_12_to_22_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_12_to_22_prop,
const double_2d& edge_12_to_22_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_12_to_22_prop[i] = edge_12_to_22_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_12_to_22_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_12_to_22_prop,
const double_2d& edge_12_to_22_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_12_to_22_prop[i] = edge_12_to_22_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_13_to_3_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_13_to_3_prop,
const double_2d& edge_13_to_3_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_13_to_3_prop[i] = edge_13_to_3_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_13_to_3_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_13_to_3_prop,
const double_2d& edge_13_to_3_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_13_to_3_prop[i] = edge_13_to_3_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_13_to_12_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_13_to_12_prop,
const double_2d& edge_13_to_12_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_13_to_12_prop[i] = edge_13_to_12_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_13_to_12_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_13_to_12_prop,
const double_2d& edge_13_to_12_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_13_to_12_prop[i] = edge_13_to_12_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_13_to_14_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_13_to_14_prop,
const double_2d& edge_13_to_14_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_13_to_14_prop[i] = edge_13_to_14_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_13_to_14_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_13_to_14_prop,
const double_2d& edge_13_to_14_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_13_to_14_prop[i] = edge_13_to_14_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_13_to_23_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_13_to_23_prop,
const double_2d& edge_13_to_23_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_13_to_23_prop[i] = edge_13_to_23_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_13_to_23_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_13_to_23_prop,
const double_2d& edge_13_to_23_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_13_to_23_prop[i] = edge_13_to_23_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_14_to_4_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_14_to_4_prop,
const double_2d& edge_14_to_4_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_14_to_4_prop[i] = edge_14_to_4_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_14_to_4_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_14_to_4_prop,
const double_2d& edge_14_to_4_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_14_to_4_prop[i] = edge_14_to_4_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_14_to_13_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_14_to_13_prop,
const double_2d& edge_14_to_13_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_14_to_13_prop[i] = edge_14_to_13_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_14_to_13_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_14_to_13_prop,
const double_2d& edge_14_to_13_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_14_to_13_prop[i] = edge_14_to_13_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_14_to_15_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_14_to_15_prop,
const double_2d& edge_14_to_15_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_14_to_15_prop[i] = edge_14_to_15_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_14_to_15_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_14_to_15_prop,
const double_2d& edge_14_to_15_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_14_to_15_prop[i] = edge_14_to_15_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_14_to_24_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_14_to_24_prop,
const double_2d& edge_14_to_24_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_14_to_24_prop[i] = edge_14_to_24_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_14_to_24_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_14_to_24_prop,
const double_2d& edge_14_to_24_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_14_to_24_prop[i] = edge_14_to_24_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_15_to_5_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_15_to_5_prop,
const double_2d& edge_15_to_5_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_15_to_5_prop[i] = edge_15_to_5_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_15_to_5_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_15_to_5_prop,
const double_2d& edge_15_to_5_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_15_to_5_prop[i] = edge_15_to_5_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_15_to_14_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_15_to_14_prop,
const double_2d& edge_15_to_14_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_15_to_14_prop[i] = edge_15_to_14_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_15_to_14_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_15_to_14_prop,
const double_2d& edge_15_to_14_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_15_to_14_prop[i] = edge_15_to_14_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_15_to_16_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_15_to_16_prop,
const double_2d& edge_15_to_16_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_15_to_16_prop[i] = edge_15_to_16_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_15_to_16_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_15_to_16_prop,
const double_2d& edge_15_to_16_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_15_to_16_prop[i] = edge_15_to_16_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_15_to_25_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_15_to_25_prop,
const double_2d& edge_15_to_25_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_15_to_25_prop[i] = edge_15_to_25_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_15_to_25_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_15_to_25_prop,
const double_2d& edge_15_to_25_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_15_to_25_prop[i] = edge_15_to_25_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_16_to_6_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_16_to_6_prop,
const double_2d& edge_16_to_6_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_16_to_6_prop[i] = edge_16_to_6_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_16_to_6_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_16_to_6_prop,
const double_2d& edge_16_to_6_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_16_to_6_prop[i] = edge_16_to_6_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_16_to_15_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_16_to_15_prop,
const double_2d& edge_16_to_15_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_16_to_15_prop[i] = edge_16_to_15_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_16_to_15_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_16_to_15_prop,
const double_2d& edge_16_to_15_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_16_to_15_prop[i] = edge_16_to_15_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_16_to_17_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_16_to_17_prop,
const double_2d& edge_16_to_17_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_16_to_17_prop[i] = edge_16_to_17_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_16_to_17_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_16_to_17_prop,
const double_2d& edge_16_to_17_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_16_to_17_prop[i] = edge_16_to_17_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_16_to_26_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_16_to_26_prop,
const double_2d& edge_16_to_26_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_16_to_26_prop[i] = edge_16_to_26_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_16_to_26_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_16_to_26_prop,
const double_2d& edge_16_to_26_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_16_to_26_prop[i] = edge_16_to_26_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_17_to_7_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_17_to_7_prop,
const double_2d& edge_17_to_7_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_17_to_7_prop[i] = edge_17_to_7_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_17_to_7_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_17_to_7_prop,
const double_2d& edge_17_to_7_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_17_to_7_prop[i] = edge_17_to_7_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_17_to_16_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_17_to_16_prop,
const double_2d& edge_17_to_16_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_17_to_16_prop[i] = edge_17_to_16_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_17_to_16_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_17_to_16_prop,
const double_2d& edge_17_to_16_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_17_to_16_prop[i] = edge_17_to_16_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_17_to_18_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_17_to_18_prop,
const double_2d& edge_17_to_18_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_17_to_18_prop[i] = edge_17_to_18_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_17_to_18_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_17_to_18_prop,
const double_2d& edge_17_to_18_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_17_to_18_prop[i] = edge_17_to_18_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_17_to_27_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_17_to_27_prop,
const double_2d& edge_17_to_27_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_17_to_27_prop[i] = edge_17_to_27_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_17_to_27_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_17_to_27_prop,
const double_2d& edge_17_to_27_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_17_to_27_prop[i] = edge_17_to_27_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_18_to_8_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_18_to_8_prop,
const double_2d& edge_18_to_8_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_18_to_8_prop[i] = edge_18_to_8_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_18_to_8_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_18_to_8_prop,
const double_2d& edge_18_to_8_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_18_to_8_prop[i] = edge_18_to_8_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_18_to_17_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_18_to_17_prop,
const double_2d& edge_18_to_17_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_18_to_17_prop[i] = edge_18_to_17_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_18_to_17_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_18_to_17_prop,
const double_2d& edge_18_to_17_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_18_to_17_prop[i] = edge_18_to_17_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_18_to_19_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_18_to_19_prop,
const double_2d& edge_18_to_19_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_18_to_19_prop[i] = edge_18_to_19_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_18_to_19_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_18_to_19_prop,
const double_2d& edge_18_to_19_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_18_to_19_prop[i] = edge_18_to_19_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_18_to_28_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_18_to_28_prop,
const double_2d& edge_18_to_28_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_18_to_28_prop[i] = edge_18_to_28_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_18_to_28_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_18_to_28_prop,
const double_2d& edge_18_to_28_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_18_to_28_prop[i] = edge_18_to_28_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_19_to_9_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_19_to_9_prop,
const double_2d& edge_19_to_9_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_19_to_9_prop[i] = edge_19_to_9_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_19_to_9_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_19_to_9_prop,
const double_2d& edge_19_to_9_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_19_to_9_prop[i] = edge_19_to_9_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_19_to_18_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_19_to_18_prop,
const double_2d& edge_19_to_18_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_19_to_18_prop[i] = edge_19_to_18_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_19_to_18_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_19_to_18_prop,
const double_2d& edge_19_to_18_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_19_to_18_prop[i] = edge_19_to_18_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_19_to_20_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_19_to_20_prop,
const double_2d& edge_19_to_20_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_19_to_20_prop[i] = edge_19_to_20_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_19_to_20_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_19_to_20_prop,
const double_2d& edge_19_to_20_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_19_to_20_prop[i] = edge_19_to_20_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_19_to_29_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_19_to_29_prop,
const double_2d& edge_19_to_29_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_19_to_29_prop[i] = edge_19_to_29_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_19_to_29_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_19_to_29_prop,
const double_2d& edge_19_to_29_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_19_to_29_prop[i] = edge_19_to_29_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_20_to_10_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_20_to_10_prop,
const double_2d& edge_20_to_10_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_20_to_10_prop[i] = edge_20_to_10_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_20_to_10_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_20_to_10_prop,
const double_2d& edge_20_to_10_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_20_to_10_prop[i] = edge_20_to_10_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_20_to_19_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_20_to_19_prop,
const double_2d& edge_20_to_19_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_20_to_19_prop[i] = edge_20_to_19_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_20_to_19_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_20_to_19_prop,
const double_2d& edge_20_to_19_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_20_to_19_prop[i] = edge_20_to_19_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_20_to_30_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_20_to_30_prop,
const double_2d& edge_20_to_30_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_20_to_30_prop[i] = edge_20_to_30_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_20_to_30_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_20_to_30_prop,
const double_2d& edge_20_to_30_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_20_to_30_prop[i] = edge_20_to_30_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_21_to_11_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_21_to_11_prop,
const double_2d& edge_21_to_11_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_21_to_11_prop[i] = edge_21_to_11_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_21_to_11_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_21_to_11_prop,
const double_2d& edge_21_to_11_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_21_to_11_prop[i] = edge_21_to_11_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_21_to_22_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_21_to_22_prop,
const double_2d& edge_21_to_22_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_21_to_22_prop[i] = edge_21_to_22_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_21_to_22_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_21_to_22_prop,
const double_2d& edge_21_to_22_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_21_to_22_prop[i] = edge_21_to_22_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_21_to_31_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_21_to_31_prop,
const double_2d& edge_21_to_31_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_21_to_31_prop[i] = edge_21_to_31_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_21_to_31_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_21_to_31_prop,
const double_2d& edge_21_to_31_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_21_to_31_prop[i] = edge_21_to_31_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_22_to_12_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_22_to_12_prop,
const double_2d& edge_22_to_12_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_22_to_12_prop[i] = edge_22_to_12_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_22_to_12_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_22_to_12_prop,
const double_2d& edge_22_to_12_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_22_to_12_prop[i] = edge_22_to_12_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_22_to_21_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_22_to_21_prop,
const double_2d& edge_22_to_21_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_22_to_21_prop[i] = edge_22_to_21_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_22_to_21_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_22_to_21_prop,
const double_2d& edge_22_to_21_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_22_to_21_prop[i] = edge_22_to_21_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_22_to_23_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_22_to_23_prop,
const double_2d& edge_22_to_23_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_22_to_23_prop[i] = edge_22_to_23_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_22_to_23_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_22_to_23_prop,
const double_2d& edge_22_to_23_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_22_to_23_prop[i] = edge_22_to_23_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_22_to_32_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_22_to_32_prop,
const double_2d& edge_22_to_32_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_22_to_32_prop[i] = edge_22_to_32_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_22_to_32_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_22_to_32_prop,
const double_2d& edge_22_to_32_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_22_to_32_prop[i] = edge_22_to_32_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_23_to_13_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_23_to_13_prop,
const double_2d& edge_23_to_13_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_23_to_13_prop[i] = edge_23_to_13_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_23_to_13_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_23_to_13_prop,
const double_2d& edge_23_to_13_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_23_to_13_prop[i] = edge_23_to_13_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_23_to_22_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_23_to_22_prop,
const double_2d& edge_23_to_22_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_23_to_22_prop[i] = edge_23_to_22_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_23_to_22_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_23_to_22_prop,
const double_2d& edge_23_to_22_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_23_to_22_prop[i] = edge_23_to_22_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_23_to_24_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_23_to_24_prop,
const double_2d& edge_23_to_24_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_23_to_24_prop[i] = edge_23_to_24_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_23_to_24_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_23_to_24_prop,
const double_2d& edge_23_to_24_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_23_to_24_prop[i] = edge_23_to_24_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_23_to_33_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_23_to_33_prop,
const double_2d& edge_23_to_33_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_23_to_33_prop[i] = edge_23_to_33_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_23_to_33_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_23_to_33_prop,
const double_2d& edge_23_to_33_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_23_to_33_prop[i] = edge_23_to_33_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_24_to_14_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_24_to_14_prop,
const double_2d& edge_24_to_14_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_24_to_14_prop[i] = edge_24_to_14_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_24_to_14_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_24_to_14_prop,
const double_2d& edge_24_to_14_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_24_to_14_prop[i] = edge_24_to_14_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_24_to_23_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_24_to_23_prop,
const double_2d& edge_24_to_23_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_24_to_23_prop[i] = edge_24_to_23_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_24_to_23_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_24_to_23_prop,
const double_2d& edge_24_to_23_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_24_to_23_prop[i] = edge_24_to_23_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_24_to_25_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_24_to_25_prop,
const double_2d& edge_24_to_25_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_24_to_25_prop[i] = edge_24_to_25_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_24_to_25_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_24_to_25_prop,
const double_2d& edge_24_to_25_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_24_to_25_prop[i] = edge_24_to_25_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_24_to_34_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_24_to_34_prop,
const double_2d& edge_24_to_34_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_24_to_34_prop[i] = edge_24_to_34_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_24_to_34_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_24_to_34_prop,
const double_2d& edge_24_to_34_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_24_to_34_prop[i] = edge_24_to_34_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_25_to_15_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_25_to_15_prop,
const double_2d& edge_25_to_15_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_25_to_15_prop[i] = edge_25_to_15_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_25_to_15_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_25_to_15_prop,
const double_2d& edge_25_to_15_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_25_to_15_prop[i] = edge_25_to_15_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_25_to_24_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_25_to_24_prop,
const double_2d& edge_25_to_24_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_25_to_24_prop[i] = edge_25_to_24_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_25_to_24_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_25_to_24_prop,
const double_2d& edge_25_to_24_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_25_to_24_prop[i] = edge_25_to_24_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_25_to_26_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_25_to_26_prop,
const double_2d& edge_25_to_26_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_25_to_26_prop[i] = edge_25_to_26_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_25_to_26_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_25_to_26_prop,
const double_2d& edge_25_to_26_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_25_to_26_prop[i] = edge_25_to_26_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_25_to_35_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_25_to_35_prop,
const double_2d& edge_25_to_35_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_25_to_35_prop[i] = edge_25_to_35_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_25_to_35_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_25_to_35_prop,
const double_2d& edge_25_to_35_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_25_to_35_prop[i] = edge_25_to_35_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_26_to_16_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_26_to_16_prop,
const double_2d& edge_26_to_16_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_26_to_16_prop[i] = edge_26_to_16_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_26_to_16_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_26_to_16_prop,
const double_2d& edge_26_to_16_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_26_to_16_prop[i] = edge_26_to_16_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_26_to_25_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_26_to_25_prop,
const double_2d& edge_26_to_25_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_26_to_25_prop[i] = edge_26_to_25_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_26_to_25_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_26_to_25_prop,
const double_2d& edge_26_to_25_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_26_to_25_prop[i] = edge_26_to_25_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_26_to_27_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_26_to_27_prop,
const double_2d& edge_26_to_27_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_26_to_27_prop[i] = edge_26_to_27_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_26_to_27_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_26_to_27_prop,
const double_2d& edge_26_to_27_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_26_to_27_prop[i] = edge_26_to_27_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_26_to_36_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_26_to_36_prop,
const double_2d& edge_26_to_36_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_26_to_36_prop[i] = edge_26_to_36_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_26_to_36_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_26_to_36_prop,
const double_2d& edge_26_to_36_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_26_to_36_prop[i] = edge_26_to_36_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_27_to_17_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_27_to_17_prop,
const double_2d& edge_27_to_17_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_27_to_17_prop[i] = edge_27_to_17_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_27_to_17_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_27_to_17_prop,
const double_2d& edge_27_to_17_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_27_to_17_prop[i] = edge_27_to_17_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_27_to_26_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_27_to_26_prop,
const double_2d& edge_27_to_26_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_27_to_26_prop[i] = edge_27_to_26_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_27_to_26_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_27_to_26_prop,
const double_2d& edge_27_to_26_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_27_to_26_prop[i] = edge_27_to_26_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_27_to_28_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_27_to_28_prop,
const double_2d& edge_27_to_28_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_27_to_28_prop[i] = edge_27_to_28_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_27_to_28_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_27_to_28_prop,
const double_2d& edge_27_to_28_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_27_to_28_prop[i] = edge_27_to_28_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_27_to_37_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_27_to_37_prop,
const double_2d& edge_27_to_37_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_27_to_37_prop[i] = edge_27_to_37_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_27_to_37_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_27_to_37_prop,
const double_2d& edge_27_to_37_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_27_to_37_prop[i] = edge_27_to_37_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_28_to_18_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_28_to_18_prop,
const double_2d& edge_28_to_18_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_28_to_18_prop[i] = edge_28_to_18_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_28_to_18_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_28_to_18_prop,
const double_2d& edge_28_to_18_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_28_to_18_prop[i] = edge_28_to_18_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_28_to_27_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_28_to_27_prop,
const double_2d& edge_28_to_27_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_28_to_27_prop[i] = edge_28_to_27_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_28_to_27_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_28_to_27_prop,
const double_2d& edge_28_to_27_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_28_to_27_prop[i] = edge_28_to_27_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_28_to_29_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_28_to_29_prop,
const double_2d& edge_28_to_29_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_28_to_29_prop[i] = edge_28_to_29_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_28_to_29_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_28_to_29_prop,
const double_2d& edge_28_to_29_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_28_to_29_prop[i] = edge_28_to_29_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_28_to_38_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_28_to_38_prop,
const double_2d& edge_28_to_38_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_28_to_38_prop[i] = edge_28_to_38_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_28_to_38_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_28_to_38_prop,
const double_2d& edge_28_to_38_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_28_to_38_prop[i] = edge_28_to_38_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_29_to_19_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_29_to_19_prop,
const double_2d& edge_29_to_19_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_29_to_19_prop[i] = edge_29_to_19_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_29_to_19_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_29_to_19_prop,
const double_2d& edge_29_to_19_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_29_to_19_prop[i] = edge_29_to_19_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_29_to_28_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_29_to_28_prop,
const double_2d& edge_29_to_28_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_29_to_28_prop[i] = edge_29_to_28_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_29_to_28_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_29_to_28_prop,
const double_2d& edge_29_to_28_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_29_to_28_prop[i] = edge_29_to_28_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_29_to_30_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_29_to_30_prop,
const double_2d& edge_29_to_30_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_29_to_30_prop[i] = edge_29_to_30_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_29_to_30_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_29_to_30_prop,
const double_2d& edge_29_to_30_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_29_to_30_prop[i] = edge_29_to_30_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_29_to_39_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_29_to_39_prop,
const double_2d& edge_29_to_39_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_29_to_39_prop[i] = edge_29_to_39_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_29_to_39_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_29_to_39_prop,
const double_2d& edge_29_to_39_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_29_to_39_prop[i] = edge_29_to_39_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_30_to_20_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_30_to_20_prop,
const double_2d& edge_30_to_20_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_30_to_20_prop[i] = edge_30_to_20_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_30_to_20_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_30_to_20_prop,
const double_2d& edge_30_to_20_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_30_to_20_prop[i] = edge_30_to_20_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_30_to_29_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_30_to_29_prop,
const double_2d& edge_30_to_29_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_30_to_29_prop[i] = edge_30_to_29_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_30_to_29_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_30_to_29_prop,
const double_2d& edge_30_to_29_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_30_to_29_prop[i] = edge_30_to_29_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_30_to_40_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_30_to_40_prop,
const double_2d& edge_30_to_40_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_30_to_40_prop[i] = edge_30_to_40_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_30_to_40_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_30_to_40_prop,
const double_2d& edge_30_to_40_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_30_to_40_prop[i] = edge_30_to_40_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_31_to_21_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_31_to_21_prop,
const double_2d& edge_31_to_21_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_31_to_21_prop[i] = edge_31_to_21_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_31_to_21_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_31_to_21_prop,
const double_2d& edge_31_to_21_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_31_to_21_prop[i] = edge_31_to_21_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_31_to_32_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_31_to_32_prop,
const double_2d& edge_31_to_32_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_31_to_32_prop[i] = edge_31_to_32_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_31_to_32_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_31_to_32_prop,
const double_2d& edge_31_to_32_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_31_to_32_prop[i] = edge_31_to_32_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_31_to_41_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_31_to_41_prop,
const double_2d& edge_31_to_41_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_31_to_41_prop[i] = edge_31_to_41_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_31_to_41_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_31_to_41_prop,
const double_2d& edge_31_to_41_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_31_to_41_prop[i] = edge_31_to_41_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_32_to_22_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_32_to_22_prop,
const double_2d& edge_32_to_22_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_32_to_22_prop[i] = edge_32_to_22_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_32_to_22_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_32_to_22_prop,
const double_2d& edge_32_to_22_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_32_to_22_prop[i] = edge_32_to_22_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_32_to_31_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_32_to_31_prop,
const double_2d& edge_32_to_31_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_32_to_31_prop[i] = edge_32_to_31_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_32_to_31_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_32_to_31_prop,
const double_2d& edge_32_to_31_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_32_to_31_prop[i] = edge_32_to_31_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_32_to_33_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_32_to_33_prop,
const double_2d& edge_32_to_33_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_32_to_33_prop[i] = edge_32_to_33_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_32_to_33_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_32_to_33_prop,
const double_2d& edge_32_to_33_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_32_to_33_prop[i] = edge_32_to_33_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_32_to_42_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_32_to_42_prop,
const double_2d& edge_32_to_42_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_32_to_42_prop[i] = edge_32_to_42_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_32_to_42_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_32_to_42_prop,
const double_2d& edge_32_to_42_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_32_to_42_prop[i] = edge_32_to_42_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_33_to_23_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_33_to_23_prop,
const double_2d& edge_33_to_23_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_33_to_23_prop[i] = edge_33_to_23_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_33_to_23_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_33_to_23_prop,
const double_2d& edge_33_to_23_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_33_to_23_prop[i] = edge_33_to_23_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_33_to_32_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_33_to_32_prop,
const double_2d& edge_33_to_32_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_33_to_32_prop[i] = edge_33_to_32_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_33_to_32_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_33_to_32_prop,
const double_2d& edge_33_to_32_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_33_to_32_prop[i] = edge_33_to_32_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_33_to_34_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_33_to_34_prop,
const double_2d& edge_33_to_34_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_33_to_34_prop[i] = edge_33_to_34_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_33_to_34_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_33_to_34_prop,
const double_2d& edge_33_to_34_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_33_to_34_prop[i] = edge_33_to_34_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_33_to_43_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_33_to_43_prop,
const double_2d& edge_33_to_43_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_33_to_43_prop[i] = edge_33_to_43_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_33_to_43_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_33_to_43_prop,
const double_2d& edge_33_to_43_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_33_to_43_prop[i] = edge_33_to_43_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_34_to_24_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_34_to_24_prop,
const double_2d& edge_34_to_24_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_34_to_24_prop[i] = edge_34_to_24_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_34_to_24_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_34_to_24_prop,
const double_2d& edge_34_to_24_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_34_to_24_prop[i] = edge_34_to_24_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_34_to_33_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_34_to_33_prop,
const double_2d& edge_34_to_33_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_34_to_33_prop[i] = edge_34_to_33_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_34_to_33_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_34_to_33_prop,
const double_2d& edge_34_to_33_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_34_to_33_prop[i] = edge_34_to_33_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_34_to_35_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_34_to_35_prop,
const double_2d& edge_34_to_35_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_34_to_35_prop[i] = edge_34_to_35_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_34_to_35_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_34_to_35_prop,
const double_2d& edge_34_to_35_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_34_to_35_prop[i] = edge_34_to_35_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_34_to_44_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_34_to_44_prop,
const double_2d& edge_34_to_44_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_34_to_44_prop[i] = edge_34_to_44_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_34_to_44_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_34_to_44_prop,
const double_2d& edge_34_to_44_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_34_to_44_prop[i] = edge_34_to_44_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_35_to_25_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_35_to_25_prop,
const double_2d& edge_35_to_25_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_35_to_25_prop[i] = edge_35_to_25_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_35_to_25_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_35_to_25_prop,
const double_2d& edge_35_to_25_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_35_to_25_prop[i] = edge_35_to_25_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_35_to_34_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_35_to_34_prop,
const double_2d& edge_35_to_34_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_35_to_34_prop[i] = edge_35_to_34_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_35_to_34_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_35_to_34_prop,
const double_2d& edge_35_to_34_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_35_to_34_prop[i] = edge_35_to_34_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_35_to_36_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_35_to_36_prop,
const double_2d& edge_35_to_36_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_35_to_36_prop[i] = edge_35_to_36_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_35_to_36_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_35_to_36_prop,
const double_2d& edge_35_to_36_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_35_to_36_prop[i] = edge_35_to_36_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_35_to_45_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_35_to_45_prop,
const double_2d& edge_35_to_45_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_35_to_45_prop[i] = edge_35_to_45_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_35_to_45_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_35_to_45_prop,
const double_2d& edge_35_to_45_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_35_to_45_prop[i] = edge_35_to_45_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_36_to_26_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_36_to_26_prop,
const double_2d& edge_36_to_26_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_36_to_26_prop[i] = edge_36_to_26_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_36_to_26_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_36_to_26_prop,
const double_2d& edge_36_to_26_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_36_to_26_prop[i] = edge_36_to_26_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_36_to_35_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_36_to_35_prop,
const double_2d& edge_36_to_35_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_36_to_35_prop[i] = edge_36_to_35_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_36_to_35_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_36_to_35_prop,
const double_2d& edge_36_to_35_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_36_to_35_prop[i] = edge_36_to_35_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_36_to_37_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_36_to_37_prop,
const double_2d& edge_36_to_37_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_36_to_37_prop[i] = edge_36_to_37_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_36_to_37_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_36_to_37_prop,
const double_2d& edge_36_to_37_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_36_to_37_prop[i] = edge_36_to_37_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_36_to_46_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_36_to_46_prop,
const double_2d& edge_36_to_46_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_36_to_46_prop[i] = edge_36_to_46_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_36_to_46_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_36_to_46_prop,
const double_2d& edge_36_to_46_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_36_to_46_prop[i] = edge_36_to_46_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_37_to_27_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_37_to_27_prop,
const double_2d& edge_37_to_27_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_37_to_27_prop[i] = edge_37_to_27_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_37_to_27_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_37_to_27_prop,
const double_2d& edge_37_to_27_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_37_to_27_prop[i] = edge_37_to_27_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_37_to_36_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_37_to_36_prop,
const double_2d& edge_37_to_36_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_37_to_36_prop[i] = edge_37_to_36_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_37_to_36_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_37_to_36_prop,
const double_2d& edge_37_to_36_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_37_to_36_prop[i] = edge_37_to_36_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_37_to_38_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_37_to_38_prop,
const double_2d& edge_37_to_38_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_37_to_38_prop[i] = edge_37_to_38_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_37_to_38_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_37_to_38_prop,
const double_2d& edge_37_to_38_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_37_to_38_prop[i] = edge_37_to_38_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_37_to_47_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_37_to_47_prop,
const double_2d& edge_37_to_47_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_37_to_47_prop[i] = edge_37_to_47_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_37_to_47_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_37_to_47_prop,
const double_2d& edge_37_to_47_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_37_to_47_prop[i] = edge_37_to_47_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_38_to_28_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_38_to_28_prop,
const double_2d& edge_38_to_28_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_38_to_28_prop[i] = edge_38_to_28_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_38_to_28_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_38_to_28_prop,
const double_2d& edge_38_to_28_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_38_to_28_prop[i] = edge_38_to_28_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_38_to_37_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_38_to_37_prop,
const double_2d& edge_38_to_37_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_38_to_37_prop[i] = edge_38_to_37_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_38_to_37_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_38_to_37_prop,
const double_2d& edge_38_to_37_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_38_to_37_prop[i] = edge_38_to_37_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_38_to_39_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_38_to_39_prop,
const double_2d& edge_38_to_39_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_38_to_39_prop[i] = edge_38_to_39_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_38_to_39_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_38_to_39_prop,
const double_2d& edge_38_to_39_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_38_to_39_prop[i] = edge_38_to_39_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_38_to_48_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_38_to_48_prop,
const double_2d& edge_38_to_48_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_38_to_48_prop[i] = edge_38_to_48_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_38_to_48_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_38_to_48_prop,
const double_2d& edge_38_to_48_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_38_to_48_prop[i] = edge_38_to_48_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_39_to_29_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_39_to_29_prop,
const double_2d& edge_39_to_29_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_39_to_29_prop[i] = edge_39_to_29_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_39_to_29_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_39_to_29_prop,
const double_2d& edge_39_to_29_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_39_to_29_prop[i] = edge_39_to_29_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_39_to_38_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_39_to_38_prop,
const double_2d& edge_39_to_38_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_39_to_38_prop[i] = edge_39_to_38_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_39_to_38_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_39_to_38_prop,
const double_2d& edge_39_to_38_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_39_to_38_prop[i] = edge_39_to_38_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_39_to_40_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_39_to_40_prop,
const double_2d& edge_39_to_40_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_39_to_40_prop[i] = edge_39_to_40_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_39_to_40_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_39_to_40_prop,
const double_2d& edge_39_to_40_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_39_to_40_prop[i] = edge_39_to_40_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_39_to_49_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_39_to_49_prop,
const double_2d& edge_39_to_49_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_39_to_49_prop[i] = edge_39_to_49_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_39_to_49_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_39_to_49_prop,
const double_2d& edge_39_to_49_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_39_to_49_prop[i] = edge_39_to_49_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_40_to_30_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_40_to_30_prop,
const double_2d& edge_40_to_30_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_40_to_30_prop[i] = edge_40_to_30_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_40_to_30_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_40_to_30_prop,
const double_2d& edge_40_to_30_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_40_to_30_prop[i] = edge_40_to_30_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_40_to_39_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_40_to_39_prop,
const double_2d& edge_40_to_39_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_40_to_39_prop[i] = edge_40_to_39_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_40_to_39_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_40_to_39_prop,
const double_2d& edge_40_to_39_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_40_to_39_prop[i] = edge_40_to_39_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_40_to_50_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_40_to_50_prop,
const double_2d& edge_40_to_50_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_40_to_50_prop[i] = edge_40_to_50_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_40_to_50_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_40_to_50_prop,
const double_2d& edge_40_to_50_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_40_to_50_prop[i] = edge_40_to_50_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_41_to_31_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_41_to_31_prop,
const double_2d& edge_41_to_31_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_41_to_31_prop[i] = edge_41_to_31_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_41_to_31_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_41_to_31_prop,
const double_2d& edge_41_to_31_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_41_to_31_prop[i] = edge_41_to_31_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_41_to_42_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_41_to_42_prop,
const double_2d& edge_41_to_42_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_41_to_42_prop[i] = edge_41_to_42_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_41_to_42_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_41_to_42_prop,
const double_2d& edge_41_to_42_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_41_to_42_prop[i] = edge_41_to_42_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_41_to_51_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_41_to_51_prop,
const double_2d& edge_41_to_51_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_41_to_51_prop[i] = edge_41_to_51_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_41_to_51_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_41_to_51_prop,
const double_2d& edge_41_to_51_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_41_to_51_prop[i] = edge_41_to_51_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_42_to_32_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_42_to_32_prop,
const double_2d& edge_42_to_32_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_42_to_32_prop[i] = edge_42_to_32_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_42_to_32_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_42_to_32_prop,
const double_2d& edge_42_to_32_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_42_to_32_prop[i] = edge_42_to_32_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_42_to_41_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_42_to_41_prop,
const double_2d& edge_42_to_41_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_42_to_41_prop[i] = edge_42_to_41_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_42_to_41_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_42_to_41_prop,
const double_2d& edge_42_to_41_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_42_to_41_prop[i] = edge_42_to_41_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_42_to_43_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_42_to_43_prop,
const double_2d& edge_42_to_43_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_42_to_43_prop[i] = edge_42_to_43_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_42_to_43_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_42_to_43_prop,
const double_2d& edge_42_to_43_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_42_to_43_prop[i] = edge_42_to_43_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_42_to_52_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_42_to_52_prop,
const double_2d& edge_42_to_52_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_42_to_52_prop[i] = edge_42_to_52_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_42_to_52_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_42_to_52_prop,
const double_2d& edge_42_to_52_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_42_to_52_prop[i] = edge_42_to_52_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_43_to_33_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_43_to_33_prop,
const double_2d& edge_43_to_33_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_43_to_33_prop[i] = edge_43_to_33_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_43_to_33_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_43_to_33_prop,
const double_2d& edge_43_to_33_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_43_to_33_prop[i] = edge_43_to_33_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_43_to_42_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_43_to_42_prop,
const double_2d& edge_43_to_42_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_43_to_42_prop[i] = edge_43_to_42_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_43_to_42_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_43_to_42_prop,
const double_2d& edge_43_to_42_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_43_to_42_prop[i] = edge_43_to_42_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_43_to_44_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_43_to_44_prop,
const double_2d& edge_43_to_44_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_43_to_44_prop[i] = edge_43_to_44_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_43_to_44_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_43_to_44_prop,
const double_2d& edge_43_to_44_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_43_to_44_prop[i] = edge_43_to_44_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_43_to_53_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_43_to_53_prop,
const double_2d& edge_43_to_53_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_43_to_53_prop[i] = edge_43_to_53_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_43_to_53_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_43_to_53_prop,
const double_2d& edge_43_to_53_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_43_to_53_prop[i] = edge_43_to_53_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_44_to_34_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_44_to_34_prop,
const double_2d& edge_44_to_34_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_44_to_34_prop[i] = edge_44_to_34_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_44_to_34_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_44_to_34_prop,
const double_2d& edge_44_to_34_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_44_to_34_prop[i] = edge_44_to_34_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_44_to_43_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_44_to_43_prop,
const double_2d& edge_44_to_43_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_44_to_43_prop[i] = edge_44_to_43_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_44_to_43_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_44_to_43_prop,
const double_2d& edge_44_to_43_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_44_to_43_prop[i] = edge_44_to_43_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_44_to_45_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_44_to_45_prop,
const double_2d& edge_44_to_45_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_44_to_45_prop[i] = edge_44_to_45_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_44_to_45_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_44_to_45_prop,
const double_2d& edge_44_to_45_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_44_to_45_prop[i] = edge_44_to_45_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_44_to_54_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_44_to_54_prop,
const double_2d& edge_44_to_54_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_44_to_54_prop[i] = edge_44_to_54_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_44_to_54_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_44_to_54_prop,
const double_2d& edge_44_to_54_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_44_to_54_prop[i] = edge_44_to_54_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_45_to_35_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_45_to_35_prop,
const double_2d& edge_45_to_35_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_45_to_35_prop[i] = edge_45_to_35_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_45_to_35_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_45_to_35_prop,
const double_2d& edge_45_to_35_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_45_to_35_prop[i] = edge_45_to_35_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_45_to_44_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_45_to_44_prop,
const double_2d& edge_45_to_44_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_45_to_44_prop[i] = edge_45_to_44_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_45_to_44_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_45_to_44_prop,
const double_2d& edge_45_to_44_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_45_to_44_prop[i] = edge_45_to_44_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_45_to_46_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_45_to_46_prop,
const double_2d& edge_45_to_46_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_45_to_46_prop[i] = edge_45_to_46_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_45_to_46_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_45_to_46_prop,
const double_2d& edge_45_to_46_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_45_to_46_prop[i] = edge_45_to_46_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_45_to_55_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_45_to_55_prop,
const double_2d& edge_45_to_55_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_45_to_55_prop[i] = edge_45_to_55_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_45_to_55_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_45_to_55_prop,
const double_2d& edge_45_to_55_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_45_to_55_prop[i] = edge_45_to_55_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_46_to_36_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_46_to_36_prop,
const double_2d& edge_46_to_36_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_46_to_36_prop[i] = edge_46_to_36_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_46_to_36_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_46_to_36_prop,
const double_2d& edge_46_to_36_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_46_to_36_prop[i] = edge_46_to_36_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_46_to_45_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_46_to_45_prop,
const double_2d& edge_46_to_45_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_46_to_45_prop[i] = edge_46_to_45_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_46_to_45_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_46_to_45_prop,
const double_2d& edge_46_to_45_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_46_to_45_prop[i] = edge_46_to_45_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_46_to_47_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_46_to_47_prop,
const double_2d& edge_46_to_47_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_46_to_47_prop[i] = edge_46_to_47_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_46_to_47_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_46_to_47_prop,
const double_2d& edge_46_to_47_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_46_to_47_prop[i] = edge_46_to_47_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_46_to_56_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_46_to_56_prop,
const double_2d& edge_46_to_56_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_46_to_56_prop[i] = edge_46_to_56_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_46_to_56_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_46_to_56_prop,
const double_2d& edge_46_to_56_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_46_to_56_prop[i] = edge_46_to_56_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_47_to_37_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_47_to_37_prop,
const double_2d& edge_47_to_37_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_47_to_37_prop[i] = edge_47_to_37_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_47_to_37_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_47_to_37_prop,
const double_2d& edge_47_to_37_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_47_to_37_prop[i] = edge_47_to_37_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_47_to_46_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_47_to_46_prop,
const double_2d& edge_47_to_46_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_47_to_46_prop[i] = edge_47_to_46_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_47_to_46_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_47_to_46_prop,
const double_2d& edge_47_to_46_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_47_to_46_prop[i] = edge_47_to_46_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_47_to_48_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_47_to_48_prop,
const double_2d& edge_47_to_48_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_47_to_48_prop[i] = edge_47_to_48_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_47_to_48_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_47_to_48_prop,
const double_2d& edge_47_to_48_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_47_to_48_prop[i] = edge_47_to_48_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_47_to_57_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_47_to_57_prop,
const double_2d& edge_47_to_57_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_47_to_57_prop[i] = edge_47_to_57_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_47_to_57_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_47_to_57_prop,
const double_2d& edge_47_to_57_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_47_to_57_prop[i] = edge_47_to_57_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_48_to_38_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_48_to_38_prop,
const double_2d& edge_48_to_38_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_48_to_38_prop[i] = edge_48_to_38_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_48_to_38_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_48_to_38_prop,
const double_2d& edge_48_to_38_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_48_to_38_prop[i] = edge_48_to_38_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_48_to_47_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_48_to_47_prop,
const double_2d& edge_48_to_47_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_48_to_47_prop[i] = edge_48_to_47_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_48_to_47_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_48_to_47_prop,
const double_2d& edge_48_to_47_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_48_to_47_prop[i] = edge_48_to_47_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_48_to_49_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_48_to_49_prop,
const double_2d& edge_48_to_49_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_48_to_49_prop[i] = edge_48_to_49_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_48_to_49_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_48_to_49_prop,
const double_2d& edge_48_to_49_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_48_to_49_prop[i] = edge_48_to_49_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_48_to_58_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_48_to_58_prop,
const double_2d& edge_48_to_58_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_48_to_58_prop[i] = edge_48_to_58_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_48_to_58_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_48_to_58_prop,
const double_2d& edge_48_to_58_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_48_to_58_prop[i] = edge_48_to_58_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_49_to_39_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_49_to_39_prop,
const double_2d& edge_49_to_39_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_49_to_39_prop[i] = edge_49_to_39_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_49_to_39_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_49_to_39_prop,
const double_2d& edge_49_to_39_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_49_to_39_prop[i] = edge_49_to_39_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_49_to_48_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_49_to_48_prop,
const double_2d& edge_49_to_48_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_49_to_48_prop[i] = edge_49_to_48_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_49_to_48_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_49_to_48_prop,
const double_2d& edge_49_to_48_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_49_to_48_prop[i] = edge_49_to_48_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_49_to_50_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_49_to_50_prop,
const double_2d& edge_49_to_50_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_49_to_50_prop[i] = edge_49_to_50_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_49_to_50_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_49_to_50_prop,
const double_2d& edge_49_to_50_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_49_to_50_prop[i] = edge_49_to_50_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_49_to_59_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_49_to_59_prop,
const double_2d& edge_49_to_59_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_49_to_59_prop[i] = edge_49_to_59_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_49_to_59_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_49_to_59_prop,
const double_2d& edge_49_to_59_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_49_to_59_prop[i] = edge_49_to_59_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_50_to_40_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_50_to_40_prop,
const double_2d& edge_50_to_40_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_50_to_40_prop[i] = edge_50_to_40_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_50_to_40_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_50_to_40_prop,
const double_2d& edge_50_to_40_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_50_to_40_prop[i] = edge_50_to_40_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_50_to_49_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_50_to_49_prop,
const double_2d& edge_50_to_49_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_50_to_49_prop[i] = edge_50_to_49_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_50_to_49_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_50_to_49_prop,
const double_2d& edge_50_to_49_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_50_to_49_prop[i] = edge_50_to_49_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_50_to_60_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_50_to_60_prop,
const double_2d& edge_50_to_60_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_50_to_60_prop[i] = edge_50_to_60_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_50_to_60_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_50_to_60_prop,
const double_2d& edge_50_to_60_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_50_to_60_prop[i] = edge_50_to_60_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_51_to_41_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_51_to_41_prop,
const double_2d& edge_51_to_41_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_51_to_41_prop[i] = edge_51_to_41_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_51_to_41_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_51_to_41_prop,
const double_2d& edge_51_to_41_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_51_to_41_prop[i] = edge_51_to_41_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_51_to_52_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_51_to_52_prop,
const double_2d& edge_51_to_52_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_51_to_52_prop[i] = edge_51_to_52_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_51_to_52_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_51_to_52_prop,
const double_2d& edge_51_to_52_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_51_to_52_prop[i] = edge_51_to_52_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_51_to_61_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_51_to_61_prop,
const double_2d& edge_51_to_61_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_51_to_61_prop[i] = edge_51_to_61_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_51_to_61_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_51_to_61_prop,
const double_2d& edge_51_to_61_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_51_to_61_prop[i] = edge_51_to_61_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_52_to_42_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_52_to_42_prop,
const double_2d& edge_52_to_42_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_52_to_42_prop[i] = edge_52_to_42_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_52_to_42_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_52_to_42_prop,
const double_2d& edge_52_to_42_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_52_to_42_prop[i] = edge_52_to_42_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_52_to_51_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_52_to_51_prop,
const double_2d& edge_52_to_51_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_52_to_51_prop[i] = edge_52_to_51_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_52_to_51_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_52_to_51_prop,
const double_2d& edge_52_to_51_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_52_to_51_prop[i] = edge_52_to_51_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_52_to_53_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_52_to_53_prop,
const double_2d& edge_52_to_53_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_52_to_53_prop[i] = edge_52_to_53_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_52_to_53_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_52_to_53_prop,
const double_2d& edge_52_to_53_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_52_to_53_prop[i] = edge_52_to_53_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_52_to_62_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_52_to_62_prop,
const double_2d& edge_52_to_62_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_52_to_62_prop[i] = edge_52_to_62_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_52_to_62_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_52_to_62_prop,
const double_2d& edge_52_to_62_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_52_to_62_prop[i] = edge_52_to_62_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_53_to_43_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_53_to_43_prop,
const double_2d& edge_53_to_43_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_53_to_43_prop[i] = edge_53_to_43_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_53_to_43_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_53_to_43_prop,
const double_2d& edge_53_to_43_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_53_to_43_prop[i] = edge_53_to_43_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_53_to_52_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_53_to_52_prop,
const double_2d& edge_53_to_52_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_53_to_52_prop[i] = edge_53_to_52_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_53_to_52_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_53_to_52_prop,
const double_2d& edge_53_to_52_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_53_to_52_prop[i] = edge_53_to_52_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_53_to_54_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_53_to_54_prop,
const double_2d& edge_53_to_54_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_53_to_54_prop[i] = edge_53_to_54_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_53_to_54_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_53_to_54_prop,
const double_2d& edge_53_to_54_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_53_to_54_prop[i] = edge_53_to_54_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_53_to_63_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_53_to_63_prop,
const double_2d& edge_53_to_63_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_53_to_63_prop[i] = edge_53_to_63_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_53_to_63_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_53_to_63_prop,
const double_2d& edge_53_to_63_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_53_to_63_prop[i] = edge_53_to_63_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_54_to_44_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_54_to_44_prop,
const double_2d& edge_54_to_44_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_54_to_44_prop[i] = edge_54_to_44_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_54_to_44_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_54_to_44_prop,
const double_2d& edge_54_to_44_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_54_to_44_prop[i] = edge_54_to_44_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_54_to_53_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_54_to_53_prop,
const double_2d& edge_54_to_53_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_54_to_53_prop[i] = edge_54_to_53_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_54_to_53_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_54_to_53_prop,
const double_2d& edge_54_to_53_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_54_to_53_prop[i] = edge_54_to_53_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_54_to_55_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_54_to_55_prop,
const double_2d& edge_54_to_55_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_54_to_55_prop[i] = edge_54_to_55_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_54_to_55_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_54_to_55_prop,
const double_2d& edge_54_to_55_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_54_to_55_prop[i] = edge_54_to_55_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_54_to_64_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_54_to_64_prop,
const double_2d& edge_54_to_64_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_54_to_64_prop[i] = edge_54_to_64_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_54_to_64_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_54_to_64_prop,
const double_2d& edge_54_to_64_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_54_to_64_prop[i] = edge_54_to_64_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_55_to_45_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_55_to_45_prop,
const double_2d& edge_55_to_45_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_55_to_45_prop[i] = edge_55_to_45_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_55_to_45_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_55_to_45_prop,
const double_2d& edge_55_to_45_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_55_to_45_prop[i] = edge_55_to_45_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_55_to_54_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_55_to_54_prop,
const double_2d& edge_55_to_54_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_55_to_54_prop[i] = edge_55_to_54_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_55_to_54_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_55_to_54_prop,
const double_2d& edge_55_to_54_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_55_to_54_prop[i] = edge_55_to_54_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_55_to_56_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_55_to_56_prop,
const double_2d& edge_55_to_56_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_55_to_56_prop[i] = edge_55_to_56_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_55_to_56_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_55_to_56_prop,
const double_2d& edge_55_to_56_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_55_to_56_prop[i] = edge_55_to_56_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_55_to_65_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_55_to_65_prop,
const double_2d& edge_55_to_65_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_55_to_65_prop[i] = edge_55_to_65_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_55_to_65_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_55_to_65_prop,
const double_2d& edge_55_to_65_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_55_to_65_prop[i] = edge_55_to_65_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_56_to_46_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_56_to_46_prop,
const double_2d& edge_56_to_46_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_56_to_46_prop[i] = edge_56_to_46_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_56_to_46_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_56_to_46_prop,
const double_2d& edge_56_to_46_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_56_to_46_prop[i] = edge_56_to_46_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_56_to_55_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_56_to_55_prop,
const double_2d& edge_56_to_55_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_56_to_55_prop[i] = edge_56_to_55_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_56_to_55_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_56_to_55_prop,
const double_2d& edge_56_to_55_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_56_to_55_prop[i] = edge_56_to_55_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_56_to_57_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_56_to_57_prop,
const double_2d& edge_56_to_57_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_56_to_57_prop[i] = edge_56_to_57_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_56_to_57_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_56_to_57_prop,
const double_2d& edge_56_to_57_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_56_to_57_prop[i] = edge_56_to_57_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_56_to_66_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_56_to_66_prop,
const double_2d& edge_56_to_66_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_56_to_66_prop[i] = edge_56_to_66_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_56_to_66_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_56_to_66_prop,
const double_2d& edge_56_to_66_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_56_to_66_prop[i] = edge_56_to_66_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_57_to_47_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_57_to_47_prop,
const double_2d& edge_57_to_47_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_57_to_47_prop[i] = edge_57_to_47_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_57_to_47_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_57_to_47_prop,
const double_2d& edge_57_to_47_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_57_to_47_prop[i] = edge_57_to_47_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_57_to_56_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_57_to_56_prop,
const double_2d& edge_57_to_56_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_57_to_56_prop[i] = edge_57_to_56_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_57_to_56_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_57_to_56_prop,
const double_2d& edge_57_to_56_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_57_to_56_prop[i] = edge_57_to_56_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_57_to_58_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_57_to_58_prop,
const double_2d& edge_57_to_58_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_57_to_58_prop[i] = edge_57_to_58_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_57_to_58_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_57_to_58_prop,
const double_2d& edge_57_to_58_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_57_to_58_prop[i] = edge_57_to_58_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_57_to_67_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_57_to_67_prop,
const double_2d& edge_57_to_67_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_57_to_67_prop[i] = edge_57_to_67_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_57_to_67_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_57_to_67_prop,
const double_2d& edge_57_to_67_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_57_to_67_prop[i] = edge_57_to_67_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_58_to_48_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_58_to_48_prop,
const double_2d& edge_58_to_48_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_58_to_48_prop[i] = edge_58_to_48_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_58_to_48_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_58_to_48_prop,
const double_2d& edge_58_to_48_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_58_to_48_prop[i] = edge_58_to_48_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_58_to_57_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_58_to_57_prop,
const double_2d& edge_58_to_57_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_58_to_57_prop[i] = edge_58_to_57_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_58_to_57_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_58_to_57_prop,
const double_2d& edge_58_to_57_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_58_to_57_prop[i] = edge_58_to_57_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_58_to_59_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_58_to_59_prop,
const double_2d& edge_58_to_59_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_58_to_59_prop[i] = edge_58_to_59_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_58_to_59_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_58_to_59_prop,
const double_2d& edge_58_to_59_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_58_to_59_prop[i] = edge_58_to_59_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_58_to_68_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_58_to_68_prop,
const double_2d& edge_58_to_68_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_58_to_68_prop[i] = edge_58_to_68_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_58_to_68_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_58_to_68_prop,
const double_2d& edge_58_to_68_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_58_to_68_prop[i] = edge_58_to_68_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_59_to_49_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_59_to_49_prop,
const double_2d& edge_59_to_49_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_59_to_49_prop[i] = edge_59_to_49_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_59_to_49_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_59_to_49_prop,
const double_2d& edge_59_to_49_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_59_to_49_prop[i] = edge_59_to_49_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_59_to_58_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_59_to_58_prop,
const double_2d& edge_59_to_58_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_59_to_58_prop[i] = edge_59_to_58_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_59_to_58_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_59_to_58_prop,
const double_2d& edge_59_to_58_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_59_to_58_prop[i] = edge_59_to_58_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_59_to_60_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_59_to_60_prop,
const double_2d& edge_59_to_60_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_59_to_60_prop[i] = edge_59_to_60_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_59_to_60_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_59_to_60_prop,
const double_2d& edge_59_to_60_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_59_to_60_prop[i] = edge_59_to_60_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_59_to_69_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_59_to_69_prop,
const double_2d& edge_59_to_69_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_59_to_69_prop[i] = edge_59_to_69_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_59_to_69_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_59_to_69_prop,
const double_2d& edge_59_to_69_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_59_to_69_prop[i] = edge_59_to_69_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_60_to_50_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_60_to_50_prop,
const double_2d& edge_60_to_50_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_60_to_50_prop[i] = edge_60_to_50_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_60_to_50_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_60_to_50_prop,
const double_2d& edge_60_to_50_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_60_to_50_prop[i] = edge_60_to_50_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_60_to_59_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_60_to_59_prop,
const double_2d& edge_60_to_59_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_60_to_59_prop[i] = edge_60_to_59_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_60_to_59_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_60_to_59_prop,
const double_2d& edge_60_to_59_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_60_to_59_prop[i] = edge_60_to_59_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_60_to_70_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_60_to_70_prop,
const double_2d& edge_60_to_70_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_60_to_70_prop[i] = edge_60_to_70_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_60_to_70_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_60_to_70_prop,
const double_2d& edge_60_to_70_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_60_to_70_prop[i] = edge_60_to_70_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_61_to_51_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_61_to_51_prop,
const double_2d& edge_61_to_51_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_61_to_51_prop[i] = edge_61_to_51_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_61_to_51_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_61_to_51_prop,
const double_2d& edge_61_to_51_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_61_to_51_prop[i] = edge_61_to_51_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_61_to_62_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_61_to_62_prop,
const double_2d& edge_61_to_62_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_61_to_62_prop[i] = edge_61_to_62_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_61_to_62_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_61_to_62_prop,
const double_2d& edge_61_to_62_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_61_to_62_prop[i] = edge_61_to_62_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_61_to_71_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_61_to_71_prop,
const double_2d& edge_61_to_71_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_61_to_71_prop[i] = edge_61_to_71_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_61_to_71_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_61_to_71_prop,
const double_2d& edge_61_to_71_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_61_to_71_prop[i] = edge_61_to_71_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_62_to_52_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_62_to_52_prop,
const double_2d& edge_62_to_52_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_62_to_52_prop[i] = edge_62_to_52_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_62_to_52_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_62_to_52_prop,
const double_2d& edge_62_to_52_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_62_to_52_prop[i] = edge_62_to_52_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_62_to_61_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_62_to_61_prop,
const double_2d& edge_62_to_61_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_62_to_61_prop[i] = edge_62_to_61_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_62_to_61_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_62_to_61_prop,
const double_2d& edge_62_to_61_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_62_to_61_prop[i] = edge_62_to_61_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_62_to_63_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_62_to_63_prop,
const double_2d& edge_62_to_63_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_62_to_63_prop[i] = edge_62_to_63_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_62_to_63_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_62_to_63_prop,
const double_2d& edge_62_to_63_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_62_to_63_prop[i] = edge_62_to_63_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_62_to_72_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_62_to_72_prop,
const double_2d& edge_62_to_72_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_62_to_72_prop[i] = edge_62_to_72_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_62_to_72_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_62_to_72_prop,
const double_2d& edge_62_to_72_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_62_to_72_prop[i] = edge_62_to_72_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_63_to_53_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_63_to_53_prop,
const double_2d& edge_63_to_53_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_63_to_53_prop[i] = edge_63_to_53_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_63_to_53_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_63_to_53_prop,
const double_2d& edge_63_to_53_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_63_to_53_prop[i] = edge_63_to_53_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_63_to_62_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_63_to_62_prop,
const double_2d& edge_63_to_62_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_63_to_62_prop[i] = edge_63_to_62_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_63_to_62_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_63_to_62_prop,
const double_2d& edge_63_to_62_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_63_to_62_prop[i] = edge_63_to_62_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_63_to_64_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_63_to_64_prop,
const double_2d& edge_63_to_64_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_63_to_64_prop[i] = edge_63_to_64_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_63_to_64_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_63_to_64_prop,
const double_2d& edge_63_to_64_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_63_to_64_prop[i] = edge_63_to_64_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_63_to_73_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_63_to_73_prop,
const double_2d& edge_63_to_73_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_63_to_73_prop[i] = edge_63_to_73_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_63_to_73_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_63_to_73_prop,
const double_2d& edge_63_to_73_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_63_to_73_prop[i] = edge_63_to_73_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_64_to_54_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_64_to_54_prop,
const double_2d& edge_64_to_54_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_64_to_54_prop[i] = edge_64_to_54_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_64_to_54_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_64_to_54_prop,
const double_2d& edge_64_to_54_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_64_to_54_prop[i] = edge_64_to_54_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_64_to_63_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_64_to_63_prop,
const double_2d& edge_64_to_63_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_64_to_63_prop[i] = edge_64_to_63_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_64_to_63_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_64_to_63_prop,
const double_2d& edge_64_to_63_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_64_to_63_prop[i] = edge_64_to_63_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_64_to_65_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_64_to_65_prop,
const double_2d& edge_64_to_65_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_64_to_65_prop[i] = edge_64_to_65_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_64_to_65_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_64_to_65_prop,
const double_2d& edge_64_to_65_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_64_to_65_prop[i] = edge_64_to_65_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_64_to_74_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_64_to_74_prop,
const double_2d& edge_64_to_74_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_64_to_74_prop[i] = edge_64_to_74_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_64_to_74_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_64_to_74_prop,
const double_2d& edge_64_to_74_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_64_to_74_prop[i] = edge_64_to_74_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_65_to_55_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_65_to_55_prop,
const double_2d& edge_65_to_55_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_65_to_55_prop[i] = edge_65_to_55_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_65_to_55_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_65_to_55_prop,
const double_2d& edge_65_to_55_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_65_to_55_prop[i] = edge_65_to_55_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_65_to_64_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_65_to_64_prop,
const double_2d& edge_65_to_64_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_65_to_64_prop[i] = edge_65_to_64_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_65_to_64_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_65_to_64_prop,
const double_2d& edge_65_to_64_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_65_to_64_prop[i] = edge_65_to_64_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_65_to_66_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_65_to_66_prop,
const double_2d& edge_65_to_66_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_65_to_66_prop[i] = edge_65_to_66_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_65_to_66_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_65_to_66_prop,
const double_2d& edge_65_to_66_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_65_to_66_prop[i] = edge_65_to_66_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_65_to_75_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_65_to_75_prop,
const double_2d& edge_65_to_75_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_65_to_75_prop[i] = edge_65_to_75_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_65_to_75_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_65_to_75_prop,
const double_2d& edge_65_to_75_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_65_to_75_prop[i] = edge_65_to_75_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_66_to_56_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_66_to_56_prop,
const double_2d& edge_66_to_56_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_66_to_56_prop[i] = edge_66_to_56_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_66_to_56_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_66_to_56_prop,
const double_2d& edge_66_to_56_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_66_to_56_prop[i] = edge_66_to_56_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_66_to_65_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_66_to_65_prop,
const double_2d& edge_66_to_65_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_66_to_65_prop[i] = edge_66_to_65_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_66_to_65_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_66_to_65_prop,
const double_2d& edge_66_to_65_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_66_to_65_prop[i] = edge_66_to_65_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_66_to_67_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_66_to_67_prop,
const double_2d& edge_66_to_67_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_66_to_67_prop[i] = edge_66_to_67_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_66_to_67_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_66_to_67_prop,
const double_2d& edge_66_to_67_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_66_to_67_prop[i] = edge_66_to_67_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_66_to_76_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_66_to_76_prop,
const double_2d& edge_66_to_76_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_66_to_76_prop[i] = edge_66_to_76_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_66_to_76_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_66_to_76_prop,
const double_2d& edge_66_to_76_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_66_to_76_prop[i] = edge_66_to_76_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_67_to_57_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_67_to_57_prop,
const double_2d& edge_67_to_57_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_67_to_57_prop[i] = edge_67_to_57_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_67_to_57_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_67_to_57_prop,
const double_2d& edge_67_to_57_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_67_to_57_prop[i] = edge_67_to_57_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_67_to_66_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_67_to_66_prop,
const double_2d& edge_67_to_66_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_67_to_66_prop[i] = edge_67_to_66_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_67_to_66_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_67_to_66_prop,
const double_2d& edge_67_to_66_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_67_to_66_prop[i] = edge_67_to_66_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_67_to_68_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_67_to_68_prop,
const double_2d& edge_67_to_68_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_67_to_68_prop[i] = edge_67_to_68_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_67_to_68_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_67_to_68_prop,
const double_2d& edge_67_to_68_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_67_to_68_prop[i] = edge_67_to_68_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_67_to_77_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_67_to_77_prop,
const double_2d& edge_67_to_77_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_67_to_77_prop[i] = edge_67_to_77_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_67_to_77_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_67_to_77_prop,
const double_2d& edge_67_to_77_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_67_to_77_prop[i] = edge_67_to_77_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_68_to_58_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_68_to_58_prop,
const double_2d& edge_68_to_58_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_68_to_58_prop[i] = edge_68_to_58_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_68_to_58_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_68_to_58_prop,
const double_2d& edge_68_to_58_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_68_to_58_prop[i] = edge_68_to_58_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_68_to_67_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_68_to_67_prop,
const double_2d& edge_68_to_67_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_68_to_67_prop[i] = edge_68_to_67_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_68_to_67_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_68_to_67_prop,
const double_2d& edge_68_to_67_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_68_to_67_prop[i] = edge_68_to_67_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_68_to_69_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_68_to_69_prop,
const double_2d& edge_68_to_69_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_68_to_69_prop[i] = edge_68_to_69_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_68_to_69_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_68_to_69_prop,
const double_2d& edge_68_to_69_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_68_to_69_prop[i] = edge_68_to_69_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_68_to_78_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_68_to_78_prop,
const double_2d& edge_68_to_78_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_68_to_78_prop[i] = edge_68_to_78_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_68_to_78_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_68_to_78_prop,
const double_2d& edge_68_to_78_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_68_to_78_prop[i] = edge_68_to_78_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_69_to_59_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_69_to_59_prop,
const double_2d& edge_69_to_59_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_69_to_59_prop[i] = edge_69_to_59_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_69_to_59_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_69_to_59_prop,
const double_2d& edge_69_to_59_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_69_to_59_prop[i] = edge_69_to_59_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_69_to_68_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_69_to_68_prop,
const double_2d& edge_69_to_68_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_69_to_68_prop[i] = edge_69_to_68_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_69_to_68_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_69_to_68_prop,
const double_2d& edge_69_to_68_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_69_to_68_prop[i] = edge_69_to_68_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_69_to_70_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_69_to_70_prop,
const double_2d& edge_69_to_70_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_69_to_70_prop[i] = edge_69_to_70_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_69_to_70_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_69_to_70_prop,
const double_2d& edge_69_to_70_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_69_to_70_prop[i] = edge_69_to_70_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_69_to_79_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_69_to_79_prop,
const double_2d& edge_69_to_79_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_69_to_79_prop[i] = edge_69_to_79_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_69_to_79_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_69_to_79_prop,
const double_2d& edge_69_to_79_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_69_to_79_prop[i] = edge_69_to_79_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_70_to_60_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_70_to_60_prop,
const double_2d& edge_70_to_60_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_70_to_60_prop[i] = edge_70_to_60_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_70_to_60_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_70_to_60_prop,
const double_2d& edge_70_to_60_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_70_to_60_prop[i] = edge_70_to_60_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_70_to_69_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_70_to_69_prop,
const double_2d& edge_70_to_69_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_70_to_69_prop[i] = edge_70_to_69_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_70_to_69_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_70_to_69_prop,
const double_2d& edge_70_to_69_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_70_to_69_prop[i] = edge_70_to_69_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_70_to_80_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_70_to_80_prop,
const double_2d& edge_70_to_80_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_70_to_80_prop[i] = edge_70_to_80_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_70_to_80_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_70_to_80_prop,
const double_2d& edge_70_to_80_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_70_to_80_prop[i] = edge_70_to_80_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_71_to_61_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_71_to_61_prop,
const double_2d& edge_71_to_61_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_71_to_61_prop[i] = edge_71_to_61_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_71_to_61_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_71_to_61_prop,
const double_2d& edge_71_to_61_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_71_to_61_prop[i] = edge_71_to_61_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_71_to_72_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_71_to_72_prop,
const double_2d& edge_71_to_72_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_71_to_72_prop[i] = edge_71_to_72_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_71_to_72_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_71_to_72_prop,
const double_2d& edge_71_to_72_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_71_to_72_prop[i] = edge_71_to_72_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_71_to_81_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_71_to_81_prop,
const double_2d& edge_71_to_81_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_71_to_81_prop[i] = edge_71_to_81_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_71_to_81_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_71_to_81_prop,
const double_2d& edge_71_to_81_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_71_to_81_prop[i] = edge_71_to_81_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_72_to_62_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_72_to_62_prop,
const double_2d& edge_72_to_62_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_72_to_62_prop[i] = edge_72_to_62_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_72_to_62_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_72_to_62_prop,
const double_2d& edge_72_to_62_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_72_to_62_prop[i] = edge_72_to_62_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_72_to_71_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_72_to_71_prop,
const double_2d& edge_72_to_71_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_72_to_71_prop[i] = edge_72_to_71_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_72_to_71_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_72_to_71_prop,
const double_2d& edge_72_to_71_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_72_to_71_prop[i] = edge_72_to_71_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_72_to_73_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_72_to_73_prop,
const double_2d& edge_72_to_73_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_72_to_73_prop[i] = edge_72_to_73_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_72_to_73_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_72_to_73_prop,
const double_2d& edge_72_to_73_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_72_to_73_prop[i] = edge_72_to_73_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_72_to_82_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_72_to_82_prop,
const double_2d& edge_72_to_82_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_72_to_82_prop[i] = edge_72_to_82_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_72_to_82_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_72_to_82_prop,
const double_2d& edge_72_to_82_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_72_to_82_prop[i] = edge_72_to_82_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_73_to_63_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_73_to_63_prop,
const double_2d& edge_73_to_63_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_73_to_63_prop[i] = edge_73_to_63_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_73_to_63_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_73_to_63_prop,
const double_2d& edge_73_to_63_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_73_to_63_prop[i] = edge_73_to_63_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_73_to_72_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_73_to_72_prop,
const double_2d& edge_73_to_72_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_73_to_72_prop[i] = edge_73_to_72_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_73_to_72_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_73_to_72_prop,
const double_2d& edge_73_to_72_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_73_to_72_prop[i] = edge_73_to_72_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_73_to_74_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_73_to_74_prop,
const double_2d& edge_73_to_74_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_73_to_74_prop[i] = edge_73_to_74_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_73_to_74_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_73_to_74_prop,
const double_2d& edge_73_to_74_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_73_to_74_prop[i] = edge_73_to_74_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_73_to_83_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_73_to_83_prop,
const double_2d& edge_73_to_83_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_73_to_83_prop[i] = edge_73_to_83_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_73_to_83_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_73_to_83_prop,
const double_2d& edge_73_to_83_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_73_to_83_prop[i] = edge_73_to_83_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_74_to_64_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_74_to_64_prop,
const double_2d& edge_74_to_64_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_74_to_64_prop[i] = edge_74_to_64_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_74_to_64_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_74_to_64_prop,
const double_2d& edge_74_to_64_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_74_to_64_prop[i] = edge_74_to_64_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_74_to_73_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_74_to_73_prop,
const double_2d& edge_74_to_73_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_74_to_73_prop[i] = edge_74_to_73_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_74_to_73_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_74_to_73_prop,
const double_2d& edge_74_to_73_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_74_to_73_prop[i] = edge_74_to_73_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_74_to_75_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_74_to_75_prop,
const double_2d& edge_74_to_75_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_74_to_75_prop[i] = edge_74_to_75_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_74_to_75_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_74_to_75_prop,
const double_2d& edge_74_to_75_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_74_to_75_prop[i] = edge_74_to_75_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_74_to_84_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_74_to_84_prop,
const double_2d& edge_74_to_84_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_74_to_84_prop[i] = edge_74_to_84_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_74_to_84_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_74_to_84_prop,
const double_2d& edge_74_to_84_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_74_to_84_prop[i] = edge_74_to_84_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_75_to_65_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_75_to_65_prop,
const double_2d& edge_75_to_65_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_75_to_65_prop[i] = edge_75_to_65_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_75_to_65_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_75_to_65_prop,
const double_2d& edge_75_to_65_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_75_to_65_prop[i] = edge_75_to_65_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_75_to_74_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_75_to_74_prop,
const double_2d& edge_75_to_74_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_75_to_74_prop[i] = edge_75_to_74_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_75_to_74_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_75_to_74_prop,
const double_2d& edge_75_to_74_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_75_to_74_prop[i] = edge_75_to_74_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_75_to_76_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_75_to_76_prop,
const double_2d& edge_75_to_76_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_75_to_76_prop[i] = edge_75_to_76_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_75_to_76_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_75_to_76_prop,
const double_2d& edge_75_to_76_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_75_to_76_prop[i] = edge_75_to_76_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_75_to_85_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_75_to_85_prop,
const double_2d& edge_75_to_85_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_75_to_85_prop[i] = edge_75_to_85_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_75_to_85_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_75_to_85_prop,
const double_2d& edge_75_to_85_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_75_to_85_prop[i] = edge_75_to_85_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_76_to_66_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_76_to_66_prop,
const double_2d& edge_76_to_66_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_76_to_66_prop[i] = edge_76_to_66_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_76_to_66_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_76_to_66_prop,
const double_2d& edge_76_to_66_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_76_to_66_prop[i] = edge_76_to_66_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_76_to_75_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_76_to_75_prop,
const double_2d& edge_76_to_75_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_76_to_75_prop[i] = edge_76_to_75_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_76_to_75_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_76_to_75_prop,
const double_2d& edge_76_to_75_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_76_to_75_prop[i] = edge_76_to_75_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_76_to_77_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_76_to_77_prop,
const double_2d& edge_76_to_77_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_76_to_77_prop[i] = edge_76_to_77_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_76_to_77_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_76_to_77_prop,
const double_2d& edge_76_to_77_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_76_to_77_prop[i] = edge_76_to_77_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_76_to_86_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_76_to_86_prop,
const double_2d& edge_76_to_86_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_76_to_86_prop[i] = edge_76_to_86_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_76_to_86_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_76_to_86_prop,
const double_2d& edge_76_to_86_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_76_to_86_prop[i] = edge_76_to_86_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_77_to_67_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_77_to_67_prop,
const double_2d& edge_77_to_67_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_77_to_67_prop[i] = edge_77_to_67_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_77_to_67_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_77_to_67_prop,
const double_2d& edge_77_to_67_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_77_to_67_prop[i] = edge_77_to_67_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_77_to_76_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_77_to_76_prop,
const double_2d& edge_77_to_76_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_77_to_76_prop[i] = edge_77_to_76_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_77_to_76_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_77_to_76_prop,
const double_2d& edge_77_to_76_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_77_to_76_prop[i] = edge_77_to_76_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_77_to_78_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_77_to_78_prop,
const double_2d& edge_77_to_78_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_77_to_78_prop[i] = edge_77_to_78_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_77_to_78_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_77_to_78_prop,
const double_2d& edge_77_to_78_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_77_to_78_prop[i] = edge_77_to_78_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_77_to_87_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_77_to_87_prop,
const double_2d& edge_77_to_87_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_77_to_87_prop[i] = edge_77_to_87_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_77_to_87_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_77_to_87_prop,
const double_2d& edge_77_to_87_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_77_to_87_prop[i] = edge_77_to_87_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_78_to_68_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_78_to_68_prop,
const double_2d& edge_78_to_68_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_78_to_68_prop[i] = edge_78_to_68_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_78_to_68_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_78_to_68_prop,
const double_2d& edge_78_to_68_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_78_to_68_prop[i] = edge_78_to_68_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_78_to_77_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_78_to_77_prop,
const double_2d& edge_78_to_77_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_78_to_77_prop[i] = edge_78_to_77_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_78_to_77_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_78_to_77_prop,
const double_2d& edge_78_to_77_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_78_to_77_prop[i] = edge_78_to_77_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_78_to_79_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_78_to_79_prop,
const double_2d& edge_78_to_79_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_78_to_79_prop[i] = edge_78_to_79_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_78_to_79_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_78_to_79_prop,
const double_2d& edge_78_to_79_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_78_to_79_prop[i] = edge_78_to_79_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_78_to_88_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_78_to_88_prop,
const double_2d& edge_78_to_88_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_78_to_88_prop[i] = edge_78_to_88_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_78_to_88_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_78_to_88_prop,
const double_2d& edge_78_to_88_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_78_to_88_prop[i] = edge_78_to_88_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_79_to_69_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_79_to_69_prop,
const double_2d& edge_79_to_69_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_79_to_69_prop[i] = edge_79_to_69_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_79_to_69_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_79_to_69_prop,
const double_2d& edge_79_to_69_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_79_to_69_prop[i] = edge_79_to_69_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_79_to_78_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_79_to_78_prop,
const double_2d& edge_79_to_78_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_79_to_78_prop[i] = edge_79_to_78_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_79_to_78_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_79_to_78_prop,
const double_2d& edge_79_to_78_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_79_to_78_prop[i] = edge_79_to_78_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_79_to_80_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_79_to_80_prop,
const double_2d& edge_79_to_80_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_79_to_80_prop[i] = edge_79_to_80_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_79_to_80_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_79_to_80_prop,
const double_2d& edge_79_to_80_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_79_to_80_prop[i] = edge_79_to_80_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_79_to_89_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_79_to_89_prop,
const double_2d& edge_79_to_89_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_79_to_89_prop[i] = edge_79_to_89_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_79_to_89_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_79_to_89_prop,
const double_2d& edge_79_to_89_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_79_to_89_prop[i] = edge_79_to_89_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_80_to_70_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_80_to_70_prop,
const double_2d& edge_80_to_70_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_80_to_70_prop[i] = edge_80_to_70_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_80_to_70_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_80_to_70_prop,
const double_2d& edge_80_to_70_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_80_to_70_prop[i] = edge_80_to_70_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_80_to_79_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_80_to_79_prop,
const double_2d& edge_80_to_79_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_80_to_79_prop[i] = edge_80_to_79_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_80_to_79_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_80_to_79_prop,
const double_2d& edge_80_to_79_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_80_to_79_prop[i] = edge_80_to_79_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_80_to_90_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_80_to_90_prop,
const double_2d& edge_80_to_90_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_80_to_90_prop[i] = edge_80_to_90_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_80_to_90_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_80_to_90_prop,
const double_2d& edge_80_to_90_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_80_to_90_prop[i] = edge_80_to_90_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_81_to_71_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_81_to_71_prop,
const double_2d& edge_81_to_71_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_81_to_71_prop[i] = edge_81_to_71_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_81_to_71_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_81_to_71_prop,
const double_2d& edge_81_to_71_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_81_to_71_prop[i] = edge_81_to_71_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_81_to_82_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_81_to_82_prop,
const double_2d& edge_81_to_82_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_81_to_82_prop[i] = edge_81_to_82_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_81_to_82_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_81_to_82_prop,
const double_2d& edge_81_to_82_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_81_to_82_prop[i] = edge_81_to_82_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_81_to_91_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_81_to_91_prop,
const double_2d& edge_81_to_91_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_81_to_91_prop[i] = edge_81_to_91_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_81_to_91_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_81_to_91_prop,
const double_2d& edge_81_to_91_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_81_to_91_prop[i] = edge_81_to_91_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_82_to_72_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_82_to_72_prop,
const double_2d& edge_82_to_72_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_82_to_72_prop[i] = edge_82_to_72_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_82_to_72_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_82_to_72_prop,
const double_2d& edge_82_to_72_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_82_to_72_prop[i] = edge_82_to_72_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_82_to_81_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_82_to_81_prop,
const double_2d& edge_82_to_81_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_82_to_81_prop[i] = edge_82_to_81_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_82_to_81_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_82_to_81_prop,
const double_2d& edge_82_to_81_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_82_to_81_prop[i] = edge_82_to_81_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_82_to_83_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_82_to_83_prop,
const double_2d& edge_82_to_83_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_82_to_83_prop[i] = edge_82_to_83_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_82_to_83_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_82_to_83_prop,
const double_2d& edge_82_to_83_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_82_to_83_prop[i] = edge_82_to_83_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_82_to_92_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_82_to_92_prop,
const double_2d& edge_82_to_92_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_82_to_92_prop[i] = edge_82_to_92_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_82_to_92_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_82_to_92_prop,
const double_2d& edge_82_to_92_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_82_to_92_prop[i] = edge_82_to_92_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_83_to_73_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_83_to_73_prop,
const double_2d& edge_83_to_73_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_83_to_73_prop[i] = edge_83_to_73_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_83_to_73_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_83_to_73_prop,
const double_2d& edge_83_to_73_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_83_to_73_prop[i] = edge_83_to_73_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_83_to_82_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_83_to_82_prop,
const double_2d& edge_83_to_82_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_83_to_82_prop[i] = edge_83_to_82_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_83_to_82_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_83_to_82_prop,
const double_2d& edge_83_to_82_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_83_to_82_prop[i] = edge_83_to_82_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_83_to_84_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_83_to_84_prop,
const double_2d& edge_83_to_84_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_83_to_84_prop[i] = edge_83_to_84_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_83_to_84_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_83_to_84_prop,
const double_2d& edge_83_to_84_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_83_to_84_prop[i] = edge_83_to_84_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_83_to_93_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_83_to_93_prop,
const double_2d& edge_83_to_93_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_83_to_93_prop[i] = edge_83_to_93_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_83_to_93_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_83_to_93_prop,
const double_2d& edge_83_to_93_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_83_to_93_prop[i] = edge_83_to_93_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_84_to_74_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_84_to_74_prop,
const double_2d& edge_84_to_74_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_84_to_74_prop[i] = edge_84_to_74_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_84_to_74_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_84_to_74_prop,
const double_2d& edge_84_to_74_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_84_to_74_prop[i] = edge_84_to_74_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_84_to_83_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_84_to_83_prop,
const double_2d& edge_84_to_83_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_84_to_83_prop[i] = edge_84_to_83_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_84_to_83_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_84_to_83_prop,
const double_2d& edge_84_to_83_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_84_to_83_prop[i] = edge_84_to_83_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_84_to_85_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_84_to_85_prop,
const double_2d& edge_84_to_85_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_84_to_85_prop[i] = edge_84_to_85_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_84_to_85_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_84_to_85_prop,
const double_2d& edge_84_to_85_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_84_to_85_prop[i] = edge_84_to_85_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_84_to_94_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_84_to_94_prop,
const double_2d& edge_84_to_94_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_84_to_94_prop[i] = edge_84_to_94_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_84_to_94_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_84_to_94_prop,
const double_2d& edge_84_to_94_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_84_to_94_prop[i] = edge_84_to_94_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_85_to_75_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_85_to_75_prop,
const double_2d& edge_85_to_75_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_85_to_75_prop[i] = edge_85_to_75_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_85_to_75_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_85_to_75_prop,
const double_2d& edge_85_to_75_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_85_to_75_prop[i] = edge_85_to_75_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_85_to_84_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_85_to_84_prop,
const double_2d& edge_85_to_84_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_85_to_84_prop[i] = edge_85_to_84_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_85_to_84_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_85_to_84_prop,
const double_2d& edge_85_to_84_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_85_to_84_prop[i] = edge_85_to_84_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_85_to_86_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_85_to_86_prop,
const double_2d& edge_85_to_86_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_85_to_86_prop[i] = edge_85_to_86_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_85_to_86_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_85_to_86_prop,
const double_2d& edge_85_to_86_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_85_to_86_prop[i] = edge_85_to_86_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_85_to_95_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_85_to_95_prop,
const double_2d& edge_85_to_95_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_85_to_95_prop[i] = edge_85_to_95_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_85_to_95_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_85_to_95_prop,
const double_2d& edge_85_to_95_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_85_to_95_prop[i] = edge_85_to_95_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_86_to_76_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_86_to_76_prop,
const double_2d& edge_86_to_76_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_86_to_76_prop[i] = edge_86_to_76_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_86_to_76_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_86_to_76_prop,
const double_2d& edge_86_to_76_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_86_to_76_prop[i] = edge_86_to_76_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_86_to_85_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_86_to_85_prop,
const double_2d& edge_86_to_85_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_86_to_85_prop[i] = edge_86_to_85_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_86_to_85_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_86_to_85_prop,
const double_2d& edge_86_to_85_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_86_to_85_prop[i] = edge_86_to_85_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_86_to_87_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_86_to_87_prop,
const double_2d& edge_86_to_87_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_86_to_87_prop[i] = edge_86_to_87_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_86_to_87_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_86_to_87_prop,
const double_2d& edge_86_to_87_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_86_to_87_prop[i] = edge_86_to_87_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_86_to_96_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_86_to_96_prop,
const double_2d& edge_86_to_96_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_86_to_96_prop[i] = edge_86_to_96_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_86_to_96_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_86_to_96_prop,
const double_2d& edge_86_to_96_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_86_to_96_prop[i] = edge_86_to_96_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_87_to_77_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_87_to_77_prop,
const double_2d& edge_87_to_77_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_87_to_77_prop[i] = edge_87_to_77_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_87_to_77_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_87_to_77_prop,
const double_2d& edge_87_to_77_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_87_to_77_prop[i] = edge_87_to_77_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_87_to_86_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_87_to_86_prop,
const double_2d& edge_87_to_86_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_87_to_86_prop[i] = edge_87_to_86_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_87_to_86_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_87_to_86_prop,
const double_2d& edge_87_to_86_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_87_to_86_prop[i] = edge_87_to_86_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_87_to_88_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_87_to_88_prop,
const double_2d& edge_87_to_88_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_87_to_88_prop[i] = edge_87_to_88_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_87_to_88_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_87_to_88_prop,
const double_2d& edge_87_to_88_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_87_to_88_prop[i] = edge_87_to_88_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_87_to_97_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_87_to_97_prop,
const double_2d& edge_87_to_97_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_87_to_97_prop[i] = edge_87_to_97_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_87_to_97_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_87_to_97_prop,
const double_2d& edge_87_to_97_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_87_to_97_prop[i] = edge_87_to_97_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_88_to_78_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_88_to_78_prop,
const double_2d& edge_88_to_78_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_88_to_78_prop[i] = edge_88_to_78_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_88_to_78_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_88_to_78_prop,
const double_2d& edge_88_to_78_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_88_to_78_prop[i] = edge_88_to_78_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_88_to_87_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_88_to_87_prop,
const double_2d& edge_88_to_87_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_88_to_87_prop[i] = edge_88_to_87_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_88_to_87_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_88_to_87_prop,
const double_2d& edge_88_to_87_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_88_to_87_prop[i] = edge_88_to_87_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_88_to_89_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_88_to_89_prop,
const double_2d& edge_88_to_89_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_88_to_89_prop[i] = edge_88_to_89_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_88_to_89_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_88_to_89_prop,
const double_2d& edge_88_to_89_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_88_to_89_prop[i] = edge_88_to_89_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_88_to_98_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_88_to_98_prop,
const double_2d& edge_88_to_98_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_88_to_98_prop[i] = edge_88_to_98_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_88_to_98_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_88_to_98_prop,
const double_2d& edge_88_to_98_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_88_to_98_prop[i] = edge_88_to_98_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_89_to_79_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_89_to_79_prop,
const double_2d& edge_89_to_79_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_89_to_79_prop[i] = edge_89_to_79_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_89_to_79_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_89_to_79_prop,
const double_2d& edge_89_to_79_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_89_to_79_prop[i] = edge_89_to_79_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_89_to_88_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_89_to_88_prop,
const double_2d& edge_89_to_88_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_89_to_88_prop[i] = edge_89_to_88_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_89_to_88_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_89_to_88_prop,
const double_2d& edge_89_to_88_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_89_to_88_prop[i] = edge_89_to_88_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_89_to_90_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_89_to_90_prop,
const double_2d& edge_89_to_90_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_89_to_90_prop[i] = edge_89_to_90_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_89_to_90_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_89_to_90_prop,
const double_2d& edge_89_to_90_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_89_to_90_prop[i] = edge_89_to_90_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_89_to_99_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_89_to_99_prop,
const double_2d& edge_89_to_99_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_89_to_99_prop[i] = edge_89_to_99_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_89_to_99_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_89_to_99_prop,
const double_2d& edge_89_to_99_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_89_to_99_prop[i] = edge_89_to_99_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_90_to_80_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_90_to_80_prop,
const double_2d& edge_90_to_80_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_90_to_80_prop[i] = edge_90_to_80_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_90_to_80_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_90_to_80_prop,
const double_2d& edge_90_to_80_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_90_to_80_prop[i] = edge_90_to_80_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_90_to_89_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_90_to_89_prop,
const double_2d& edge_90_to_89_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_90_to_89_prop[i] = edge_90_to_89_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_90_to_89_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_90_to_89_prop,
const double_2d& edge_90_to_89_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_90_to_89_prop[i] = edge_90_to_89_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_90_to_100_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_90_to_100_prop,
const double_2d& edge_90_to_100_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_90_to_100_prop[i] = edge_90_to_100_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_90_to_100_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_90_to_100_prop,
const double_2d& edge_90_to_100_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_90_to_100_prop[i] = edge_90_to_100_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_91_to_81_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_91_to_81_prop,
const double_2d& edge_91_to_81_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_91_to_81_prop[i] = edge_91_to_81_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_91_to_81_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_91_to_81_prop,
const double_2d& edge_91_to_81_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_91_to_81_prop[i] = edge_91_to_81_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_91_to_92_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_91_to_92_prop,
const double_2d& edge_91_to_92_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_91_to_92_prop[i] = edge_91_to_92_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_91_to_92_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_91_to_92_prop,
const double_2d& edge_91_to_92_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_91_to_92_prop[i] = edge_91_to_92_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_92_to_82_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_92_to_82_prop,
const double_2d& edge_92_to_82_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_92_to_82_prop[i] = edge_92_to_82_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_92_to_82_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_92_to_82_prop,
const double_2d& edge_92_to_82_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_92_to_82_prop[i] = edge_92_to_82_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_92_to_91_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_92_to_91_prop,
const double_2d& edge_92_to_91_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_92_to_91_prop[i] = edge_92_to_91_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_92_to_91_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_92_to_91_prop,
const double_2d& edge_92_to_91_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_92_to_91_prop[i] = edge_92_to_91_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_92_to_93_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_92_to_93_prop,
const double_2d& edge_92_to_93_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_92_to_93_prop[i] = edge_92_to_93_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_92_to_93_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_92_to_93_prop,
const double_2d& edge_92_to_93_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_92_to_93_prop[i] = edge_92_to_93_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_93_to_83_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_93_to_83_prop,
const double_2d& edge_93_to_83_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_93_to_83_prop[i] = edge_93_to_83_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_93_to_83_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_93_to_83_prop,
const double_2d& edge_93_to_83_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_93_to_83_prop[i] = edge_93_to_83_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_93_to_92_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_93_to_92_prop,
const double_2d& edge_93_to_92_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_93_to_92_prop[i] = edge_93_to_92_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_93_to_92_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_93_to_92_prop,
const double_2d& edge_93_to_92_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_93_to_92_prop[i] = edge_93_to_92_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_93_to_94_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_93_to_94_prop,
const double_2d& edge_93_to_94_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_93_to_94_prop[i] = edge_93_to_94_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_93_to_94_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_93_to_94_prop,
const double_2d& edge_93_to_94_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_93_to_94_prop[i] = edge_93_to_94_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_94_to_84_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_94_to_84_prop,
const double_2d& edge_94_to_84_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_94_to_84_prop[i] = edge_94_to_84_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_94_to_84_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_94_to_84_prop,
const double_2d& edge_94_to_84_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_94_to_84_prop[i] = edge_94_to_84_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_94_to_93_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_94_to_93_prop,
const double_2d& edge_94_to_93_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_94_to_93_prop[i] = edge_94_to_93_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_94_to_93_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_94_to_93_prop,
const double_2d& edge_94_to_93_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_94_to_93_prop[i] = edge_94_to_93_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_94_to_95_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_94_to_95_prop,
const double_2d& edge_94_to_95_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_94_to_95_prop[i] = edge_94_to_95_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_94_to_95_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_94_to_95_prop,
const double_2d& edge_94_to_95_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_94_to_95_prop[i] = edge_94_to_95_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_95_to_85_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_95_to_85_prop,
const double_2d& edge_95_to_85_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_95_to_85_prop[i] = edge_95_to_85_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_95_to_85_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_95_to_85_prop,
const double_2d& edge_95_to_85_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_95_to_85_prop[i] = edge_95_to_85_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_95_to_94_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_95_to_94_prop,
const double_2d& edge_95_to_94_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_95_to_94_prop[i] = edge_95_to_94_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_95_to_94_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_95_to_94_prop,
const double_2d& edge_95_to_94_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_95_to_94_prop[i] = edge_95_to_94_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_95_to_96_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_95_to_96_prop,
const double_2d& edge_95_to_96_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_95_to_96_prop[i] = edge_95_to_96_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_95_to_96_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_95_to_96_prop,
const double_2d& edge_95_to_96_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_95_to_96_prop[i] = edge_95_to_96_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_96_to_86_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_96_to_86_prop,
const double_2d& edge_96_to_86_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_96_to_86_prop[i] = edge_96_to_86_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_96_to_86_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_96_to_86_prop,
const double_2d& edge_96_to_86_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_96_to_86_prop[i] = edge_96_to_86_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_96_to_95_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_96_to_95_prop,
const double_2d& edge_96_to_95_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_96_to_95_prop[i] = edge_96_to_95_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_96_to_95_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_96_to_95_prop,
const double_2d& edge_96_to_95_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_96_to_95_prop[i] = edge_96_to_95_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_96_to_97_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_96_to_97_prop,
const double_2d& edge_96_to_97_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_96_to_97_prop[i] = edge_96_to_97_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_96_to_97_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_96_to_97_prop,
const double_2d& edge_96_to_97_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_96_to_97_prop[i] = edge_96_to_97_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_97_to_87_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_97_to_87_prop,
const double_2d& edge_97_to_87_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_97_to_87_prop[i] = edge_97_to_87_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_97_to_87_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_97_to_87_prop,
const double_2d& edge_97_to_87_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_97_to_87_prop[i] = edge_97_to_87_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_97_to_96_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_97_to_96_prop,
const double_2d& edge_97_to_96_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_97_to_96_prop[i] = edge_97_to_96_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_97_to_96_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_97_to_96_prop,
const double_2d& edge_97_to_96_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_97_to_96_prop[i] = edge_97_to_96_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_97_to_98_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_97_to_98_prop,
const double_2d& edge_97_to_98_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_97_to_98_prop[i] = edge_97_to_98_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_97_to_98_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_97_to_98_prop,
const double_2d& edge_97_to_98_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_97_to_98_prop[i] = edge_97_to_98_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_98_to_88_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_98_to_88_prop,
const double_2d& edge_98_to_88_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_98_to_88_prop[i] = edge_98_to_88_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_98_to_88_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_98_to_88_prop,
const double_2d& edge_98_to_88_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_98_to_88_prop[i] = edge_98_to_88_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_98_to_97_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_98_to_97_prop,
const double_2d& edge_98_to_97_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_98_to_97_prop[i] = edge_98_to_97_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_98_to_97_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_98_to_97_prop,
const double_2d& edge_98_to_97_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_98_to_97_prop[i] = edge_98_to_97_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_98_to_99_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_98_to_99_prop,
const double_2d& edge_98_to_99_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_98_to_99_prop[i] = edge_98_to_99_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_98_to_99_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_98_to_99_prop,
const double_2d& edge_98_to_99_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_98_to_99_prop[i] = edge_98_to_99_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_99_to_89_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_99_to_89_prop,
const double_2d& edge_99_to_89_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_99_to_89_prop[i] = edge_99_to_89_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_99_to_89_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_99_to_89_prop,
const double_2d& edge_99_to_89_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_99_to_89_prop[i] = edge_99_to_89_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_99_to_98_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_99_to_98_prop,
const double_2d& edge_99_to_98_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_99_to_98_prop[i] = edge_99_to_98_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_99_to_98_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_99_to_98_prop,
const double_2d& edge_99_to_98_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_99_to_98_prop[i] = edge_99_to_98_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_99_to_100_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_99_to_100_prop,
const double_2d& edge_99_to_100_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_99_to_100_prop[i] = edge_99_to_100_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_99_to_100_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_99_to_100_prop,
const double_2d& edge_99_to_100_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_99_to_100_prop[i] = edge_99_to_100_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_100_to_90_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_100_to_90_prop,
const double_2d& edge_100_to_90_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_100_to_90_prop[i] = edge_100_to_90_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_100_to_90_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_100_to_90_prop,
const double_2d& edge_100_to_90_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_100_to_90_prop[i] = edge_100_to_90_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }



inline void edge_100_to_99_update_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_100_to_99_prop,
const double_2d& edge_100_to_99_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_100_to_99_prop[i] = edge_100_to_99_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }


inline void edge_100_to_99_init_func( size_t n_targets, double t, double dt, int lt, 
                                    double_1d& edge_100_to_99_prop,
const double_2d& edge_100_to_99_rate_diffusion_matrix_field,const double_2d& input_states, 
                                    const double_2d& input_coeffs )
{                  // --- Diffusion Logic ---
        double rate = 1;
        for (size_t i = 0; i < n_targets; ++i) {

        edge_100_to_99_prop[i] = edge_100_to_99_rate_diffusion_matrix_field[i][0] * input_states[i][0];
          
 
          }
    }

