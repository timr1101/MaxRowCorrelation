// =================================================================================================
// dice_q3_afm.cpp
// =================================================================================================


#include <vector>
#include <string>
#include <iostream>
#include <cassert>
#include <thread>
#include <chrono>

#include <fmt/core.h>

#include "types.hpp"
#include "lattices/dice.hpp"
#include "spin_states/q_state.hpp"
#include "bonds/antiferromagnetic.hpp"
#include "fields/no_field.hpp"
#include "hamiltonians/delta_nn.hpp"
#include "model.hpp"
#include "simulations/sim_utils.hpp"        // getTs, parse_cla
#include "python_utils.hpp"                 // saveFloatVector

// -------------------------------------------- Experiment --------------------------------------------

// Model
using Lattice = lattice::DiceLattice;
using SpinState = spin_state::QState<3>;
using Bonds = bonds::Antiferromagnetic<-1.0f>;
using Field = field::NoField;
using Hamiltonian = hamiltonian::DeltaNN;

// Lattice sizes
const std::vector<Index> Ls = { 8, 17, 32, 65, 128, 5 }; 

// Temperatures
std::vector<float> Ts = simulation::getTs(1e-8f, 0.25f, 0.75f, 1.50f, 5, 40, 15);

// Sampling
const int processes = 1;
const int samples = 100;
constexpr int steps_eq_metro(int L)  { return 400 * L * L; }
constexpr int steps_metro(int L)     { return 10  * L * L; }

// P
const std::vector<int> k_factors = { 20 };

// -------------------------------------------- Simulation --------------------------------------------

int main(int argc, char** argv) {
    // Check Ls
    for (Index L : Ls) {
        assert((L % 3 == 2) && "L = 3n + 2 assumed.");
    }

    // Parse the command-line arguments
    const simulation::CLA cla = simulation::parse_cla(argc, argv);
    const std::string run_id = cla.run_id;
    const std::uint64_t seed = cla.seed;

    // Set the seed
    rng::set_seed(seed);
    std::cout << fmt::format("Set seed {} for run {}.", rng::get_seed(), run_id) << std::endl;

    // Main loop
    for (Index L : Ls) {
        model::Model<Lattice, SpinState, Bonds, Hamiltonian, Field, true> m(L, Ts.back());

        const int n_eq_metro = steps_eq_metro(L);
        const int n_metro = steps_metro(L);

        // Independent annealing processes
        for (int p = 0; p < processes; ++p) {
            m.reset();
            for (auto T_it = Ts.rbegin(); T_it != Ts.rend(); ++T_it) {
                const float T = *T_it;
                m.setT(T);
                
                // Equilibration phase
		        std::cerr << fmt::format("ENTER L={} T={:.9g} (before equilibration)", L, T) << std::endl;
                m.metropolis(n_eq_metro);
		        std::cerr << fmt::format("DONE L={} T={:.9g} (after equilibration)",  L, T) << std::endl;

                // Measurement phase
                std::vector<std::vector<float>> Ps_different_k(k_factors.size());
                for (auto& v : Ps_different_k) v.reserve(samples);

                for (int s = 0; s < samples; ++s) {
                    m.metropolis(n_metro);
                    for (Index i = 0; i < k_factors.size(); ++i) {
		    	        const int k = k_factors[i] * static_cast<int>(L);
			            const float P = m.P_Potts(k, 3);
			            Ps_different_k[i].push_back(P);
		            }
                }
		        std::cerr << fmt::format("DONE L={} T={:.9g} (after measurement)", L, T) << std::endl;

                // Save the order parameters
                std::string file_id = fmt::format("{}_{:.9g}_{}", L, T, p);
                std::cerr << fmt::format("BEGIN SAVE L={} T={:.9g}", L, T) << std::endl;
                for (Index i = 0; i < k_factors.size(); ++i) {
                    const int k_factor = k_factors[i];
                    const std::string folder = fmt::format("P_k_factor_{}", k_factor);
                    python_utils::saveFloatVector(Ps_different_k[i], folder, run_id, file_id);
                }
                std::cerr << fmt::format("END SAVE L={} T={:.9g}", L, T) << std::endl;
            }
        }
    }
    std::this_thread::sleep_for(std::chrono::seconds(300));
    std::cout << "FINISHED JOB WITH JOB SEED " << seed << std::endl;
}
