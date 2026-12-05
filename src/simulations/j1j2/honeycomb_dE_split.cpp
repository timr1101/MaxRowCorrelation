// =================================================================================================
// honeycomb_dE_split.cpp
// =================================================================================================

#include <vector>
#include <string>
#include <iostream>
#include <cmath>
#include <functional>

#include <fmt/core.h>

#include "types.hpp"
#include "lattices/honeycomb.hpp"
#include "spin_states/binary.hpp"
#include "bonds/j1_j2_for_honeycomb_lattice.hpp"
#include "fields/no_field.hpp"
#include "hamiltonians/multiplication_nnn.hpp"
#include "model.hpp"
#include "simulations/sim_utils.hpp"        // getTs, parse_cla
#include "python_utils.hpp"                 // saveFloatVector

// -------------------------------------------- Experiment --------------------------------------------

// Model
using Lattice = lattice::HoneycombLattice;
using SpinState = spin_state::Binary<spin_state::PosNegOne>;
constexpr float J1 = -1.0f;
constexpr float J2 = -1.0f;
using Bonds = bonds::J1J2ForHoneycombLattice<J1, J2>; // Zukovic sign convention
using Field = field::NoField;
using Hamiltonian = hamiltonian::MultiplicationNNN;

// Lattice sizes
const std::vector<Index> Ls = { 8, 16, 32, 64 };

// Temperatures
std::vector<float> Ts = simulation::getTs(1e-8f, 0.4f, 1.1f, 1.9f,
					  5, 30, 10);

// Sampling
const int processes = 1;
const int samples = 500;
constexpr int steps_eq(int L)  { return 200000 * 2 * L * L; } // One sweep ≙ N flips = 2 L² flips 
constexpr int steps_me(int L)  { return 200    * 2 * L * L; }

// -------------------------------------------- Simulation --------------------------------------------

int main(int argc, char** argv) {
    // Parse the command-line arguments
    const simulation::CLA cla = simulation::parse_cla(argc, argv);
    const std::string run_id = cla.run_id;
    const std::uint64_t seed = cla.seed;

    // Set the seed
    rng::set_seed(seed);
    std::cout << fmt::format("Set seed {} for run {}.", rng::get_seed(), run_id) << std::endl;

    // Prepare the lambdas for measuring Q later
    std::vector<std::function<int(typename SpinState::SpinType)>> lambdas;
    lambdas.emplace_back([](typename SpinState::SpinType s) {
        return s; // Already PosNegOne Encoding
    });

    // Prepare the possible dEs for meassuring InvariantQ later
    const std::vector<float> possible_dEs = { -18.0f, -14.0f, -10.0f, -6.0f, -2.0f, 2.0f, 6.0f, 10.0f, 14.0f, 18.0f };

    // Main loop
    for (Index L : Ls) {
        model::Model<Lattice, SpinState, Bonds, Hamiltonian, Field, true> m(L, Ts.back());

        const int n_eq = steps_eq(L);
        const int n_me = steps_me(L);

        // Independent annealing processes
        for (int p = 0; p < processes; ++p) {
            m.reset();
            for (auto T_it = Ts.rbegin(); T_it != Ts.rend(); ++T_it) {
                const float T = *T_it;
                m.setT(T);
                
                // Equilibration phase
		std::cerr << fmt::format("ENTER L={} T={:.9g} (before equilibration)", L, T) << std::endl;
                m.metropolis(n_eq);
		std::cerr << fmt::format("DONE L={} T={:.9g} (after equilibration)",  L, T) << std::endl;

                // Measurement phase
                std::vector<float> Os{};
                std::vector<float> Qs{};
                Os.reserve(samples);
                Qs.reserve(samples);
                std::vector<std::vector<float>> InvariantQs_by_dE(possible_dEs.size());
		for (auto& v : InvariantQs_by_dE) v.reserve(samples);

                for (int s = 0; s < samples; ++s) {
                    m.metropolis(n_me);
                    const float O = m.maxRowCorrelation();
                    const float Q = m.Q(lambdas);
                    Os.push_back(O);
                    Qs.push_back(Q);
                    for (Index i = 0; i < possible_dEs.size(); ++i) {
		    	const float dE = possible_dEs[i];
			const float InvariantQ = m.InvariantQ(std::vector<float>{ dE });
			InvariantQs_by_dE[i].push_back(InvariantQ);
		    }
                }
		std::cerr << fmt::format("DONE L={} T={:.9g} (after measurement)", L, T) << std::endl;

                // Save the order parameters
                std::string file_id = fmt::format("{}_{:.9g}_{}", L, T, p);
		std::cerr << fmt::format("BEGIN SAVE L={} T={:.9g}", L, T) << std::endl;
                python_utils::saveFloatVector(Os, "max_row_corr", run_id, file_id);
                python_utils::saveFloatVector(Qs, "experimental_Q", run_id, file_id);
		auto dE_folder_suffix = [](float dE) {
    		    const std::string sign = dE < 0.0f ? "m" : "";
    		    return fmt::format("{}{:.1f}f", sign, std::abs(dE));
		};
		for (Index i = 0; i < possible_dEs.size(); ++i) {
		    const float dE = possible_dEs[i];
                    const std::string folder = "experimental_InvariantQ_" + dE_folder_suffix(dE);
   		    python_utils::saveFloatVector(InvariantQs_by_dE[i], folder, run_id, file_id);
		}
		std::cerr << fmt::format("END SAVE L={} T={:.9g}", L, T) << std::endl;
            }
        }
    }    
}
