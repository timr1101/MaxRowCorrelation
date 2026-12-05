// =================================================================================================
// square_ising_fm.cpp
// =================================================================================================


#include <vector>
#include <string>
#include <cassert>
#include <thread>
#include <chrono>

#include <fmt/core.h>

#include "types.hpp"
#include "lattices/square.hpp"
#include "spin_states/binary.hpp"
#include "bonds/ferromagnetic.hpp"
#include "fields/no_field.hpp"
#include "hamiltonians/multiplication_nn.hpp"
#include "model.hpp"
#include "simulations/sim_utils.hpp"        // getTs, parse_cla
#include "python_utils.hpp"                 // saveFloatVector
#include "math.hpp" 			    // linspace

// -------------------------------------------- Experiment --------------------------------------------

// Model
using Lattice = lattice::SquareLattice;
using SpinState = spin_state::Binary<spin_state::PosNegOne>;
using Bonds = bonds::Ferromagnetic<1.0f>;
using Field = field::NoField;
using Hamiltonian = hamiltonian::MultiplicationNN;

// Lattice sizes
const std::vector<Index> Ls = { 80, 96, 112 };

// Temperatures
const float T_c_min = 1.8f;
const float T_c_max = 2.6f;

// Sampling
const int processes = 1;
const int samples = 300;
constexpr int steps_eq_metro(int L)  { return 200 * L * L; }
constexpr int steps_metro(int L)     { return 10  * L * L; }
constexpr int steps_eq_wolff(int L)  { return       L * L; }
constexpr int steps_wolff()          { return 10;          }

// -------------------------------------------- Simulation --------------------------------------------

int main(int argc, char** argv) {
    // Build Ts manually
    const std::vector<float> Ts_mid = math::linspace(1.8f, 2.6f, 30);
    const std::vector<float> Ts_high = math::linspace(2.6f, 4.4f, 8);
    std::vector<float> Ts{};
    Ts.reserve(Ts_mid.size() + Ts_high.size());
    for (Index i = 0; i < Ts_mid.size(); ++i) {
        Ts.push_back(Ts_mid[i]);
    }
    for (Index i = 1; i < Ts_high.size(); ++i) {
        Ts.push_back(Ts_high[i]);
    }

    // Parse the command-line arguments
    const simulation::CLA cla = simulation::parse_cla(argc, argv);
    const std::string run_id = cla.run_id;
    const std::uint64_t seed = cla.seed;

    // Set the seed
    rng::set_seed(seed);
    std::cout << fmt::format("Set seed {} for run {}.", rng::get_seed(), run_id) << std::endl;

    // Define search depths for meassuring P later
    const std::vector<int> k_factors = {1, 5, 10};

    // Main loop
    for (Index L : Ls) {
        model::Model<Lattice, SpinState, Bonds, Hamiltonian, Field, true> m(L, Ts.back());

        const int n_eq_metro = steps_eq_metro(L);
        const int n_metro = steps_metro(L);
        const int n_eq_wolff = steps_eq_wolff(L);
        const int n_wolff = steps_wolff();

        // Independent annealing processes
        for (int p = 0; p < processes; ++p) {
            m.reset();
            for (auto T_it = Ts.rbegin(); T_it != Ts.rend(); ++T_it) {
                const float T = *T_it;
                m.setT(T);
                const bool crit = (T > T_c_min && T < T_c_max);
                
                // Equilibration phase
		        std::cerr << fmt::format("ENTER L={} T={:.9g} (before equilibration)", L, T) << std::endl;
                crit ? m.wolff(n_eq_wolff) : m.metropolis(n_eq_metro);
		        std::cerr << fmt::format("DONE L={} T={:.9g} (after equilibration)",  L, T) << std::endl;

                // Measurement phase
                std::vector<std::vector<float>> Ps_different_k(k_factors.size());
                for (auto& v : Ps_different_k) v.reserve(samples);

                for (int s = 0; s < samples; ++s) {
                    crit ? m.wolff(n_wolff): m.metropolis(n_metro);
                    for (Index i = 0; i < k_factors.size(); ++i) {
		    	        const int k = k_factors[i] * static_cast<int>(L);
			            const float P = m.P(k);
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
    std::this_thread::sleep_for(std::chrono::seconds(60));
}
