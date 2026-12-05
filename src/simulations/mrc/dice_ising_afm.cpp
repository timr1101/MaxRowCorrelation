// =================================================================================================
// dice_ising_afm.cpp
// =================================================================================================


#include <vector>
#include <string>
#include <cassert>

#include <fmt/core.h>

#include "types.hpp"
#include "lattices/dice.hpp"
#include "spin_states/binary.hpp"
#include "bonds/antiferromagnetic.hpp"
#include "fields/no_field.hpp"
#include "hamiltonians/multiplication_nn.hpp"
#include "model.hpp"
#include "simulations/sim_utils.hpp"        // getTs, parse_cla
#include "python_utils.hpp"                 // saveFloatVector

// -------------------------------------------- Experiment --------------------------------------------

// Model
using Lattice = lattice::DiceLattice;
using SpinState = spin_state::Binary<spin_state::PosNegOne>;
using Bonds = bonds::Antiferromagnetic<-1.0f>;
using Field = field::NoField;
using Hamiltonian = hamiltonian::MultiplicationNN;

// Lattice sizes
const std::vector<Index> Ls = { 8, 17, 32 };

// Temperatures
std::vector<float> Ts = simulation::getTs(1e-8f, 0.25f, 0.75f, 1.75f,
					 3, 30, 12);

// Sampling
const int processes = 1;
const int samples = 300;
constexpr int steps_eq(int L)  { return 400 * L * L; }
constexpr int steps_me(int L)  { return 10  * L * L; }

// -------------------------------------------- Simulation --------------------------------------------

int main(int argc, char** argv) {
    // Parse the command-line arguments
    const simulation::CLA cla = simulation::parse_cla(argc, argv);
    const std::string run_id = cla.run_id;
    const std::uint64_t seed = cla.seed;

    // Set the seed
    rng::set_seed(seed);
    std::cout << fmt::format("Set seed {} for run {}.", rng::get_seed(), run_id) << std::endl;

    // Define search depths for meassuring P later
    const std::vector<int> ks = {0, 10, 20, 30, 40, 50};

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
                std::vector<std::vector<float>> Ps_different_k(ks.size());
                for (auto& v : Ps_different_k) v.reserve(samples);

                for (int s = 0; s < samples; ++s) {
                    m.metropolis(n_me);
                    for (Index i = 0; i < ks.size(); ++i) {
		    	const int k = ks[i];
			const float P = m.P(k);
			Ps_different_k[i].push_back(P);
		    }
                }
		std::cerr << fmt::format("DONE L={} T={:.9g} (after measurement)", L, T) << std::endl;

                // Save the order parameters
                std::string file_id = fmt::format("{}_{:.9g}_{}", L, T, p);
		std::cerr << fmt::format("BEGIN SAVE L={} T={:.9g}", L, T) << std::endl;
		for (Index i = 0; i < ks.size(); ++i) {
		    const int k = ks[i];
                    const std::string folder = fmt::format("P_{}", k);
   		    python_utils::saveFloatVector(Ps_different_k[i], folder, run_id, file_id);
		}
		std::cerr << fmt::format("END SAVE L={} T={:.9g}", L, T) << std::endl;
            }
        }
    }    
}
