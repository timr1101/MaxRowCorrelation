// =================================================================================================
// square_g_small.cpp
// =================================================================================================


#include <vector>
#include <string>
#include <fmt/core.h>

#include "types.hpp"
#include "lattices/square.hpp"
#include "spin_states/binary.hpp"
#include "bonds/j1_j2_for_square_lattice.hpp"
#include "fields/no_field.hpp"
#include "hamiltonians/multiplication_nnn.hpp"
#include "model.hpp"
#include "simulations/sim_utils.hpp"        // getTs, parse_cla
#include "python_utils.hpp"                 // saveFloatVector

// -------------------------------------------- Experiment --------------------------------------------

// Model
using Lattice = lattice::SquareLattice;
using SpinState = spin_state::Binary<spin_state::PosNegOne>;
constexpr float J1 = -1.0f;
constexpr float J2 = 0.01f;
using Bonds = bonds::J1J2ForSquareLattice<-J1, -J2>; // Paper: Different sign convention for the Hamiltonian
using Field = field::NoField;
using Hamiltonian = hamiltonian::MultiplicationNNN;

// Lattice sizes
const std::vector<Index> Ls = { 8, 16, 32, 64, 128 };

// Temperatures
std::vector<float> Ts = simulation::getTs(0.0f, 2.0f, 3.0f, 5.0f, 20, 40, 20);

// Sampling
const int processes = 80;
const int samples = 1000;
constexpr int steps_eq(int L)  { return 100 * L * L; }
constexpr int steps_me(int L)  { return 200 * L * L; }

// -------------------------------------------- Simulation --------------------------------------------

int main(int argc, char** argv) {
    // Preprocess Ts (remove dublicates)
    Ts.erase(std::unique(Ts.begin(), Ts.end()), Ts.end());

    // Parse the command-line arguments
    const simulation::CLA cla = simulation::parse_cla(argc, argv);
    const std::string run_id = cla.run_id;
    rng::set_seed(cla.seed);

    // Prepare the lambdas for measuring Q later
    std::vector<std::function<int(typename SpinState::SpinType)>> lambdas;
    lambdas.emplace_back([](typename SpinState::SpinType s) {
        return s; // Already PosNegOne Encoding
    });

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
                m.metropolis(n_eq);

                // Measurement phase
                std::vector<float> Os{};
                std::vector<float> Qs{};
                Os.reserve(samples);
                Qs.reserve(samples);

                for (int s = 0; s < samples; ++s) {
                    m.metropolis(n_me);
                    const float O = m.maxRowCorrelation();
                    const float Q = m.Q(lambdas);
                    Os.push_back(O);
                    Qs.push_back(Q);
                }

                // Save the order parameters
                const std::string file_id = fmt::format("{}_{:.9g}_{}", L, T, p);
                python_utils::saveFloatVector(Os, "max_row_corr", run_id, file_id);
                python_utils::saveFloatVector(Qs, "experimental", run_id, file_id);

                // Save some samples of the spin configurations
                if (p == 0) m.saveMatrixRepresentation(run_id, file_id);
            }
        }
    }    
}
