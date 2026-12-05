// =================================================================================================
// square_q3_fm.cpp
// =================================================================================================


#include <vector>
#include <string>
#include <fmt/core.h>

#include "types.hpp"
#include "lattices/square.hpp"
#include "spin_states/q_state.hpp"
#include "bonds/ferromagnetic.hpp"
#include "fields/no_field.hpp"
#include "hamiltonians/delta_nn.hpp"
#include "model.hpp"
#include "simulations/sim_utils.hpp"        // getTs, parse_cla
#include "python_utils.hpp"                 // saveFloatVector

// -------------------------------------------- Experiment --------------------------------------------

// Model
using Lattice = lattice::SquareLattice;
using SpinState = spin_state::QState<3>;
using Bonds = bonds::Ferromagnetic<1.0f>;
using Field = field::NoField;
using Hamiltonian = hamiltonian::DeltaNN;

// Lattice sizes
const std::vector<Index> Ls = {8, 16, 32, 64, 128};

// Temperatures
std::vector<float> Ts = simulation::getTs(0.0f, 0.75f, 1.25f, 2.75f, 10, 50, 20);
const float T_c_min = 0.75f;
const float T_c_max = 1.25f;

// Sampling
const int processes = 80;
const int samples = 1000;
constexpr int steps_eq_metro(int L)  { return 400 * L * L; }
constexpr int steps_metro(int L)     { return 10  * L * L; }
constexpr int steps_eq_wolff(int L)  { return       L * L; }
constexpr int steps_wolff()          { return 10;          }

// -------------------------------------------- Simulation --------------------------------------------

int main(int argc, char** argv) {
    // Preprocess T (remove dublicates)
    Ts.erase(std::unique(Ts.begin(), Ts.end()), Ts.end());

    // Parse the command-line arguments
    const simulation::CLA cla = simulation::parse_cla(argc, argv);
    const std::string run_id = cla.run_id;
    rng::set_seed(cla.seed);

    // Prepare the lambdas for measuring Q later
    std::vector<std::function<int(typename SpinState::SpinType)>> lambdas;
    lambdas.emplace_back([](typename SpinState::SpinType s) {
        return (s == 0) ? 1 : -1;
    });
    lambdas.emplace_back([](typename SpinState::SpinType s) {
        return (s == 1) ? 1 : -1;
    });
    lambdas.emplace_back([](typename SpinState::SpinType s) {
        return (s == 2) ? 1 : -1;
    });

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
                const bool critical = T_c_min <= T && T <= T_c_max;

                // Equilibration phase
                critical ? m.wolff(n_eq_wolff) : m.metropolis(n_eq_metro);

                // Measurement phase
                std::vector<float> Os{};
                Os.reserve(samples);
                std::vector<float> Qs{};
                Qs.reserve(samples);

                for (int s = 0; s < samples; ++s) {
                    critical ? m.wolff(n_wolff) : m.metropolis(n_metro);
                    const float O = m.maxRowCorrelation();
                    Os.push_back(O);
                    const float Q = m.Q(lambdas);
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
