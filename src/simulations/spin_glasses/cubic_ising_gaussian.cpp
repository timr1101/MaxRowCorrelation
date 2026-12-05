// =================================================================================================
// cubic_ising_gaussian.cpp
// =================================================================================================
 

#include <vector>
#include <string>
#include <iostream>
#include <cmath>
#include <functional>
#include <thread>
#include <chrono>
#include <algorithm>

#include <fmt/core.h>

#include "types.hpp"
#include "lattices/simple_cubic.hpp"
#include "spin_states/binary.hpp"
#include "bonds/gaussian.hpp"
#include "fields/no_field.hpp"
#include "hamiltonians/multiplication_nn.hpp"
#include "model.hpp"
#include "simulations/sim_utils.hpp"        // getTs, parse_cla
#include "python_utils.hpp"                 // saveFloatVector
#include "math.hpp"                         // linspace
#include "rng.hpp"                          // ContinuousUniform

// -------------------------------------------- Experiment --------------------------------------------

// Model
using Lattice = lattice::SimpleCubicLattice;
using SpinState = spin_state::Binary<spin_state::PosNegOne>;
using Bonds = bonds::Gaussian<0.0f, 1.0f>;
using Field = field::NoField;
using Hamiltonian = hamiltonian::MultiplicationNN;
using ModelType = model::Model<Lattice, SpinState, Bonds, Hamiltonian, Field, true>;
 
// Lattice sizes
const std::vector<Index> Ls = { 4, 6, 8, 12, 16 }; // N = L³

// Parallel Tempering steps
const std::vector<int> N_DISORDER_SAMPLES_TOTAL = { 10000, 10000, 10000, 5000, 2500 };
constexpr int N_JOBS = 100;
const std::vector<int> N_SWEEPS = { 20000, 40000, 50000, 650000, 1000000 };
const Index SWAP_EVERY = 1;

// Temperatures
const float T_min = 0.8f;
const float T_max = 1.6f;
const std::vector<int> N_TS = { 6, 6, 8, 12, 25 };

// Measurement interval in sweeps for each lattice size
const std::vector<int> k_factors = { 1 };
const std::vector<Index> MEASSURE_EVERY = { 500, 1000, 1000, 10000, 15000 };

// ----------------------------------------- Helper functions -----------------------------------------

void do_metropolis_sweeps(std::vector<ModelType*>& ms, int n) {
    for (ModelType* m : ms) {
        const int metro_steps = m->getLattice().sizeS() * n;
        m->metropolis(metro_steps);
    }
}

void try_swap(std::vector<ModelType*>& ms, Index model_index_1, Index model_index_2,
              rng::ContinuousUniform<float>& unit_interval_gen, const std::vector<float>& TS, int& swap_attemps, int& swaps) {
    const float E1 = ms[model_index_1]->getE();
    const float E2 = ms[model_index_2]->getE();
    const float beta1 = ms[model_index_1]->beta();
    const float beta2 = ms[model_index_2]->beta();
    const float prob = std::exp((E1 - E2) * (beta1 - beta2));
    if (prob >= 1.0f || unit_interval_gen() <= prob) {
        // i) Swap
        std::swap(ms[model_index_1], ms[model_index_2]); // Works since we are dealing with pointers
        // ii) Adjust temperatures so ascending order remains intact
        ms[model_index_1]->setT(TS[model_index_1]);
        ms[model_index_2]->setT(TS[model_index_2]);
        swaps += 1;
    }
    swap_attemps += 1;
}

// -------------------------------------------- Simulation --------------------------------------------

int main(int argc, char** argv) {
    // Parse the command-line arguments
    const simulation::CLA cla = simulation::parse_cla(argc, argv);
    const std::string run_id = cla.run_id;
    const std::uint64_t seed = cla.seed;

    // Set the seed
    rng::set_seed(seed);
    std::cout << fmt::format("Set seed {} for run {}.", rng::get_seed(), run_id) << std::endl;

    // The low three decimal digits of the seed identify the array task in output filenames.
    const int task_id = static_cast<int>(cla.seed % std::uint64_t{1000});

    // Build N_DISORDER_SAMPLES (split across jobs)
    std::vector<int> N_DISORDER_SAMPLES(N_DISORDER_SAMPLES_TOTAL.size());
    std::transform(N_DISORDER_SAMPLES_TOTAL.begin(), N_DISORDER_SAMPLES_TOTAL.end(), N_DISORDER_SAMPLES.begin(),
                [](int x){ return x / N_JOBS; } );

    // Build TS_ALL_L (uniform spacing in beta-space)
    std::vector<std::vector<float>> TS_ALL_L;
    TS_ALL_L.reserve(Ls.size());
    for (Index L_index = 0; L_index < Ls.size(); L_index++) {
        const std::vector<float> betas = math::linspace(1.0f / T_max, 1.0f / T_min, N_TS[L_index]);
        std::vector<float> Ts(betas.size());
        std::transform(betas.begin(), betas.end(), Ts.begin(),
            [](float x){ return 1.0f / x; } );
        std::reverse(Ts.begin(), Ts.end()); // Ascending order
        TS_ALL_L.push_back(Ts);
    }

    // Uniform distribution for parallel tempering
    rng::ContinuousUniform<float> unit_interval_gen{0.0f, 1.0f};

    // Main loop
    for (Index L_index = 0; L_index < Ls.size(); ++L_index) {
        const Index L = Ls[L_index];
        const Index N_DO = N_DISORDER_SAMPLES[L_index];
        const Index NT = N_TS[L_index];
        const Index N_SW = N_SWEEPS[L_index];
        const Index N_EQ = N_SW / 2;
        const Index N_MES = N_SW / 2;
        const std::vector<float> TS = TS_ALL_L[L_index];
        const Index NK = k_factors.size();
        const Index MES_EV = MEASSURE_EVERY[L_index];

        // Container for P measurments: sum P and P^2 (for mean and variance)
        // Dimensions: [NT, NK]
        // All jobs average over the same number of samples for given (L,T,k) --> partial averaging works
        std::vector<std::vector<double>> P_sums_diff_T_k(NT,
            std::vector<double>(NK, double{0})
        );
        std::vector<std::vector<double>> P2_sums_diff_T_k(NT,
            std::vector<double>(NK, double{0})
        );

        // Reference: Energy and specific heat
        std::vector<double> E_sums_T(NT, 0.0);
        std::vector<double> E2_sums_T(NT, 0.0);

        // Track number of measurements for each (L,T,k)
        std::uint64_t n_datapoints = 0;

        for (Index disorder_index = 0; disorder_index < N_DO; ++disorder_index) {
            // Track the acceptance rate
            int swap_attempts = 0;
            int swaps = 0;

            // i) Model list
            ModelType m(L, T_min); // Dummy temperature value for initialisation
            std::vector<ModelType> ms_owner_vec(NT, m); // Copy constructor: All copies must have the same J-configuration!
            for (Index model_index = 0; model_index < NT; ++model_index) {
                ms_owner_vec[model_index].setT(TS[model_index]);
                ms_owner_vec[model_index].reset_state(); // Different start configurations for better equilibration
            }

            // ii) Pointer to these models
            std::vector<ModelType*> ms;
            ms.reserve(NT);
            for (Index model_index = 0; model_index < NT; ++model_index) {
                ms.push_back(&ms_owner_vec[model_index]);
            }

            std::cerr << fmt::format("ENTER MEASUREMENTS L={}, disorder_index={}/{}", L, disorder_index, N_DO) << std::endl;

            // Equilibration & measurement loop
            for (Index sample_index = 0; sample_index < N_EQ + N_MES; ++sample_index) {

                // i) Metropolis sweeps
                do_metropolis_sweeps(ms, 1);

                // ii) Parallel tempering swaps
                if (sample_index % SWAP_EVERY == 0) {

                    // Odd
                    for (Index model_index = 0; model_index < NT - 1; model_index += 2) try_swap(ms, model_index, model_index + 1,
                                                                                                 unit_interval_gen, TS, swap_attempts, swaps);

                    // Even
                    for (Index model_index = 1; model_index < NT - 1; model_index += 2) try_swap(ms, model_index, model_index + 1,
                                                                                                 unit_interval_gen, TS, swap_attempts, swaps);
                }

                // iii) Measurements
                if ((sample_index >= N_EQ) && ((sample_index - N_EQ) % MES_EV == 0)) {
                    for (Index model_index = 0; model_index < NT; ++model_index) {
                        for (Index k_index = 0; k_index < NK; ++k_index) {
                            const int k = k_factors[k_index] * static_cast<int>(L);
                            const float P = ms[model_index]->P(k);
                            P_sums_diff_T_k[model_index][k_index] += static_cast<double>(P);
                            P2_sums_diff_T_k[model_index][k_index] += static_cast<double>(P*P);
                        }
                        // Reference measurements
                        const double E = static_cast<double>(ms[model_index]->getE());
                        E_sums_T[model_index]  += E;
                        E2_sums_T[model_index] += E * E;
                    }
                    n_datapoints += 1;
                }
            }

            const float acceptance = static_cast<float>(swaps) / static_cast<float>(swap_attempts);
            std::cerr << fmt::format("END MEASUREMENTS, L={}, disorder_index={}/{}, acceptance={:.3g}", L, disorder_index, N_DO, acceptance) << std::endl;

            // Each completed realization updates this task's cumulative arrays for the current L.
            // The two array axes index temperature and search depth k.

            std::cerr << fmt::format("BEGIN SAVE L={}, disorder_index={}/{}", L, disorder_index, N_DO) << std::endl;

            // i) Compute stats
            std::vector<float> P_means_diff_T_k_flat;
            std::vector<float> P_vars_diff_T_k_flat;
            P_means_diff_T_k_flat.reserve(NT * NK);
            P_vars_diff_T_k_flat.reserve(NT * NK);
            for (Index model_index = 0; model_index < NT; ++model_index) {
                for (Index k_index = 0; k_index < NK; ++k_index) {
                    const double mean = P_sums_diff_T_k[model_index][k_index] / static_cast<double>(n_datapoints);
                    const double var = P2_sums_diff_T_k[model_index][k_index] / static_cast<double>(n_datapoints) - mean*mean;
                    P_means_diff_T_k_flat.push_back(static_cast<float>(mean));
                    P_vars_diff_T_k_flat.push_back(static_cast<float>(var));
                }
            }

            // ii) Save (preserve shape)
            const std::string folder = "P";
            const std::string file_id_means = fmt::format("{}_{}_means", L, task_id);
            const std::string file_id_vars = fmt::format("{}_{}_vars", L, task_id);
            const std::vector<Index> shape = { NT, NK };
            python_utils::saveFloatVector(P_means_diff_T_k_flat, folder, run_id, file_id_means, shape);
            python_utils::saveFloatVector(P_vars_diff_T_k_flat, folder, run_id, file_id_vars, shape);

            // Reference measurements
            const double N = static_cast<double>(L*L*L);
            std::vector<float> e_means(NT);
            std::vector<float> c_means(NT);
            for (Index model_index = 0; model_index < NT; ++model_index) {
                const double Emean = E_sums_T[model_index] / static_cast<double>(n_datapoints);
                const double E2mean = E2_sums_T[model_index] / static_cast<double>(n_datapoints);
                const double VarE = E2mean - Emean*Emean;
                const double beta = 1.0 / static_cast<double>(TS[model_index]);
                const double e = Emean / N;
                const double c = (beta*beta) * VarE / N;
                e_means[model_index] = static_cast<float>(e);
                c_means[model_index] = static_cast<float>(c);
            }
            python_utils::saveFloatVector(e_means, "E", run_id, fmt::format("{}_{}_e_means", L, task_id), {NT});
            python_utils::saveFloatVector(c_means, "E", run_id, fmt::format("{}_{}_c_means", L, task_id), {NT});

            std::cerr << fmt::format("END SAVE L={}, disorder_index={}/{}", L, disorder_index, N_DO) << std::endl;             
        }
    }

    std::this_thread::sleep_for(std::chrono::seconds(60));
    std::cerr << "FINISHED TASK " << task_id << std::endl;
}
