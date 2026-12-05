// ===========================================================================================================
// model.hpp
// public methods:
//     getter and setter for the temperature
//     getter for the inverse temperature (k_B = 1 for convenience)
//     getter for the total energy
//     recalculation of the total energy
//     reset the model (resample all random parameters)
//     updates:
//         Metropolis (n times)
//         Wolff (n times, nearest-neighbour cluster growth)
//     order parameters:
//         maximal row correlation
//     python interface:
//         save the spin configuration in matrix representation
//         assumption: the working directory is a sub-subfolder of the project root (see python_utils.hpp)
// ===========================================================================================================


#ifndef MODEL_HPP
#define MODEL_HPP

#include <cmath>                    // std::exp, std::pow
#include <vector>
#include <concepts>                 // std::constructible_from
#include <cassert>
#include <stdexcept>
#include <filesystem>
#include <string>
#include <iostream>
#include <fmt/core.h>

#include <Eigen/Dense>
#include <cnpy.h>

#include "types.hpp"
#include "lattices/lattice.hpp"                  // IsLattice, HasMatrixRepresentation
#include "spin_states/spin_state.hpp"            // IsSpinState, HasMRCElementwiseProduct, HasStringRepresentation, CanBuildMatrixStorageVec
#include "bonds/bonds.hpp"                       // IsBonds
#include "hamiltonians/hamiltonian.hpp"          // IsHamiltonian
#include "fields/field.hpp"                      // IsField
#include "fields/no_field.hpp"                   // NoField
#include "rng.hpp"

namespace model {

template<class Lattice, class SpinState, class Bonds, class Hamiltonian, class Field = field::NoField, bool EdgesOnlyWolff = true>
    requires lattice::IsLattice<Lattice> &&
             spin_state::IsSpinState<SpinState> &&
             bonds::IsBonds<Bonds> &&
             field::IsField<Field, typename SpinState::SpinType> &&
             hamiltonian::IsHamiltonian<Hamiltonian, Lattice, SpinState, Bonds, Field>
class Model {
public:
    // Constructor
    explicit Model(Index L, float T)
        : lat(L),
          state(lat.sizeS()),
          b(makeWithIndex<Bonds>( bondCount(lat) )),
          h(makeWithIndex<Field>( lat.sizeS() )),
          T_(T),
          E_(Hamiltonian::E(lat, state, b, h)),
          idx_gen(0, lat.sizeS() - 1)
    {
        if (L <= 0) throw std::runtime_error(std::string("Model: Linear lattice size must be positive. Got L = ") + std::to_string(L));
        if (T < 0) throw std::runtime_error(std::string("Model: Temperature can't be negative. Got T = ") + std::to_string(T));
    }

    // Getter for the model components
    [[nodiscard]] const SpinState& getState() const noexcept { return state; }
    [[nodiscard]] const Lattice& getLattice() const noexcept { return lat; }
    [[nodiscard]] const Bonds& getBonds() const noexcept { return b; }
    [[nodiscard]] const Field& getField() const noexcept { return h; }

    // Get temperature
    [[nodiscard]] float getT() const noexcept { return T_; }

    // Set temperature
    void setT(float T)
    {
        if (T < 0) throw std::runtime_error(std::string("setT: Temperature can't be negative. Got T = ") + std::to_string(T));
        T_ = T;
    }
    
    // Helper for inverse temperature (k_B = 1)
    [[nodiscard]] float beta() const noexcept { return 1.0f / T_; }

    // Get total energy
    [[nodiscard]] float getE() const noexcept { return E_; }

    // Recalculate total energy
    void recalculateE() { E_ = Hamiltonian::E(lat, state, b, h); }

    // Reset
    void reset()
    {
        state.reset();
        b.reset();
        recalculateE();
    }

    // Reset only the spin configuration
    void reset_state()
    {
        state.reset();
        recalculateE();
    }

    // --------------------------------------------------- Updates ---------------------------------------------------

    // Metropolis update (n times)
    void metropolis(int n)
    {
        // Cache the inverse temperature
        const float invT = beta();
        
        for (int iter = 0; iter < n; ++iter) {
            // Generate random spin index
            const Index i = idx_gen();

            // Get the current spin value
            const typename SpinState::SpinType old_s = state.getSpin(i);

            // Sample a new spin value
            const typename SpinState::SpinType new_s = state.sampleSpinValue(i);

            // Calculate the potential energy change
            const float dE = Hamiltonian::dE(lat, state, b, h, i, old_s, new_s);
            
            // Accept the proposed spin flip if it represents no energy loss
            if (dE <= 0.0f) {
                state.setSpin(i, new_s);
                E_ += dE;
            }
            else {
                // Compute the flip probability
                const float p = std::exp(-invT * dE);
    
                // Random flip with this probability
                const float x = unit_interval_gen();
                if (x <= p) {
                    state.setSpin(i, new_s);
                    E_ += dE;
                }
            }            
        }
    }

    // Wolff update (n times)
    void wolff(int n)
    {
        // Cache the inverse temperature
        const float invT = beta();
        
        for (int iter = 0; iter < n; ++iter) {
        
            // i) Determine the cluster
            
            // Container for the spin indices
            std::vector<Index> indices{};
            
            // Additional vector for O(1) lookups if a certain spin index is already part of the cluster
            std::vector<bool> in_cluster(lat.sizeS(), false);
            
            // Spin indices to process (potentially add neighbours to the cluster)
            std::vector<Index> stack{};
            
            // Generate a random spin index
            const Index start_idx = idx_gen();

            // Sample a flip parameteter
            const typename SpinState::FlipParamType fp = state.sampleFlipParam(start_idx);
            
            // Add start index to the cluster
            in_cluster[start_idx] = true;
            stack.push_back(start_idx);
            indices.push_back(start_idx);
            
            // Process the stack
            Index i;
            while (!stack.empty()) {
                // Pop the last element
                i = stack.back();
                stack.pop_back();
                
                // Test for all neighbours (add to cluster?)
                // If a spin is not added to the cluster, there is still a chance that a follup-up try through another of its bonds is successful.
                lat.forEachNeighbour(i, [&](Index j){
                    if(!in_cluster[j]) {
                        // Calculate cluster probability p = 1 - exp(-β J f) for given flip correlation f
                        const float f = state.flipCorrelation(i, j, fp);
                        auto idx_provider = [&](){ return lat.bondIndexBetween(i, j); };
                        const float J = b.getBond(idx_provider);
                        const float Jf = J * f;
                        
                        // Finish computation only if p will be positive
                        if (Jf > 0.0f) {
                            const float p = 1.0f - std::exp(-invT * Jf);
                            
                            // Proceed with probability p
                            const float x = unit_interval_gen();
                            if (x <= p) {
                                // Add j to cluster and all its neighbours to the stack
                                in_cluster[j] = true;
                                stack.push_back(j);
                                indices.push_back(j);
                            }
                        }
                    }
                });
            }
            
            // ii) Store the old and new spin values + Apply the spin flips
            
            // Containers for the old and new spin values
            const Index cluster_size = indices.size();
            
            std::vector<typename SpinState::SpinType> old_s_cluster{};
            old_s_cluster.reserve(cluster_size);
            
            std::vector<typename SpinState::SpinType> new_s_cluster{};
            new_s_cluster.reserve(cluster_size);
            
            // Iterate over the cluster
            for (Index idx = 0; idx < indices.size(); idx++) {
                const typename SpinState::SpinType old_s = state.getSpin(indices[idx]);
                old_s_cluster.push_back(old_s);
                
                const typename SpinState::SpinType new_s = state.translateFlipParam(old_s, fp);
                new_s_cluster.push_back(new_s);
                
                state.setSpin(indices[idx], new_s_cluster[idx]);
            }
            
            // iii) Update the total energy
            
            const float dE = Hamiltonian::template dECluster<
                Lattice, 
                SpinState,
                Bonds,
                Field,
                EdgesOnlyWolff
            >(
                lat,
                state,
                b,
                h,
                indices,
                old_s_cluster,
                new_s_cluster
            );
            E_ += dE;
        }
    }

    // ----------------------------------------------- Order parameters -----------------------------------------------

    // Maximal row correlation
    [[nodiscard]] float maxRowCorrelation() const noexcept
        requires lattice::HasMatrixRepresentation<Lattice> &&
                 spin_state::HasMRCElementwiseProduct<SpinState>
    {
        // Get the matrix dimensions of the configuration matrix A
        const Index x_size = lat.matrixSizeX();
        const Index y_size = lat.matrixSizeY();
        assert((x_size * y_size == lat.sizeS()) && "maxRowCorrelation: Invalid matrix dimensions.");
        assert((y_size == lat.L()) &&
            "maxRowCorrelation: According to the paper, all excess indices should be collapsed, "
            "always resulting in L (potentially higher dimensional) rows.");
        
        // Construct the Matrix M = A A**T
        const Eigen::Index y_size_eig = static_cast<Eigen::Index>(y_size);
        Eigen::MatrixXf M(y_size_eig, y_size_eig);
        
        // Fill M
        // M_ij is the scalar product of row i and row j of A --> M is symmetric.
        // We compute the entries of the upper triangle matrix (and diagonal matrix) and copy them to the lower triangle matrix.
        // Since i_upper < i_lower for every pair (i,j), we can do this in one row-major iteration over the matrix.
        // If the spin type is not a scalar type but a vector, we use the inner product instead of a multiplication.
        for (Index i = 0; i < y_size; ++i) {
            for (Index j = 0; j < y_size; ++j) {
                // Upper triangle or diagonal matrix
                if (i <= j) {
                    // Calculate the scalar product of the i-th and j-th row
                    // Sum in double to reduce rounding errors
                    double m_ij{};
                    for (Index r = 0; r < x_size; ++r) {
                        // Note: the terminology used in many lattice classes does not match the canonical "orientation" of a matrix.
                        // For matrices: (0, 0) is considered the upper-left corner; (max, max) the lower-right corner.
                        // In lattice classes: (0, 0) is called the lower-left corner; (max, max) the upper-right corner.
                        // Since this terminology for specific indices is only for documentation, this has no numerical effect.
                        // For 3D lattices, this analogy is, of course, completely broken.
                        const Index idx1 = lat.matrixSpinIndex(r, i);
                        const Index idx2 = lat.matrixSpinIndex(r, j);
                        const typename SpinState::SpinType s1 = state.getSpin(idx1);
                        const typename SpinState::SpinType s2 = state.getSpin(idx2);
                        const float prod = SpinState::mrcElementwiseProduct(s1, s2);
                        m_ij += prod;
                    }
                    const Eigen::Index i_eig = static_cast<Eigen::Index>(i);
                    const Eigen::Index j_eig = static_cast<Eigen::Index>(j);
                    M(i_eig, j_eig) = static_cast<float>(m_ij);
                }
                // Lower triangle matrix
                else {
                    // Copy from upper triangle matrix
                    const Eigen::Index i_eig = static_cast<Eigen::Index>(i);
                    const Eigen::Index j_eig = static_cast<Eigen::Index>(j);
                    M(i_eig, j_eig) = M(j_eig, i_eig);
                }
            }
        }

        // Normalizing by the site count also covers lattices with multiple sites per cell.
        
        // Determine the largest eigenvalue of M
        Eigen::SelfAdjointEigenSolver<Eigen::MatrixXf> es(M);
        const float lambda_max = es.eigenvalues().maxCoeff();

        // Normalize
        const float lambda_norm = lambda_max / static_cast<float>(lat.sizeS());
        
        // Take n-th root (n = lattice dimension)
        const int n = Lattice::dim();
        const float O = std::pow(lambda_norm, 1.0f / static_cast<float>(n));
        
        return O;
    }

    // Q (experimental order parameter)
    [[nodiscard]] float Q(const std::vector<std::function<int(typename SpinState::SpinType)>>& lambdas) const
        requires lattice::HasMatrixRepresentation<Lattice>
    {
        // Each supplied function projects a spin onto {-1, 1} before rank estimation.

        // Get the matrix dimensions of the configuration matrix A
        const Index x_size = lat.matrixSizeX();
        const Index y_size = lat.matrixSizeY();
        assert((x_size * y_size == lat.sizeS()) && "Q: Invalid matrix dimensions.");
        const Eigen::Index x_size_eig = static_cast<Eigen::Index>(x_size);
        const Eigen::Index y_size_eig = static_cast<Eigen::Index>(y_size);

        // Check the existence of the binary maps
        if (lambdas.empty()) throw std::runtime_error("Q: Got no lambdas.");

        double Q_sum{};

         for (const auto& lambda : lambdas) {
            // Fill A
            Eigen::MatrixXd A(y_size_eig, x_size_eig);
            for (Index y = 0; y < y_size; ++y) {
                for (Index x = 0; x < x_size; ++x) {
                        const Index idx = lat.matrixSpinIndex(x, y);
                        const typename SpinState::SpinType s = state.getSpin(idx);
                        const Eigen::Index x_eig = static_cast<Eigen::Index>(x);
                        const Eigen::Index y_eig = static_cast<Eigen::Index>(y);
                        A(y_eig, x_eig) = static_cast<double>(lambda(s));
                }
            }

            // Compute singular values
            Eigen::JacobiSVD<Eigen::MatrixXd> svd(A);
            const Eigen::VectorXd s = svd.singularValues();
            const Eigen::Index k = s.size();

            // Compute Q_i
            float Q_i{};
            if (k < 2) {
                Q_i = 1.0f; // Just for safety
            }
            else {
                // Rank check (numerically)
                const double tol = 1e-12;
                if (s[k - 1] < tol * s[0]) {
                    Q_i = 1.0f;
                }
                else {
                    // Full rank: use definition without the ε-limit
                    double sum{};
                    float maxq{};
                    for(Eigen::Index i = 0; i < k - 1; ++i) {
                        const double q = s[i] / s[i + 1];
                        sum += q;
                        if (q > maxq) maxq = q;
                    }
                    Q_i = maxq / static_cast<float>(sum);                    
                }
            }
            Q_sum += static_cast<double>(Q_i);
        }

        const float Q_mean = static_cast<float>(Q_sum) / static_cast<float>(lambdas.size());
        return Q_mean;
    }

    // InvariantQ (experimental order parameter)
    [[nodiscard]] float InvariantQ(const std::vector<float>& possible_dEs) const
        requires lattice::HasMatrixRepresentation<Lattice>
    {
        // An Ising spin has one possible flip. Build a binary map for each requested energy change.

        // Get the matrix dimensions of the configuration matrix A
        const Index x_size = lat.matrixSizeX();
        const Index y_size = lat.matrixSizeY();
        assert((x_size * y_size == lat.sizeS()) && "InvariantQ: Invalid matrix dimensions.");
        const Eigen::Index x_size_eig = static_cast<Eigen::Index>(x_size);
        const Eigen::Index y_size_eig = static_cast<Eigen::Index>(y_size);

        // Check the existence of the binary energy maps
        if (possible_dEs.empty()) throw std::runtime_error("InvariantQ: Got no dE list.");

        // Cache dEs for performance reasons
        Eigen::MatrixXf dEs(y_size_eig, x_size_eig);
        for (Index y = 0; y < y_size; ++y) {
            for (Index x = 0; x < x_size; ++x) {
                const Index idx = lat.matrixSpinIndex(x, y);
                const typename SpinState::SpinType old_s = state.getSpin(idx);
                const typename SpinState::SpinType new_s = state.sampleFlipParam(idx);
                const float dE = Hamiltonian::dE(lat, state, b, h, idx, old_s, new_s);
                const Eigen::Index x_eig = static_cast<Eigen::Index>(x);
                const Eigen::Index y_eig = static_cast<Eigen::Index>(y);
                dEs(y_eig, x_eig) = dE;
            }
        }

        // Compute Q_i for each possible dE
        double Q_sum{};        
        for (float possible_dE : possible_dEs) {
            // Build A
            Eigen::MatrixXd A(y_size_eig, x_size_eig);
            for (Index y = 0; y < y_size; ++y) {
                for (Index x = 0; x < x_size; ++x) {
                    const Eigen::Index x_eig = static_cast<Eigen::Index>(x);
                    const Eigen::Index y_eig = static_cast<Eigen::Index>(y);                    
                    const float dE = dEs(y_eig, x_eig);
                    constexpr float tol_eq = 1e-5;
                    const double s_mapped = std::abs(dE - possible_dE) < tol_eq ? double{1} : double{-1};
                    A(y_eig, x_eig) = s_mapped;
                }
            }

            // Compute singular values
            Eigen::JacobiSVD<Eigen::MatrixXd> svd(A);
            const Eigen::VectorXd s = svd.singularValues();
            const Eigen::Index k = s.size();

            // Compute Q_i
            float Q_i{};
            if (k < 2) {
                Q_i = 1.0f; // Just for safety
            }
            else {
                // Rank check (numerically)
                const double tol_sv = 1e-12;
                if (s[k - 1] < tol_sv * s[0]) {
                    Q_i = 1.0f;
                }
                else {
                    // Full rank: use definition without the ε-limit
                    double sum{};
                    float maxq{};
                    for(Eigen::Index i = 0; i < k - 1; ++i) {
                        const double q = s[i] / s[i + 1];
                        sum += q;
                        if (q > maxq) maxq = q;
                    }
                    Q_i = maxq / static_cast<float>(sum);                    
                }
            }
            Q_sum += static_cast<double>(Q_i);
        }

        const float Q_mean = static_cast<float>(Q_sum) / static_cast<float>(possible_dEs.size());
        return Q_mean;
    }

    // P (experimental order parameter)
    // Current implementation: Ising models only; no external field
    // With external field: requires minimal adjustment (energy calculation)
    [[nodiscard]] float P(int k) const
    {
        // Init
        std::vector<float> expected_dEs(lat.sizeS());
        std::vector<float> stay_probs(lat.sizeS());

        // Fill
        for(Index i = 0; i < lat.sizeS(); ++i) {
            const typename SpinState::SpinType s = state.getSpin(i);
            const float dE = Hamiltonian::dE(lat, state, b, h, i, s, -s);
            expected_dEs[i] = dE;
            const float stay_prob = T(dE);
            stay_probs[i] = stay_prob;
        }

        // Update k times
        for (int epoch = 0; epoch < k; ++epoch) {
            for (Index i = 0; i < lat.sizeS(); ++i) {
                expected_dEs[i] = get_expected_dE(i, stay_probs);
            }
            for (Index i = 0; i < lat.sizeS(); ++i) {
                stay_probs[i] = T(expected_dEs[i]);
            }
        }

        // Compute P
        double P_sum{};
        for (Index i = 0; i < lat.sizeS(); ++i) {
            const double P_single = double{2} * static_cast<double>(stay_probs[i]) - double{1};
            P_sum += P_single;
        }
        return static_cast<float>(P_sum) / static_cast<float>(lat.sizeS());
    }

    // P (Potts implementation)
    // Current implemenation: Potts models only; no field
    // Assumption: integer encoding {0, ..., q - 1}
    [[nodiscard]] float P_Potts(int k, int q) const
    {
        using ST = SpinState::SpinType; // Should be std::uint8_t

        // Init
        const int S = (q - 1) * q / 2;
        std::vector<std::vector<float>> expected_dEs(
            lat.sizeS(),
            std::vector<float>(S)
        );
        std::vector<std::vector<float>> state_probs(
            lat.sizeS(),
            std::vector<float>(q)
        );

        // Fill
        for (Index i = 0; i < lat.sizeS(); ++i) {
            for (int b_int = 1; b_int < q; ++b_int) {
                for (int a_int = 0; a_int < b_int; ++a_int) {
                    const Index I = get_I(a_int, b_int, q);
                    const ST a_ST = static_cast<ST>(a_int);
                    const ST b_ST = static_cast<ST>(b_int);
                    const float dE = Hamiltonian::dE(lat, state, b, h, i, a_ST, b_ST);
                    expected_dEs[i][I] = dE;
                }
            }
            state_probs[i] = get_state_probs_Potts(expected_dEs[i], q);
        }

        // Update k times
        for (int epoch = 0; epoch < k; ++epoch) {
            for (Index i = 0; i < lat.sizeS(); ++i) expected_dEs[i] = get_expected_dEs_Potts(i, state_probs, q, S);
            for (Index i = 0; i < lat.sizeS(); ++i) state_probs[i] = get_state_probs_Potts(expected_dEs[i], q);
        }

        // Compute P
        double P_sum = 0;
        for (Index i = 0; i < lat.sizeS(); ++i) {
            const ST spin_i = state.getSpin(i);
            const Index spin_i_index = static_cast<Index>(spin_i);
            float sum_other_states = 0;
            for (Index q_index = 0; q_index < q; q_index++) {
                if (q_index == spin_i_index) continue;
                sum_other_states += state_probs[i][q_index];
            }
            const double avg_other_states = static_cast<double>(sum_other_states) / static_cast<double>(q - 1);
            const double P_single = static_cast<double>(state_probs[i][spin_i_index]) - avg_other_states;
            P_sum += P_single;
        }
        return static_cast<float>(P_sum) / static_cast<float>(lat.sizeS());
    }
    
    // ---------------------------------------------- Python interface -----------------------------------------------
    
    // Save the spin configuration in matrix form
    void saveMatrixRepresentation(std::string run_id, std::string file_id) const
        requires lattice::HasMatrixRepresentation<Lattice> &&
                 spin_state::HasStringRepresentation<SpinState> &&
                 spin_state::CanBuildMatrixStorageVec<SpinState>
    {
        // i) Build a vector representing the current spin configuration
        
        // Get the matrix dimensions of the configuration matrix A
        const Index x_size = lat.matrixSizeX();
        const Index y_size = lat.matrixSizeY();
        assert((x_size * y_size == lat.sizeS()) && "saveSpinConfig: Invalid matrix dimensions.");
        
        // Spin state builds a vector containing all spin values in row major order (storage type compatible with cnpy)
        const auto [config, shape] = state.getMatrixStorageVec(x_size,
                                                               y_size,
                                                               [this](Index x, Index y){ return lat.matrixSpinIndex(x,y); });
        
        // ii) Create the filepath
        
        // Create the the directory if not existent
        const std::filesystem::path project_root = std::filesystem::current_path().parent_path().parent_path();
        std::filesystem::path dir = project_root / "data" / "matrix_repr" / run_id;
        std::filesystem::create_directories(dir);
        
        // Derive the filename from the file id and spin state
        const std::string filename = fmt::format("{}_{}.npy", file_id, SpinState::toString());
        const std::string filepath = (dir / filename).string();
        
        // iii) Save with cnpy
        cnpy::npy_save(filepath, config.data(), shape, "w");
        std::cout << "Saved matrix representation: " << std::filesystem::absolute(filepath) << std::endl;
    }

private:
    // Lattice instance
    const Lattice lat;
    
    // Spin State instance
    SpinState state;

    // Bonds instance
    Bonds b;

    // Field instance
    const Field h;

    // Temperature
    float T_;
     
    // Total energy
    float E_;

    // Distribution instance to generate random spin indices
    rng::DiscreteUniform<Index> idx_gen;

    // Distribution for random spin flips with given probability
    rng::ContinuousUniform<float> unit_interval_gen{0.0f, 1.0f};
    
    // --------------------------- CONSTRUCTOR ---------------------------

    // Pass Index for consruction only if necessary    
    template<class T>
    [[nodiscard]] static T makeWithIndex(Index N) {
        if constexpr (std::constructible_from<T, Index>) {
            return T{N};
        }
        else {
            return T{};
        }
    }

    // Compile time branching for the bond count
    [[nodiscard]] static Index bondCount(const Lattice& l) {
        if constexpr(Hamiltonian::UsesNNN()) {
            return l.sizeBNNN();
        }
        else {
            return l.sizeB();
        }
    }

    // --------------------------- P ---------------------------

    // Stay probability for fixed neighbours and energy change u
   [[nodiscard]] float T(float u) const { return float{1} / (float{1} + std::exp(-beta() * u)); }

   // Expected energy change for given spin i and current stay probabilites
   [[nodiscard]] float get_expected_dE(Index i, const std::vector<float>& stay_probs) const
   {
        const typename SpinState::SpinType spin_i = state.getSpin(i);
        float exp_dE{};
        if constexpr(Hamiltonian::UsesNNN()) {
            lat.forEachNNNeighbour(i, [&](Index j){
                const typename SpinState::SpinType spin_j = state.getSpin(j);
                const float prob_j_stays = stay_probs[j];
                auto idx_provider = [&](){ return lat.bondIndexBetweenNNN(i, j); };
                const float J = b.getBond(idx_provider);
                const float dE_j_stays = float{2} * J * spin_i * spin_j; // Assuming an Ising model; no field 
                const float prob_j_flips = float{1} - prob_j_stays;
                const float dE_j_flips = -dE_j_stays;
                exp_dE += prob_j_stays * dE_j_stays + prob_j_flips * dE_j_flips;
            });
        }
        else {
            lat.forEachNeighbour(i, [&](Index j){
                const typename SpinState::SpinType spin_j = state.getSpin(j);
                const float prob_j_stays = stay_probs[j];
                auto idx_provider = [&](){ return lat.bondIndexBetween(i, j); };
                const float J = b.getBond(idx_provider);
                const float dE_j_stays = float{2} * J * spin_i * spin_j; // Assuming an Ising model; no field
                const float prob_j_flips = float{1} - prob_j_stays;
                const float dE_j_flips = -dE_j_stays;
                exp_dE += prob_j_stays * dE_j_stays + prob_j_flips * dE_j_flips;
            });
        }
        return exp_dE;
   }

   // --------------------------- P (Potts Implementation) ---------------------------

   // Triangular indexing for 0 <= a < b < q
   [[nodiscard]] Index get_I(int a_int, int b_int, int q) const {
        return static_cast<Index>(a_int * (2 * q - a_int - 1) / 2 + (b_int - a_int - 1));
   }

   // Create list of state probablities based on the expected energy changes
   [[nodiscard]] std::vector<float> get_state_probs_Potts(const std::vector<float>& exp_dEs, int q) const {
        std::vector<float> state_pbs;
        state_pbs.reserve(q);
        for (int a_int = 0; a_int < q; ++a_int) {
            float sum = 0;
            for (int b_int = 0; b_int < q; ++b_int) {
                if (a_int == b_int) continue;
                const float dE = a_int < b_int ? exp_dEs[get_I(a_int, b_int, q)] : -exp_dEs[get_I(b_int, a_int, q)];
                sum += std::exp(-beta() * dE);
            }
            const float pb = float{1} / (float{1} + sum);
            state_pbs.push_back(pb);
        }
        return state_pbs;
   }

   // Expected energy change for given spin i and current stay probabilitites
   [[nodiscard]] std::vector<float> get_expected_dEs_Potts(Index i, const std::vector<std::vector<float>>& state_probs, int q, int S) const {
        std::vector<float> exp_dEs(S);
        for (int b_int = 1; b_int < q; ++b_int) {
            for (int a_int = 0; a_int < b_int; ++a_int) {
                const Index I = get_I(a_int, b_int, q);
                float exp_dE = 0;
                if constexpr(!Hamiltonian::UsesNNN()) {
                    lat.forEachNeighbour(i, [&](Index j){
                        for (Index j_spin_index = 0; j_spin_index < static_cast<Index>(q); ++j_spin_index) {
                            auto idx_provider = [&](){ return lat.bondIndexBetween(i, j); };
                            const float J = b.getBond(idx_provider);
                            const Index a_Index = static_cast<Index>(a_int);
                            const Index b_Index = static_cast<Index>(b_int);
                            const float dE_single_bond = -J * (static_cast<float>(b_Index == j_spin_index) - static_cast<float>(a_Index == j_spin_index));
                            const float prob_spin_j = state_probs[j][j_spin_index];
                            exp_dE += prob_spin_j * dE_single_bond;
                        }
                    });                  
                }
                else {
                    lat.forEachNNNeighbour(i, [&](Index j){
                        for (Index j_spin_index = 0; j_spin_index < static_cast<Index>(q); ++j_spin_index) {
                            auto idx_provider = [&](){ return lat.bondIndexBetweenNNN(i, j); };
                            const float J = b.getBond(idx_provider);
                            const Index a_Index = static_cast<Index>(a_int);
                            const Index b_Index = static_cast<Index>(b_int);
                            const float dE_single_bond = -J * (static_cast<float>(b_Index == j_spin_index) - static_cast<float>(a_Index == j_spin_index));
                            const float prob_spin_j = state_probs[j][j_spin_index];
                            exp_dE += prob_spin_j * dE_single_bond;
                        }
                    });         
                }
                exp_dEs[I] = exp_dE;
            }
        }
        return exp_dEs;
   }
};

} // namespace model

#endif // MODEL_HPP
