// ========================================================================================================
// multiplication_nnn.hpp
// H = Sum_over_all_nnn(-J * spin 1 * spin 2) + external field
// Note: NNN always includes NN by definition.
// ========================================================================================================


#ifndef MULTIPLICATION_NNN_HPP
#define MULTIPLICATION_NNN_HPP

#include <cassert>
#include <span>
#include <algorithm>                // std::sort, std::lower_bound
#include <vector>
#include <utility>                  // std::pair

#include "types.hpp"
#include "lattices/lattice.hpp"                // IsLattice
#include "spin_states/spin_state.hpp"          // IsSpinState
#include "bonds/bonds.hpp"                     // IsBonds
#include "fields/field.hpp"                    // IsField
#include "math.hpp"                            // inner
#include "fields/no_field.hpp"                 // NoField

namespace hamiltonian {

class MultiplicationNNN {
public:
    // Prevent instantiation (Hamiltonian is stateless policy)
    MultiplicationNNN() = delete;

    // Uses next nearest neighbours flag
    [[nodiscard]] static constexpr bool UsesNNN() noexcept { return true; } 

    // Get the current total energy
    template<class Lattice, class SpinState, class Bonds, class Field = field::NoField>
        requires lattice::IsLattice<Lattice> &&
                 spin_state::IsSpinState<SpinState> &&
                 bonds::IsBonds<Bonds> &&
                 field::IsField<Field, typename SpinState::SpinType> &&
                 SpinState::template accepts<MultiplicationNNN> && // Check if the SpinState is compatible with this Hamiltonian
                 requires(typename SpinState::SpinType s_x, typename SpinState::SpinType s_y) { math::inner(s_x, s_y); } // Make the concept fail if inner fails
    [[nodiscard]] static float E(const Lattice& lat, const SpinState& state, const Bonds& b, const Field& h)
    {
        // Sum in double to reduce rounding errors
        double energy{};

        const Index size_s = lat.sizeS();
        for (Index i = 0; i < size_s; ++i) {

            // Get the spin value of spin i
            const typename SpinState::SpinType s_i = state.getSpin(i);

            // i) Pair interaction terms (count every bond once)
            lat.forEachNNNeighbour(i, [&](Index j){
                if (j > i) {
                    // Get the bond value
                    auto idx_provider = [&](){ return lat.bondIndexBetweenNNN(i, j); };
                    const float J = b.getBond(idx_provider);

                    // Get the spin value of spin j
                    const typename SpinState::SpinType s_j = state.getSpin(j);

                    // Update the total energy
                    const float prod = math::inner(s_i, s_j);
                    energy += -J * prod;
                }
            });

            // ii) External field terms
            energy += h.term(i, s_i);
        }
        
        return static_cast<float>(energy);
    }

    // Energy change for a single spin flip
    template<class Lattice, class SpinState, class Bonds, class Field = field::NoField>
        requires lattice::IsLattice<Lattice> &&
                 spin_state::IsSpinState<SpinState> &&
                 bonds::IsBonds<Bonds> &&
                 field::IsField<Field, typename SpinState::SpinType> &&
                 SpinState::template accepts<MultiplicationNNN> && // Check if the SpinState is compatible with this Hamiltonian
                 requires(typename SpinState::SpinType s_x, typename SpinState::SpinType s_y) { math::inner(s_x, s_y); } // Make the concept fail if inner fails
    [[nodiscard]] static float dE(const Lattice& lat, const SpinState& state, const Bonds& b, const Field& h,
                                  Index i, typename SpinState::SpinType old_s, typename SpinState::SpinType new_s)
    {
        // Sum in double
        double d_energy{};

        // i) Changed pair interaction terms
        lat.forEachNNNeighbour(i, [&](Index j){
            // Get the bond value
            auto idx_provider = [&](){ return lat.bondIndexBetweenNNN(i, j); };
            const float J = b.getBond(idx_provider);

            // Get the spin value of spin j
            const typename SpinState::SpinType s_j = state.getSpin(j);

            // Total energy change
            const float old_prod = math::inner(old_s, s_j);
            const float new_prod = math::inner(new_s, s_j);
            d_energy -= -J * old_prod;
            d_energy += -J * new_prod;
        });

        // ii) Changed field term
        d_energy -= h.term(i, old_s);
        d_energy += h.term(i, new_s);

        return static_cast<float>(d_energy);
    }

    // Energy change for flipping a cluster of spins
    // This method is optimized for small and medium sized clusters (≲ 1000 sites).
    template<class Lattice, class SpinState, class Bonds, class Field = field::NoField, bool EdgesOnly = true>
        requires lattice::IsLattice<Lattice> &&
                 spin_state::IsSpinState<SpinState> &&
                 bonds::IsBonds<Bonds> &&
                 field::IsField<Field, typename SpinState::SpinType> &&
                 SpinState::template accepts<MultiplicationNNN> && // Check if the SpinState is compatible with this Hamiltonian
                 requires(typename SpinState::SpinType s_x, typename SpinState::SpinType s_y) { math::inner(s_x, s_y); } // Make the concept fail if inner fails
    [[nodiscard]] static float dECluster(const Lattice& lat, const SpinState& state, const Bonds& b, const Field& h,
                                         std::span<const Index> indices,
                                         std::span<const typename SpinState::SpinType> old_s_cluster,
                                         std::span<const typename SpinState::SpinType> new_s_cluster)
    {
        // Determine the size of the cluster
        const Index cluster_size = indices.size();
        assert((old_s_cluster.size() == cluster_size &&
                new_s_cluster.size() == cluster_size) &&
               "dECluster: Expected the same number of spin indices, old spin values and new spin values.");

        // Build an ascending sorted copy of indices which holds their original positions in indices too
        // Applying binary search later to check if spin j is part of the cluster will therefore run with complexity O(cluster_size * log(cluster_size)).
        std::vector<std::pair<Index, Index>> indices_pos_sorted;
        indices_pos_sorted.reserve(cluster_size);
        for(Index p = 0; p < cluster_size; ++p) {
            indices_pos_sorted.emplace_back(indices[p], p);
        }
        std::sort(indices_pos_sorted.begin(), indices_pos_sorted.end(),
                  [](std::pair<Index, Index> a, std::pair<Index, Index> b){ return a.first < b.first; });

        // Sum in double
        double d_energy{};

        for(Index cluster_idx = 0; cluster_idx < cluster_size; ++cluster_idx) {
            const Index i = indices[cluster_idx];
            const typename SpinState::SpinType old_s_i = old_s_cluster[cluster_idx];
            const typename SpinState::SpinType new_s_i = new_s_cluster[cluster_idx];

            // i) Changed pair interaction terms (count every bond once)
            lat.forEachNNNeighbour(i, [&](Index j){
                // Binary search for spin index j in the sorted version of indices
                // Increase the iterator as long as the found spin index is smaller than j.
                auto iter = std::lower_bound(indices_pos_sorted.begin(), indices_pos_sorted.end(), j,
                            [](std::pair<Index, Index> a, Index v){ return a.first < v; });
                // "j in cluster" <=> iterator stopped before the last element and the found element (>= j) is exactly j (not > j)
                const bool j_in_cluster = (iter != indices_pos_sorted.end() && iter->first == j);

                // Case A: spin j is part of the cluster
                if (j_in_cluster) {
                    // Usually no energy change for bonds inside the cluster
                    if constexpr (!EdgesOnly) {
                        // Count every bond once
                        if (j > i) {
                            // Get the bond value
                            auto idx_provider = [&](){ return lat.bondIndexBetweenNNN(i, j); };
                            const float J = b.getBond(idx_provider);

                            // Retrive the old and new spin value of spin j
                            const Index pos_j = iter->second;
                            const typename SpinState::SpinType old_s_j = old_s_cluster[pos_j];
                            const typename SpinState::SpinType new_s_j = new_s_cluster[pos_j];

                            // Total energy change
                            const float old_prod = math::inner(old_s_i, old_s_j);
                            const float new_prod = math::inner(new_s_i, new_s_j);
                            d_energy -= -J * old_prod;
                            d_energy += -J * new_prod;                               
                        } 
                    }
                }
                // Case B: spin j is not part of the cluster
                // Therefore, each "broken bond" is already counted exactly once.
                else {
                    // Get the bond value
                    auto idx_provider = [&](){ return lat.bondIndexBetweenNNN(i, j); };
                    const float J = b.getBond(idx_provider);

                    // Get the spin value of spin j
                    const typename SpinState::SpinType s_j = state.getSpin(j);

                    // Total energy change
                    const float old_prod = math::inner(old_s_i, s_j);
                    const float new_prod = math::inner(new_s_i, s_j);
                    d_energy -= -J * old_prod;
                    d_energy += -J * new_prod;  
                }
            });

            // ii) Changed field terms
            d_energy -= h.term(i, old_s_i);
            d_energy += h.term(i, new_s_i);
        }

        return static_cast<float>(d_energy);
    }
};

} // namespace hamiltonian

#endif // MULTIPLICATION_NNN_HPP
