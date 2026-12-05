// =================================================================================================
// types.hpp
// - Type aliases of the project
// - Generic concepts for some types
// =================================================================================================


#ifndef TYPES_HPP
#define TYPES_HPP

#include <cstddef>         // std::size_t
#include <cstdint>         // std::int32_t
#include <concepts>

// Unsigned integer for indices and container sizes
using Index = std::size_t;

// Signed integer for arithmetic operations
using Int32 = std::int32_t;

// ----------------------------------------- Generic concepts -----------------------------------------

// Callable with Index
template<class F>
concept CallableWithIndex = requires(Index i, F& f) {
    { f(i) }        -> std::same_as<void>;
};

// Index provider
template<class P>
concept IsIdxProvider = requires(P& p) {
    { p() }         -> std::same_as<Index>;
};

// Matrix indices to spin index map
template<class MatrixSpinIndex>
concept IsMatrixSpinIndex = requires(Index x, Index y, MatrixSpinIndex&& matrix_spin_index) {
    { matrix_spin_index(x, y) }        -> std::same_as<Index>;
};

#endif // TYPES_HPP
