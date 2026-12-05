cmake_minimum_required(VERSION 3.21)
project(MaxRowCorrelation LANGUAGES CXX)

# --- C++ standard ---
set(CMAKE_CXX_STANDARD 23)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

# --- Compiler diagnostics ---
add_compile_options(-fconcepts-diagnostics-depth=4)

# --- Dependencies ---
find_package(Eigen3 3.4 REQUIRED CONFIG)
find_package(Boost 1.88 REQUIRED)
find_package(ZLIB REQUIRED)
find_package(cnpy REQUIRED CONFIG)
find_package(fmt CONFIG REQUIRED)

# --- Select a simulation ---
if(NOT DEFINED SELECT_SIM)
    message(FATAL_ERROR "You must set -DSELECT_SIM=<mrc_square_q2_fm|mrc_square_q3_fm|mrc_dice_q3_afm|j1j2_square_g_small|
                         j1j2_honeycomb_test|j1j2_honeycomb_fbc|j1j2_honeycomb_dESplit|j1j2_honeycomb_P|
                         mrc_dice_ising_afm|mrc_square_ising_fm|glass_cubic_ising_gaussian> when configuring CMake.")
endif()

if (SELECT_SIM STREQUAL "mrc_square_q2_fm")
    set(SIM_SRC src/simulations/mrc/square_q2_fm.cpp)
    set(LATTICE_SRC src/lattices/square.cpp)
elseif (SELECT_SIM STREQUAL "mrc_square_q3_fm")
    set(SIM_SRC src/simulations/mrc/square_q3_fm.cpp)
    set(LATTICE_SRC src/lattices/square.cpp)
elseif(SELECT_SIM STREQUAL "mrc_dice_q3_afm")
    set(SIM_SRC src/simulations/mrc/dice_q3_afm.cpp)
    set(LATTICE_SRC src/lattices/dice.cpp)     
elseif (SELECT_SIM STREQUAL "j1j2_square_g_small")
    set(SIM_SRC src/simulations/j1j2/square_g_small.cpp)
    set(LATTICE_SRC src/lattices/square.cpp)
elseif (SELECT_SIM STREQUAL "j1j2_honeycomb_test")
    set(SIM_SRC src/simulations/j1j2/honeycomb_test.cpp)
    set(LATTICE_SRC src/lattices/honeycomb.cpp)
elseif (SELECT_SIM STREQUAL "j1j2_honeycomb_fbc")
    set(SIM_SRC src/simulations/j1j2/honeycomb_fbc.cpp)
    set(LATTICE_SRC src/lattices/honeycomb_fbc.cpp)
elseif (SELECT_SIM STREQUAL "j1j2_honeycomb_dESplit")
    set(SIM_SRC src/simulations/j1j2/honeycomb_dE_split.cpp)
    set(LATTICE_SRC src/lattices/honeycomb.cpp)
elseif (SELECT_SIM STREQUAL "j1j2_honeycomb_P")
    set(SIM_SRC src/simulations/j1j2/honeycomb_P.cpp)
    set(LATTICE_SRC src/lattices/honeycomb.cpp)
elseif (SELECT_SIM STREQUAL "mrc_dice_ising_afm")
    set(SIM_SRC src/simulations/mrc/dice_ising_afm.cpp)
    set(LATTICE_SRC src/lattices/dice.cpp)
elseif (SELECT_SIM STREQUAL "mrc_square_ising_fm")
    set(SIM_SRC src/simulations/mrc/square_ising_fm.cpp)
    set(LATTICE_SRC src/lattices/square.cpp)
elseif (SELECT_SIM STREQUAL "glass_cubic_ising_gaussian")
    set(SIM_SRC src/simulations/spin_glasses/cubic_ising_gaussian.cpp)
    set(LATTICE_SRC src/lattices/simple_cubic.cpp)
else()
    message(FATAL_ERROR "Unknown SELECT_SIM='${SELECT_SIM}'. Valid options: mrc_square_q2_fm, mrc_square_q3_fm, mrc_dice_q3_afm, j1j2_square_g_small,
                                                                            j1j2_honeycomb_test, j1j2_honeycomb_fbc, j1j2_honeycomb_dESplit, j1j2_honeycomb_P,
                                                                            mrc_dice_ising_afm, mrc_square_ising_fm, glass_cubic_ising_gaussian.")
endif()

# --- Executables and libraries ---
add_executable(simulation
    ${SIM_SRC}
    ${LATTICE_SRC}
)

target_include_directories(simulation PRIVATE
    ${CMAKE_SOURCE_DIR}/include
    ${Boost_INCLUDE_DIRS}
)

target_link_libraries(simulation
	PRIVATE
		Eigen3::Eigen
		cnpy::cnpy
		ZLIB::ZLIB
		fmt::fmt
)
target_include_directories(simulation PRIVATE ${Boost_INCLUDE_DIRS})
