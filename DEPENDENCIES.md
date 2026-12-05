# Dependencies

The Linux build uses GCC in C++23 mode and GNU Make. The CMake project requires 3.21 or newer. The checked-in presets use schema version 5 and require CMake 3.24 or newer. [Preset format](https://cmake.org/cmake/help/latest/manual/cmake-presets.7.html#format)

| C++ dependency | Role |
| --- | --- |
| Boost 1.88 or newer | Bit-packed binary spins and the xoshiro256 random engine |
| Eigen 3.4 or newer | Eigenvalues and matrix rank in the order-parameter calculations |
| cnpy | Writes NumPy arrays from C++ |
| zlib | Linked dependency of cnpy |
| fmt | Formats filenames and simulation logs |

The vcpkg registry baseline and the cnpy source revision are pinned in the repository. [Manifest](vcpkg.json) · [Registry](vcpkg-configuration.json) · [cnpy overlay](overlay-ports/cnpy/portfile.cmake)

The Python analysis uses NumPy and pandas for statistics and Matplotlib for plots.
