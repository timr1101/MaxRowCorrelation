# MaxRowCorrelation

Large-scale Markov chain Monte Carlo simulations in C++23, run on TU Chemnitz’s RIESZ Linux cluster with Slurm. The experiments compare order parameters for statistical spin models across lattice sizes and temperatures.

## Workload distribution

Independent samples can run on different CPUs. The Slurm job array assigns each task a batch of samples and a distinct random seed. Within a task, the C++ driver handles equilibration, temperature updates and measurements. Tasks write separate NumPy files, so Python can aggregate the measurements across runs.

## Build and run on Linux

Use GCC with C++23 support, GNU Make, CMake 3.24 or newer and a bootstrapped vcpkg checkout. Each experiment has its own CMake preset.
Jobs that use the included Slurm script must be submitted from the repository root on a shared filesystem.

### Example

```bash
export VCPKG_ROOT="$HOME/vcpkg"
cmake --list-presets
experiment=glass_cubic_ising_gaussian
CXX=g++ cmake --preset "linux-gnu12-vcpkg-${experiment}" -DCMAKE_BUILD_TYPE=Release
cmake --build --preset "build-linux-${experiment}" --parallel 2

sbatch slurm/spin_glass.sbatch
squeue -u "$USER"
```

Set the partition, account and time limit as required by your cluster. Slurm records a separate log for each array task.

## Analysis

The Python tools read annealing measurements one trial at a time and compute means and fluctuations by lattice size and temperature. The plotting scripts take a run ID and can display or save the plots.
