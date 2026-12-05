// ======================================================================================================================
// python_utils.hpp
// - Save float vector helper:
//      save simple 1D data vector of floating point values
//      Run from build/<preset-directory> so output is rooted at the project's data directory.
// =======================================================================================================================


#ifndef PYTHON_UTILS_HPP
#define PYTHON_UTILS_HPP

#include <vector>
#include <string>
#include <filesystem>
#include <iostream>

#include <cnpy.h>

#include "types.hpp"

namespace python_utils {

// Save vector with floating point values
inline void saveFloatVector(const std::vector<float>& data,
                            std::string data_folder,
                            std::string run_id,
                            std::string file_id,
                            std::vector<Index> shape = {})
{
    // Create the directory if not existent
    const std::filesystem::path project_root = std::filesystem::current_path().parent_path().parent_path();
    const std::filesystem::path dir = project_root / "data" / data_folder / run_id;
    std::filesystem::create_directories(dir);

    // Create the filepath
    const std::string filename = file_id + ".npy";
    const std::string filepath = (dir / filename).string();
    
    // Save the file
    if (shape.empty()) shape = { data.size() }; // Default shape: 1D vector
    cnpy::npy_save(filepath, data.data(), shape, "w");
    std::cout << "Saved: " << std::filesystem::absolute(filepath) << std::endl;
}

} // namespace python_utils

#endif // PYTHON_UTILS_HPP
