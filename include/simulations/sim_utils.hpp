// =================================================================================================
// sim_utils.hpp
// - Get temperatures helper:
//      evenly spaced in three invervals (low, critical, high)
//      different densities through different interval lengths and number of data points
// - Parse command-line arguments:
//     run id (str)
//     seed (uint64_t)
// =================================================================================================


#ifndef SIM_UTILS_HPP
#define SIM_UTILS_HPP

#include <vector>
#include <cstdint>          // std::unit64_t
#include <limits>           // std::numeric_limits
#include <stdexcept>        // std::runtime_error

#include "types.hpp"
#include "math.hpp"         // linspace

namespace simulation {

// Get temperatures (low temperatures, critical regime, high temperatures)
[[nodiscard]] inline std::vector<float> getTs(float a, float b, float c, float d,
					      int n1, int n2, int n3)
{
    // Create the three intervals
    const std::vector<float> Ts_low = math::linspace(a, b, n1);
    const std::vector<float> Ts_mid = math::linspace(b, c, n2);
    const std::vector<float> Ts_high = math::linspace(c, d, n3);

    // Merge the intervals
    std::vector<float> Ts{};
    Ts.reserve(Ts_low.size() + Ts_mid.size() + Ts_high.size());
    
    for (Index i = 0; i < Ts_low.size(); ++i) {
        Ts.push_back(Ts_low[i]);
    }

    for (Index i = 1; i < Ts_mid.size(); ++i) { // Skip first element
        Ts.push_back(Ts_mid[i]);
    }

    for (Index i = 1; i < Ts_high.size(); ++i) { // Skip first element
        Ts.push_back(Ts_high[i]);
    }

    return Ts;
}

// Parse command-line arguments

// Small helper struct holding all CLAs
struct CLA {
    std::string run_id;
    std::uint64_t seed;
};

[[nodiscard]] inline CLA parse_cla(int argc, char** argv)
{
    // Require set flags for all CLAs without default
    std::string run_id;
    bool run_id_set = false;
    std::uint64_t seed = 123456789ULL;

    // Iterate over all given CLAs: skip argv[0] which is the program name
    for (int i = 1; i < argc; ++i) {
        const std::string arg = argv[i];
        
        if (arg.starts_with("--run_id=")) {
            run_id = arg.substr(9);
            run_id_set = true;
        }
        else if (arg.starts_with("--seed=")) {
            const std::string seed_string = arg.substr(7);
            try {
                Index pos;
                const auto tmp = std::stoull(seed_string, &pos, 10);
                if (pos != seed_string.size()) {
                    throw std::runtime_error("parse_cla: Invalid --seed value: " + seed_string);
                }
                if (tmp > std::numeric_limits<std::uint64_t>::max()) {
                    throw std::runtime_error("parse_cla: Seed exceeds numeric limits for uint64_t: " + seed_string);
                }
                seed = static_cast<std::uint64_t>(tmp);
            }
            catch (const std::exception&) {
                throw std::runtime_error("parse_cla: Invalid --seed value: " + seed_string);
            }
        }
        else {
            throw std::runtime_error("parse_cla: Unknown command line argument: " + arg);
        }
    }

    // Check if all required CLAs are set
    if (!run_id_set) {
        throw std::runtime_error("parse_cla: Missing required argument: --run_id");   
    }

    return CLA{run_id, seed};
}

} // namespace simulation

#endif // SIM_UTILS_HPP
