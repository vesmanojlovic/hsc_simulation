#include <iostream>
#include <fstream>
#include <string>
#include <stdexcept>
#include <vector>
#include <algorithm>
#include "simulation.h"

// Struct to hold the processed results from a single simulation run
struct SimulationResult {
    int simulation_index;
    std::string clone_type;
    int driver_id;
    double driver_age;
    double driver_birth_time;
    int passengers_at_birth;
    long long final_cell_count;
};

// Function to parse parameters from a config file
void load_parameters(const std::string& config_filename, Parameters& params) {
    std::ifstream config_file(config_filename);
    if (!config_file.is_open()) {
        throw std::runtime_error("Error: Could not open config file " + config_filename);
    }

    std::string line;
    while (std::getline(config_file, line)) {
        if (line.empty() || line[0] == '#') continue;
        size_t delimiter_pos = line.find('=');
        if (delimiter_pos != std::string::npos) {
            std::string key = line.substr(0, delimiter_pos);
            std::string value_str = line.substr(delimiter_pos + 1);
            key.erase(0, key.find_first_not_of(" \t"));
            key.erase(key.find_last_not_of(" \t") + 1);
            value_str.erase(0, value_str.find_first_not_of(" \t"));
            value_str.erase(value_str.find_last_not_of(" \t") + 1);
            double value = std::stod(value_str);
            if (key == "r_driver") params.r_driver = value;
            else if (key == "mu_passenger") params.mu_passenger = value;
            else if (key == "s_driver") params.s_driver = value;
            else if (key == "tcl1a_activation_rate") params.tcl1a_activation_rate = value;
            else if (key == "t_end") params.t_end = value;
            else if (key == "N_max") params.N_max = static_cast<int>(value);
            else if (key == "initial_cells") params.initial_cells = static_cast<int>(value);
        }
    }
}

// Function to save the aggregated simulation results
void save_simulation_results(const std::vector<SimulationResult>& results, const std::string& filename) {
    std::ofstream outfile(filename);
    if (!outfile.is_open()) {
        std::cerr << "Error: Could not open file " << filename << std::endl;
        return;
    }
    outfile << "simulation_index,clone_type,driver_id,driver_age,driver_birth_time,passengers_at_birth,final_cell_count" << std::endl;
    for (const auto& res : results) {
        outfile << res.simulation_index << ","
                << res.clone_type << ","
                << res.driver_id << ","
                << res.driver_age << ","
                << res.driver_birth_time << ","
                << res.passengers_at_birth << ","
                << res.final_cell_count << std::endl;
    }
}


int main() {
    Parameters params;
    try {
        load_parameters("config.cfg", params);
    } catch (const std::exception& e) {
        std::cerr << e.what() << std::endl;
        return 1;
    }

    std::cout << "Starting batch of 10,000 simulations with TCL1A parameter..." << std::endl;
    
    const int num_simulations = 10000;
    std::vector<SimulationResult> results;

    for (int i = 1; i <= num_simulations; ++i) {
        Simulation sim(params);
        sim.run(false);
        const auto& final_clones = sim.get_results();

        // Find the dominant clone (either driver or tcl1a)
        auto it = std::max_element(final_clones.begin(), final_clones.end(),
            [](const HSC& a, const HSC& b) {
                // Prioritize driver/tcl1a clones over wild-type
                bool a_is_special = a.is_driver || a.is_tcl1a;
                bool b_is_special = b.is_driver || b.is_tcl1a;
                if (a_is_special != b_is_special) return !a_is_special;
                // If both are same type (special or not), sort by cell count
                return a.n_cells < b.n_cells;
            });

        if (it != final_clones.end() && (it->is_driver || it->is_tcl1a)) {
            const HSC& dominant_clone = *it;
            
            std::string clone_type = "unknown";
            if (dominant_clone.is_driver) clone_type = "driver";
            else if (dominant_clone.is_tcl1a) clone_type = "tcl1a";

            int passengers_at_birth = 0;
            if (dominant_clone.parent_id != -1) {
                 auto parent_it = std::find_if(final_clones.begin(), final_clones.end(), 
                    [&](const HSC& c){ return c.id == dominant_clone.parent_id; });
                if(parent_it != final_clones.end()){
                    passengers_at_birth = parent_it->n_passengers;
                }
            }

            results.push_back({
                i,
                clone_type,
                dominant_clone.id,
                params.t_end - dominant_clone.t_birth, // driver_age
                dominant_clone.t_birth,
                passengers_at_birth,
                dominant_clone.n_cells
            });
        }
        
        if (i % 100 == 0) {
            std::cout << "Completed " << i << " of " << num_simulations << " simulations." << std::endl;
        }
    }

    std::cout << "Simulation batch finished. Found dominant clones in " << results.size() << " simulations." << std::endl;

    const std::string output_filename = "tcl1a_simulations.csv";
    save_simulation_results(results, output_filename);

    std::cout << "Aggregated results saved to " << output_filename << std::endl;

    return 0;
}
