#include "simulation.h"
#include <iostream>
#include <fstream>
#include <iomanip>
#include <numeric>
#include <algorithm>
#include <cmath>

Simulation::Simulation(Parameters params)
    : params(params), time(0.0), last_report_time(0.0), next_clone_id(1), total_cells(params.initial_cells),
      rng(std::random_device{}()) {
    // Initialize with a single wild-type clone
    clones.emplace_back(0, -1, 1.0, 0, params.initial_cells, 0.0, false, false);
}

void Simulation::report_progress() {
    std::cout << "Time: " << std::fixed << std::setprecision(2) << time
              << " years | Total Cells: " << total_cells
              << " | Clones: " << clones.size() << std::endl;
}

void Simulation::run(bool log_progress) {
    while (time < params.t_end && total_cells > 0 && total_cells < params.N_max) {
        cycle();
        if (log_progress && time >= last_report_time + 1.0) {
            report_progress();
            last_report_time = time;
        }
    }
}

void Simulation::cycle() {
    // Calculate total fitness of the population
    double total_fitness = 0.0;
    for (const auto& clone : clones) {
        total_fitness += clone.n_cells * clone.fitness;
    }

    if (total_fitness <= 0) return;

    // Time step is exponentially distributed
    time += 1.0 / total_fitness;

    // Choose a clone to undergo birth or death
    std::uniform_real_distribution<> dist(0, 1);
    double r = dist(rng);

    double cumulative_p = 0.0;
    int chosen_clone_idx = -1;

    for (size_t i = 0; i < clones.size(); ++i) {
        cumulative_p += (clones[i].n_cells * clones[i].fitness) / total_fitness;
        if (r < cumulative_p) {
            chosen_clone_idx = i;
            break;
        }
    }

    if (chosen_clone_idx != -1) {
        // Decide between birth and death (50/50 chance)
        if (dist(rng) < 0.5) {
            birth(chosen_clone_idx, total_fitness);
        } else {
            death(chosen_clone_idx, total_fitness);
        }
    }

    // Cull clones with no cells
    clones.erase(std::remove_if(clones.begin(), clones.end(),
                                [](const HSC& clone) {
                                    return clone.n_cells <= 0;
                                }),
                 clones.end());
}

void Simulation::birth(int clone_idx, double total_fitness) {
    // Copy parent clone's data before any potential reallocation
    int parent_id = clones[clone_idx].id;
    double parent_fitness = clones[clone_idx].fitness;
    int parent_n_passengers = clones[clone_idx].n_passengers;

    // Check for mutations/activations
    std::uniform_real_distribution<> dist(0, 1);
    if (dist(rng) < params.r_driver / total_fitness) { // Driver mutation
        clones.emplace_back(next_clone_id++, parent_id, parent_fitness + params.s_driver,
                            parent_n_passengers, 1, time, true, false);
        clones[clone_idx].n_cells--;
    } else if (dist(rng) < params.tcl1a_activation_rate / total_fitness) { // TCL1A activation
        clones.emplace_back(next_clone_id++, parent_id, parent_fitness, // No fitness advantage
                            parent_n_passengers, 1, time, false, true);
        clones[clone_idx].n_cells--;
    }
    else {
        // Check for passenger mutation
        std::poisson_distribution<> passenger_dist(params.mu_passenger / total_fitness);
        int new_passengers = passenger_dist(rng);

        if (new_passengers > 0) {
            clones.emplace_back(next_clone_id++, parent_id, parent_fitness,
                                parent_n_passengers + new_passengers, 1, time, false, false);
            clones[clone_idx].n_cells--;
        } else {
            clones[clone_idx].n_cells++;
            total_cells++; // Only increment on simple birth
        }
    }
}

void Simulation::death(int clone_idx, double total_fitness) {
    clones[clone_idx].n_cells--;
    total_cells--;
}

const std::vector<HSC>& Simulation::get_results() const {
    return clones;
}

// Helper to save results to CSV
void save_results_to_csv(const std::vector<HSC>& clones, const std::string& filename) {
    std::ofstream outfile(filename);
    if (!outfile.is_open()) {
        std::cerr << "Error: Could not open file " << filename << std::endl;
        return;
    }

    // Write header
    outfile << "id,parent_id,fitness,n_passengers,n_cells,t_birth,is_driver" << std::endl;

    // Write data
    for (const auto& clone : clones) {
        outfile << clone.id << ","
                << clone.parent_id << ","
                << clone.fitness << ","
                << clone.n_passengers << ","
                << clone.n_cells << ","
                << clone.t_birth << ","
                << (clone.is_driver ? "true" : "false") << std::endl;
    }
}
