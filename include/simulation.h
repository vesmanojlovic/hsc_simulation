#ifndef SIMULATION_H
#define SIMULATION_H

#include <vector>
#include <random>

// Represents a single Hematopoietic Stem Cell clone
struct HSC {
    int id;                 // Unique identifier for the clone
    int parent_id;          // ID of the parent clone
    double fitness;         // Proliferation fitness advantage
    int n_passengers;       // Number of neutral passenger mutations
    long long n_cells;      // Number of cells in this clone
    double t_birth;         // Simulation time of clone's appearance
    bool is_driver;         // Whether this clone has a driver mutation
    bool is_tcl1a;          // Whether this clone was activated by TCL1A

    HSC(int id, int parent_id, double fitness, int n_passengers, long long n_cells, double t_birth, bool is_driver, bool is_tcl1a)
        : id(id), parent_id(parent_id), fitness(fitness), n_passengers(n_passengers),
          n_cells(n_cells), t_birth(t_birth), is_driver(is_driver), is_tcl1a(is_tcl1a) {}
};

// Parameters for the simulation
struct Parameters {
    double r_driver;        // Driver mutation rate
    double mu_passenger;    // Passenger mutation rate
    double s_driver;        // Fitness advantage of a driver mutation
    double tcl1a_activation_rate; // TCL1A activation rate
    double t_end;           // End time of the simulation in years
    int N_max;              // Maximum number of stem cells
    int initial_cells;      // Initial number of stem cells in the wild-type clone
};

// Main class to manage and run the simulation
class Simulation {
public:
    Simulation(Parameters params);
    void run(bool log_progress);
    const std::vector<HSC>& get_results() const;

private:
    void cycle();
    void birth(int clone_idx, double total_fitness);
    void death(int clone_idx, double total_fitness);
    void report_progress();

    Parameters params;
    std::vector<HSC> clones;
    double time;
    double last_report_time;
    int next_clone_id;
    long long total_cells;

    std::mt19937 rng; // Mersenne Twister random number generator
};

#endif // SIMULATION_H
