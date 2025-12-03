### 1. High-Level Goal

The program runs a large-scale computational experiment to simulate and compare two different mechanisms of clonal hematopoiesis (CH), which is the expansion of distinct populations (clones) of blood stem cells.

1.  **Driven CH**: A stem cell acquires a "driver" mutation that gives it a fitness advantage, causing it to multiply faster than its neighbors.
2.  **Driverless CH (TCL1A)**: A stem cell undergoes a "TCL1A activation" event. This creates a new, distinct clone that can be tracked, but this clone has **no fitness advantage**.

The ultimate goal is to run thousands of simulations to see how clones from these different mechanisms grow over a lifetime. By adjusting the rates in the configuration, you can compare the final distributions of these simulated clones to data from real patients to see which parameters best explain the observed biology.

### 2. Configuration Parameters (`config.cfg`)

The simulation is controlled by the `config.cfg` file. The `main` function reads this file at the start, so you can change these parameters without recompiling the code.

*   `r_driver = 0.001`
    *   **What it is**: The **Driver Mutation Rate**.
    *   **How it's used**: Controls the probability that a cell division results in a new clone with a fitness advantage. A higher value means more frequent driver mutations.

*   `mu_passenger = 1.0`
    *   **What it is**: The **Passenger Mutation Rate**.
    *   **How it's used**: Controls the rate of neutral mutations that accumulate in clones. These mutations don't affect fitness but act like a "clock," allowing you to see how many mutations a clone has accumulated over its lifetime.

*   `s_driver = 0.1`
    *   **What it is**: The **Driver Fitness Advantage (s)**.
    *   **How it's used**: This is the percentage boost in fitness a clone receives when it acquires a driver mutation. A value of `0.1` means the new clone multiplies 10% faster than its parent.

*   `tcl1a_activation_rate = 0.0005`
    *   **What it is**: The **TCL1A Activation Rate**.
    *   **How it's used**: This is the new parameter. It controls the probability that a cell division results in a new, trackable "TCL1A" clone that has **no fitness advantage**. It allows you to model clonal expansion without a driver mutation.

*   `t_end = 90.0`
    *   **What it is**: The simulation **End Time** in years.

*   `N_max = 20000`
    *   **What it is**: The **Maximum Population Size**. The simulation stops if the total number of cells exceeds this limit.

*   `initial_cells = 10000`
    *   **What it is**: The starting number of stem cells in the initial, healthy "wild-type" clone.

### 3. The `main` Function: The Experiment Orchestrator

The `main` function in `src/main.cpp` no longer just runs one simulation. It now manages the entire experiment:

1.  **Loop**: It loops 10,000 times. Each iteration is a complete, independent simulation of one person's 90-year lifespan.
2.  **Run Simulation**: Inside the loop, it creates a `Simulation` object and calls `sim.run(false)` to execute one full simulation.
3.  **Analyze the Outcome**: After each 90-year simulation is complete, the code analyzes the final population of clones to find the "dominant" one. The dominant clone is defined as the largest clone that is **not** wild-type (i.e., it must have either `is_driver = true` or `is_tcl1a = true`).
4.  **Record Results**: If a dominant clone is found, key statistics about it are stored: its type ("driver" or "tcl1a"), its final size, its age, and when it was born.
5.  **Aggregate and Save**: After all 10,000 simulations are done, the collected statistics are saved into a single summary file: `tcl1a_simulations.csv`. This file does *not* contain the raw data of every clone, but rather the high-level outcome of each of the 10,000 experiments.

### 4. The Simulation Engine: How a Single Simulation Works

This logic is contained within the `Simulation` class. The core `cycle()` function, which advances time and chooses a clone for an event, remains the same. The key change is in the `birth()` method, which now decides what kind of new clone might be created.

When a "birth" event (a cell division) is chosen for a cell, the following checks happen **in this specific order**:

1.  **Check for Driver Mutation**: Is `random_number < r_driver / total_fitness`?
    *   If `true`, a new **driver** clone is created. It gets a fitness boost (`+ s_driver`) and is marked `is_driver = true`.

2.  **Check for TCL1A Activation**: If the first check was false, is `random_number < tcl1a_activation_rate / total_fitness`?
    *   If `true`, a new **TCL1A** clone is created. It gets **no fitness boost** and is marked `is_tcl1a = true`. This is the "driverless" mechanism.

3.  **Check for Passenger Mutation**: If both checks above were false, does it acquire a neutral passenger mutation?
    *   If `true`, a new clone is created that is identical to its parent but has a higher `n_passengers` count. This has no effect on fitness.

4.  **Simple Duplication**: If none of the above occurred, the cell simply duplicates. No new clone is created. The parent clone's cell count is incremented, and the total population size grows by one.

In summary, the simulation is a sophisticated tool for comparing the long-term growth dynamics of fitness-driven clonal expansion versus a new, fitness-neutral expansion mechanism, providing a statistical basis for comparison against real-world biological data.