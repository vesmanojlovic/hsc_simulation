include("./simulation.jl")
using CSV
using YAML

config = YAML.load_file("config.yml")

date = config["simulation"]["date"]
n_sims = config["simulation"]["n_sims"]

for (run_name, run_params) in config["run_modes"]
    println("Running simulation: ", run_name)

    results = HscSim.main(
        n_sims;
        two_drivers=run_params["two_drivers"],
        relative_fitness_between_drivers=run_params["relative_fitness"],
        tcl1a_simulation=run_params["tcl1a_simulation"],
        tcl1a_activation_rate=run_params["tcl1a_activation_rate"],
        parameters=config["parameters"]
    )

    show(results)
    CSV.write("HSC_sim_results_$(run_name)_$date.csv", results, delim = "\t")
end