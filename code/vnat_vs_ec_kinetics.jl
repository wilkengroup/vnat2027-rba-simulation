
const number_processes = 64 # TODO change this to match the size of your computer
const num_threads = 1 # keep this to 1, otherwise your processes will thrash

using LinearAlgebra
BLAS.set_num_threads(num_threads)

using Distributed, ProgressMeter
nprocs() == 1 && addprocs(number_processes)

isdir("out") || mkdir("out")

@everywhere begin
    using COBREXA, CSV, DataFrames, DataFramesMeta, JuMP
    import AbstractFBCModels as A
    import ConstraintTrees as C
    import COBREXA as X
    import Tables, CSV, DataFrames, DataFramesMeta
    using Serialization, Statistics
    using Mosek, MosekTools, CliqueTrees
    using VibrioNatriegens  
    include("simplify.jl")
    include("srba.jl")  
end

include("config_sim.jl")

optimizer = () -> begin
    model = Mosek.Optimizer()
    MOI.set(model, MOI.RawOptimizerAttribute("MSK_IPAR_LOG"), 0)
    MOI.set(model, MOI.RawOptimizerAttribute("MSK_IPAR_NUM_THREADS"), num_threads)
    MOI.set(model, MOI.RawOptimizerAttribute("MSK_DPAR_INTPNT_TOL_PATH"), 1e-7) # numeric stability (increase to 1e-6 if problems occur)

    return model
end

resolution = 50
extra_masses = range(0, 500, length = 500) # allow the models to have more proteome capacity

settings = [ # we are only interested in seeing what happens at the experimentally observed growth rate
    (gbnd-0.1, gbnd + 0.2, tr, condition, kinetics) 
    for (gbnd, tr, condition) in [
        (0.63, 16, "Acetate"),
        (0.67, 17, "Glutamate"),
        (0.87, 19, "Ribose"),
        (0.95, 20, "Alanine"),
        (1.05, 21, "Succinate"),
        (1.74, 23, "Glucose"),
    ] for kinetics in ["vn-kinetics", "ec-kinetics"]
]

dfs = []
@showprogress for (glb, gub, tr, condition, kinetics) in settings # this meter is less useful because the time intensive stuff happens only 6 times...
    _df = run_model(condition; translation_rate = tr, resolution, config = sim_config, optimizer, quiet = true, extra_masses, scan_lb = glb, scan_ub = gub, kapp_root = kinetics)
    isempty(_df) && continue # some simulations are infeasible
    _df = @by _df [:Condition, :TranslationRate, :ExtraMass, :KineticData]  @astable begin
        idx = argmax(:mu)
        :mu = :mu[idx]
        :Membrane = :membrane_mass[idx]
        :TotalMass = :total_mass[idx]
        :HouseMass = :housekeeping_mass[idx]
        :Ribosome = :ribosome_mass[idx]
        :Nucleotide = :Nucleotide[idx]
        :Carbon = :Carbon[idx]
        :AminoAcid = :Aminoacid[idx]
        :Lipid = :Lipid[idx]
        :Cofactor = :Cofactor[idx]
    end
    push!(dfs, _df)
end

df = vcat(dfs...)
CSV.write("out/vnat_vs_ec_kinetics.csv", df)

rmprocs(workers()) # clean up

