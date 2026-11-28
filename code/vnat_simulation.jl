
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

optimizer = () -> begin
    model = Mosek.Optimizer()
    MOI.set(model, MOI.RawOptimizerAttribute("MSK_IPAR_LOG"), 0)
    MOI.set(model, MOI.RawOptimizerAttribute("MSK_IPAR_NUM_THREADS"), num_threads)
    MOI.set(model, MOI.RawOptimizerAttribute("MSK_DPAR_INTPNT_TOL_PATH"), 1e-7) # numeric stability (increase to 1e-6 if problems occur)

    return model
end

settings = [ # these translation rates are from Zhu et al., 2025.
    (tr, condition) for (tr, condition) in [
        (16, "Acetate"),
        (17, "Glutamate"),
        (19, "Ribose"),
        (20, "Alanine"),
        (21, "Succinate"),
        (23, "Glucose"),
    ]
]

include("config_sim.jl")
resolution = 250

dfs = []
@showprogress for (tr, condition) in settings
    _df = run_model(condition; translation_rate = tr, config = sim_config, optimizer, quiet = true, resolution, observed_exchanges=true)
    isempty(_df) && continue # some simulations are infeasible
    _df = @by _df [:Condition, :TranslationRate]  @astable begin
        idx = argmax(:mu)
        :mu = :mu[idx]
        :Membrane = :membrane_mass[idx]
        :TotalMass = :total_mass[idx]
        :HouseMass = :housekeeping_mass[idx]
        :Ribosome = :ribosome_mass[idx]
        :Metabolic = :metabolic_mass[idx]
        :Nucleotide = :Nucleotide[idx]
        :Carbon = :Carbon[idx]
        :AminoAcid = :Aminoacid[idx]
        :Lipid = :Lipid[idx]
        :Cofactor = :Cofactor[idx]
        :proteins = :proteins[idx]
        :fluxes = :fluxes[idx]
    end
    push!(dfs, _df)
end

df = vcat(dfs...)
CSV.write("out/vnat_basic_simulations.csv", df)

rmprocs(workers()) # clean up
