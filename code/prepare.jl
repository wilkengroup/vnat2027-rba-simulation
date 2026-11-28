using DataFrames, CSV, DataFramesMeta, Tables
using FASTX, COBREXA
import AbstractFBCModels as A
import ConstraintTrees as C
import COBREXA as X
using Mosek, MosekTools, CliqueTrees
using Serialization, Statistics
using VibrioNatriegens

include("simplify.jl")
include("config_prep.jl")
optimizer = Mosek.Optimizer

function is_transporter_name(model, rid)
    startswith(rid, "EX_") && return true
    mids = model.reactions[rid].stoichiometry |> keys |> collect
    any(occursin("_", string(x)) for x in mids) || return false

    unique(x -> last.(split.(x, "_")), mids) |> length != 1
end


isdir("tmp") || mkdir("tmp")

# Serialize base model once, faster
if !isfile("tmp/vnat_full_model.js")
    serialize("tmp/vnat_full_model.js", VibrioNatriegens.build_model())
end

seqs = Dict()
FASTAReader(open("data/proteome/vnat_locus_proteome.fasta")) do reader
    for record in reader
        seqs[identifier(record)] = sequence(record)
    end
end

amino_acids = Dict(
    "29985" => "E",
    "32551" => "K",
    "57595" => "H",
    "33384" => "S",
    "32682" => "R",
    "58359" => "Q",
    "57912" => "W",
    "58045" => "I",
    "58315" => "Y",
    "57305" => "G",
    "57926" => "T",
    "57972" => "A",
    "35235" => "C",
    "58048" => "N",
    "60039" => "P",
    "58095" => "F",
    "29991" => "D",
    "57762" => "V",
    "57427" => "L",
    "57844" => "M",
)

df = DataFrame(Gene = String[], AminoAcid = String[], Count=Int[])
for (gid, seq) in seqs
    for (mid, aa) in amino_acids
        push!(df, (gid, mid, count(aa .== split(seq, ""))))
    end
end

aacount = begin
    res = Dict{Symbol,Dict{Symbol,Int}}()
    for gp in df.Gene
        res[Symbol(gp)] = Dict{Symbol,Int}()
    end
    for (gp, met, n) in zip(df.Gene, df.AminoAcid, df.Count)
        res[Symbol(gp)][Symbol(met)] = n
    end
    res
end

# assume ribosome to be relatively average in AA counts
avg_prot = Dict()
for v in values(aacount)
    for (k, vv) in v
        avg_prot[k] = get(avg_prot, k, 0) + vv
    end
end
for (k, v) in avg_prot
    avg_prot[k] = v / sum(values(avg_prot))
end
aas_in_ribosome = 7459 # https://bionumbers.hms.harvard.edu/bionumber.aspx?id=101175
aacount[:ribosome] = Dict(k => round(Int, aas_in_ribosome * v, RoundNearest) for (k, v) in avg_prot)
aas_in_housekeeping = 550 # average protein length in remainder
aacount[:housekeeping] = Dict(k => round(Int, aas_in_housekeeping * v, RoundNearest) for (k, v) in avg_prot)

serialize("tmp/aacount.js", aacount)

# get some useful information
model = deserialize("tmp/vnat_full_model.js")
df_names = CSV.File("data/annotations/module.csv") |> DataFrame

sector_rxns = Dict()
for row in eachrow(df_names)
    r, s = row.RID, row.Module
    push!(get!(sector_rxns, s, String[]), r)
end
for (k,v) in sector_rxns
    sector_rxns[k] = unique(v)
end
serialize("tmp/sector_rxns.js", sector_rxns)

sector_mets = Dict()
for (sec, rids) in sector_rxns
    for rid in rids
        append!(get!(sector_mets, sec, String[]), find_metabolites_with_rxn(model, rid))
    end
end
for (k,v) in sector_mets
    sector_mets[k] = unique(v)
end

sd = Dict()
for row in eachrow(df_names)
    rid, sec = row.RID, row.Module
    append!(get!(sd, sec, String[]), find_genes_with_rxn(model, rid))
end
for (k, v) in sd
    sd[k] = unique(v)
end
serialize("tmp/sector_genes.js", sd)

# create simplified models
for condition in [
        "Acetate"
        "Glutamate"
        "Ribose"
        "Alanine"
        "Succinate"
        "Glucose"
    ]
    # load the model data
    full_model = deserialize("tmp/vnat_full_model.js")
    full_model = simplify_base_model(full_model; config = prep_config, condition = condition, optimizer,)
    serialize("tmp/$condition.simplified.js", full_model)
end

@info "Models prepared!"
