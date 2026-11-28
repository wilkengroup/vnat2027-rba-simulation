
function find_rxns_with_gene(model, gid)
    rxns = Set{String}()

    for (rid, rxn) in model.reactions
        grrs = rxn.gene_association
        isnothing(grrs) && continue
        for grr in values(grrs)
            for g in keys(grr.gene_product_stoichiometry)
                if gid == g
                    push!(rxns, rid)
                end
            end
        end
    end

    collect(rxns)
end

function find_genes_with_rxn(model, rid)
    grrs = model.reactions[rid].gene_association
    isnothing(grrs) && return []
    gids = String[]
    for grr in values(grrs)
        for gid in keys(grr.gene_product_stoichiometry)
            push!(gids, gid)
        end
    end
    return unique(gids)
end

function find_metabolites_with_rxn(model, rid)
    return collect(keys(model.reactions[rid].stoichiometry))
end

function remove_orphans!(model)
    mids_in_model = unique(
        vcat([collect(keys(rxn.stoichiometry)) for rxn in values(model.reactions)]...),
    )

    gids_in_model = unique(
        vcat(
            [
                vcat(
                    [
                        collect(keys(iso.gene_product_stoichiometry)) for
                        iso in values(rxn.gene_association)
                    ]...,
                ) for rxn in values(model.reactions) if !isnothing(rxn.gene_association)
            ]...,
        ),
    )

    for gid in setdiff(collect(keys(model.genes)), gids_in_model)
        delete!(model.genes, gid)
    end
    for mid in setdiff(collect(keys(model.metabolites)), mids_in_model)
        delete!(model.metabolites, mid)
    end
end

function is_transporter_name(model, rid)
    startswith(rid, "EX_") && return true
    mids = model.reactions[rid].stoichiometry |> keys |> collect
    any(occursin("_", string(x)) for x in mids) || return false

    unique(x -> last.(split.(x, "_")), mids) |> length != 1
end

function simplify_base_model(model; config, condition, optimizer,)

    # disable the default carbon source
    model.reactions[config.default_carbon_source].lower_bound = 0

    # Remove transporters not experimentall observed, set GRRS to nothing
    # because transport is not modeled
    for rid in keys(model.reactions)
        if is_transporter_name(model, rid)
            if rid in config.transporters_to_keep[condition] || rid in config.metabolic_transporters
                if !(rid in config.metabolic_transporters) # keep the GRRs of metabolic transporters
                    model.reactions[rid].gene_association = nothing
                end
            else
                delete!(model.reactions, rid)
            end
        end
    end
    for rid in config.quirks_remove_reactions
        delete!(model.reactions, rid)
    end
    for rid in get(config.quirks_remove_reactions_in_condition, condition, [])
        delete!(model.reactions, rid)
    end


    # Enable the goal carbon source for a moment (gratuitously) and identify
    # blocked reactions
    carbon_source_rid = config.carbon_sources[condition]
    model.reactions[carbon_source_rid].lower_bound = config.test_carbon_source_lb[condition]
    vsols = flux_variability_analysis(model; optimizer)
    blocked_rxns = [string(k) for (k, (lb, ub)) in vsols if lb ≈ 0 && ub ≈ 0]
    model.reactions[carbon_source_rid].lower_bound = 0
    for rid in blocked_rxns
        delete!(model.reactions, rid)
    end
    remove_orphans!(model)

    # check if model can grow in each condition
    carbon_source_rid = config.carbon_sources[condition]
    model.reactions[carbon_source_rid].lower_bound = config.test_carbon_source_lb[condition]
    sol = flux_balance_analysis(model; optimizer)
    isnothing(sol) && error("Producing a simplified model for $condition has failed.")
    @info "$condition solves with objective: $(sol.objective)"

    model.reactions[carbon_source_rid].lower_bound = -1000 # prepare for RBA model
    model.reactions["ATPM"].lower_bound = config.condition_measured_atpm[condition]

    sol = flux_balance_analysis(model; optimizer)
    isnothing(sol) && error("Producing a simplified model for $condition has failed.")    
    serialize("tmp/$(condition).simplified.js", model)
    model
end

@info "Model simplification functions loaded."
