
function ecFBA_model(model, reaction_isozymes, membrane_gids, config)
    
    membrane_bound = config.membrane_fraction * config.prot_mass_fraction
    total_bound = config.prot_mass_fraction
    
    ct = enzyme_constrained_flux_balance_constraints(
        model;
        reaction_isozymes,
        gene_product_molar_masses = config.gene_product_molar_masses,
        capacity = [
            ("membrane", membrane_gids, float(membrane_bound)),
            ("total", A.genes(model), float(total_bound)),
        ],
    )

    # inject housekeeping in here (these are unmodeled proteins that need to get produced)
    ct += :gene_product_amounts^C.variables(; keys = [:housekeeping,], bounds = C.Between(0.0, Inf))
    ct.gene_product_capacity.total.value += ct.gene_product_amounts.housekeeping.value * config.housekeeping_mm

    ct
end

function with_srba_constraints(ct, mu, kr, biomass, config)

    # attach new variables for ribosomes
    rbatree = ct + :ribosomes^C.variables(;
        keys = [collect(keys(ct.gene_product_amounts)); :ribosome],
        bounds = C.Between(0, Inf),
    )

    # we are going to modify a few parts locally so let's make a copy of them
    rbatree = C.ConstraintTree(
        rbatree...,
        :flux_stoichiometry => deepcopy(rbatree.flux_stoichiometry),
        :gene_product_capacity => deepcopy(rbatree.gene_product_capacity),
    )

    # amino acid dilution by growth
    for aa in keys(config.amino_acids)
        rbatree.flux_stoichiometry[aa].value -=
            mu *
            0.001 *
            ( #= umol to mmol conversion ratio=#
                sum(
                    config.aacount[g][aa] * c.value for (g, c) in rbatree.gene_product_amounts if
                    haskey(config.aacount, g) && haskey(config.aacount[g], aa);
                    init = zero(C.LinearValue),
                ) + sum(
                    config.aacount[:ribosome][aa] * C.value(c) for
                    (_, c) in rbatree.ribosomes if haskey(config.aacount[:ribosome], aa);
                    init = zero(C.LinearValue),
                )
            )
    end

    # RNA dilution by growth, assume mostly rRNA here
    for nucl in keys(config.rna_bases) 
        rbatree.flux_stoichiometry[nucl].value -=
            mu *
            0.001 *
            ( #= umol to mmol conversion ratio=#
                sum(
                    config.total_nucleotide * config.rrna_composition[nucl] * C.value(c) for c in values(rbatree.ribosomes);
                    init = zero(C.LinearValue),
                )
            )
    end

    # add all biomass components diluted by growth (assume these scale linearly with growth rate, e.g. lipids, DNA, etc. -> non-autocatalytic ones)
    for (mid, v) in biomass.stoichiometry
        k = Symbol(mid)
        haskey(config.amino_acids, k) && continue
        haskey(config.rna_bases, k) && continue
        haskey(config.energy_metabolites, k) && continue
        rbatree.flux_stoichiometry[k].value += mu * v # these are already negative from the biomass function
    end

    # subtract protein polymerization costs from original biomass function
    for (mid, v) in biomass.stoichiometry
        k = Symbol(mid)
        haskey(config.energy_metabolites, k) || continue
        # if the metabolite is an energy metabolite, we subtract the energy cost of translation because that is accounted for next
        offset = haskey(config.energy_metabolites, k) ? -config.energy_metabolites[k] * config.prot_atp_req : 0.0
        rbatree.flux_stoichiometry[k].value += mu * (v + offset)
    end    

    # add energy costs of protein synthesis
    for (k, kk) in config.energy_metabolites
        # / 1000 to get units to mmol/gDW
        # proteins
        rbatree.flux_stoichiometry[k].value +=
            (kk * mu * 0.001 * config.atp_polymerization_cost) * sum(
                sum(values(config.aacount[g])) * C.value(c) for
                (g, c) in rbatree.gene_product_amounts if haskey(config.aacount, g);
                init = C.zero(C.LinearValue),
            )

        # ribosome synthesis also costs energy
        rbatree.flux_stoichiometry[k].value +=
            (kk * mu * 0.001 * config.atp_polymerization_cost * config.aas_in_ribosome) *
            sum(C.value(x) for x in values(rbatree.ribosomes); init = C.zero(C.LinearValue))
    end

    # add the equations for protein synthesis by ribosomes
    aa_sum(g) = haskey(config.aacount, g) ? sum(values(config.aacount[g])) : config.aas_in_housekeeping

    rbatree *= :protein_synthesis^C.ConstraintTree(
        g => C.Constraint(kr * rbatree.ribosomes[g].value - mu * c.value * aa_sum(g), 0)
        for (g, c) in rbatree.gene_product_amounts
    )

    # add the equation for ribosome synthesis by themselves
    rbatree *= :ribosome_balance^C.Constraint(
        kr * rbatree.ribosomes[:ribosome].value -
        (mu * config.aas_in_ribosome) *
        sum(C.value.(values(rbatree.ribosomes)); init = zero(C.LinearValue)),
        0,
    )

    # patch the total gene product capacity bound with the new ribosomes
    rbatree.gene_product_capacity.total.value += sum(C.value.(values(rbatree.ribosomes))) * config.gene_product_molar_masses["ribosome"]

    return rbatree
end

# This runs the sRBA on a uniform sample of growth values for a given model.
function screen_srba(ct, tr, biomass, housekeeping_capacity, config; optimizer, quiet, scan_lb, scan_ub, resolution, extra_masses)
    kr = tr * 3600 # ribosome elongation rate amino acids/second => amino acids/hr
    
    current_mass = ct.gene_product_capacity.total.bound.upper
    ct = C.ConstraintTree(ct..., :gene_product_amounts => deepcopy(ct.gene_product_amounts))
    ct = C.ConstraintTree(ct..., :gene_product_capacity => deepcopy(ct.gene_product_capacity))
    
    # add requirement to produce all the other proteins
    ct.gene_product_amounts[:housekeeping].bound = C.EqualTo(housekeeping_capacity / config.housekeeping_mm)

    # screen through the expectably viable range
    res = screen(Iterators.product(collect(range(scan_lb, scan_ub, resolution)), extra_masses)) do (mu, extra_mass)
        quiet || @info "sRBA step" mu extra_mass
        ct.gene_product_capacity.total.bound = C.Between(0, current_mass + extra_mass)
        rbat = with_srba_constraints(ct, mu, kr, biomass, config)
        rbat *= :lp_objective^C.Constraint(
                sum(
                    C.value(v) * config.gene_product_molar_masses[string(k)] for
                    (k, v) in rbat.gene_product_amounts
                ) + sum(
                    C.value(v) * config.gene_product_molar_masses["ribosome"] for
                    v in values(rbat.ribosomes)
                ),
                nothing,
            )

        sol = optimized_values(
            rbat;
            settings = [silence],
            objective = rbat.lp_objective.value,
            optimizer,
            sense = Minimal,
        )
        isnothing(sol) && return nothing
        
        return (;
            mu,
            ExtraMass = extra_mass,
            ribosome_mass = config.gene_product_molar_masses["ribosome"] * sum(values(sol.ribosomes)),
            membrane_mass = sol.gene_product_capacity.membrane,
            total_mass = sol.gene_product_capacity.total,
            housekeeping_mass = housekeeping_capacity,
            proteins = Dict(string(k) => v * config.gene_product_molar_masses[string(k)] for (k, v) in sol.gene_product_amounts), # convert proteins to mass fractions - easier to compare to proteomics
            fluxes = Dict(string(k) => v for (k, v) in sol.fluxes),
            [Symbol(replace(sec, " "=>"")) => sum(config.gene_product_molar_masses[gid] * get(sol.gene_product_amounts, Symbol(gid), 0) for gid in gids) for (sec, gids) in config.sector_proteins]...,
            metabolic_mass = sum(sum(config.gene_product_molar_masses[gid] * get(sol.gene_product_amounts, Symbol(gid), 0) for gid in gids) for (sec, gids) in config.sector_proteins),
        )
    end

    return Tables.columntable(filter(!isnothing, vcat(res)))
end

function run_model(condition; optimizer, translation_rate, resolution, config, scan_lb = 0.1, scan_ub = 2.0, quiet = false, extra_masses = [0,], observed_exchanges=false, kapp_root="vn-kinetics")

    hf = config.proteome_allocation_housekeeping[condition]
    housekeeping_capacity = hf * config.prot_mass_fraction # mg/gDW
    
    # load the model data
    model = deserialize("tmp/$condition.simplified.js")

    # constrain exchanges to reasonable ranges based on experiments
    for (rid, flux) in config.condition_measured_exchanges[condition]
        observed_exchanges || continue
        interval = flux .* [1-config.allowed_flux_error, 1+config.allowed_flux_error]
        model.reactions[rid].upper_bound = max(interval...)
        model.reactions[rid].lower_bound = min(interval...) 
    end

    # save biomass composition for later
    biomass = model.reactions["BIOMASS"]
    # remove the biomass functions for rba
    delete!(model.reactions, "BIOMASS")

    # identify membrane reactions (transporting stuff between compartments)
    membrane_rids = [
        rid for (rid, r) in model.reactions if
        is_transporter_name(model, rid)
    ]

    # identify membrane proteins as the ones catalyzing the membrane reactions from above
    membrane_gids = unique(
        g for
        rid in membrane_rids if !isnothing(A.reaction_gene_association_dnf(model, rid)) for
        gs in A.reaction_gene_association_dnf(model, rid) for g in gs
    )

    # assemble various stuff
    kapp_estimates = Dict(r.Reaction => r.Kapp * config.unit_correction for r in CSV.File("data/$kapp_root/$condition-kapp.csv"))
    
    vx(iso, rid) = COBREXA.Isozyme(
        iso.gene_product_stoichiometry,
        get(kapp_estimates, rid, config.default_kcat),
        get(kapp_estimates, rid, config.default_kcat),
    )

    rid_grrs = Dict(
        rid => model.reactions[rid].gene_association for
        rid in A.reactions(model) if !isnothing(model.reactions[rid].gene_association)
    )

    reaction_isozymes = Dict(k => Dict(kk => vx(vv, k) for (kk, vv) in v) for (k, v) in rid_grrs)

    # build the "base" enzyme-constrained tree
    ct = ecFBA_model(
        model,
        reaction_isozymes,
        membrane_gids,
        config,
    )

    # run simulation
    df = screen_srba(ct, translation_rate, biomass, housekeeping_capacity, config; optimizer, quiet, scan_lb, scan_ub, resolution, extra_masses) |> DataFrame
    
    # add some contextual info
    df.Condition .= condition
    df.TranslationRate .= translation_rate
    df.KineticData .= kapp_root

    df
end

@info "sRBA functions loaded."
