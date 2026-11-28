
vn_all_conditions = ["Glucose", "Succinate", "Alanine", "Ribose", "Glutamate", "Acetate"]

sim_config = (
    conditions = vn_all_conditions,
    housekeeping_mm = 60.0, # kDa, average protein, also used below, from proteomics
    aas_in_housekeeping = 550, #  average unmodeled protein, from proteomics
    gene_product_molar_masses = begin
        mms = Dict(
            CSV.File(
                "data/proteome/vnat_molar_masses.csv",
                drop = ["Length"],
                types = [String, Float64, Float64],
            ),
        )
        mms["ribosome"] = 1000.0 # https://bionumbers.hms.harvard.edu/bionumber.aspx?s=n&v=2&id=100120        
        mms["housekeeping"] = 60.0 # kDa, average protein
        mms
    end,
    condition_measured_exchanges = Dict( # within noise of estimates, allow wiggle room with allowed_flux_error
        "Acetate" => Dict("EX_30089" => -38.49),
        "Alanine" => Dict("EX_30089" => 4.73, "EX_57972" => -34.1),
        "Glucose" => Dict("EX_30089" => 14.4, "EX_15903" => -25.77), 
        "Glutamate" => Dict("EX_29985" => -15.74),
        "Ribose" => Dict("EX_47013" => -17.24),
        "Succinate" => Dict("EX_29806" => 0.4597, "EX_30031" => -27.11), # fumarate
    ),
    allowed_flux_error = 0.05,
    default_kcat = 100 * 3.6, # used as a default for missing data
    membrane_fraction = 0.20, #gprot/gprottotal
    prot_mass_fraction = 460.0, # mg/gDW
    unit_correction = 3.6, # converts kapps from 1/s -> k/h
    total_nucleotide = 4566, # 16S - 1,542 & 23S - 2,904 & 5S - 120
    rna_bases = Dict(
        Symbol("37565") => "GTP",
        Symbol("37563") => "CTP",
        Symbol("46398") => "UTP",
        Symbol("30616") => "ATP"
    ),
    rrna_composition = Dict( # composition of rRNA
        Symbol("37565") => 0.33,
        Symbol("37563") => 0.27,
        Symbol("46398") => 0.19,
        Symbol("30616") => 0.21
    ),
    atp_id = Symbol("30616"),
    energy_metabolites = Dict(Symbol("30616") => -1, Symbol("15377") => -1, Symbol("456216") => 1, Symbol("15378") => 1, Symbol("43474") => 1), ## atp + h2o -> adp + h + po4
    aas_in_ribosome = 7459, # https://bionumbers.hms.harvard.edu/bionumber.aspx?id=101175
    atp_polymerization_cost = 4.2, # https://bionumbers.hms.harvard.edu/bionumber.aspx?id=114971&ver=1&trm=ribosome+amino+acid&org=
    amino_acids = Dict(
        Symbol("29985") => "E",
        Symbol("32551") => "K",
        Symbol("57595") => "H",
        Symbol("33384") => "S",
        Symbol("32682") => "R",
        Symbol("58359") => "Q",
        Symbol("57912") => "W",
        Symbol("58045") => "I",
        Symbol("58315") => "Y",
        Symbol("57305") => "G",
        Symbol("57926") => "T",
        Symbol("57972") => "A",
        Symbol("35235") => "C", 
        Symbol("58048") => "N",
        Symbol("60039") => "P",
        Symbol("58095") => "F",
        Symbol("29991") => "D",
        Symbol("57762") => "V",
        Symbol("57427") => "L",
        Symbol("57844") => "M",
    ),
    aacount = deserialize("tmp/aacount.js"),
    prot_atp_req = 12.0, # protein polymerization cost for average proteome in 1 gDW
    sector_proteins = deserialize("tmp/sector_genes.js"),
    proteome_allocation_housekeeping = Dict( # fraction derived from proteomics
        "Acetate" => 0.33,
        "Glutamate" => 0.39,
        "Ribose" => 0.38,
        "Alanine" => 0.39,
        "Succinate" => 0.38,
        "Glucose" => 0.26,
    ),
)

@info "Model simulation configuration loaded."
