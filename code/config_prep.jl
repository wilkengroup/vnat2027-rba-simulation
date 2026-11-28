
#=
This config file is needed to prepare the V. natriegens model for conversion
into a simplified RBA (sRBA) model. The sRBA model focusses on the proteome. 
=#

vn_all_conditions = ["Glucose", "Succinate", "Alanine", "Ribose", "Glutamate", "Acetate"]

prep_config = (
    conditions = vn_all_conditions,
    default_carbon_source = "EX_15903",
    transporters_to_keep = Dict(
        condition => [
            String(r.RID) for
            r in CSV.File("data/transporter_simplification/$condition.tsv")
        ] for condition in vn_all_conditions
    ),
    metabolic_transporters = [
        String(r.RID) for
        r in CSV.File("data/transporter_simplification/metabolic_transporters.csv")
    ],
    quirks_remove_reactions = [
        "11844", # PFL - anaerobic
        "51616", # ATP:formate 2'-oxidoreductase" - anaerobic
        "51620", # CTP:formate 2'-oxidoreductase" - anaerobic
        "51624", # GTP:formate 2'-oxidoreductase" - anaerobic
        "51628", # UTP:formate 2'-oxidoreductase" - anaerobic
        "16601", # L-aspartate ammonia-lyase (fumarate-forming) - weak proteomic evidence
        "46012", # MQO (quinol) - bad proteomic evidence for this reaction
        "18229", # GLYCLTDx
        "18169", # HOG
        "14369", # PGLYCP
    ],
    quirks_remove_reactions_in_condition = Dict( # quirks of model in condition, typically excluded due to weak evidence of activity in condition
        "Alanine" => [
            "82027",
            "18181",
            "19453",
            "15985",
            "13217",
            "32263"
        ],
        "Glutamate" => [
            "19453",
            "15985",
            "13217",
            "32263"
        ],
        "Succinate" => [
            "oad",
            "18253",
            "12653",
        ],
    ),
    test_carbon_source_lb = Dict( # measured flux
       "Acetate" => -38.0,
        "Alanine" => -42.0,
        "Glucose" => -25.0,
        "Glutamate" => -18.0,
        "Ribose" => -16.0,
        "Succinate" => -28.0,
    ),
    carbon_sources = Dict( # map from rhea
        "Acetate" => "EX_30089",
        "Alanine" => "EX_57972",
        "Glucose" => "EX_15903",
        "Glutamate" => "EX_29985",
        "Glycerol" => "EX_17754",
        "Ribose" => "EX_47013",
        "Succinate" => "EX_30031",
    ),
    condition_measured_atpm = Dict(
        "Acetate" => 53.0, 
        "Ribose" => 95.0, 
        "Glucose" => 59.0,
        "Glutamate" => 86.0,
        "Alanine" => 50.0,
        "Succinate" => 35.0,
    ),
)

@info "Model preparation configuration loaded."
