rule sensitivity_normal_only:
    input:
        lv_workspace="results/wgcna/LV_workspace.RData",
        rv_workspace="results/wgcna/RV_workspace.RData",
        clinical="data/clinical/clinical.tsv"
    output:
        table="results/validation/sensitivity_normal_only.tsv",
        plot="results/validation/sensitivity_normal_only.pdf",
        correlation="results/validation/sensitivity_correlation.pdf"
    log:
        "logs/validation/sensitivity.log"
    params:
        directional_pct=config["chamber_specificity"]["directional_pct"],
        min_degs=config["chamber_specificity"]["min_degs_per_module"]
    script:
        "../scripts/downstream/sensitivity_normal_only.R"


rule bootstrap_stability:
    input:
        scores="results/divergence/per_patient_score.tsv",
        clinical="data/clinical/clinical.tsv"
    output:
        table="results/validation/bootstrap.tsv",
        plot="results/validation/bootstrap.pdf"
    log:
        "logs/validation/bootstrap.log"
    params:
        iterations=config["validation"]["bootstrap_iterations"],
        random_seed=config["validation"]["bootstrap_seed"]
    script:
        "../scripts/downstream/bootstrap.R"


rule loocv_classification:
    input:
        scores="results/divergence/per_patient_score.tsv",
        clinical="data/clinical/clinical.tsv"
    output:
        table="results/validation/loocv.tsv",
        plot="results/validation/loocv.pdf"
    log:
        "logs/validation/loocv.log"
    script:
        "../scripts/downstream/loocv.R"
