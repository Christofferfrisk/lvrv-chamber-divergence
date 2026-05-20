rule figure_1_design:
    input:
        samples=config["samples"],
        clinical="data/clinical/clinical.tsv",
        directionality="results/deg/module_directionality.tsv"
    output:
        "results/figures/figure_1_design.pdf"
    log:
        "logs/figures/figure_1.log"
    params:
        dpi=config["figures"]["dpi"]
    script:
        "../scripts/downstream/figure_1_design.R"


rule figure_2_traits:
    input:
        lv_workspace="results/wgcna/LV_workspace.RData",
        rv_workspace="results/wgcna/RV_workspace.RData",
        clinical="data/clinical/clinical.tsv"
    output:
        "results/figures/figure_2_traits.pdf"
    log:
        "logs/figures/figure_2.log"
    script:
        "../scripts/downstream/figure_2_traits.R"


rule figure_3_divergence:
    input:
        scores="results/divergence/per_patient_score.tsv",
        per_module="results/divergence/per_patient_per_module.tsv",
        sensitivity="results/validation/sensitivity_normal_only.tsv",
        quadrant="results/subtypes/preservation_vs_hfpef_effect.tsv",
        clinical="data/clinical/clinical.tsv"
    output:
        "results/figures/figure_3_divergence.pdf"
    log:
        "logs/figures/figure_3.log"
    script:
        "../scripts/downstream/figure_3_divergence.R"


rule figure_4_subtypes:
    input:
        clusters="results/subtypes/hfpef_clusters.tsv",
        per_module="results/divergence/per_patient_per_module.tsv",
        clinical="data/clinical/clinical.tsv"
    output:
        "results/figures/figure_4_subtypes.pdf"
    log:
        "logs/figures/figure_4.log"
    script:
        "../scripts/downstream/figure_4_subtypes.R"


rule figure_5_mechanism:
    input:
        scores="results/divergence/per_patient_score.tsv",
        bootstrap="results/validation/bootstrap.tsv",
        loocv="results/validation/loocv.tsv",
        directionality="results/deg/module_directionality.tsv",
        clinical="data/clinical/clinical.tsv"
    output:
        "results/figures/figure_5_mechanism.pdf"
    log:
        "logs/figures/figure_5.log"
    script:
        "../scripts/downstream/figure_5_mechanism.R"
