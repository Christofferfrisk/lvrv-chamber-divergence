rule divergence_score:
    input:
        lv_workspace="results/wgcna/LV_workspace.RData",
        rv_workspace="results/wgcna/RV_workspace.RData",
        chamber_specific="results/deg/chamber_specific_modules.tsv",
        clinical="data/clinical/clinical.tsv"
    output:
        per_patient="results/divergence/per_patient_score.tsv",
        per_module="results/divergence/per_patient_per_module.tsv"
    log:
        "logs/divergence/score.log"
    params:
        min_genes=config["divergence"]["min_genes_per_module"]
    script:
        "../scripts/downstream/divergence_score.R"


rule divergence_hf_test:
    input:
        scores="results/divergence/per_patient_score.tsv",
        clinical="data/clinical/clinical.tsv"
    output:
        test="results/divergence/hf_class_test.tsv",
        boxplot="results/divergence/hf_class_boxplot.pdf",
        per_module_lollipop="results/divergence/per_module_lollipop.pdf"
    log:
        "logs/divergence/hf_test.log"
    script:
        "../scripts/downstream/divergence_hf_test.R"
