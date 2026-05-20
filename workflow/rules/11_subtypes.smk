rule hfpef_clusters:
    input:
        per_module="results/divergence/per_patient_per_module.tsv",
        per_patient="results/divergence/per_patient_score.tsv",
        clinical="data/clinical/clinical.tsv"
    output:
        clusters="results/subtypes/hfpef_clusters.tsv",
        silhouette="results/subtypes/silhouette.pdf",
        pca="results/subtypes/pca_full_cohort.pdf",
        cluster_traits="results/subtypes/cluster_clinical_traits.pdf"
    log:
        "logs/subtypes/clusters.log"
    params:
        k=config["clustering"]["k"],
        random_seed=config["clustering"]["random_seed"],
        scale=config["clustering"]["scale"]
    script:
        "../scripts/downstream/hfpef_clustering.R"


rule preservation_quadrant:
    input:
        preservation="results/preservation/preservation_LV_in_RV.tsv",
        per_module="results/divergence/per_patient_per_module.tsv",
        chamber_specific="results/deg/chamber_specific_modules.tsv",
        clinical="data/clinical/clinical.tsv"
    output:
        table="results/subtypes/preservation_vs_hfpef_effect.tsv",
        plot="results/subtypes/quadrant_plot.pdf"
    log:
        "logs/subtypes/preservation_quadrant.log"
    script:
        "../scripts/downstream/preservation_quadrant.R"
