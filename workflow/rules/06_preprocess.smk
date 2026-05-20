rule preprocess_vst_combat:
    input:
        counts="results/counts/counts_matrix.tsv",
        samples=config["samples"],
        clinical="data/clinical/clinical.tsv"
    output:
        vst_lv="results/preprocess/vst_LV.RData",
        vst_rv="results/preprocess/vst_RV.RData",
        qc_pca="results/preprocess/pca_after_combat.pdf"
    log:
        "logs/preprocess/vst_combat.log"
    params:
        min_count=config["preprocess"]["min_count"],
        min_samples=config["preprocess"]["min_samples"],
        batch_column=config["preprocess"]["batch_column"],
        design=config["preprocess"]["design"]
    script:
        "../scripts/downstream/preprocess_vst_combat.R"
