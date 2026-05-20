rule lv_vs_rv_deg:
    input:
        counts="results/counts/counts_matrix.tsv",
        samples=config["samples"]
    output:
        degs="results/deg/LV_vs_RV_DEGs.tsv",
        ma_plot="results/deg/LV_vs_RV_MA.pdf",
        volcano="results/deg/LV_vs_RV_volcano.pdf"
    log:
        "logs/deg/lv_vs_rv.log"
    params:
        alpha=config["deg"]["alpha"],
        log2fc=config["deg"]["log2fc_threshold"]
    threads: 4
    script:
        "../scripts/downstream/lv_vs_rv_degs.R"


rule module_directionality:
    input:
        degs="results/deg/LV_vs_RV_DEGs.tsv",
        lv_modules="results/wgcna/LV_module_assignments.tsv"
    output:
        directionality="results/deg/module_directionality.tsv",
        chamber_specific="results/deg/chamber_specific_modules.tsv"
    log:
        "logs/deg/module_directionality.log"
    params:
        directional_pct=config["chamber_specificity"]["directional_pct"],
        min_degs=config["chamber_specificity"]["min_degs_per_module"]
    script:
        "../scripts/downstream/module_directionality.R"
