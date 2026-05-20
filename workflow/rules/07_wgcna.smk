rule wgcna_lv:
    input:
        vst="results/preprocess/vst_LV.RData"
    output:
        workspace="results/wgcna/LV_workspace.RData",
        modules="results/wgcna/LV_module_assignments.tsv",
        eigengenes="results/wgcna/LV_eigengenes.tsv",
        sft_plot="results/wgcna/LV_soft_threshold.pdf",
        dendro="results/wgcna/LV_dendrogram.pdf"
    log:
        "logs/wgcna/LV.log"
    params:
        chamber="LV",
        soft_power=config["wgcna"]["soft_power_lv"],
        min_module_size=config["wgcna"]["min_module_size"],
        merge_threshold=config["wgcna"]["merge_threshold"],
        deepsplit=config["wgcna"]["deepsplit"],
        network_type=config["wgcna"]["network_type"],
        cor_type=config["wgcna"]["cor_type"],
        max_block_size=config["wgcna"]["max_block_size"]
    threads: 8
    script:
        "../scripts/downstream/wgcna.R"


rule wgcna_rv:
    input:
        vst="results/preprocess/vst_RV.RData"
    output:
        workspace="results/wgcna/RV_workspace.RData",
        modules="results/wgcna/RV_module_assignments.tsv",
        eigengenes="results/wgcna/RV_eigengenes.tsv",
        sft_plot="results/wgcna/RV_soft_threshold.pdf",
        dendro="results/wgcna/RV_dendrogram.pdf"
    log:
        "logs/wgcna/RV.log"
    params:
        chamber="RV",
        soft_power=config["wgcna"]["soft_power_rv"],
        min_module_size=config["wgcna"]["min_module_size"],
        merge_threshold=config["wgcna"]["merge_threshold"],
        deepsplit=config["wgcna"]["deepsplit"],
        network_type=config["wgcna"]["network_type"],
        cor_type=config["wgcna"]["cor_type"],
        max_block_size=config["wgcna"]["max_block_size"]
    threads: 8
    script:
        "../scripts/downstream/wgcna.R"
