rule preservation_lv_in_rv:
    input:
        lv="results/wgcna/LV_workspace.RData",
        rv="results/wgcna/RV_workspace.RData"
    output:
        table="results/preservation/preservation_LV_in_RV.tsv",
        plot="results/preservation/preservation_LV_in_RV.pdf"
    log:
        "logs/preservation/LV_in_RV.log"
    params:
        direction="LV_in_RV",
        n_permutations=config["preservation"]["n_permutations"],
        random_seed=config["preservation"]["random_seed"]
    threads: 4
    script:
        "../scripts/downstream/preservation.R"


rule preservation_rv_in_lv:
    input:
        lv="results/wgcna/LV_workspace.RData",
        rv="results/wgcna/RV_workspace.RData"
    output:
        table="results/preservation/preservation_RV_in_LV.tsv",
        plot="results/preservation/preservation_RV_in_LV.pdf"
    log:
        "logs/preservation/RV_in_LV.log"
    params:
        direction="RV_in_LV",
        n_permutations=config["preservation"]["n_permutations"],
        random_seed=config["preservation"]["random_seed"]
    threads: 4
    script:
        "../scripts/downstream/preservation.R"
