import pandas as pd
from snakemake.utils import min_version

min_version("7.0")

configfile: "config/config.yaml"

samples = pd.read_csv(config["samples"], sep="\t")
SAMPLES   = samples["sample"].tolist()
PATIENTS  = samples["patient"].unique().tolist()
CHAMBERS  = ["LV", "RV"]

include: "workflow/rules/01_fastq_qc.smk"
include: "workflow/rules/02_trim.smk"
include: "workflow/rules/03_align.smk"
include: "workflow/rules/04_count.smk"
include: "workflow/rules/05_qc.smk"
include: "workflow/rules/06_preprocess.smk"
include: "workflow/rules/07_wgcna.smk"
include: "workflow/rules/08_preservation.smk"
include: "workflow/rules/09_deg.smk"
include: "workflow/rules/10_divergence.smk"
include: "workflow/rules/11_subtypes.smk"
include: "workflow/rules/12_validation.smk"
include: "workflow/rules/13_figures.smk"

rule all:
    input:
        "results/qc/multiqc_report.html",
        "results/preprocess/vst_LV.RData",
        "results/preprocess/vst_RV.RData",
        "results/wgcna/LV_workspace.RData",
        "results/wgcna/RV_workspace.RData",
        "results/preservation/preservation_LV_in_RV.tsv",
        "results/preservation/preservation_RV_in_LV.tsv",
        "results/deg/LV_vs_RV_DEGs.tsv",
        "results/deg/module_directionality.tsv",
        "results/divergence/per_patient_score.tsv",
        "results/divergence/hf_class_test.tsv",
        "results/subtypes/hfpef_clusters.tsv",
        "results/validation/sensitivity_normal_only.tsv",
        "results/validation/bootstrap.tsv",
        "results/validation/loocv.tsv",
        "results/figures/figure_1_design.pdf",
        "results/figures/figure_2_traits.pdf",
        "results/figures/figure_3_divergence.pdf",
        "results/figures/figure_4_subtypes.pdf",
        "results/figures/figure_5_mechanism.pdf"
