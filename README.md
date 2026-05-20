# LV-RV Chamber Transcriptional Analysis

Reproducible Snakemake pipeline for bi-ventricular WGCNA analysis of paired left and right ventricular myocardial biopsies from patients undergoing CABG. The pipeline computes per-patient chamber-specific transcriptional metrics and tests their relationship with heart failure phenotype (Normal, HFpEF, HFrEF).

This repository contains the analytical methodology only. Results are not yet published; this codebase will be updated with a citation and link to the published article when available.

## Pipeline overview

```
FASTQ ─► QC ─► trim ─► align ─► count ─► QC merge ─┐
                                                    │
                                                    ▼
                              ┌──────── VST + ComBat ────────┐
                              ▼                                ▼
                          LV WGCNA                         RV WGCNA
                              │                                │
                              └────────► preservation ◄────────┘
                                              │
                                              ▼
                                LV vs RV DEGs + module bias
                                              │
                                              ▼
                                  per-patient divergence score
                                              │
                  ┌───────────────────────────┼───────────────────────────┐
                  ▼                           ▼                           ▼
            HF class testing          HFpEF clustering          Sensitivity / LOOCV
                  │                           │                           │
                  └───────────────────────────┼───────────────────────────┘
                                              ▼
                                       Figures + tables
```

## Repository layout

```
lvrv-chamber-divergence/
├── Snakefile                       top-level workflow entry point
├── config/config.yaml              parameters (WGCNA, thresholds, paths)
├── data/
│   ├── samples.tsv                 sample sheet (sample, chamber, hf_class, batch)
│   ├── reference/                  reference genome and GTF (not tracked)
│   └── README.md                   data acquisition instructions
├── workflow/
│   ├── rules/                      per-stage Snakemake rule files
│   │   ├── 01_fastq_qc.smk
│   │   ├── 02_trim.smk
│   │   ├── 03_align.smk
│   │   ├── 04_count.smk
│   │   ├── 05_qc.smk
│   │   ├── 06_preprocess.smk
│   │   ├── 07_wgcna.smk
│   │   ├── 08_preservation.smk
│   │   ├── 09_deg.smk
│   │   ├── 10_divergence.smk
│   │   ├── 11_subtypes.smk
│   │   ├── 12_validation.smk
│   │   └── 13_figures.smk
│   ├── scripts/
│   │   ├── upstream/               wrappers for FASTQ → counts stages
│   │   └── downstream/             R scripts for VST → figures stages
│   └── envs/                       per-rule conda environments
├── results/                        pipeline output (not tracked)
└── docs/                           methods notes
```

## Usage

```bash
conda env create -f environment.yml
conda activate lvrv-chamber-divergence

snakemake -n
snakemake --use-conda --cores 16
```

Run a single stage:

```bash
snakemake --use-conda --cores 8 wgcna_lv
```

Run from the count matrix onward (skipping alignment) if you start from the deposited count data:

```bash
snakemake --use-conda --cores 8 --until divergence_score
```

## Data

Patient-level clinical data are not included in this repository for ethics and privacy reasons. Access requests should be directed to the corresponding author of the associated study.

Raw RNA-seq from related work in this cohort has been deposited on EMBL-EBI ArrayExpress (E-MTAB-13553). See `data/README.md` for the sample sheet schema and data acquisition instructions.

## Related publications

Frisk C, Das S, Eriksson MJ, Walentinsson A, Corbascio M, Hage C, Kumar C, Ekström M, Maret E, Persson H, Linde C, Persson B (2024). *Cardiac biopsies reveal differences in transcriptomics between left and right ventricle in patients with or without diagnostic signs of heart failure.* Scientific Reports 14:5811.

Das S, Frisk C, Eriksson MJ, Walentinsson A, Corbascio M, Hage C, Kumar C, Asp M, Lundeberg J, Maret E, Persson H, Linde C, Persson B (2019). *Transcriptomics of cardiac biopsies reveals differences in patients with or without diagnostic parameters for heart failure with preserved ejection fraction.* Scientific Reports 9:3179.

## License

MIT. See `LICENSE`.
