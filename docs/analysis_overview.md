# Analysis overview

## Aim

Quantify chamber-specific transcriptional differences between left and right ventricle in paired myocardial biopsies, and test whether HF phenotype (Normal / HFpEF / HFrEF) modulates them.

## Cohort

Patients undergoing elective CABG with paired LV and RV biopsies. HF phenotype groups defined by current ESC guidelines on ejection fraction, diastolic indices and NT-proBNP.

## Pipeline stages

### Upstream (FASTQ → counts)

1. **FastQC** on raw reads
2. **fastp** adapter trimming and quality filtering
3. **STAR** alignment to GRCh38 (GENCODE v37)
4. **featureCounts** gene-level quantification
5. **MultiQC** aggregate QC report

### Downstream (counts → tables and figures)

6. **VST normalisation** (DESeq2) followed by **ComBat** batch correction
7. **WGCNA** networks for LV and RV separately (signed, bicor)
8. **Module preservation** (LV-in-RV, RV-in-LV) by `modulePreservation`
9. **LV vs RV DEGs** (DESeq2, batch + chamber model)
10. **Module directional bias** (% DEGs Up_in_LV vs Up_in_RV per module)
11. **Per-patient divergence score** (mean LV-RV expression difference across chamber-specific modules, sign-flipped for RV-specific modules so higher = greater chamber separation)
12. **HF class testing** (t-tests, ANOVA)
13. **HFpEF subtype clustering** (k-means on per-module deltas, silhouette validation)
14. **Preservation × divergence quadrant** (Z-summary × HFpEF-vs-Normal module effect)
15. **Sensitivity analysis** (modules redefined using paired LV-RV tests in Normal patients only, addressing circularity)
16. **Bootstrap stability** (resampling of the HF class test)
17. **LOOCV classification** (logistic models comparing divergence vs standard clinical predictors)

## Definitions

**Chamber-specific module:** WGCNA module where the majority directional threshold (default 95%) of significant LV vs RV DEGs assigned to that module point in one direction.

**Per-patient divergence score:** For each chamber-specific module, compute mean LV - mean RV expression in that patient. RV-specific modules are sign-flipped so positive values consistently indicate greater chamber separation. The mean across all chamber-specific modules gives a single per-patient score.

**HFpEF subtypes:** k-means clustering on per-module divergence profiles, restricted to HFpEF patients. Silhouette analysis used to validate the chosen k.

## Parameters

All thresholds, soft powers, seeds, and design formulae are exposed in `config/config.yaml`. The pipeline is deterministic given the same input data and configuration.

## Robustness framework

The pipeline includes built-in robustness analyses for any HF class effect detected:

| Check | Implementation |
|---|---|
| Module selection circularity | Re-derive chamber-specific modules on Normal patients only; recompute scores; compare per-patient correlation with the original scoring |
| Statistical fragility | Bootstrap the HF class t-test with configurable iterations |
| Classifier honesty | Leave-one-out cross-validation comparing divergence to standard clinical predictors (EF, E/e') |
| Subgroup stability | Silhouette validation of k-means clustering |
| Preservation interaction | Quadrant analysis of module preservation Z-summary vs HF class effect size |

## Reproducibility

All randomised steps use fixed seeds (see `config/config.yaml`). Software versions are pinned through the conda environment in `environment.yml`.
