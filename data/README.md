# Data

## Raw RNA-seq

Paired-end RNA-seq from paired LV and RV myocardial biopsies of patients undergoing CABG. Raw data from a related study in this cohort is available on EMBL-EBI ArrayExpress (E-MTAB-13553). The accession for the data underlying this pipeline will be added on publication.

Place downloaded FASTQ files in `data/raw/` and ensure the file paths match `samples.tsv`.

## Reference

The pipeline targets GRCh38 with GENCODE v37:

```
data/reference/
├── GRCh38.primary_assembly.genome.fa
├── gencode.v37.annotation.gtf
└── star_index/
```

Build the STAR index once:

```bash
STAR --runMode genomeGenerate \
     --genomeDir data/reference/star_index \
     --genomeFastaFiles data/reference/GRCh38.primary_assembly.genome.fa \
     --sjdbGTFfile data/reference/gencode.v37.annotation.gtf \
     --sjdbOverhang 124 \
     --runThreadN 8
```

## Clinical data

Patient clinical data are **not** included in this repository for ethics and privacy reasons.

The pipeline expects `data/clinical/clinical.tsv` with at minimum the following columns:

| Column | Description |
|---|---|
| `patient` | Patient identifier matching `samples.tsv` |
| `hf_class` | One of `Normal`, `HFpEF`, `HFrEF` |
| `EF` | Ejection fraction (%) |
| `E_e` | E/e' ratio |
| `LAVI` | Left atrial volume index (mL/m²) |
| `NTproBNP` | NT-proBNP (pg/mL) |
| `age` | Years |
| `sex` | F / M |
| `batch` | Sequencing batch identifier |

Optional extended columns are listed in `docs/clinical_schema.md`.

Access to the clinical dataset is governed by the regional ethics committee approval (EPN Dnr 2013/1869-31/1). Requests should be directed to the corresponding author.

## Sample sheet

`samples.tsv` is a tab-separated file with columns:

```
sample    patient    chamber    hf_class    batch    fastq_r1    fastq_r2
```

`sample` is `{patient}_{chamber}` and is used as the rule wildcard throughout the pipeline.
