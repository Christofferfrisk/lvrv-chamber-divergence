rule multiqc:
    input:
        expand("results/qc/fastqc_raw/{sample}_R1_fastqc.zip", sample=SAMPLES),
        expand("results/qc/fastqc_raw/{sample}_R2_fastqc.zip", sample=SAMPLES),
        expand("results/qc/fastqc_trimmed/{sample}_R1_fastqc.zip", sample=SAMPLES),
        expand("results/qc/fastqc_trimmed/{sample}_R2_fastqc.zip", sample=SAMPLES),
        expand("results/qc/fastp/{sample}.json", sample=SAMPLES),
        expand("results/align/{sample}/Log.final.out", sample=SAMPLES),
        "results/counts/raw_counts.tsv.summary"
    output:
        "results/qc/multiqc_report.html",
        directory("results/qc/multiqc_data")
    log:
        "logs/multiqc/multiqc.log"
    shell:
        """
        multiqc \
            results/qc results/align results/counts \
            --outdir results/qc \
            --filename multiqc_report.html \
            --force \
            > {log} 2>&1
        """
