rule fastqc_raw:
    input:
        r1=lambda wc: samples.loc[samples["sample"] == wc.sample, "fastq_r1"].iloc[0],
        r2=lambda wc: samples.loc[samples["sample"] == wc.sample, "fastq_r2"].iloc[0]
    output:
        r1_html="results/qc/fastqc_raw/{sample}_R1_fastqc.html",
        r1_zip="results/qc/fastqc_raw/{sample}_R1_fastqc.zip",
        r2_html="results/qc/fastqc_raw/{sample}_R2_fastqc.html",
        r2_zip="results/qc/fastqc_raw/{sample}_R2_fastqc.zip"
    log:
        "logs/fastqc_raw/{sample}.log"
    threads: 2
    shell:
        """
        fastqc \
            --threads {threads} \
            --outdir results/qc/fastqc_raw \
            {input.r1} {input.r2} \
            > {log} 2>&1
        """
