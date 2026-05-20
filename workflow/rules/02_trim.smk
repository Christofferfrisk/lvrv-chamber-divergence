rule fastp_trim:
    input:
        r1=lambda wc: samples.loc[samples["sample"] == wc.sample, "fastq_r1"].iloc[0],
        r2=lambda wc: samples.loc[samples["sample"] == wc.sample, "fastq_r2"].iloc[0]
    output:
        r1="results/trimmed/{sample}_R1.fastq.gz",
        r2="results/trimmed/{sample}_R2.fastq.gz",
        json="results/qc/fastp/{sample}.json",
        html="results/qc/fastp/{sample}.html"
    log:
        "logs/fastp/{sample}.log"
    params:
        adapter_5p=config["trimming"]["adapter_5p"],
        adapter_3p=config["trimming"]["adapter_3p"],
        min_length=config["trimming"]["min_length"],
        quality=config["trimming"]["quality"]
    threads: 4
    shell:
        """
        fastp \
            --in1 {input.r1} --in2 {input.r2} \
            --out1 {output.r1} --out2 {output.r2} \
            --adapter_sequence {params.adapter_5p} \
            --adapter_sequence_r2 {params.adapter_3p} \
            --length_required {params.min_length} \
            --qualified_quality_phred {params.quality} \
            --detect_adapter_for_pe \
            --thread {threads} \
            --json {output.json} \
            --html {output.html} \
            > {log} 2>&1
        """


rule fastqc_trimmed:
    input:
        r1="results/trimmed/{sample}_R1.fastq.gz",
        r2="results/trimmed/{sample}_R2.fastq.gz"
    output:
        r1_zip="results/qc/fastqc_trimmed/{sample}_R1_fastqc.zip",
        r2_zip="results/qc/fastqc_trimmed/{sample}_R2_fastqc.zip"
    log:
        "logs/fastqc_trimmed/{sample}.log"
    threads: 2
    shell:
        """
        fastqc \
            --threads {threads} \
            --outdir results/qc/fastqc_trimmed \
            {input.r1} {input.r2} \
            > {log} 2>&1
        """
