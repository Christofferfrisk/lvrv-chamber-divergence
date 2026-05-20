rule featurecounts:
    input:
        bams=expand("results/align/{sample}/Aligned.sortedByCoord.out.bam", sample=SAMPLES),
        gtf=config["reference"]["gtf"]
    output:
        counts="results/counts/raw_counts.tsv",
        summary="results/counts/raw_counts.tsv.summary"
    log:
        "logs/featurecounts/featurecounts.log"
    params:
        feature=config["counting"]["feature"],
        attribute=config["counting"]["attribute"],
        strandedness=config["counting"]["strandedness"]
    threads: config["counting"]["threads"]
    shell:
        """
        featureCounts \
            -a {input.gtf} \
            -o {output.counts} \
            -F GTF \
            -t {params.feature} \
            -g {params.attribute} \
            -s {params.strandedness} \
            -p --countReadPairs \
            -T {threads} \
            {input.bams} \
            > {log} 2>&1
        """


rule build_counts_matrix:
    input:
        counts="results/counts/raw_counts.tsv",
        samples=config["samples"]
    output:
        matrix="results/counts/counts_matrix.tsv"
    log:
        "logs/build_counts_matrix.log"
    script:
        "../scripts/upstream/build_counts_matrix.R"
