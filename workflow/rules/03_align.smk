rule star_align:
    input:
        r1="results/trimmed/{sample}_R1.fastq.gz",
        r2="results/trimmed/{sample}_R2.fastq.gz",
        index=config["reference"]["star_index"]
    output:
        bam="results/align/{sample}/Aligned.sortedByCoord.out.bam",
        log_final="results/align/{sample}/Log.final.out",
        sj="results/align/{sample}/SJ.out.tab"
    log:
        "logs/star/{sample}.log"
    params:
        outdir="results/align/{sample}",
        mismatch_max=config["alignment"]["out_filter_mismatch_nmax"],
        multimap_max=config["alignment"]["out_filter_multimap_nmax"]
    threads: config["alignment"]["threads"]
    shell:
        """
        STAR \
            --runThreadN {threads} \
            --genomeDir {input.index} \
            --readFilesIn {input.r1} {input.r2} \
            --readFilesCommand zcat \
            --outSAMtype BAM SortedByCoordinate \
            --outFileNamePrefix {params.outdir}/ \
            --outFilterMismatchNmax {params.mismatch_max} \
            --outFilterMultimapNmax {params.multimap_max} \
            --outSAMstrandField intronMotif \
            --quantMode GeneCounts \
            > {log} 2>&1
        """


rule samtools_index:
    input:
        "results/align/{sample}/Aligned.sortedByCoord.out.bam"
    output:
        "results/align/{sample}/Aligned.sortedByCoord.out.bam.bai"
    log:
        "logs/samtools_index/{sample}.log"
    threads: 2
    shell:
        "samtools index -@ {threads} {input} {output} 2> {log}"
