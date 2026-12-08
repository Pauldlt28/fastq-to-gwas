# =====================================================================
#  Módulo 6 · bam_processing — combinar corridas, fixmate, ordenar,
#  marcar duplicados, indexar y generar métricas de calidad
# =====================================================================


rule bam_processing:
    input: lambda wc: expand("results/alignment/runs/{run}.unsorted.bam", run=runs_of(wc.sample))
    output:
        bam="results/alignment/{sample}.bam",
        bai="results/alignment/{sample}.bam.bai",
    threads: THREADS
    log: "logs/bam_processing/{sample}.log"
    conda: "../../environments/align.yaml"
    shell:
        # samtools cat concatena las corridas de una misma cepa (mismo SM) sin
        # romper la agrupación por nombre; nunca se tratan como individuos distintos.
        """
        tmp=results/alignment/tmp_{wildcards.sample}; mkdir -p $tmp
        samtools cat {input} \
          | samtools fixmate -m -@ {threads} - - \
          | samtools sort -@ {threads} -T $tmp/sort -o - - \
          | samtools markdup -@ {threads} -s - {output.bam} 2> {log}
        samtools index {output.bam} 2>> {log}
        rm -rf $tmp
        """


rule bam_stats:
    input:
        bam="results/alignment/{sample}.bam",
        bai="results/alignment/{sample}.bam.bai",
    output:
        flagstat="results/alignment/{sample}.flagstat.txt",
        coverage="results/alignment/{sample}.coverage.tsv",
        rg="results/alignment/{sample}.read_groups.txt",
    log: "logs/bam_processing/{sample}.stats.log"
    conda: "../../environments/align.yaml"
    shell:
        """
        samtools flagstat {input.bam} > {output.flagstat} 2> {log}
        samtools coverage {input.bam} > {output.coverage} 2>> {log}
        samtools view -H {input.bam} | grep '^@RG' > {output.rg}
        """


rule bam_qc_summary:
    input:
        flagstat=expand("results/alignment/{sample}.flagstat.txt", sample=SAMPLES),
        coverage=expand("results/alignment/{sample}.coverage.tsv", sample=SAMPLES),
        rg=expand("results/alignment/{sample}.read_groups.txt", sample=SAMPLES),
    output:
        summary="results/alignment/bam_qc_summary.tsv",
        passing="results/alignment/bams_for_calling.txt",
    params:
        samples=",".join(SAMPLES),
        min_map=config["bam_qc"]["min_mapping_rate"],
        min_depth=config["bam_qc"]["min_mean_depth"],
        exclude="--exclude-failed" if config["bam_qc"]["exclude_failed"] else "",
    conda: "../../environments/python.yaml"
    shell:
        "python scripts/summarize_qc.py bam --samples {params.samples} --dir results/alignment "
        "--min-mapping-rate {params.min_map} --min-mean-depth {params.min_depth} {params.exclude} "
        "--out {output.summary} --passing-out {output.passing}"
