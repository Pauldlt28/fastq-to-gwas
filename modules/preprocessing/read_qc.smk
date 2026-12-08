# =====================================================================
#  Módulo 4 · read_qc — control de calidad y trimming con fastp
# =====================================================================


rule fastp:
    input:
        r1=lambda wc: fastq_of(wc.run, 1),
        r2=lambda wc: fastq_of(wc.run, 2),
        manifest="results/metadata/manifest_check.tsv",
    output:
        r1="results/qc/fastp/{run}_R1.clean.fastq.gz",
        r2="results/qc/fastp/{run}_R2.clean.fastq.gz",
        html="results/qc/fastp/{run}.fastp.html",
        json="results/qc/fastp/{run}.fastp.json",
    params:
        q=config["fastp"]["qualified_quality"],
        l=config["fastp"]["min_length"],
        extra=config["fastp"].get("extra", ""),
    threads: min(THREADS, 8)
    log: "logs/read_qc/{run}.fastp.log"
    conda: "../../environments/qc.yaml"
    shell:
        # En modo paired-end fastp descarta ambos reads si uno no pasa el filtro,
        # por lo que la sincronía de los pares se conserva.
        "fastp -i {input.r1} -I {input.r2} -o {output.r1} -O {output.r2} "
        "--qualified_quality_phred {params.q} --length_required {params.l} {params.extra} "
        "--thread {threads} --html {output.html} --json {output.json} "
        "--report_title '{wildcards.run}' 2> {log}"


rule fastp_summary:
    input: expand("results/qc/fastp/{run}.fastp.json", run=RUNS)
    output: "results/qc/fastp_summary.tsv"
    conda: "../../environments/python.yaml"
    shell: "python scripts/summarize_qc.py fastp --out {output} {input}"
