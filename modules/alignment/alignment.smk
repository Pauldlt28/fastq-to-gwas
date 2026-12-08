# =====================================================================
#  Módulo 5 · alignment — BWA-MEM con read groups (una corrida = un RG)
#  ID = run_accession, SM = identificador canónico de la cepa
# =====================================================================


rule bwa_mem:
    input:
        r1="results/qc/fastp/{run}_R1.clean.fastq.gz",
        r2="results/qc/fastp/{run}_R2.clean.fastq.gz",
        ref=REF,
        idx=multiext(REF, ".amb", ".ann", ".bwt", ".pac", ".sa"),
    output: temp("results/alignment/runs/{run}.unsorted.bam")
    params:
        rg=lambda wc: f"@RG\\tID:{wc.run}\\tSM:{UNITS.loc[wc.run, 'sample_id']}\\tPL:ILLUMINA\\tLB:{UNITS.loc[wc.run, 'sample_id']}",
    threads: THREADS
    log: "logs/alignment/{run}.bwa.log"
    conda: "../../environments/align.yaml"
    shell:
        # La salida de BWA queda agrupada por nombre de read, requisito de samtools fixmate.
        "bwa mem -t {threads} -R '{params.rg}' {input.ref} {input.r1} {input.r2} 2> {log} "
        "| samtools view -b -o {output} - 2>> {log}"
