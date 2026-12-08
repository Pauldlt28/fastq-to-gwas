# =====================================================================
#  Módulo 2 · download_fastq — descarga de secuencias y datos públicos
#  Si un archivo ya existe localmente, Snakemake no lo vuelve a descargar.
# =====================================================================


rule download_fastq:
    """Descarga R1 y R2 de una corrida (reanudable; submuestreo opcional)."""
    output:
        r1="data/raw/{run}_1.fastq.gz",
        r2="data/raw/{run}_2.fastq.gz",
    params:
        url1=lambda wc: UNITS.loc[wc.run, "fastq_1_url"],
        url2=lambda wc: UNITS.loc[wc.run, "fastq_2_url"],
        max_pairs=int(config["downsample"]["max_read_pairs"]),
    log: "logs/download/{run}.log"
    retries: 1
    # Pocas descargas simultáneas: ENA corta conexiones si se abren muchas a la vez
    resources: ena_downloads=1
    shell:
        "bash scripts/download_fastq_pair.sh '{params.url1}' '{params.url2}' "
        "{output.r1} {output.r2} {params.max_pairs} {log}"


rule download_reference:
    output:
        fasta=config["reference"]["fasta_gz"],
        gff=config["reference"]["gff_gz"],
    params:
        fasta_url=config["downloads"]["reference_fasta_url"],
        gff_url=config["downloads"]["reference_gff_url"],
    log: "logs/download/reference.log"
    shell:
        "wget -q --tries=5 -O {output.fasta} '{params.fasta_url}' 2> {log} && "
        "wget -q --tries=5 -O {output.gff} '{params.gff_url}' 2>> {log}"


rule download_phenotypes:
    output: config["phenotype"]["file"]
    params: url=config["downloads"]["phenotype_url"]
    log: "logs/download/phenotypes.log"
    shell: "wget -q --tries=5 -O {output} '{params.url}' 2> {log}"


if config["published_genotypes"]["format"] == "vcf":
    rule download_published_genotypes:
        output: config["published_genotypes"]["file"]
        params: url=config["downloads"]["published_genotypes_url"]
        log: "logs/download/published_genotypes.log"
        shell: "wget -c --tries=10 -O {output} '{params.url}' 2> {log}"
