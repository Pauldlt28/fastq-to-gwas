# =====================================================================
#  Módulo 2 · download_fastq — descarga de secuencias y datos públicos
#  Si un archivo ya existe localmente, Snakemake no lo vuelve a descargar.
# =====================================================================


rule download_fastq:
    output: "data/raw/{run}_{read}.fastq.gz"
    wildcard_constraints: read="1|2"
    params: url=lambda wc: UNITS.loc[wc.run, f"fastq_{wc.read}_url"]
    log: "logs/download/{run}_{read}.log"
    retries: 2
    shell:
        """
        if [ -z "{params.url}" ]; then echo "Sin URL para {wildcards.run}_{wildcards.read}" > {log}; exit 1; fi
        wget -c --tries=10 --timeout=60 -O {output}.part '{params.url}' 2> {log}
        gzip -t {output}.part && mv {output}.part {output}
        """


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
