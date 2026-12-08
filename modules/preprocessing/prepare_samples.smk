# =====================================================================
#  Módulo 1 · prepare_samples — identificación y correspondencia de muestras
# =====================================================================

ENA_FIELDS = ("run_accession,sample_accession,secondary_sample_accession,sample_alias,"
              "sample_title,library_layout,instrument_platform,base_count,read_count,fastq_ftp,fastq_bytes")


rule fetch_ena_metadata:
    output: "data/metadata/ena_runs.tsv"
    params:
        url=lambda wc: ("https://www.ebi.ac.uk/ena/portal/api/filereport?accession="
                        f"{config['downloads']['ena_project']}&result=read_run&fields={ENA_FIELDS}"
                        "&format=tsv&download=true&limit=0")
    log: "logs/prepare_samples/fetch_ena_metadata.log"
    shell:
        "wget -q --tries=5 -O {output}.part '{params.url}' 2> {log} && mv {output}.part {output}"


rule download_run_mapping:
    """Tabla pública run_accession (ERR...) -> nombre estandarizado de la cepa (3 letras)."""
    output: config["run_mapping"]["file"]
    params: url=config["run_mapping"]["url"]
    log: "logs/prepare_samples/download_run_mapping.log"
    shell: "wget -q --tries=5 -O {output} '{params.url}' 2> {log}"


rule prepare_phenotype_matrix:
    input: config["phenotype"]["file"]
    output:
        matrix="results/metadata/phenotype_matrix.tsv",
        columns="results/metadata/phenotype_columns.txt",
    params: id_col=config["phenotype"].get("id_column")
    log: "logs/prepare_samples/phenotype_matrix.log"
    conda: "../../environments/python.yaml"
    shell:
        "python scripts/prepare_phenotypes.py --input {input} --id-column '{params.id_col}' "
        "--matrix-out {output.matrix} --columns-out {output.columns} 2> {log}"


rule inspect_phenotypes:
    """Lista las condiciones disponibles para elegir phenotype.column."""
    input: "results/metadata/phenotype_columns.txt"
    shell: "cat {input}"


rule select_phenotype:
    input: config["phenotype"]["file"]
    output: "results/metadata/phenotype.tsv"
    params:
        id_col=config["phenotype"].get("id_column"),
        column=config["phenotype"].get("column"),
    log: "logs/prepare_samples/select_phenotype.log"
    conda: "../../environments/python.yaml"
    shell:
        "python scripts/prepare_phenotypes.py --input {input} --id-column '{params.id_col}' "
        "--matrix-out /dev/null --columns-out /dev/null "
        "--column '{params.column}' --phenotype-out {output} 2> {log}"


rule published_sample_ids:
    input: published_genotype_input()
    output: "results/metadata/published_sample_ids.txt"
    params:
        fmt=config["published_genotypes"]["format"],
        prefix=config["published_genotypes"]["file"],
    conda: "../../environments/variants.yaml"
    shell:
        """
        if [ "{params.fmt}" = "plink" ]; then
            awk '{{print $2}}' {params.prefix}.fam > {output}
        else
            bcftools query -l {params.prefix} > {output}
        fi
        """


rule prepare_samples:
    input:
        ena="data/metadata/ena_runs.tsv",
        matrix="results/metadata/phenotype_matrix.tsv",
        published="results/metadata/published_sample_ids.txt",
        run_map=config["run_mapping"]["file"],
    output:
        mapping="results/metadata/sample_id_mapping.auto.tsv",
        candidates="results/metadata/candidate_strains.tsv",
        samples="results/metadata/samples.auto.tsv",
        report="results/metadata/sample_selection_report.txt",
    params:
        column=config["phenotype"].get("column"),
        rm_run=config["run_mapping"]["run_column"],
        rm_id=config["run_mapping"]["id_column"],
        meta=config["strain_metadata"].get("file"),
        meta_id=config["strain_metadata"].get("id_column"),
        meta_ploidy=config["strain_metadata"].get("ploidy_column"),
        n=config["selection"]["n_samples"],
        strategy=config["selection"]["strategy"],
        seed=config["selection"]["seed"],
    log: "logs/prepare_samples/prepare_samples.log"
    conda: "../../environments/python.yaml"
    shell:
        "python scripts/prepare_samples.py --ena {input.ena} --phenotype-matrix {input.matrix} "
        "--phenotype-column '{params.column}' --published-ids {input.published} "
        "--run-map {input.run_map} --run-map-run-col '{params.rm_run}' --run-map-id-col '{params.rm_id}' "
        "--strain-metadata '{params.meta}' --strain-id-column '{params.meta_id}' "
        "--ploidy-column '{params.meta_ploidy}' --n {params.n} --strategy {params.strategy} "
        "--seed {params.seed} --mapping-out {output.mapping} --candidates-out {output.candidates} "
        "--samples-out {output.samples} --report-out {output.report} 2> {log}"


rule validate_manifest:
    """Correspondencia de muestras verificada ANTES de procesar los FASTQ."""
    input:
        samples=config["samples"],
        mapping=config["sample_id_mapping"],
        matrix="results/metadata/phenotype_matrix.tsv",
    output: "results/metadata/manifest_check.tsv"
    log: "logs/prepare_samples/validate_manifest.log"
    conda: "../../environments/python.yaml"
    shell:
        "python scripts/validate_manifest.py --samples {input.samples} --mapping {input.mapping} "
        "--phenotype-matrix {input.matrix} --out {output} 2> {log}"
