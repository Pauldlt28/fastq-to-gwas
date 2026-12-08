# =====================================================================
#  Módulo 9 · annotate_variants — anotación funcional con SnpEff
#  La base de datos se construye a partir del mismo FASTA y GFF3 usados en
#  el alineamiento, garantizando la misma nomenclatura (I..XVI) y coordenadas.
# =====================================================================

SNPEFF_DIR = "results/reference/snpeff"
SNPEFF_GENOME = config["snpeff"]["genome_name"]
# Algunos empaquetados de snpEff (p. ej. Debian/Ubuntu) imprimen la línea de
# comando en stdout; este filtro descarta todo lo previo a la cabecera del VCF.
VCF_ONLY = "awk 'f || /^##fileformat/ {{f=1; print}}'"
SNPEFF_ANN = f"snpEff -Xmx{config['snpeff']['java_mem']} ann -c {SNPEFF_DIR}/snpEff.config"


rule snpeff_build:
    input:
        fasta=REF,
        gff="results/reference/annotation.gff3",
    output:
        config=f"{SNPEFF_DIR}/snpEff.config",
        db=f"{SNPEFF_DIR}/data/{SNPEFF_GENOME}/snpEffectPredictor.bin",
    params: g=SNPEFF_GENOME, java_mem=config["snpeff"]["java_mem"]
    log: "logs/annotation/snpeff_build.log"
    conda: "../../environments/snpeff.yaml"
    shell:
        """
        mkdir -p {SNPEFF_DIR}/data/{params.g}
        cp {input.fasta} {SNPEFF_DIR}/data/{params.g}/sequences.fa
        cp {input.gff} {SNPEFF_DIR}/data/{params.g}/genes.gff
        {{
          echo "data.dir = $(realpath {SNPEFF_DIR})/data/"
          echo "{params.g}.genome : Saccharomyces cerevisiae S288C R64 (nuclear)"
        }} > {output.config}
        snpEff -Xmx{params.java_mem} build -gff3 -v -noCheckCds -noCheckProtein \
            -c {output.config} {params.g} > {log} 2>&1
        """


rule annotate_variants:
    input:
        vcf="results/variants/variants.filtered.vcf.gz",
        db=f"{SNPEFF_DIR}/data/{SNPEFF_GENOME}/snpEffectPredictor.bin",
    output:
        vcf="results/annotation/variants.annotated.vcf.gz",
        html="results/annotation/annotation_summary.html",
        csv="results/annotation/annotation_summary.csv",
    log: "logs/annotation/snpeff.log"
    conda: "../../environments/snpeff.yaml"
    shell:
        "{SNPEFF_ANN} -s {output.html} -csvStats {output.csv} {SNPEFF_GENOME} {input.vcf} 2> {log} "
        "| {VCF_ONLY} | bgzip -c > {output.vcf} && tabix -f -p vcf {output.vcf}"


rule annotation_table:
    input:
        vcf="results/annotation/variants.annotated.vcf.gz",
        gff="results/reference/annotation.gff3",
    output:
        table="results/annotation/variant_annotations.tsv",
        counts="results/annotation/consequence_counts.tsv",
    conda: "../../environments/python.yaml"
    shell:
        "python scripts/parse_snpeff.py --vcf {input.vcf} --gff {input.gff} "
        "--out {output.table} --counts {output.counts}"
