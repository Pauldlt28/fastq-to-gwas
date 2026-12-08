# =====================================================================
#  From FASTQ to GWAS: A Lightweight Automated Bioinformatics Pipeline
#  Saccharomyces cerevisiae — 1002 Yeast Genomes (Peter et al. 2018)
#
#  Uso rápido:
#     snakemake --cores 1 prepare_samples     # módulo 1 (revisar salida)
#     snakemake --cores 8 day1                # módulos 1-6
#     snakemake --cores 8 day2                # módulos 7-9
#     snakemake --cores 8 all                 # módulos 10-15 (pipeline completo)
#  Con entornos Conda:  añadir  --use-conda
# =====================================================================

configfile: "config/config.yaml"

# Máximo de descargas simultáneas desde ENA (sobrescribible con --resources ena_downloads=N)
workflow.global_resources.setdefault("ena_downloads", 2)

include: "modules/common.smk"

# ---------------- Día 1: datos, QC y alineamiento --------------------
include: "modules/preprocessing/prepare_samples.smk"    # 1
include: "modules/preprocessing/download.smk"           # 2
include: "modules/preprocessing/reference.smk"          # 3
include: "modules/preprocessing/read_qc.smk"            # 4
include: "modules/alignment/alignment.smk"              # 5
include: "modules/alignment/bam_processing.smk"         # 6
# ---------------- Día 2: variantes ----------------------------------
include: "modules/variants/joint_calling.smk"           # 7
include: "modules/variants/filter_variants.smk"         # 8
include: "modules/variants/annotate_variants.smk"       # 9
# ---------------- Día 3: genética de poblaciones y GWAS -------------
include: "modules/gwas/published_genotypes.smk"         # 10
include: "modules/gwas/population_qc.smk"               # 11
include: "modules/gwas/pca.smk"                         # 12
include: "modules/gwas/match_samples.smk"               # 13
include: "modules/gwas/gwas.smk"                        # 14
include: "modules/gwas/report.smk"                      # 15


DAY1 = (
    expand("results/qc/fastp/{run}.fastp.html", run=RUNS)
    + ["results/qc/fastp_summary.tsv", "results/alignment/bam_qc_summary.tsv"]
    + expand("results/alignment/{sample}.bam.bai", sample=SAMPLES)
    + ["results/reference/reference_check.tsv"]
)
DAY2 = [
    "results/variants/vcf_sample_check.tsv",
    "results/variants/variants.filtered.vcf.gz",
    "results/variants/filtering_statistics.tsv",
    "results/annotation/variants.annotated.vcf.gz",
    "results/annotation/variant_annotations.tsv",
    "results/annotation/annotation_summary.html",
]
DAY3 = (
    expand("results/gwas/{ds}/gwas_results.tsv", ds=DATASETS)
    + expand("results/gwas/{ds}/top_variants_annotated.tsv", ds=DATASETS)
    + expand("results/figures/{ds}/{fig}.png", ds=DATASETS,
             fig=["pca", "manhattan", "qq", "genotype_phenotype"])
    + ["results/figures/variant_filtering.png", "results/figures/consequences.png",
       "results/report/summary.md"]
)


rule all:
    input: DAY1 + DAY2 + DAY3

rule day1:
    input: DAY1

rule day2:
    input: DAY1 + DAY2

rule day3:
    input: DAY1 + DAY2 + DAY3
