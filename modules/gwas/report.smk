# =====================================================================
#  Módulo 15 · report_results — anotación de las variantes principales,
#  visualizaciones e informe de resultados
# =====================================================================


DATASET_LABELS = {
    "fastq": "10 cepas desde FASTQ (exploratorio)",
    "published": "Genotipos publicados (GWAS poblacional)",
}


rule annotate_top_hits:
    """Anota con SnpEff las variantes con menor valor p (ID = CHROM:POS:REF:ALT)."""
    input:
        top="results/gwas/{ds}/top_variants.tsv",
        fai=REF + ".fai",
        gff="results/reference/annotation.gff3",
        db=f"{SNPEFF_DIR}/data/{SNPEFF_GENOME}/snpEffectPredictor.bin",
    output:
        vcf="results/gwas/{ds}/top_variants.ann.vcf.gz",
        table="results/gwas/{ds}/top_variants_annotated.tsv",
    log: "logs/report/{ds}_annotate_top.log"
    conda: "../../environments/snpeff.yaml"
    shell:
        """
        python scripts/visualize_results.py top-vcf --top {input.top} --fai {input.fai} \
            --out results/gwas/{wildcards.ds}/top_variants.vcf
        {SNPEFF_ANN} -noStats {SNPEFF_GENOME} results/gwas/{wildcards.ds}/top_variants.vcf 2> {log} \
            | {VCF_ONLY} | bgzip -c > {output.vcf}
        python scripts/parse_snpeff.py --vcf {output.vcf} --gff {input.gff} --out {output.table}.ann
        python scripts/visualize_results.py top-table --top {input.top} --ann {output.table}.ann \
            --out {output.table}
        rm {output.table}.ann results/gwas/{wildcards.ds}/top_variants.vcf
        """


rule top_snp_genotypes:
    input:
        top="results/gwas/{ds}/top_variants.tsv",
        pgen="results/population/{ds}/qc.pgen",
        keep="results/gwas/{ds}/keep.plink.txt",
    output: "results/gwas/{ds}/top_snp.raw"
    params:
        prefix="results/population/{ds}/qc",
        out="results/gwas/{ds}/top_snp",
    log: "logs/report/{ds}_top_snp.log"
    conda: "../../environments/plink.yaml"
    shell:
        """
        snp=$(awk -F'\\t' 'NR==2{{print $3}}' {input.top})
        plink2 --pfile {params.prefix} {PLINK_CHR} --keep {input.keep} --snp "$snp" \
               --export A --out {params.out} > {log} 2>&1
        """


rule plot_dataset:
    input:
        gwas="results/gwas/{ds}/gwas_results.tsv",
        summary="results/gwas/{ds}/gwas_summary.tsv",
        eigenvec="results/population/{ds}/pca.eigenvec",
        eigenval="results/population/{ds}/pca.eigenval",
        matched="results/gwas/{ds}/matched_samples.tsv",
        raw="results/gwas/{ds}/top_snp.raw",
        top="results/gwas/{ds}/top_variants_annotated.tsv",
    output:
        pca="results/figures/{ds}/pca.png",
        manhattan="results/figures/{ds}/manhattan.png",
        qq="results/figures/{ds}/qq.png",
        gp="results/figures/{ds}/genotype_phenotype.png",
    params:
        label=lambda wc: DATASET_LABELS[wc.ds],
    conda: "../../environments/python.yaml"
    shell:
        "python scripts/visualize_results.py dataset --gwas {input.gwas} --summary {input.summary} "
        "--eigenvec {input.eigenvec} --eigenval {input.eigenval} --matched {input.matched} "
        "--raw {input.raw} --top {input.top} --label '{params.label}' --outdir results/figures/{wildcards.ds}"


rule plot_variants:
    input:
        stats="results/variants/filtering_statistics.tsv",
        counts="results/annotation/consequence_counts.tsv",
    output:
        filt="results/figures/variant_filtering.png",
        cons="results/figures/consequences.png",
    conda: "../../environments/python.yaml"
    shell:
        "python scripts/visualize_results.py variants --stats {input.stats} --counts {input.counts} "
        "--filtering-out {output.filt} --consequences-out {output.cons}"


rule report_results:
    input:
        fastp="results/qc/fastp_summary.tsv",
        bam="results/alignment/bam_qc_summary.tsv",
        filt="results/variants/filtering_statistics.tsv",
        counts="results/annotation/consequence_counts.tsv",
        figs=expand("results/figures/{ds}/manhattan.png", ds=DATASETS)
             + ["results/figures/variant_filtering.png", "results/figures/consequences.png"],
        summaries=expand("results/gwas/{ds}/gwas_summary.tsv", ds=DATASETS),
        tops=expand("results/gwas/{ds}/top_variants_annotated.tsv", ds=DATASETS),
        matching=expand("results/gwas/{ds}/sample_matching_report.tsv", ds=DATASETS),
        popqc=expand("results/population/{ds}/population_qc.tsv", ds=DATASETS),
    output: "results/report/summary.md"
    params:
        datasets=",".join(DATASETS),
        phenotype=config["phenotype"].get("column"),
    conda: "../../environments/python.yaml"
    shell:
        "python scripts/visualize_results.py report --datasets {params.datasets} "
        "--phenotype '{params.phenotype}' --out {output}"
