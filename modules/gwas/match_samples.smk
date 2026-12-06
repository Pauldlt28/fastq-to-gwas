# =====================================================================
#  Módulo 13 · match_samples — integración y validación genotipo-fenotipo
#  Si la validación falla, el script termina con error y el GWAS no corre.
# =====================================================================


rule match_samples:
    input:
        psam="results/population/{ds}/qc.psam",
        eigenvec="results/population/{ds}/pca.eigenvec",
        phenotype="results/metadata/phenotype.tsv",
        mapping=config["sample_id_mapping"],
    output:
        matched="results/gwas/{ds}/matched_samples.tsv",
        excluded="results/gwas/{ds}/excluded_samples.tsv",
        pheno="results/gwas/{ds}/phenotypes.plink.tsv",
        covar="results/gwas/{ds}/covariates.plink.tsv",
        keep="results/gwas/{ds}/keep.plink.txt",
        report="results/gwas/{ds}/sample_matching_report.tsv",
    params:
        id_key=lambda wc: "canonical_id" if wc.ds == "fastq" else "published_vcf_id",
        n_pcs=lambda wc: n_pcs(wc.ds),
    log: "logs/gwas/{ds}_match_samples.log"
    conda: "../../environments/python.yaml"
    shell:
        "python scripts/match_samples.py --psam {input.psam} --eigenvec {input.eigenvec} "
        "--phenotype {input.phenotype} --mapping {input.mapping} --id-key {params.id_key} "
        "--n-pcs {params.n_pcs} --outdir results/gwas/{wildcards.ds} 2> {log}"
