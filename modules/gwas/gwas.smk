# =====================================================================
#  Módulo 14 · gwas — regresión lineal ajustada por PCs (PLINK 2 --glm)
#     Y_i = b0 + b1*G_i + sum_k g_k*PC_ik + e_i      H0: b1 = 0
# =====================================================================


rule gwas:
    input:
        pgen="results/population/{ds}/qc.pgen",
        pheno="results/gwas/{ds}/phenotypes.plink.tsv",
        covar="results/gwas/{ds}/covariates.plink.tsv",
        keep="results/gwas/{ds}/keep.plink.txt",
    output:
        raw="results/gwas/{ds}/gwas.Phenotype.glm.linear",
        table="results/gwas/{ds}/gwas_results.tsv",
        top="results/gwas/{ds}/top_variants.tsv",
        summary="results/gwas/{ds}/gwas_summary.tsv",
    params:
        prefix="results/population/{ds}/qc",
        out="results/gwas/{ds}/gwas",
        alpha=config["gwas"]["alpha"],
        top=config["gwas"]["top_n"],
    threads: THREADS
    log: "logs/gwas/{ds}_gwas.log"
    conda: "../../environments/plink.yaml"
    shell:
        """
        plink2 --pfile {params.prefix} {PLINK_CHR} --keep {input.keep} \
               --pheno {input.pheno} --pheno-name Phenotype \
               --covar {input.covar} --covar-variance-standardize \
               --glm hide-covar cols=chrom,pos,ref,alt,a1freq,nobs,beta,se,tz,p \
               --threads {threads} --out {params.out} > {log} 2>&1
        python scripts/gwas_postprocess.py --glm {output.raw} --alpha {params.alpha} \
               --top {params.top} --out {output.table} --top-out {output.top} \
               --summary-out {output.summary} 2>> {log}
        """
