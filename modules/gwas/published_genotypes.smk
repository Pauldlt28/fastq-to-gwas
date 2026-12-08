# =====================================================================
#  Módulo 10 · prepare_published_genotypes — GWAS poblacional principal
#  Los genotipos publicados se procesan de forma INDEPENDIENTE; nunca se
#  concatenan con el VCF generado desde FASTQ.
# =====================================================================

PUB = config["published_genotypes"]


rule published_cohort:
    input:
        mapping=config["sample_id_mapping"],
        phenotype="results/metadata/phenotype.tsv",
        ids="results/metadata/published_sample_ids.txt",
        chrom_map="results/reference/chrom_map.tsv",
    output:
        keep="results/population/published/keep_samples.txt",
        rename="results/population/published/rename_chroms.tsv",
        report="results/population/published/cohort_report.txt",
    conda: "../../environments/python.yaml"
    shell:
        "python scripts/prepare_published.py --mapping {input.mapping} --phenotype {input.phenotype} "
        "--published-ids {input.ids} --chrom-map {input.chrom_map} --keep-out {output.keep} "
        "--rename-out {output.rename} --report-out {output.report}"


rule prepare_published_genotypes:
    input:
        geno=published_genotype_input(),
        keep="results/population/published/keep_samples.txt",
        rename="results/population/published/rename_chroms.tsv",
        ref=REF,
        fai=REF + ".fai",
    output:
        vcf="results/population/published/genotypes.vcf.gz",
        csi="results/population/published/genotypes.vcf.gz.csi",
    params:
        fmt=PUB["format"],
        prefix=PUB["file"],
        chroms=",".join(CHROMS),
        tmp="results/population/published/tmp",
    threads: THREADS
    log: "logs/population/prepare_published.log"
    conda: "../../environments/plink.yaml"
    shell:
        """
        mkdir -p {params.tmp}
        if [ "{params.fmt}" = "plink" ]; then
            plink2 --bfile {params.prefix} --keep {input.keep} --allow-extra-chr --chr-set 16 no-xy no-mt \
                   --export vcf bgz id-paste=iid --out {params.tmp}/from_plink > {log} 2>&1
            src={params.tmp}/from_plink.vcf.gz
        else
            src={input.geno}
        fi
        # cepas elegibles -> SNPs bialélicos -> cromosomas I..XVI -> REF verificado -> ID único
        bcftools view --threads {threads} -S {input.keep} --force-samples -m2 -M2 -v snps -Ou $src 2>> {log} \
          | bcftools annotate --rename-chrs {input.rename} -Ou 2>> {log} \
          | bcftools view -t {params.chroms} -Ou 2>> {log} \
          | bcftools norm -f {input.ref} -c x -Ou 2>> {log} \
          | bcftools annotate --set-id '%CHROM:%POS:%REF:%FIRST_ALT' -Oz -o {output.vcf} 2>> {log}
        bcftools index -f {output.vcf}
        echo "Variantes: $(bcftools index -n {output.vcf}); muestras: $(bcftools query -l {output.vcf} | wc -l)" >> {log}
        rm -rf {params.tmp}
        """
