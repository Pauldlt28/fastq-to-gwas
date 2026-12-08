# =====================================================================
#  Módulo 11 · population_qc — conversión a PLINK 2 y filtrado poblacional
#  {ds} = fastq (10 cepas, exploratorio) | published (GWAS principal)
# =====================================================================

PLINK_CHR = "--chr-set 16 no-xy no-mt"
CHROMS_STR = " ".join(CHROMS)

GENOTYPE_VCF = {
    "fastq": "results/variants/variants.filtered.vcf.gz",
    "published": "results/population/published/genotypes.vcf.gz",
}


rule population_qc:
    input: lambda wc: GENOTYPE_VCF[wc.ds]
    output:
        pgen="results/population/{ds}/qc.pgen",
        pvar="results/population/{ds}/qc.pvar",
        psam="results/population/{ds}/qc.psam",
        report="results/population/{ds}/population_qc.tsv",
    params:
        out="results/population/{ds}",
        maf=lambda wc: config["population_qc"][wc.ds]["maf"],
        mac=lambda wc: config["population_qc"][wc.ds]["mac"],
        geno=lambda wc: config["population_qc"][wc.ds]["geno"],
        mind=lambda wc: config["population_qc"][wc.ds]["mind"],
    threads: THREADS
    log: "logs/population/{ds}_qc.log"
    conda: "../../environments/plink.yaml"
    shell:
        # PLINK interpretaría el cromosoma romano "X" como el cromosoma X humano.
        # Dentro de PLINK se usan códigos numéricos 1..16 (--chr-set 16, sin X/Y/MT);
        # los IDs de variante conservan la forma I:POS:REF:ALT.
        """
        for i in $(seq 1 16); do echo -e "$(echo {CHROMS_STR} | cut -d' ' -f$i)\t$i"; done > {params.out}/roman2num.tsv
        bcftools annotate --rename-chrs {params.out}/roman2num.tsv -Oz -o {params.out}/numeric.vcf.gz {input} 2> {log}
        plink2 --vcf {params.out}/numeric.vcf.gz {PLINK_CHR} --snps-only just-acgt --max-alleles 2 \
               --make-pgen --threads {threads} --out {params.out}/raw >> {log} 2>&1
        rm {params.out}/numeric.vcf.gz
        plink2 --pfile {params.out}/raw {PLINK_CHR} \
               --mind {params.mind} --geno {params.geno} --maf {params.maf} --mac {params.mac} \
               --make-pgen --threads {threads} --out {params.out}/qc >> {log} 2>&1
        nv() {{ grep -vc '^#' "$1"; }}
        {{
          echo -e "stage\\tn_samples\\tn_variants"
          echo -e "input\\t$(nv {params.out}/raw.psam)\\t$(nv {params.out}/raw.pvar)"
          echo -e "after_qc\\t$(nv {output.psam})\\t$(nv {output.pvar})"
        }} > {output.report}
        rm -f {params.out}/raw.pgen {params.out}/raw.pvar {params.out}/raw.psam
        """
