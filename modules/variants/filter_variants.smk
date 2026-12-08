# =====================================================================
#  Módulo 8 · filter_variants — normalización y filtrado
#   1. normalizar (left-align) y verificar REF contra el genoma
#   2. QUAL >= min_qual
#   3. genotipos con DP < min_dp o GQ < min_gq  ->  ./.  (nunca 0/0)
#   4. SNPs bialélicos
#   5. missingness <= max_missing y al menos un alelo ALT observado
#   6. ID único CHROM:POS:REF:ALT
# =====================================================================


rule filter_variants:
    input:
        vcf="results/variants/variants.raw.vcf.gz",
        ref=REF,
    output:
        vcf="results/variants/variants.filtered.vcf.gz",
        csi="results/variants/variants.filtered.vcf.gz.csi",
        stats="results/variants/filtering_statistics.tsv",
    params:
        qual=config["variant_filters"]["min_qual"],
        dp=config["variant_filters"]["min_dp"],
        gq=config["variant_filters"]["min_gq"],
        miss=config["variant_filters"]["max_missing"],
        tmp="results/variants/tmp_filter",
    log: "logs/variants/filter_variants.log"
    conda: "../../environments/variants.yaml"
    shell:
        """
        mkdir -p {params.tmp}; t={params.tmp}
        count() {{ bcftools view -H "$1" | wc -l; }}

        bcftools norm -f {input.ref} -c w -Oz -o $t/1_norm.vcf.gz {input.vcf} 2> {log}
        bcftools view -i 'QUAL>={params.qual}' -Oz -o $t/2_qual.vcf.gz $t/1_norm.vcf.gz 2>> {log}
        bcftools +setGT $t/2_qual.vcf.gz -Oz -o $t/3_gt.vcf.gz -- -t q -n . \
            -i 'FMT/DP<{params.dp} | FMT/GQ<{params.gq}' 2>> {log}
        bcftools view -m2 -M2 -v snps -Oz -o $t/4_snps.vcf.gz $t/3_gt.vcf.gz 2>> {log}
        bcftools view -i 'F_MISSING<={params.miss}' -c 1 $t/4_snps.vcf.gz -Ou 2>> {log} \
          | bcftools annotate --set-id '%CHROM:%POS:%REF:%FIRST_ALT' -Oz -o {output.vcf} 2>> {log}
        bcftools index -f {output.vcf}

        {{
          echo -e "step\\tdescription\\tn_variants"
          echo -e "raw\\tVariantes crudas\\t$(count {input.vcf})"
          echo -e "normalized\\tNormalizadas (left-align, REF verificado)\\t$(count $t/1_norm.vcf.gz)"
          echo -e "quality\\tQUAL >= {params.qual}\\t$(count $t/2_qual.vcf.gz)"
          echo -e "biallelic_snps\\tSNPs bialélicos (tras enmascarar DP<{params.dp} / GQ<{params.gq})\\t$(count $t/4_snps.vcf.gz)"
          echo -e "final\\tMissingness <= {params.miss} y ALT observado\\t$(count {output.vcf})"
        }} > {output.stats}

        # Genotipos enmascarados (informativo)
        echo "Genotipos faltantes antes/después del enmascarado:" >> {log}
        bcftools query -f '[%GT\\n]' $t/2_qual.vcf.gz | grep -c '\\.' >> {log} || true
        bcftools query -f '[%GT\\n]' $t/3_gt.vcf.gz  | grep -c '\\.' >> {log} || true
        rm -rf {params.tmp}
        """
