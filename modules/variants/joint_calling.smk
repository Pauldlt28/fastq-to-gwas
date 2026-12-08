# =====================================================================
#  Módulo 7 · joint_variant_calling — llamado conjunto con BCFtools
#  Todas las cepas que pasaron el QC de BAM se llaman juntas (multisample VCF)
# =====================================================================

CALL_PLOIDY = "" if int(config["calling"]["ploidy"]) == 2 else f"--ploidy {config['calling']['ploidy']}"
MPILEUP = ("bcftools mpileup -f {input.ref} -b {input.bams} -a FORMAT/AD,FORMAT/DP "
           "-q {params.mapq} -Q {params.baseq} --max-depth 1000 {params.region} -Ou "
           "| bcftools call -m -v -a GQ " + CALL_PLOIDY + " -Oz -o {output.vcf}")


def calling_inputs(wc=None):
    return {
        "ref": REF, "fai": REF + ".fai",
        "bams": "results/alignment/bams_for_calling.txt",
        "bam_files": expand("results/alignment/{sample}.bam", sample=SAMPLES),
        "bai": expand("results/alignment/{sample}.bam.bai", sample=SAMPLES),
    }


if config["calling"].get("scatter_by_chrom", False):
    # Scatter-gather opcional: un proceso por cromosoma, ejecutables en paralelo
    rule call_variants_chrom:
        input: unpack(calling_inputs)
        output: vcf=temp("results/variants/by_chrom/{chrom}.vcf.gz")
        params:
            mapq=config["calling"]["min_mapq"],
            baseq=config["calling"]["min_baseq"],
            region="-r {chrom}",
        wildcard_constraints: chrom="|".join(CHROMS)
        log: "logs/variants/call_{chrom}.log"
        conda: "../../environments/variants.yaml"
        shell: "(" + MPILEUP + ") 2> {log}"

    rule joint_variant_calling:
        input: expand("results/variants/by_chrom/{chrom}.vcf.gz", chrom=CHROMS)
        output:
            vcf="results/variants/variants.raw.vcf.gz",
            csi="results/variants/variants.raw.vcf.gz.csi",
        log: "logs/variants/concat.log"
        conda: "../../environments/variants.yaml"
        shell: "bcftools concat -Oz -o {output.vcf} {input} 2> {log} && bcftools index {output.vcf}"
else:
    rule joint_variant_calling:
        input: unpack(calling_inputs)
        output:
            vcf="results/variants/variants.raw.vcf.gz",
            csi="results/variants/variants.raw.vcf.gz.csi",
        params:
            mapq=config["calling"]["min_mapq"],
            baseq=config["calling"]["min_baseq"],
            region="",
        threads: THREADS
        log: "logs/variants/joint_calling.log"
        conda: "../../environments/variants.yaml"
        shell: "(" + MPILEUP + ") 2> {log} && bcftools index {output.vcf}"


rule check_vcf_samples:
    """Valida que las muestras del VCF coincidan con los SM esperados."""
    input:
        vcf="results/variants/variants.raw.vcf.gz",
        bams="results/alignment/bams_for_calling.txt",
    output: "results/variants/vcf_sample_check.tsv"
    conda: "../../environments/variants.yaml"
    shell:
        """
        bcftools query -l {input.vcf} | sort > {output}.vcf_ids
        xargs -n1 basename < {input.bams} | sed 's/\\.bam$//' | sort > {output}.expected
        echo -e "sample_id\\tin_vcf\\tin_manifest" > {output}
        join -a1 -a2 -e NA -o 0,1.1,2.1 {output}.vcf_ids {output}.expected \
          | awk 'BEGIN{{OFS="\\t"}}{{print $1, ($2!="NA"), ($3!="NA")}}' >> {output}
        rm {output}.vcf_ids {output}.expected
        if awk 'NR>1 && ($2==0 || $3==0)' {output} | grep -q .; then
            echo "ERROR: los IDs del VCF no coinciden con samples.tsv"; cat {output}; exit 1
        fi
        """
