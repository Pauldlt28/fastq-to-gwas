# =====================================================================
#  Módulo 12 · pca — LD pruning + PCA (estructura poblacional)
# =====================================================================


rule pca:
    input:
        pgen="results/population/{ds}/qc.pgen",
        psam="results/population/{ds}/qc.psam",
    output:
        prune="results/population/{ds}/pruned.prune.in",
        eigenvec="results/population/{ds}/pca.eigenvec",
        eigenval="results/population/{ds}/pca.eigenval",
    params:
        prefix="results/population/{ds}",
        ld=lambda wc: f"{config['ld_pruning']['window']} {config['ld_pruning']['step']} {config['ld_pruning']['r2']}",
        max_pcs=10,
    threads: THREADS
    log: "logs/population/{ds}_pca.log"
    conda: "../../environments/plink.yaml"
    shell:
        """
        n=$(grep -vc '^#' {input.psam})
        k=$(( n - 1 < {params.max_pcs} ? n - 1 : {params.max_pcs} ))   # nº de PCs: min(10, n-1)
        small=""; freq=""
        if [ "$n" -lt 50 ]; then
            # PLINK exige >= 50 muestras para estimar LD y frecuencias "decentes".
            # En la rama exploratoria de 10 cepas se fuerza el cálculo (--bad-ld y
            # frecuencias de la propia muestra); los PCs deben leerse con cautela.
            echo "AVISO: solo $n muestras; LD y frecuencias estimadas con muestra pequeña" > {log}
            small="--bad-ld"
            plink2 --pfile {params.prefix}/qc {PLINK_CHR} --freq --out {params.prefix}/pca_freq >> {log} 2>&1
            freq="--read-freq {params.prefix}/pca_freq.afreq"
        fi
        plink2 --pfile {params.prefix}/qc {PLINK_CHR} --indep-pairwise {params.ld} $small \
               --threads {threads} --out {params.prefix}/pruned >> {log} 2>&1
        plink2 --pfile {params.prefix}/qc {PLINK_CHR} --extract {output.prune} $freq \
               --pca $k --threads {threads} --out {params.prefix}/pca >> {log} 2>&1
        """
