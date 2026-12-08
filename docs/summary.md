# Resumen de resultados

**Fenotipo analizado:** `YPDCUSO410MM`

## Control de calidad (fastp)

| run | reads_before | reads_after | pct_reads_kept | q30_before | q30_after |
|---|---|---|---|---|---|
| ERR1309392 | 3826816 | 3780106 | 98.78 | 0.952 | 0.9541 |
| ERR1309053 | 4000000 | 3925416 | 98.14 | 0.9214 | 0.9241 |
| ERR1308892 | 4000000 | 3892140 | 97.3 | 0.87 | 0.8744 |
| ERR1309402 | 4000000 | 3977518 | 99.44 | 0.9616 | 0.9621 |
| ERR1308952 | 4000000 | 3840662 | 96.02 | 0.951 | 0.9636 |
| ERR1309123 | 4000000 | 3807124 | 95.18 | 0.9484 | 0.9636 |
| ERR1309000 | 4000000 | 3889956 | 97.25 | 0.8749 | 0.8793 |
| ERR1308926 | 4000000 | 3819274 | 95.48 | 0.9498 | 0.9642 |
| ERR1308763 | 4000000 | 3822296 | 95.56 | 0.9499 | 0.9642 |
| ERR1309454 | 4000000 | 3967720 | 99.19 | 0.954 | 0.955 |

## Alineamiento

| sample | mapping_rate | properly_paired_rate | mean_depth | chromosomes_covered | sm_matches | qc_pass |
|---|---|---|---|---|---|---|
| AGB | 0.8685 | 0.8457 | 27.26 | 16 | True | True |
| AGC | 0.8935 | 0.8713 | 27.98 | 16 | True | True |
| BFN | 0.9044 | 0.8865 | 42.71 | 16 | True | True |
| BGN | 0.8944 | 0.8777 | 27.71 | 16 | True | True |
| BGP | 0.9212 | 0.9054 | 44.23 | 16 | True | True |
| BTD | 0.8675 | 0.8477 | 40.32 | 16 | True | True |
| BVH | 0.8699 | 0.8434 | 40.18 | 16 | True | True |
| CAS | 0.7021 | 0.6705 | 31.46 | 16 | True | False |
| CBH | 0.8804 | 0.8645 | 41.35 | 16 | True | True |
| CRL | 0.8401 | 0.815 | 38.84 | 16 | True | True |

## Filtrado de variantes

| step | description | n_variants |
|---|---|---|
| raw | Variantes crudas | 243454 |
| normalized | Normalizadas (left-align, REF verificado) | 243454 |
| quality | QUAL >= 30 | 237662 |
| biallelic_snps | SNPs bialélicos (tras enmascarar DP<5 / GQ<20) | 223381 |
| final | Missingness <= 0.1 y ALT observado | 193765 |

## Anotación funcional (top 10 consecuencias)

| consequence | impact | n |
|---|---|---|
| upstream_gene_variant | MODIFIER | 69759 |
| synonymous_variant | LOW | 68232 |
| missense_variant | MODERATE | 54837 |
| stop_gained | HIGH | 479 |
| splice_region_variant | LOW | 212 |
| start_lost | HIGH | 86 |
| stop_lost | HIGH | 76 |
| downstream_gene_variant | MODIFIER | 71 |
| splice_acceptor_variant | HIGH | 7 |
| splice_donor_variant | HIGH | 4 |

## Rama A — 10 cepas desde FASTQ (exploratoria)

**Filtrado poblacional**

| stage | n_samples | n_variants |
|---|---|---|
| input | 9 | 193765 |
| after_qc | 9 | 185001 |

**Integración genotipo-fenotipo**

| check | value | status |
|---|---|---|
| muestras_genotipadas | 9 | OK |
| fenotipos_validos_en_archivo | 971 | OK |
| fenotipos_sin_genotipo | 962 | INFO |
| cohorte_final | 9 | OK |
| validacion | superada | OK |

**GWAS**

| metric | value |
|---|---|
| variants_in_glm | 185001 |
| variants_tested_M | 182621 |
| n_samples | 9 |
| bonferroni_threshold | 2.738e-07 |
| bonferroni_log10 | 6.563 |
| n_significant | 0 |
| min_p | 3.210e-04 |
| lambda_gc | 1.821 |
| n_significant_after_gc | 0 |
| min_p_gc | 7.671e-03 |

**Variantes con menor valor p**

| SNP_ID | gene | locus_tag | consequence | impact | EFFECT_ALLELE | EFFECT_ALLELE_FREQ | BETA | SE | P | P_GC |
|---|---|---|---|---|---|---|---|---|---|---|
| XIV:598258:G:A | ARK1 | YNL020C | upstream_gene_variant | MODIFIER | A | 0.444 | 0.888 | 0.101 | 3.21e-04 | 7.67e-03 |
| V:399921:T:C | AVT6 | YER119C | missense_variant | MODERATE | C | 0.500 | 0.435 | 0.050 | 3.37e-04 | 7.89e-03 |
| XV:589248:G:A | SFL1 | YOR140W | synonymous_variant | LOW | A | 0.389 | 0.507 | 0.062 | 4.34e-04 | 9.12e-03 |
| XV:589272:T:C | SFL1 | YOR140W | synonymous_variant | LOW | C | 0.389 | 0.507 | 0.062 | 4.34e-04 | 9.12e-03 |
| XI:20281:G:T | SRY1 | YKL218C | upstream_gene_variant | MODIFIER | T | 0.389 | 0.507 | 0.062 | 4.34e-04 | 9.12e-03 |
| XI:20294:A:G | SRY1 | YKL218C | upstream_gene_variant | MODIFIER | G | 0.389 | 0.507 | 0.062 | 4.34e-04 | 9.12e-03 |
| XIII:462521:T:C | ATP25 | YMR098C | missense_variant | MODERATE | C | 0.389 | 0.507 | 0.062 | 4.34e-04 | 9.12e-03 |
| XI:17570:C:T | SRY1 | YKL218C | missense_variant | MODERATE | T | 0.389 | 0.507 | 0.062 | 4.34e-04 | 9.12e-03 |
| XI:20296:C:T | SRY1 | YKL218C | upstream_gene_variant | MODIFIER | T | 0.389 | 0.507 | 0.062 | 4.34e-04 | 9.12e-03 |
| XI:20445:T:C | SRY1 | YKL218C | upstream_gene_variant | MODIFIER | C | 0.389 | 0.507 | 0.062 | 4.34e-04 | 9.12e-03 |

## Rama B — genotipos publicados (GWAS poblacional)

**Filtrado poblacional**

| stage | n_samples | n_variants |
|---|---|---|
| input | 971 | 1544489 |
| after_qc | 971 | 102516 |

**Integración genotipo-fenotipo**

| check | value | status |
|---|---|---|
| muestras_genotipadas | 971 | OK |
| fenotipos_validos_en_archivo | 971 | OK |
| fenotipos_sin_genotipo | 0 | INFO |
| cohorte_final | 971 | OK |
| validacion | superada | OK |

**GWAS**

| metric | value |
|---|---|
| variants_in_glm | 102516 |
| variants_tested_M | 102516 |
| n_samples | 971 |
| bonferroni_threshold | 4.877e-07 |
| bonferroni_log10 | 6.312 |
| n_significant | 692 |
| min_p | 1.677e-19 |
| lambda_gc | 3.472 |
| n_significant_after_gc | 0 |
| min_p_gc | 1.248e-06 |

**Variantes con menor valor p**

| SNP_ID | gene | locus_tag | consequence | impact | EFFECT_ALLELE | EFFECT_ALLELE_FREQ | BETA | SE | P | P_GC |
|---|---|---|---|---|---|---|---|---|---|---|
| XIII:915009:T:A | ADH6 | YMR318C | upstream_gene_variant | MODIFIER | A | 0.462 | -0.205 | 0.022 | 1.68e-19 | 1.25e-06 |
| XIV:179537:C:G | MPA43 | YNL249C | missense_variant | MODERATE | G | 0.074 | -0.213 | 0.024 | 1.06e-17 | 4.27e-06 |
| XIII:915455:T:G | ADH6 | YMR318C | upstream_gene_variant | MODIFIER | G | 0.479 | -0.184 | 0.023 | 1.13e-15 | 1.71e-05 |
| VI:76160:G:A | RIM15 | YFL033C | upstream_gene_variant | MODIFIER | A | 0.054 | -0.224 | 0.028 | 2.03e-15 | 2.03e-05 |
| X:146117:G:A | SMT1 | YJL147C | upstream_gene_variant | MODIFIER | A | 0.090 | 0.258 | 0.034 | 9.98e-14 | 6.50e-05 |
| XI:584994:G:A | VPS501 | YKR078W | missense_variant | MODERATE | A | 0.053 | -0.214 | 0.029 | 1.97e-13 | 7.97e-05 |
| XV:352665:A:G | AUS1 | YOR011W | missense_variant | MODERATE | A | 0.088 | 0.184 | 0.025 | 1.00e-12 | 1.30e-04 |
| XVI:818228:G:A | LOA1 | YPR139C | upstream_gene_variant | MODIFIER | G | 0.299 | 0.123 | 0.017 | 1.39e-12 | 1.43e-04 |
| XIV:300017:T:C | RHO5 | YNL180C | synonymous_variant | LOW | T | 0.064 | 0.193 | 0.027 | 1.56e-12 | 1.48e-04 |
| XV:710305:A:G | YOR192C-B | YOR192C-B | upstream_gene_variant | MODIFIER | G | 0.459 | -0.130 | 0.018 | 1.58e-12 | 1.49e-04 |

