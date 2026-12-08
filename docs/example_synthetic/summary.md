# Resumen de resultados

**Fenotipo analizado:** `TEST_heat_stress`

## Control de calidad (fastp)

| run | reads_before | reads_after | pct_reads_kept | q30_before | q30_after |
|---|---|---|---|---|---|
| ERR1000003 | 91126 | 91126 | 100.0 | 0.9847 | 1 |
| ERR1000010 | 91126 | 91126 | 100.0 | 0.9848 | 1 |
| ERR1000001 | 91126 | 91126 | 100.0 | 0.9854 | 1 |
| ERR1000015 | 91126 | 91126 | 100.0 | 0.9847 | 1 |
| ERR1000019 | 91126 | 91126 | 100.0 | 0.9851 | 1 |
| ERR1000014 | 91126 | 91126 | 100.0 | 0.9847 | 1 |
| ERR1000013 | 91126 | 91126 | 100.0 | 0.9848 | 1 |
| ERR1000016 | 91126 | 91126 | 100.0 | 0.9851 | 1 |
| ERR1000006 | 91126 | 91126 | 100.0 | 0.9851 | 1 |
| ERR1000017 | 91126 | 91126 | 100.0 | 0.9847 | 1 |

## Alineamiento

| sample | mapping_rate | properly_paired_rate | mean_depth | chromosomes_covered | sm_matches | qc_pass |
|---|---|---|---|---|---|---|
| AAA | 1.0 | 1.0 | 11.81 | 16 | True | True |
| AAC | 1.0 | 1.0 | 11.81 | 16 | True | True |
| AAF | 1.0 | 1.0 | 11.81 | 16 | True | True |
| AAJ | 1.0 | 1.0 | 11.81 | 16 | True | True |
| ABC | 1.0 | 1.0 | 11.81 | 16 | True | True |
| ABD | 1.0 | 1.0 | 11.81 | 16 | True | True |
| ABE | 1.0 | 1.0 | 11.8 | 16 | True | True |
| ABF | 1.0 | 1.0 | 11.81 | 16 | True | True |
| ABG | 1.0 | 1.0 | 11.81 | 16 | True | True |
| ABI | 1.0 | 1.0 | 11.81 | 16 | True | True |

## Filtrado de variantes

| step | description | n_variants |
|---|---|---|
| raw | Variantes crudas | 2120 |
| normalized | Normalizadas (left-align, REF verificado) | 2120 |
| quality | QUAL >= 30 | 1819 |
| biallelic_snps | SNPs bialélicos (tras enmascarar DP<5 / GQ<20) | 1818 |
| final | Missingness <= 0.1 y ALT observado | 1517 |

## Anotación funcional (top 10 consecuencias)

| consequence | impact | n |
|---|---|---|
| upstream_gene_variant | MODIFIER | 608 |
| missense_variant | MODERATE | 605 |
| synonymous_variant | LOW | 161 |
| downstream_gene_variant | MODIFIER | 56 |
| stop_gained | HIGH | 43 |
| stop_lost | HIGH | 38 |
| stop_retained_variant | LOW | 5 |
| splice_region_variant | LOW | 1 |

## Rama A — 10 cepas desde FASTQ (exploratoria)

**Filtrado poblacional**

| stage | n_samples | n_variants |
|---|---|---|
| input | 10 | 1517 |
| after_qc | 10 | 1350 |

**Integración genotipo-fenotipo**

| check | value | status |
|---|---|---|
| muestras_genotipadas | 10 | OK |
| fenotipos_validos_en_archivo | 215 | OK |
| fenotipos_sin_genotipo | 205 | INFO |
| cohorte_final | 10 | OK |
| validacion | superada | OK |

**GWAS**

| metric | value |
|---|---|
| variants_in_glm | 1350 |
| variants_tested_M | 1350 |
| n_samples | 10 |
| bonferroni_threshold | 3.704e-05 |
| bonferroni_log10 | 4.431 |
| n_significant | 0 |
| min_p | 1.259e-04 |
| lambda_gc | 0.907 |

**Variantes con menor valor p**

| SNP_ID | gene | consequence | impact | EFFECT_ALLELE | EFFECT_ALLELE_FREQ | BETA | SE | P |
|---|---|---|---|---|---|---|---|---|
| IV:5969:C:T | YDL003W | missense_variant | MODERATE | T | 0.300 | 0.577 | 0.066 | 1.26e-04 |
| XVI:27749:A:G | YPL011C | upstream_gene_variant | MODIFIER | G | 0.333 | 0.575 | 0.072 | 4.91e-04 |
| I:4587:G:A | YAL001W | downstream_gene_variant | MODIFIER | G | 0.222 | -0.728 | 0.126 | 2.17e-03 |
| XIV:16784:T:A | YNL008C | missense_variant | MODERATE | A | 0.167 | 0.723 | 0.143 | 3.97e-03 |
| I:31068:A:T | YAL012C | upstream_gene_variant | MODIFIER | A | 0.350 | -0.686 | 0.156 | 4.56e-03 |
| XIII:39960:C:G | YML016W | missense_variant | MODERATE | C | 0.200 | -0.675 | 0.155 | 4.72e-03 |
| XIV:17815:G:C | YNL008C | missense_variant | MODERATE | G | 0.200 | -0.675 | 0.155 | 4.72e-03 |
| XV:42779:G:C | YOL019W | missense_variant | MODERATE | C | 0.200 | -0.675 | 0.155 | 4.72e-03 |
| XV:11188:G:A | YOL004C | upstream_gene_variant | MODIFIER | A | 0.200 | -0.675 | 0.155 | 4.72e-03 |
| XIV:25925:G:T | YNL010W | downstream_gene_variant | MODIFIER | T | 0.100 | -1.350 | 0.309 | 4.72e-03 |

## Rama B — genotipos publicados (GWAS poblacional)

**Filtrado poblacional**

| stage | n_samples | n_variants |
|---|---|---|
| input | 201 | 2165 |
| after_qc | 201 | 1893 |

**Integración genotipo-fenotipo**

| check | value | status |
|---|---|---|
| muestras_genotipadas | 201 | OK |
| fenotipos_validos_en_archivo | 215 | OK |
| fenotipos_sin_genotipo | 14 | INFO |
| cohorte_final | 201 | OK |
| validacion | superada | OK |

**GWAS**

| metric | value |
|---|---|
| variants_in_glm | 1893 |
| variants_tested_M | 1893 |
| n_samples | 201 |
| bonferroni_threshold | 2.641e-05 |
| bonferroni_log10 | 4.578 |
| n_significant | 1 |
| min_p | 3.056e-64 |
| lambda_gc | 0.996 |

**Variantes con menor valor p**

| SNP_ID | gene | consequence | impact | EFFECT_ALLELE | EFFECT_ALLELE_FREQ | BETA | SE | P |
|---|---|---|---|---|---|---|---|---|
| IV:5969:C:T | YDL003W | missense_variant | MODERATE | T | 0.307 | 0.356 | 0.014 | 3.06e-64 |
| XIV:27067:C:G | YNL012C | missense_variant | MODERATE | G | 0.422 | -0.098 | 0.026 | 2.41e-04 |
| XII:29573:T:G | YLL014C | missense_variant | MODERATE | G | 0.138 | 0.147 | 0.040 | 2.96e-04 |
| V:4092:G:T | YEL002W | stop_lost | HIGH | T | 0.266 | 0.104 | 0.029 | 4.08e-04 |
| VI:6468:T:A | YFL001C | upstream_gene_variant | MODIFIER | A | 0.278 | 0.102 | 0.030 | 8.29e-04 |
| VII:53325:T:C | YGL021C | upstream_gene_variant | MODIFIER | C | 0.276 | -0.092 | 0.029 | 1.61e-03 |
| IX:4548:T:A | YIL002C | missense_variant | MODERATE | T | 0.490 | 0.087 | 0.027 | 1.88e-03 |
| VIII:6075:T:G | YHL004W | missense_variant | MODERATE | G | 0.357 | -0.086 | 0.028 | 1.98e-03 |
| VI:27204:G:T | YFL010C | upstream_gene_variant | MODIFIER | G | 0.325 | -0.088 | 0.028 | 2.24e-03 |
| V:33553:T:A | YEL015C | upstream_gene_variant | MODIFIER | T | 0.245 | -0.097 | 0.031 | 2.39e-03 |

