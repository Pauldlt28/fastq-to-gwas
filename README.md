# From FASTQ to GWAS: un pipeline bioinformático ligero y automatizado

Pipeline **Snakemake** modular y reproducible que va de lecturas crudas (FASTQ) a un estudio de asociación de genoma completo (GWAS) en *Saccharomyces cerevisiae*, con datos reales del proyecto **1002 Yeast Genomes** (Peter *et al.*, 2018, *Nature* 556:339–344).

Abarca: adquisición de datos → control de calidad → alineamiento → llamado conjunto de variantes → filtrado → anotación funcional → integración genotipo-fenotipo → PCA → GWAS → visualización. Se procesan los **16 cromosomas nucleares** (I–XVI).

## Diseño: dos ramas con datos del mismo estudio

| Rama | Genotipos | Muestras | Propósito |
|---|---|---|---|
| **A · FASTQ** | VCF generado por este pipeline desde FASTQ | 10 cepas (2 para la prueba inicial, hasta 20) | Demostrar el pipeline completo. GWAS **exploratorio** (potencia muy baja) |
| **B · Publicada** | Genotipos publicados por los autores (`1011Matrix.gvcf.gz`) | Todas las cepas elegibles con fenotipo | **GWAS poblacional principal** |

Las dos ramas se procesan **de forma independiente** (nunca se concatenan los VCF) y convergen en los mismos módulos de QC poblacional, PCA, integración, GWAS y reporte (`{ds} = fastq | published`).

## Módulos (15)

| Día | N.º | Módulo | Reglas Snakemake | Archivo |
|---|---|---|---|---|
| 1 | 1 | prepare_samples | `fetch_ena_metadata`, `prepare_phenotype_matrix`, `published_sample_ids`, `prepare_samples`, `validate_manifest` | `modules/preprocessing/prepare_samples.smk` |
| 1 | 2 | download_fastq | `download_fastq`, `download_reference`, `download_phenotypes`, `download_published_genotypes` | `modules/preprocessing/download.smk` |
| 1 | 3 | prepare_reference | `prepare_reference`, `index_reference` | `modules/preprocessing/reference.smk` |
| 1 | 4 | read_qc | `fastp`, `fastp_summary` | `modules/preprocessing/read_qc.smk` |
| 1 | 5 | alignment | `bwa_mem` | `modules/alignment/alignment.smk` |
| 1 | 6 | bam_processing | `bam_processing`, `bam_stats`, `bam_qc_summary` | `modules/alignment/bam_processing.smk` |
| 2 | 7 | joint_variant_calling | `joint_variant_calling` (+ `call_variants_chrom` opcional), `check_vcf_samples` | `modules/variants/joint_calling.smk` |
| 2 | 8 | filter_variants | `filter_variants` | `modules/variants/filter_variants.smk` |
| 2 | 9 | annotate_variants | `snpeff_build`, `annotate_variants`, `annotation_table` | `modules/variants/annotate_variants.smk` |
| 3 | 10 | prepare_published_genotypes | `select_phenotype`, `published_cohort`, `prepare_published_genotypes` | `modules/gwas/published_genotypes.smk` |
| 3 | 11 | population_qc | `population_qc` | `modules/gwas/population_qc.smk` |
| 3 | 12 | pca | `pca` | `modules/gwas/pca.smk` |
| 3 | 13 | match_samples | `match_samples` | `modules/gwas/match_samples.smk` |
| 3 | 14 | gwas | `gwas` | `modules/gwas/gwas.smk` |
| 3 | 15 | report_results | `annotate_top_hits`, `top_snp_genotypes`, `plot_dataset`, `plot_variants`, `report_results` | `modules/gwas/report.smk` |

## Estructura del repositorio

```
fastq-to-gwas/
├── Snakefile                  # punto de entrada; objetivos day1, day2, day3/all
├── config/
│   ├── config.yaml            # rutas, URLs, umbrales y fenotipo
│   ├── samples.tsv            # manifiesto (una fila por corrida) — se genera en el módulo 1
│   └── sample_id_mapping.tsv  # correspondencia de IDs — se genera en el módulo 1
├── modules/                   # reglas, una carpeta por etapa
│   ├── common.smk
│   ├── preprocessing/  alignment/  variants/  gwas/
├── scripts/                   # Python: muestras, integración, GWAS y figuras
├── environments/              # entornos Conda (uno por herramienta + uno global)
├── tests/                     # generador de datos sintéticos + prueba de punta a punta
├── data/                      # datos crudos (no se versionan)
├── results/                   # resultados (no se versionan)
└── docs/                      # DAGs, figuras y resumen para este README
```

## Instalación

Requisitos: Linux o Windows con WSL2, 4–8 núcleos, 8–16 GB de RAM y entre 30 y 60 GB libres. El espacio real depende del tamaño de los FASTQ y del archivo de genotipos publicados.

```bash
git clone https://github.com/Pauldlt28/fastq-to-gwas.git
cd fastq-to-gwas
mamba env create -f environments/fastq-to-gwas.yaml   # o: conda env create -f ...
conda activate fastq-to-gwas
```

Alternativa: instalar solo Snakemake y dejar que cree un entorno por regla con `--use-conda`.

## Prueba rápida con datos sintéticos (≈1–2 min)

Antes de descargar gigas de datos, comprueba que todo funciona:

```bash
bash tests/run_test.sh
```

Genera en `.test/` un genoma de juguete de 16 cromosomas con encabezados estilo NCBI, un GFF3, una matriz fenotípica, un VCF "publicado" con cromosomas llamados `chromosome1..16`, metadatos de ENA y FASTQ paired-end simulados. Después ejecuta el pipeline completo. El dataset incluye un SNP causal plantado (`IV:5969:C:T`, *missense* en `YDL003W`) que debe aparecer como primer resultado del GWAS. Las figuras de esta prueba están en [`docs/example_synthetic/`](docs/example_synthetic/). **Son datos simulados** y no deben usarse en el reporte.

## Ejecución con los datos reales

### Día 1: datos, QC y alineamiento

**1. Elegir el fenotipo.** Descarga la matriz fenotípica y lista las condiciones disponibles:

```bash
snakemake --cores 1 inspect_phenotypes
```

Copia el nombre exacto de una condición cuantitativa en `config/config.yaml` (`phenotype.column`).

**2. Correspondencia de muestras (obligatoria antes de descargar FASTQ).**

```bash
snakemake --cores 4 prepare_samples
cat results/metadata/sample_selection_report.txt
```

Este paso descarga los metadatos del proyecto ENA `ERP014555`, la matriz fenotípica y la lista de cepas de los genotipos publicados. Después:

* cruza los identificadores: corrida de ENA (`ERR…`) ↔ nombre estandarizado de la cepa (código de 3 letras) ↔ ID del VCF publicado. En ENA los alias (`sample_BCM_4932_OS_245`) y títulos usan el nombre original del aislado, no el código de 3 letras, así que el cruce usa una tabla pública corrida → cepa de las 918 cepas secuenciadas ([nicolo-tellini/S.cerevisiaeData](https://github.com/nicolo-tellini/S.cerevisiaeData), `run_mapping` en el config);
* escribe `results/metadata/sample_id_mapping.auto.tsv` (todas las cepas) y `candidate_strains.tsv`;
* propone `samples.auto.tsv` con las N cepas paired-end, con fenotipo y con una sola corrida (`selection.strategy: smallest` elige las de menor tamaño para que las descargas sean rápidas).

**Revisa las tablas** y cópialas a `config/`:

```bash
cp results/metadata/sample_id_mapping.auto.tsv config/sample_id_mapping.tsv
cp results/metadata/samples.auto.tsv           config/samples.tsv
```

> Para conservar solo cepas **diploides**, guarda la tabla suplementaria S1 del artículo como TSV y configúrala en `strain_metadata` (columnas de ID y de ploidía). Para la prueba inicial usa `selection.n_samples: 2` y después súbelo a 10.

**3. Ejecutar el día 1**

```bash
snakemake --cores 8 day1
```

Este paso descarga los FASTQ (por defecto solo los primeros 2 M de pares por cepa, ≈30×, con `downsample.max_read_pairs`; las cepas se secuenciaron a ~200×), prepara la referencia S288C R64 (`GCF_000146045.2`) y renombra `NC_001133.9 → I`, …, descartando el mitocondrial. También verifica los 16 cromosomas, ejecuta fastp (Q20, ≥50 pb, adaptadores, pares sincronizados), BWA-MEM con read groups (`ID` = corrida, `SM` = cepa) y `fixmate → sort → markdup → index`, y genera las métricas de cada BAM.

Salidas clave: `results/qc/fastp/*.html`, `results/qc/fastp_summary.tsv`, `results/alignment/bam_qc_summary.tsv`.

### Día 2: variantes

```bash
snakemake --cores 8 day2
```

* **Llamado conjunto** con `bcftools mpileup | bcftools call -m` (diploide, `FORMAT/AD,DP` y `GQ`) de todas las cepas que pasaron el QC de BAM. `calling.scatter_by_chrom: true` activa el modo opcional de un proceso por cromosoma más `concat`.
* `check_vcf_samples` comprueba que `bcftools query -l` coincida con `samples.tsv`.
* **Filtrado:** normalización con verificación de REF → `QUAL ≥ 30` → genotipos con `DP < 5` o `GQ < 20` convertidos en `./.` (nunca en `0/0`) → SNPs bialélicos → missingness ≤ 10 %. Cada variante recibe el ID `CHROM:POS:REF:ALT`.
* **Anotación:** SnpEff con una base de datos construida a partir del mismo FASTA y GFF3, lo que garantiza la misma nomenclatura y las mismas coordenadas.

Salidas: `variants.raw.vcf.gz`, `variants.filtered.vcf.gz`, `filtering_statistics.tsv`, `variants.annotated.vcf.gz`, `variant_annotations.tsv`, `annotation_summary.html`.

### Día 3: integración y GWAS

```bash
snakemake --cores 8 all
bash scripts/make_dags.sh        # DAGs + copia de figuras a docs/
```

1. **Genotipos publicados:** se conservan las cepas elegibles (con fenotipo y, si se conoce, diploides), solo SNPs bialélicos y los cromosomas renombrados a I–XVI. La REF se verifica contra la referencia. También acepta el formato PLINK (`published_genotypes.format: plink`).
2. **QC poblacional (PLINK 2):** MAF ≥ 0,05, MAC ≥ 5 (≥ 1 en la rama de 10 cepas), missingness por muestra y por variante ≤ 10 %. Dentro de PLINK los cromosomas se codifican 1–16 (`--chr-set 16 no-xy no-mt`) para que el cromosoma romano `X` no se interprete como el cromosoma X humano.
3. **PCA** tras LD pruning (`--indep-pairwise 50 5 0.5`).
4. **Integración genotipo-fenotipo** (`scripts/match_samples.py`): uniones **por identificador** con `pandas.merge(validate="one_to_one")`. La cohorte es S<sub>GWAS</sub> = S<sub>genotipos</sub> ∩ S<sub>fenotipos</sub> ∩ S<sub>covariables</sub>. **Si hay IDs duplicados, correspondencias ambiguas o muy pocas muestras, el script termina con error y el GWAS no se ejecuta.**
5. **GWAS:** `plink2 --glm`, con el modelo $Y_i=\beta_0+\beta_1G_i+\sum_{k=1}^{K}\gamma_kPC_{ik}+\varepsilon_i$, K = 10 PCs en la rama poblacional (3 PCs como análisis de sensibilidad) y 2 en la rama FASTQ, con corrección de Bonferroni $\alpha/M$ y control genómico (χ² / λ<sub>GC</sub>).
6. **Reporte:** las 10 variantes con menor p se anotan con SnpEff, se generan las figuras y se escribe `results/report/summary.md`.

Opciones útiles: `snakemake -n all` (simulación), `--rerun-incomplete`, `--use-conda`.

## Arquitectura: DAGs acumulados

| Día 1: datos y alineamiento | Día 2: variantes y anotación |
|---|---|
| ![DAG día 1](docs/dag_day1.png) | ![DAG día 2](docs/dag_day2.png) |

**Día 3: pipeline completo con las dos ramas**

![DAG día 3](docs/dag_day3.png)

Versiones vectoriales: [`docs/dag_day1.svg`](docs/dag_day1.svg), [`dag_day2.svg`](docs/dag_day2.svg), [`dag_day3.svg`](docs/dag_day3.svg). El grafo completo de jobs (una caja por cepa, corrida y rama) está en [`dag_full_jobs.svg`](docs/dag_full_jobs.svg).

## Resultados

Tablas completas en [`docs/summary.md`](docs/summary.md). Fenotipo analizado: **`YPDCUSO410MM`**, crecimiento en sulfato de cobre 10 mM normalizado por YPD (la condición con mayor variación entre cepas, sd = 0,455).

### Calidad de lecturas y alineamiento (rama A)

Se procesaron **10 cepas desde FASTQ** (2 M de pares por cepa, ≈30× de cobertura):

* **fastp** conservó entre 95 % y 99 % de las lecturas (Q30 ≥ 0,87).
* **BWA-MEM:** tasa de mapeo de 84–92 %, profundidad media de 27–44× y los 16 cromosomas cubiertos en todas las cepas.
* **CAS** quedó excluida automáticamente del llamado de variantes por baja tasa de mapeo (70,2 %, umbral 80 %). Su profundidad era buena (31×), así que el problema no es de cantidad de datos: casi un tercio de sus lecturas no se parece a S288C. Es compatible con una cepa muy divergente o con introgresiones de otra especie, aunque también podría haber contaminación.
* El VCF multimuestra contiene exactamente las **9 cepas** esperadas (`vcf_sample_check.tsv`).

### Variantes

| Paso | Variantes |
|---|---|
| Crudas | 243 454 |
| QUAL ≥ 30 | 237 662 |
| SNPs bialélicos (DP < 5 / GQ < 20 → `./.`) | 223 381 |
| Missingness ≤ 10 % y ALT observado | **193 765** |

| Variantes antes y después del filtrado | Consecuencias funcionales |
|---|---|
| ![](docs/figures/variant_filtering.png) | ![](docs/figures/consequences.png) |

En la anotación hay 54 837 variantes *missense* y 68 232 sinónimas (razón ≈ 0,8), además de ~650 de impacto HIGH (479 *stop gained*). No aparecen variantes intergénicas ni intrónicas: el genoma de levadura es muy compacto y casi no tiene intrones, así que SnpEff clasifica las variantes entre genes como *upstream/downstream*.

### Rama B: GWAS poblacional (genotipos publicados)

* Las **971 cepas** con fenotipo emparejaron 1:1 con los genotipos publicados.
* El QC poblacional redujo 1 544 489 SNPs bialélicos a **102 516**. Casi toda la reducción viene del filtro MAF ≥ 0,05: la mayor parte de la variación en levadura es rara.

| PCA | QQ plot |
|---|---|
| ![](docs/figures/published/pca.png) | ![](docs/figures/published/qq.png) |

![Manhattan](docs/figures/published/manhattan.png)

**Sensibilidad al número de PCs**

| Covariables | λ<sub>GC</sub> | SNPs < Bonferroni (4,9 × 10⁻⁷) | Tras control genómico |
|---|---|---|---|
| 3 PCs | 4,33 | 1098 | — |
| 10 PCs | 3,47 | 692 | **0** |

**Variantes priorizadas (10 PCs)**

| Variante | Gen (SGD) | Consecuencia | β | p | p (GC) |
|---|---|---|---|---|---|
| XIII:915009:T:A | *ADH6* (YMR318C) | upstream | −0,205 | 1,7 × 10⁻¹⁹ | 1,2 × 10⁻⁶ |
| XIV:179537:C:G | *MPA43* (YNL249C) | missense | −0,213 | 1,1 × 10⁻¹⁷ | 4,3 × 10⁻⁶ |
| XIII:915455:T:G | *ADH6* (YMR318C) | upstream | −0,184 | 1,1 × 10⁻¹⁵ | 1,7 × 10⁻⁵ |
| VI:76160:G:A | *RIM15* (YFL033C) | upstream | −0,224 | 2,0 × 10⁻¹⁵ | 2,0 × 10⁻⁵ |
| XV:352665:A:G | *AUS1* (YOR011W) | missense | 0,184 | 1,0 × 10⁻¹² | 1,3 × 10⁻⁴ |

![Genotipo vs fenotipo](docs/figures/published/genotype_phenotype.png)

### Rama A: 9 cepas desde FASTQ (exploratoria)

Con 9 cepas se evaluaron 182 621 SNPs. Ninguno se acerca al umbral (p mínimo = 3,2 × 10⁻⁴). Muchas variantes comparten exactamente el mismo valor p porque, con tan pocas cepas, segregan con el mismo patrón de genotipos.

| Manhattan | Genotipo vs fenotipo |
|---|---|
| ![](docs/figures/fastq/manhattan.png) | ![](docs/figures/fastq/genotype_phenotype.png) |

## Interpretación

* **La integración genotipo-fenotipo funcionó con identificadores reales.** Los alias de ENA (`sample_BCM_4932_OS_…`) no contienen el código de la cepa, así que unirlos por coincidencias de texto asignó todas las corridas a una sola cepa. El pipeline lo detecta y se detiene. El cruce correcto usa una tabla corrida → cepa y valida la correspondencia antes de alinear y antes del GWAS.
* **La estructura poblacional domina la señal.** Con 3 PCs, λ<sub>GC</sub> = 4,33. Subir a 10 PCs lo baja a 3,47, pero la inflación sigue siendo muy alta. *S. cerevisiae* forma linajes casi clonales ligados a su origen ecológico o de domesticación, y unas cuantas PCs no capturan ese parentesco. Por eso los 692 SNPs "significativos" no deben leerse como asociaciones confirmadas: tras el control genómico **ninguno supera Bonferroni**. Se reportan como **variantes priorizadas**.
* **La señal más fuerte**, incluso después de la corrección (p<sub>GC</sub> = 1,2 × 10⁻⁶, cerca del umbral), está en la región subtelomérica del cromosoma XIII, río arriba de ***ADH6***, una alcohol deshidrogenasa dependiente de NADPH que reduce aldehídos. El cobre genera estrés oxidativo y aldehídos tóxicos por peroxidación lipídica, así que es un candidato plausible, aunque no demostrado.
* Otros candidatos: ***RIM15***, una quinasa que integra señales de nutrientes (TORC1/PKA) y controla la respuesta a estrés y la entrada en quiescencia, y ***AUS1***, un transportador ABC de esteroles con una variante *missense*. Hay que confirmar su función en [SGD](https://www.yeastgenome.org) antes de discutirlos a fondo.
* **CUP1 no aparece, y eso era esperable.** La resistencia al cobre en levadura depende sobre todo del **número de copias** de la metalotioneína *CUP1* (cromosoma VIII). Una variación en número de copias no se representa en un GWAS de SNPs, y la región repetida de *CUP1* tiende a perderse en los filtros de calidad. Un análisis de CNV sería el siguiente paso natural.
* **Rama A frente a rama B:** las 9 cepas no reproducen la señal poblacional. Es lo esperado con n = 9: la rama A demuestra el pipeline completo de FASTQ a GWAS, pero no tiene potencia estadística.

## Limitaciones

* El ajuste por PCs no controla el parentesco (λ<sub>GC</sub> = 3,47 con 10 PCs). Un modelo lineal mixto con matriz de parentesco (GEMMA, GCTA, `plink2 --glm` con covariables de kinship) quedó fuera del alcance del proyecto de 3 días y es la mejora prioritaria.
* Solo se analizan SNPs. CNVs, presencia/ausencia de genes e introgresiones, todos relevantes en el estudio 1011, no se evalúan.
* Para que el proyecto cupiera en 3 días se usaron 2 M de pares por cepa (≈30×) en lugar de la cobertura completa (~200×).
* No se filtró por ploidía: la tabla S1 no estaba disponible en un formato tabular. Algunas cepas haploides o poliploides pueden tener genotipos mal especificados.
* Los SNPs en LD alto aparecen juntos, así que la variante con menor p no es necesariamente la causal.
* Rama A: PLINK exige ≥ 50 muestras para estimar LD y frecuencias, por lo que se fuerzan (`--bad-ld`) y el log lo advierte.
* La descarga de ENA fue inestable (conexiones cortadas). El pipeline reanuda las descargas por rangos de bytes y sincroniza R1/R2.

## Referencias

* Peter J., De Chiara M., Friedrich A. *et al.* (2018). Genome evolution across 1,011 *Saccharomyces cerevisiae* isolates. *Nature* 556, 339–344. doi:10.1038/s41586-018-0030-5
* Datos: ENA [ERP014555](https://www.ebi.ac.uk/ena/browser/view/ERP014555) · [1002genomes.u-strasbg.fr/files](http://1002genomes.u-strasbg.fr/files/) · NCBI [GCF_000146045.2](https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_000146045.2/)
* Herramientas: Snakemake (Mölder *et al.*, 2021), fastp (Chen *et al.*, 2018), BWA-MEM (Li, 2013), SAMtools/BCFtools (Danecek *et al.*, 2021), SnpEff (Cingolani *et al.*, 2012), PLINK 2 (Chang *et al.*, 2015).
