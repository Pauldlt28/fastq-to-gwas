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

* cruza los identificadores (`sample_alias` / `sample_title` de ENA ↔ nombre estandarizado de la cepa ↔ ID del VCF publicado);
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

Este paso descarga los FASTQ, prepara la referencia S288C R64 (`GCF_000146045.2`) y renombra `NC_001133.9 → I`, …, descartando el mitocondrial. También verifica los 16 cromosomas, ejecuta fastp (Q20, ≥50 pb, adaptadores, pares sincronizados), BWA-MEM con read groups (`ID` = corrida, `SM` = cepa) y `fixmate → sort → markdup → index`, y genera las métricas de cada BAM.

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
5. **GWAS:** `plink2 --glm`, con el modelo $Y_i=\beta_0+\beta_1G_i+\sum_{k=1}^{K}\gamma_kPC_{ik}+\varepsilon_i$, K = 3 PCs (2 en la rama de 10 cepas) y corrección de Bonferroni $\alpha/M$.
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

> Las figuras de esta sección aparecen después de ejecutar el pipeline con los datos reales y `bash scripts/make_dags.sh`. Las tablas completas están en [`docs/summary.md`](docs/summary.md).

**Fenotipo analizado:** `<<nombre de la condición>>`

| Variantes antes y después del filtrado | Consecuencias funcionales |
|---|---|
| ![](docs/figures/variant_filtering.png) | ![](docs/figures/consequences.png) |

**Rama B: GWAS poblacional (genotipos publicados)**

| PCA | QQ plot |
|---|---|
| ![](docs/figures/published/pca.png) | ![](docs/figures/published/qq.png) |

![Manhattan](docs/figures/published/manhattan.png)

![Genotipo vs fenotipo](docs/figures/published/genotype_phenotype.png)

**Rama A: 10 cepas desde FASTQ (exploratoria)**

| Manhattan | Genotipo vs fenotipo |
|---|---|
| ![](docs/figures/fastq/manhattan.png) | ![](docs/figures/fastq/genotype_phenotype.png) |

## Interpretación

<!-- Completa con tus resultados reales (números en docs/summary.md). Guía: -->

* **Calidad de los datos:** porcentaje de lecturas conservadas por fastp, tasa de mapeo y profundidad media de los BAM, y cuántas variantes sobrevivieron a cada filtro.
* **Estructura poblacional:** ¿el PCA muestra agrupamientos? En levaduras suelen corresponder a orígenes ecológicos o domesticados. Se ajustaron K = 3 PCs, y λ<sub>GC</sub> ≈ 1 indica que la inflación está controlada.
* **Asociaciones:** M = `<<n>>` SNPs evaluados y umbral de Bonferroni = `<<p>>`. Indica si algún SNP lo supera. Si ninguno lo hace, describe las variantes principales como **priorizadas o exploratorias**, no como asociaciones confirmadas.
* **Genes candidatos:** elige hasta 3 genes de la tabla de variantes principales, consulta su función en [SGD](https://www.yeastgenome.org) y discute su posible relación con el fenotipo, por ejemplo respuesta a estrés, transporte o pared celular.
* **Rama A frente a rama B:** con 10 cepas la potencia es mínima y las PCs se estiman con una muestra pequeña. Comenta si la señal principal de la rama B se reproduce o no.

## Limitaciones

* El ajuste por PCs no controla por completo el parentesco entre cepas. Un modelo lineal mixto con matriz de parentesco quedó fuera del alcance de este proyecto de 3 días.
* Los SNPs con LD alto aparecen juntos y la señal no identifica por sí sola la variante causal.
* Rama A: con n = 10 el GWAS es didáctico. PLINK exige ≥ 50 muestras para estimar LD y frecuencias, por lo que en esa rama se fuerzan (`--bad-ld`, frecuencias de la propia muestra) y se avisa en el log.
* Algunas cepas del estudio son haploides o poliploides. Usar la tabla S1 para quedarse con las diploides evita genotipos mal especificados.

## Referencias

* Peter J., De Chiara M., Friedrich A. *et al.* (2018). Genome evolution across 1,011 *Saccharomyces cerevisiae* isolates. *Nature* 556, 339–344. doi:10.1038/s41586-018-0030-5
* Datos: ENA [ERP014555](https://www.ebi.ac.uk/ena/browser/view/ERP014555) · [1002genomes.u-strasbg.fr/files](http://1002genomes.u-strasbg.fr/files/) · NCBI [GCF_000146045.2](https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_000146045.2/)
* Herramientas: Snakemake (Mölder *et al.*, 2021), fastp (Chen *et al.*, 2018), BWA-MEM (Li, 2013), SAMtools/BCFtools (Danecek *et al.*, 2021), SnpEff (Cingolani *et al.*, 2012), PLINK 2 (Chang *et al.*, 2015).
