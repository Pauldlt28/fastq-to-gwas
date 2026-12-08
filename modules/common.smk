# ---------------------------------------------------------------------
#  Funciones y variables compartidas por todos los módulos
# ---------------------------------------------------------------------
import os
import sys
import pandas as pd

# Cromosomas nucleares de S. cerevisiae (nomenclatura SGD / SnpEff)
CHROMS = ["I", "II", "III", "IV", "V", "VI", "VII", "VIII",
          "IX", "X", "XI", "XII", "XIII", "XIV", "XV", "XVI"]

THREADS = int(config.get("threads", 4))
DATASETS = list(config["gwas"]["datasets"])
REF = "results/reference/reference.fasta"

UNIT_COLUMNS = ["sample_id", "run_accession", "fastq_1", "fastq_2", "fastq_1_url", "fastq_2_url"]


def load_units(path):
    """Lee config/samples.tsv (una fila por corrida) y valida su estructura."""
    if not os.path.exists(path):
        return pd.DataFrame(columns=UNIT_COLUMNS).set_index("run_accession", drop=False)
    df = pd.read_csv(path, sep="\t", dtype=str, comment="#").fillna("")
    missing = [c for c in ["sample_id", "run_accession", "fastq_1", "fastq_2"] if c not in df.columns]
    if missing:
        raise ValueError(f"{path}: faltan columnas obligatorias {missing}")
    if df["run_accession"].duplicated().any():
        dups = df.loc[df["run_accession"].duplicated(), "run_accession"].tolist()
        raise ValueError(f"{path}: run_accession duplicados {dups}")
    for c in ["fastq_1_url", "fastq_2_url"]:
        if c not in df.columns:
            df[c] = ""
    return df.set_index("run_accession", drop=False)


UNITS = load_units(config["samples"])
RUNS = list(UNITS.index)
SAMPLES = sorted(UNITS["sample_id"].unique())

if not SAMPLES:
    sys.stderr.write(
        "\n[fastq-to-gwas] AVISO: no existe config/samples.tsv (o está vacío).\n"
        "  Ejecuta primero:  snakemake --cores 1 prepare_samples\n"
        "  y copia results/metadata/samples.auto.tsv -> config/samples.tsv\n\n"
    )
    if "fastq" in DATASETS:
        DATASETS.remove("fastq")


def runs_of(sample):
    return UNITS.loc[UNITS["sample_id"] == sample, "run_accession"].tolist()


def fastq_of(run, read):
    return UNITS.loc[run, f"fastq_{read}"]


def n_pcs(dataset):
    return int(config["pca"]["n_pcs"][dataset])


wildcard_constraints:
    run="[A-Za-z0-9_.-]+",
    sample="[A-Za-z0-9_.-]+",
    ds="fastq|published",


def published_genotype_input():
    pg = config["published_genotypes"]
    if pg["format"] == "plink":
        return [pg["file"] + ext for ext in (".bed", ".bim", ".fam")]
    return pg["file"]
