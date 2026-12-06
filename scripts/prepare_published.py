#!/usr/bin/env python3
"""Módulo 10 — prepara la lista de cepas y el renombrado de cromosomas para
los genotipos publicados del 1002 Yeast Genomes.

Cepas elegibles = presentes en el archivo publicado ∩ con fenotipo válido
(∩ diploides, si la tabla de correspondencia incluye ploidía).
"""
import argparse
import sys

import pandas as pd

ROMAN = ["I", "II", "III", "IV", "V", "VI", "VII", "VIII",
         "IX", "X", "XI", "XII", "XIII", "XIV", "XV", "XVI"]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--mapping", required=True)
    ap.add_argument("--phenotype", required=True)
    ap.add_argument("--published-ids", required=True)
    ap.add_argument("--chrom-map", required=True, help="chrom_map.tsv de la referencia")
    ap.add_argument("--keep-out", required=True)
    ap.add_argument("--rename-out", required=True)
    ap.add_argument("--report-out", required=True)
    a = ap.parse_args()

    m = pd.read_csv(a.mapping, sep="\t", dtype=str).fillna("")
    for c in ("canonical_id", "phenotype_id", "published_vcf_id"):
        if c not in m.columns:
            sys.exit(f"[prepare_published] Falta la columna {c} en {a.mapping}")
    ph = pd.read_csv(a.phenotype, sep="\t", dtype={"phenotype_id": str})
    valid = set(ph.loc[ph["phenotype"].notna(), "phenotype_id"])
    pub = set(l.strip() for l in open(a.published_ids) if l.strip())

    m = m[(m["published_vcf_id"] != "") & m["published_vcf_id"].isin(pub)]
    n_geno = len(m)
    m = m[m["phenotype_id"].isin(valid)]
    n_pheno = len(m)
    note = ""
    if "ploidy" in m.columns and (m["ploidy"] != "").any():
        m = m[m["ploidy"].astype(str).str.strip() == "2"]
        note = " y diploides"
    if m["published_vcf_id"].duplicated().any():
        sys.exit("[prepare_published] published_vcf_id duplicados en la tabla de correspondencia")
    m["published_vcf_id"].to_csv(a.keep_out, index=False, header=False)

    # Renombrado de cromosomas hacia la nomenclatura SGD (I..XVI)
    with open(a.rename_out, "w") as fh:
        for i, r in enumerate(ROMAN, start=1):
            for alias in (f"chromosome{i}", f"chr{i}", str(i), f"chr{r}", f"chromosome{r}",
                          f"Chr{i}", f"Chr{r}", f"chr{i:02d}"):
                fh.write(f"{alias}\t{r}\n")
        for line in open(a.chrom_map):
            acc, roman = line.split()
            fh.write(f"{acc}\t{roman}\n")

    msg = (f"Cepas en genotipos publicados: {len(pub)}\n"
           f"  con ID en la tabla de correspondencia: {n_geno}\n"
           f"  con fenotipo válido: {n_pheno}\n"
           f"  elegibles (fenotipo{note}): {len(m)}\n")
    open(a.report_out, "w").write(msg)
    sys.stderr.write(msg)
    if len(m) < 20:
        sys.exit("[prepare_published] Menos de 20 cepas elegibles: revisa la correspondencia de IDs")


if __name__ == "__main__":
    main()
