#!/usr/bin/env python3
"""Módulo 3 — Prepara el genoma de referencia S288C (R64, GCF_000146045.2).

* Renombra las secuencias de NCBI (NC_001133.9 ...) a la nomenclatura SGD
  (I ... XVI) a partir de la descripción "chromosome I", "chromosome II", ...
* Conserva solo los 16 cromosomas nucleares (descarta el mitocondrial).
* Aplica el mismo renombrado a la columna 1 del GFF3 para que FASTA y GFF3
  usen coordenadas y nombres compatibles.
* Escribe una tabla de verificación con la longitud de cada cromosoma.
"""
import argparse
import gzip
import re
import sys

CHROMS = ["I", "II", "III", "IV", "V", "VI", "VII", "VIII",
          "IX", "X", "XI", "XII", "XIII", "XIV", "XV", "XVI"]


def opener(path):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--fasta", required=True)
    ap.add_argument("--gff", required=True)
    ap.add_argument("--fasta-out", required=True)
    ap.add_argument("--gff-out", required=True)
    ap.add_argument("--map-out", required=True)
    ap.add_argument("--check-out", required=True)
    a = ap.parse_args()

    rename, lengths, keep, name = {}, {}, False, None
    with opener(a.fasta) as fin, open(a.fasta_out, "w") as fout:
        for line in fin:
            if line.startswith(">"):
                acc = line[1:].split()[0]
                m = re.search(r"chromosome\s+([IVXLC]+)\b", line)
                if acc in CHROMS:                       # ya en nomenclatura SGD
                    name = acc
                elif m and "mitochondri" not in line.lower():
                    name = m.group(1)
                else:
                    name = None
                keep = name in CHROMS
                if keep:
                    rename[acc] = name
                    lengths[name] = 0
                    fout.write(f">{name}\n")
                else:
                    sys.stderr.write(f"[prepare_reference] Descartada: {line.strip()}\n")
            elif keep:
                seq = line.strip()
                lengths[name] += len(seq)
                fout.write(seq + "\n")

    missing = [c for c in CHROMS if c not in lengths]
    if missing:
        sys.exit(f"[prepare_reference] Faltan cromosomas nucleares: {missing}")

    n_feat = 0
    with opener(a.gff) as fin, open(a.gff_out, "w") as fout:
        for line in fin:
            if line.startswith("##sequence-region"):
                parts = line.split()
                if parts[1] in rename:
                    parts[1] = rename[parts[1]]
                    fout.write(" ".join(parts) + "\n")
                continue
            if line.startswith("#"):
                if line.startswith("##FASTA"):
                    break
                fout.write(line)
                continue
            cols = line.rstrip("\n").split("\t")
            if len(cols) < 9 or cols[0] not in rename:
                continue
            cols[0] = rename[cols[0]]
            if int(cols[4]) > lengths[cols[0]]:
                sys.exit(f"[prepare_reference] Coordenada GFF fuera del cromosoma: {line}")
            fout.write("\t".join(cols) + "\n")
            n_feat += 1

    with open(a.map_out, "w") as fh:
        for acc, nm in rename.items():
            fh.write(f"{acc}\t{nm}\n")
    with open(a.check_out, "w") as fh:
        fh.write("chrom\tlength_bp\tsource_accession\n")
        inv = {v: k for k, v in rename.items()}
        for c in CHROMS:
            fh.write(f"{c}\t{lengths[c]}\t{inv[c]}\n")
    sys.stderr.write(f"[prepare_reference] 16 cromosomas, {sum(lengths.values()):,} bp, {n_feat} features GFF\n")


if __name__ == "__main__":
    main()
