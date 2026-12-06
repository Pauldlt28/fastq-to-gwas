#!/usr/bin/env python3
"""Normaliza la matriz fenotípica del 1002 Yeast Genomes.

- Detecta la orientación (cepas en filas o en columnas).
- Escribe una matriz con una fila por cepa (columna `phenotype_id`).
- Lista las condiciones disponibles.
- Si se indica --column, extrae ese fenotipo a una tabla de dos columnas.
"""
import argparse
import sys

import pandas as pd


def read_matrix(path, id_column=None):
    df = pd.read_csv(path, sep="\t", dtype=str, comment=None)
    df.columns = [str(c).strip() for c in df.columns]
    id_col = id_column or df.columns[0]
    if id_col not in df.columns:
        sys.exit(f"[prepare_phenotypes] La columna de ID '{id_col}' no existe. Columnas: {list(df.columns)[:10]}...")
    df[id_col] = df[id_col].astype(str).str.strip()

    # Heurística de orientación: si casi todas las columnas (salvo la primera)
    # son numéricas por filas -> cepas en filas. Si la tabla tiene muchas más
    # columnas que filas, probablemente las cepas están en columnas.
    if df.shape[1] - 1 > 3 * df.shape[0]:
        df = df.set_index(id_col).T.reset_index().rename(columns={"index": id_col})
        sys.stderr.write("[prepare_phenotypes] Matriz transpuesta (cepas estaban en columnas)\n")

    df = df.rename(columns={id_col: "phenotype_id"})
    if df["phenotype_id"].duplicated().any():
        d = df.loc[df["phenotype_id"].duplicated(), "phenotype_id"].tolist()[:10]
        sys.exit(f"[prepare_phenotypes] IDs de fenotipo duplicados: {d}")
    for c in df.columns[1:]:
        df[c] = pd.to_numeric(df[c], errors="coerce")
    return df


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--input", required=True)
    ap.add_argument("--id-column", default=None)
    ap.add_argument("--matrix-out", required=True)
    ap.add_argument("--columns-out", required=True)
    ap.add_argument("--column", default=None)
    ap.add_argument("--phenotype-out", default=None)
    a = ap.parse_args()

    df = read_matrix(a.input, a.id_column if a.id_column not in (None, "None", "") else None)
    df.to_csv(a.matrix_out, sep="\t", index=False)

    conds = df.columns[1:]
    with open(a.columns_out, "w") as fh:
        fh.write("column\tn_non_missing\tmean\tsd\n")
        for c in conds:
            s = df[c].dropna()
            fh.write(f"{c}\t{len(s)}\t{s.mean():.4f}\t{s.std():.4f}\n")
    sys.stderr.write(f"[prepare_phenotypes] {len(df)} cepas, {len(conds)} condiciones\n")

    if a.phenotype_out:
        if a.column in (None, "None", ""):
            sys.exit(
                "\n[prepare_phenotypes] No se ha elegido fenotipo (phenotype.column: null).\n"
                f"  Revisa {a.columns_out} y escribe el nombre exacto en config/config.yaml\n"
            )
        if a.column not in df.columns:
            sys.exit(f"[prepare_phenotypes] La columna '{a.column}' no existe. Ver {a.columns_out}")
        out = df[["phenotype_id", a.column]].rename(columns={a.column: "phenotype"})
        out.to_csv(a.phenotype_out, sep="\t", index=False, na_rep="NA")
        sys.stderr.write(
            f"[prepare_phenotypes] Fenotipo '{a.column}': {out['phenotype'].notna().sum()} cepas con valor\n"
        )


if __name__ == "__main__":
    main()
