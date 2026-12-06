#!/usr/bin/env python3
"""Módulo 1 — valida config/samples.tsv contra config/sample_id_mapping.tsv
antes de procesar cualquier FASTQ.

Comprueba: IDs únicos, que cada corrida pertenezca a la cepa indicada en la
tabla de correspondencia, que cada cepa tenga fenotipo y que no haya dos
corridas de una misma cepa registradas como cepas distintas.
"""
import argparse
import sys

import pandas as pd


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--samples", required=True)
    ap.add_argument("--mapping", required=True)
    ap.add_argument("--phenotype-matrix", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()

    s = pd.read_csv(a.samples, sep="\t", dtype=str).fillna("")
    m = pd.read_csv(a.mapping, sep="\t", dtype=str).fillna("")
    pm = pd.read_csv(a.phenotype_matrix, sep="\t", dtype={"phenotype_id": str})
    errors = []
    for col in ("canonical_id", "phenotype_id", "published_vcf_id"):
        dup = m.loc[(m[col] != "") & m[col].duplicated(keep=False), col]
        if len(dup):
            errors.append(f"mapping: {col} duplicados {sorted(set(dup))[:5]}")

    run2strain = {}
    for _, r in m.iterrows():
        for run in filter(None, r.get("run_accession", "").split(";")):
            if run in run2strain:
                errors.append(f"la corrida {run} aparece en dos cepas")
            run2strain[run] = r["canonical_id"]
    ids = set(m["canonical_id"])
    pheno_ok = set(pm["phenotype_id"])

    rows = []
    for _, r in s.iterrows():
        sid, run = r["sample_id"], r["run_accession"]
        st = []
        if sid not in ids:
            st.append("sample_id_no_en_mapping")
        elif run2strain and run2strain.get(run, sid) != sid:
            st.append(f"run_pertenece_a_{run2strain[run]}")
        ph = m.loc[m["canonical_id"] == sid, "phenotype_id"]
        if sid in ids and (ph.iloc[0] == "" or ph.iloc[0] not in pheno_ok):
            st.append("sin_fenotipo")
        rows.append({"sample_id": sid, "run_accession": run,
                     "phenotype_id": ph.iloc[0] if len(ph) else "",
                     "status": ";".join(st) or "OK"})
    out = pd.DataFrame(rows)
    out.to_csv(a.out, sep="\t", index=False)
    bad = out[out["status"] != "OK"]
    if len(bad) or errors:
        sys.exit("[validate_manifest] ERROR:\n" + "\n".join(errors) + "\n" + bad.to_string(index=False))
    sys.stderr.write(f"[validate_manifest] {out['sample_id'].nunique()} cepas, {len(out)} corridas: OK\n")


if __name__ == "__main__":
    main()
