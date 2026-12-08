#!/usr/bin/env python3
"""Módulo 1 — Identificación y correspondencia de muestras.

Cruza tres fuentes de identificadores del mismo estudio:
  * metadatos de ENA (run_accession, sample_alias, sample_title, fastq_ftp)
  * matriz fenotípica (phenotype_id)
  * lista de muestras de los genotipos publicados (published_vcf_id)

Produce:
  sample_id_mapping.auto.tsv  correspondencia para todas las cepas
  candidate_strains.tsv       cepas elegibles para la rama FASTQ
  samples.auto.tsv            manifiesto (una fila por corrida) de las N elegidas
  sample_selection_report.txt resumen legible
"""
import argparse
import re
import sys

import pandas as pd


def norm(x):
    return str(x).strip().upper()


def tokens(text):
    return [t for t in re.split(r"[^A-Za-z0-9]+", str(text)) if t]


def match_run_to_strain(row, id_lookup, common_tokens=frozenset(), run_map=None):
    """Devuelve el ID canónico de la corrida.

    1) tabla explícita run_accession -> nombre estandarizado (la opción fiable)
    2) nombre completo en sample_alias / sample_title
    3) token único en esos campos, ignorando tokens comunes a muchas corridas
    """
    if run_map:
        sid = run_map.get(row["run_accession"])
        if sid is None:
            return None, "not_in_run_map"
        return (id_lookup[norm(sid)], "run_map") if norm(sid) in id_lookup else (None, "run_map_id_unknown")
    fields = [row.get("sample_alias", ""), row.get("sample_title", "")]
    # 1) coincidencia exacta de campo completo
    for f in fields:
        if norm(f) in id_lookup:
            return id_lookup[norm(f)], "exact"
    # 2) coincidencia por token (p. ej. "SACE_AAA" -> "AAA")
    hits = set()
    for f in fields:
        for t in tokens(f):
            if norm(t) in id_lookup and norm(t) not in common_tokens:
                hits.add(id_lookup[norm(t)])
    if len(hits) == 1:
        return hits.pop(), "token"
    if len(hits) > 1:
        return None, "ambiguous:" + ",".join(sorted(hits))
    return None, "no_match"


def https(url):
    url = url.strip()
    if not url:
        return ""
    return url if re.match(r"^(https?|ftp)://", url) else "https://" + url


def split_fastq(ftp_field):
    files = [f for f in str(ftp_field).split(";") if f and f != "nan"]
    r1 = [f for f in files if re.search(r"_1\.f(ast)?q\.gz$", f)]
    r2 = [f for f in files if re.search(r"_2\.f(ast)?q\.gz$", f)]
    return (https(r1[0]) if r1 else "", https(r2[0]) if r2 else "")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ena", required=True)
    ap.add_argument("--phenotype-matrix", required=True)
    ap.add_argument("--phenotype-column", default=None)
    ap.add_argument("--published-ids", required=True)
    ap.add_argument("--run-map", default=None,
                    help="TSV con run_accession y nombre estandarizado de la cepa")
    ap.add_argument("--run-map-run-col", default="vcfname")
    ap.add_argument("--run-map-id-col", default="strainName")
    ap.add_argument("--strain-metadata", default=None)
    ap.add_argument("--strain-id-column", default="Standardized name")
    ap.add_argument("--ploidy-column", default="Ploidy")
    ap.add_argument("--n", type=int, default=10)
    ap.add_argument("--strategy", default="smallest", choices=["smallest", "first", "random"])
    ap.add_argument("--seed", type=int, default=42)
    ap.add_argument("--mapping-out", required=True)
    ap.add_argument("--candidates-out", required=True)
    ap.add_argument("--samples-out", required=True)
    ap.add_argument("--report-out", required=True)
    a = ap.parse_args()
    log = []

    # --- Fenotipos ---------------------------------------------------------
    pm = pd.read_csv(a.phenotype_matrix, sep="\t", dtype={"phenotype_id": str})
    col = a.phenotype_column if a.phenotype_column not in (None, "", "None") else None
    if col and col in pm.columns:
        has_pheno = dict(zip(pm["phenotype_id"], pm[col].notna()))
    else:
        has_pheno = dict(zip(pm["phenotype_id"], pm.iloc[:, 1:].notna().any(axis=1)))
        if col:
            log.append(f"AVISO: la columna '{col}' no existe; se usa 'algún fenotipo disponible'")
    pheno_ids = list(pm["phenotype_id"])

    # --- Genotipos publicados ---------------------------------------------
    pub_ids = [l.strip() for l in open(a.published_ids) if l.strip()]

    # --- Tabla de cepas: canonical_id = phenotype_id (nombre estandarizado) -
    pub_by_norm = {}
    for p in pub_ids:
        pub_by_norm.setdefault(norm(p), []).append(p)
    rows = []
    for pid in pheno_ids:
        pubs = pub_by_norm.get(norm(pid), [])
        rows.append({"canonical_id": pid, "phenotype_id": pid,
                     "published_vcf_id": pubs[0] if len(pubs) == 1 else ""})
    pheno_norm = {norm(p) for p in pheno_ids}
    for p in pub_ids:  # cepas genotipadas sin fenotipo
        if norm(p) not in pheno_norm:
            rows.append({"canonical_id": p, "phenotype_id": "", "published_vcf_id": p})
    strains = pd.DataFrame(rows)
    if strains["canonical_id"].map(norm).duplicated().any():
        d = strains.loc[strains["canonical_id"].map(norm).duplicated(), "canonical_id"].tolist()[:10]
        sys.exit(f"[prepare_samples] IDs canónicos duplicados (ignorando mayúsculas): {d}")
    id_lookup = {norm(c): c for c in strains["canonical_id"]}

    # --- ENA ---------------------------------------------------------------
    ena = pd.read_csv(a.ena, sep="\t", dtype=str).fillna("")
    run_map = None
    if a.run_map not in (None, "", "None"):
        rm = pd.read_csv(a.run_map, sep="\t", dtype=str).fillna("")
        run_map = dict(zip(rm[a.run_map_run_col].str.strip(), rm[a.run_map_id_col].str.strip()))
        log.append(f"Tabla de corridas: {len(run_map)} run_accession -> cepa")
    tok_count = {}
    for _, r in ena.iterrows():
        for t in {norm(t) for f in (r.get("sample_alias", ""), r.get("sample_title", "")) for t in tokens(f)}:
            tok_count[t] = tok_count.get(t, 0) + 1
    common = frozenset(t for t, n in tok_count.items() if n > 5)
    res = ena.apply(lambda r: match_run_to_strain(r, id_lookup, common, run_map), axis=1, result_type="expand")
    ena["canonical_id"], ena["match_type"] = res[0], res[1]
    n_amb = ena["match_type"].str.startswith("ambiguous").sum()
    log.append(f"Corridas ENA: {len(ena)}; asignadas: {ena['canonical_id'].notna().sum()}; "
               f"ambiguas: {n_amb}; sin coincidencia: {(ena['canonical_id'].isna()).sum() - n_amb}")
    ena_ok = ena[ena["canonical_id"].notna()].copy()
    runs_per = ena_ok.groupby("canonical_id").agg(
        run_accession=("run_accession", lambda s: ";".join(sorted(s))),
        n_runs=("run_accession", "size"),
        all_paired=("library_layout", lambda s: bool((s.str.upper() == "PAIRED").all())),
        base_count=("base_count", lambda s: pd.to_numeric(s, errors="coerce").sum()),
    ).reset_index()

    top = runs_per["n_runs"].max() if len(runs_per) else 0
    if top > 10:
        sys.exit(f"[prepare_samples] ERROR: una cepa recibió {top} corridas; el emparejamiento de IDs "
                 "es incorrecto. Usa una tabla run_accession -> cepa (config: run_mapping).")
    mapping = strains.merge(runs_per, on="canonical_id", how="left", validate="one_to_one")
    mapping["has_phenotype"] = mapping["phenotype_id"].map(has_pheno).fillna(False).astype(bool)

    # --- Ploidía (opcional) ----------------------------------------------------
    mapping["ploidy"] = ""
    if a.strain_metadata not in (None, "", "None"):
        sm = pd.read_csv(a.strain_metadata, sep="\t", dtype=str)
        pl = dict(zip(sm[a.strain_id_column].map(norm), sm[a.ploidy_column]))
        mapping["ploidy"] = mapping["canonical_id"].map(lambda c: pl.get(norm(c), "")).fillna("")
        log.append(f"Ploidía conocida para {(mapping['ploidy'] != '').sum()} cepas")

    out_cols = ["canonical_id", "phenotype_id", "run_accession", "published_vcf_id",
                "n_runs", "ploidy", "has_phenotype"]
    mapping["n_runs"] = mapping["n_runs"].fillna(0).astype(int)
    mapping["run_accession"] = mapping["run_accession"].fillna("")
    mapping[out_cols].to_csv(a.mapping_out, sep="\t", index=False)

    # --- Candidatas para la rama FASTQ --------------------------------------
    cand = mapping[(mapping["n_runs"] > 0) & (mapping["all_paired"] == True) & mapping["has_phenotype"]]
    if (mapping["ploidy"] != "").any():
        cand = cand[cand["ploidy"].astype(str).str.strip() == "2"]
    single = cand[cand["n_runs"] == 1]
    log.append(f"Cepas candidatas (paired-end, con fenotipo{', diploides' if (mapping['ploidy'] != '').any() else ''}): "
               f"{len(cand)} ({len(single)} con una sola corrida)")
    pool = single if len(single) >= a.n else cand
    if a.strategy == "smallest":
        pool = pool.sort_values("base_count")
    elif a.strategy == "random":
        pool = pool.sample(frac=1, random_state=a.seed)
    cand.sort_values("base_count").to_csv(a.candidates_out, sep="\t", index=False)
    chosen = pool.head(a.n)
    if len(chosen) < a.n:
        log.append(f"AVISO: solo hay {len(chosen)} cepas elegibles (se pidieron {a.n})")

    # --- Manifiesto: una fila por corrida -----------------------------------
    man = []
    for _, s in chosen.iterrows():
        for _, r in ena_ok[ena_ok["canonical_id"] == s["canonical_id"]].iterrows():
            u1, u2 = split_fastq(r.get("fastq_ftp", ""))
            run = r["run_accession"]
            man.append({"sample_id": s["canonical_id"], "run_accession": run,
                        "fastq_1": f"data/raw/{run}_1.fastq.gz", "fastq_2": f"data/raw/{run}_2.fastq.gz",
                        "fastq_1_url": u1, "fastq_2_url": u2})
    pd.DataFrame(man, columns=["sample_id", "run_accession", "fastq_1", "fastq_2",
                               "fastq_1_url", "fastq_2_url"]).to_csv(a.samples_out, sep="\t", index=False)

    log.append(f"Cepas con fenotipo: {mapping['has_phenotype'].sum()}; "
               f"con genotipo publicado: {(mapping['published_vcf_id'] != '').sum()}; "
               f"con ambos: {(mapping['has_phenotype'] & (mapping['published_vcf_id'] != '')).sum()}")
    log.append(f"Seleccionadas ({a.strategy}): {', '.join(chosen['canonical_id'])}")
    with open(a.report_out, "w") as fh:
        fh.write("\n".join(log) + "\n")
    sys.stderr.write("\n".join(log) + "\n")


if __name__ == "__main__":
    main()
