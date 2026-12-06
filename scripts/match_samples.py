#!/usr/bin/env python3
"""Módulo 13 — Integración genotipo-fenotipo con validación automática.

La cohorte del GWAS es  S_GWAS = S_genotipos ∩ S_fenotipos ∩ S_covariables.
Todas las uniones se hacen por IDENTIFICADOR (pandas.merge con
validate="one_to_one"), nunca por la posición de las filas.

Si hay IDs duplicados, correspondencias ambiguas, inconsistencias o muy pocas
muestras, el script termina con código de error y Snakemake detiene el GWAS.
"""
import argparse
import sys

import pandas as pd


class ValidationError(Exception):
    pass


def require_unique(df, col, name):
    d = df.loc[df[col].duplicated(keep=False) & (df[col] != ""), col]
    if len(d):
        raise ValidationError(f"IDs duplicados en {name}.{col}: {sorted(set(d))[:10]}")


def read_psam(path):
    df = pd.read_csv(path, sep="\t", dtype=str)
    df.columns = [c.lstrip("#") for c in df.columns]
    return df


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--psam", required=True)
    ap.add_argument("--eigenvec", required=True)
    ap.add_argument("--phenotype", required=True)
    ap.add_argument("--mapping", required=True)
    ap.add_argument("--id-key", required=True, choices=["canonical_id", "published_vcf_id"],
                    help="columna de la tabla de correspondencia que coincide con los IDs del genotipo")
    ap.add_argument("--n-pcs", type=int, required=True)
    ap.add_argument("--outdir", required=True)
    a = ap.parse_args()
    o = a.outdir
    report = []

    def rep(check, value, status="OK"):
        report.append({"check": check, "value": value, "status": status})

    try:
        # Tabla 1 · IDs de los genotipos (FAM/PSAM definitivo tras el QC de PLINK)
        geno = read_psam(a.psam)
        has_fid = "FID" in geno.columns
        geno = geno.rename(columns={"IID": "genotype_id"})
        require_unique(geno, "genotype_id", "genotipos")
        rep("muestras_genotipadas", len(geno))

        # Tabla 2 · correspondencia de identificadores
        mp = pd.read_csv(a.mapping, sep="\t", dtype=str).fillna("")
        for c in ("canonical_id", "phenotype_id", a.id_key):
            if c not in mp.columns:
                raise ValidationError(f"falta la columna '{c}' en {a.mapping}")
        mp = mp[mp[a.id_key] != ""].copy()
        mp = pd.DataFrame({"genotype_id": mp[a.id_key], "canonical_id": mp["canonical_id"],
                           "phenotype_id": mp["phenotype_id"]})
        for c in ("genotype_id", "canonical_id", "phenotype_id"):
            require_unique(mp, c, "mapping")

        # Tabla 3 · fenotipos originales (orden arbitrario)
        ph = pd.read_csv(a.phenotype, sep="\t", dtype={"phenotype_id": str})
        require_unique(ph, "phenotype_id", "fenotipos")

        # Covariables · PCs
        pcs = pd.read_csv(a.eigenvec, sep="\t", dtype=str)
        pcs.columns = [c.lstrip("#") for c in pcs.columns]
        pcs = pcs.rename(columns={"IID": "genotype_id"})
        pc_cols = [f"PC{i}" for i in range(1, a.n_pcs + 1)]
        missing_pc = [c for c in pc_cols if c not in pcs.columns]
        if missing_pc:
            raise ValidationError(f"el PCA no contiene {missing_pc} (hay {len(pcs.columns) - 1} PCs)")
        pcs = pcs[["genotype_id"] + pc_cols]
        require_unique(pcs, "genotype_id", "covariables")

        # --- Uniones por identificador ------------------------------------
        m = geno[["genotype_id"] + (["FID"] if has_fid else [])].merge(
            mp, on="genotype_id", how="left", validate="one_to_one", indicator="_map")
        m = m.merge(ph, on="phenotype_id", how="left", validate="many_to_one", indicator="_ph")
        m = m.merge(pcs, on="genotype_id", how="left", validate="one_to_one", indicator="_pc")

        def reason(r):
            if r["_map"] == "left_only":
                return "sin_correspondencia_en_mapping"
            if r["phenotype_id"] == "" or r["_ph"] == "left_only":
                return "sin_fenotipo"
            if pd.isna(r["phenotype"]):
                return "fenotipo_NA"
            if r["_pc"] == "left_only" or r[pc_cols].isna().any():
                return "sin_covariables"
            return ""

        m["exclusion_reason"] = m.apply(reason, axis=1)
        matched = m[m["exclusion_reason"] == ""].copy()
        excluded = m[m["exclusion_reason"] != ""].copy()

        # Fenotipos sin genotipo (informativo)
        ph_valid = ph[ph["phenotype"].notna()]
        lost = ph_valid[~ph_valid["phenotype_id"].isin(m["phenotype_id"])]
        rep("fenotipos_validos_en_archivo", len(ph_valid))
        rep("fenotipos_sin_genotipo", len(lost), "INFO")
        for r, n in excluded["exclusion_reason"].value_counts().items():
            rep(f"excluidas_{r}", int(n), "INFO")
        rep("cohorte_final", len(matched))

        # --- Comprobaciones de consistencia --------------------------------
        if matched["genotype_id"].duplicated().any() or matched["phenotype_id"].duplicated().any():
            raise ValidationError("correspondencias ambiguas: un fenotipo asignado a más de una cepa")
        min_n = a.n_pcs + 3
        if len(matched) < min_n:
            raise ValidationError(f"solo {len(matched)} muestras emparejadas (mínimo {min_n} para {a.n_pcs} PCs)")
        if matched["phenotype"].astype(float).std() == 0:
            raise ValidationError("el fenotipo no tiene varianza en la cohorte")

        # --- Salidas -------------------------------------------------------
        cols = ["genotype_id", "canonical_id", "phenotype_id", "phenotype"] + pc_cols
        matched[cols].to_csv(f"{o}/matched_samples.tsv", sep="\t", index=False)
        excluded[["genotype_id", "canonical_id", "phenotype_id", "exclusion_reason"]] \
            .to_csv(f"{o}/excluded_samples.tsv", sep="\t", index=False)
        idc = (["FID"] if has_fid else []) + ["genotype_id"]
        hdr = (["#FID", "IID"] if has_fid else ["#IID"])
        pheno = matched[idc + ["phenotype"]].copy()
        pheno.columns = hdr + ["Phenotype"]
        pheno.to_csv(f"{o}/phenotypes.plink.tsv", sep="\t", index=False)
        cov = matched[idc + pc_cols].copy()
        cov.columns = hdr + pc_cols
        cov.to_csv(f"{o}/covariates.plink.tsv", sep="\t", index=False)
        matched[idc].to_csv(f"{o}/keep.plink.txt", sep="\t", index=False, header=False)
        rep("validacion", "superada")
        status = 0
    except ValidationError as e:
        rep("validacion", str(e), "FAIL")
        status = 1

    pd.DataFrame(report).to_csv(f"{o}/sample_matching_report.tsv", sep="\t", index=False)
    print(pd.DataFrame(report).to_string(index=False), file=sys.stderr)
    if status:
        sys.exit("\n[match_samples] VALIDACIÓN FALLIDA — el GWAS no se ejecutará.\n")


if __name__ == "__main__":
    main()
