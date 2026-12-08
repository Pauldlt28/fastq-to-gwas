#!/usr/bin/env python3
"""Convierte el campo ANN de SnpEff en una tabla (una fila por variante).

Para cada variante se conserva la anotación de mayor impacto (SnpEff ordena
las anotaciones de más a menos grave, así que es la primera).
"""
import argparse
import gzip
import re
from collections import Counter

import pandas as pd


def gff_gene_lookup(gff):
    """ID de cualquier feature (exón, mRNA, CDS, gen) -> (nombre del gen, locus_tag).

    Con el GFF3 de NCBI, SnpEff puede reportar el ID del exón o del transcrito
    (p. ej. exon-NM_001182831.3-1) en lugar del gen; se resuelve subiendo por la
    cadena Parent hasta llegar a la feature de tipo gene.
    """
    feats = {}
    for line in open(gff):
        if line.startswith("#"):
            continue
        c = line.rstrip("\n").split("\t")
        if len(c) < 9:
            continue
        a = dict(kv.split("=", 1) for kv in c[8].split(";") if "=" in kv)
        if "ID" in a:
            feats[a["ID"]] = (c[2], a)
    out = {}
    for fid in feats:
        cur, seen = fid, set()
        while cur in feats and cur not in seen:
            seen.add(cur)
            ftype, a = feats[cur]
            if ftype in ("gene", "pseudogene") or "Parent" not in a:
                break
            cur = a["Parent"].split(",")[0]
        ftype, a = feats.get(cur, ("", {}))
        locus = a.get("locus_tag", "")
        name = a.get("Name", a.get("gene", locus)) or locus
        out[fid] = (name, locus)
        for k in ("Name", "locus_tag"):  # también resolver por nombre de gen
            if k in a:
                out.setdefault(a[k], (name, locus))
    return out


def resolve(lookup, *keys):
    for k in keys:
        if not k:
            continue
        if k in lookup:
            return lookup[k]
        base = re.sub(r"^(exon|rna|cds|gene|id)-", "", k)
        for cand in (base, "rna-" + base, "gene-" + base, "exon-" + base):
            if cand in lookup:
                return lookup[cand]
    return (keys[0] if keys else "", "")


def parse(vcf):
    rows = []
    with gzip.open(vcf, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            c = line.rstrip("\n").split("\t")
            chrom, pos, vid, ref, alt, info = c[0], c[1], c[2], c[3], c[4], c[7]
            ann = next((f[4:] for f in info.split(";") if f.startswith("ANN=")), "")
            first = ann.split(",")[0].split("|") if ann else [""] * 16
            first += [""] * (16 - len(first))
            rows.append({
                "variant_id": vid if vid != "." else f"{chrom}:{pos}:{ref}:{alt}",
                "chrom": chrom, "pos": int(pos), "ref": ref, "alt": alt,
                "gene": first[3], "gene_id": first[4],
                "consequence": first[1], "impact": first[2],
                "feature_type": first[5], "hgvs_c": first[9], "hgvs_p": first[10],
            })
    return pd.DataFrame(rows)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--vcf", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--counts", default=None)
    ap.add_argument("--gff", default=None, help="GFF3 para resolver nombres de gen")
    a = ap.parse_args()
    df = parse(a.vcf)
    df["locus_tag"] = ""
    if a.gff and len(df):
        lk = gff_gene_lookup(a.gff)
        res = [resolve(lk, g, gid) if (g or gid) else ("", "") for g, gid in zip(df["gene"], df["gene_id"])]
        df["gene"] = [r[0] for r in res]
        df["locus_tag"] = [r[1] for r in res]
    df.to_csv(a.out, sep="\t", index=False)
    if a.counts:
        cnt = Counter()
        for cons, imp in zip(df["consequence"], df["impact"]):
            # "missense_variant&splice_region_variant" -> término principal
            cnt[(cons.split("&")[0] if cons else "none", imp or "none")] += 1
        pd.DataFrame([{"consequence": k[0], "impact": k[1], "n": v} for k, v in cnt.most_common()]) \
            .to_csv(a.counts, sep="\t", index=False)


if __name__ == "__main__":
    main()
