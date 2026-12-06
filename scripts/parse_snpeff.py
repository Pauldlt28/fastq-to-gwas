#!/usr/bin/env python3
"""Convierte el campo ANN de SnpEff en una tabla (una fila por variante).

Para cada variante se conserva la anotación de mayor impacto (SnpEff ordena
las anotaciones de más a menos grave, así que es la primera).
"""
import argparse
import gzip
from collections import Counter

import pandas as pd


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
    a = ap.parse_args()
    df = parse(a.vcf)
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
