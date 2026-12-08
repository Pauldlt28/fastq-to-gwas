#!/usr/bin/env python3
"""Ordena los resultados de PLINK 2 --glm, aplica Bonferroni y calcula lambda_GC."""
import argparse

import numpy as np
import pandas as pd


def lambda_gc(p):
    # chi2(1) mediana esperada = 0.4549364
    from statistics import median
    try:
        from scipy.stats import chi2
        obs = chi2.isf(p, 1)
    except Exception:  # aproximación sin scipy
        z = np.sqrt(2) * _erfinv(1 - p)
        obs = z ** 2
    return float(median(obs) / 0.4549364)


def _erfinv(y):
    a = 0.147
    ln = np.log(1 - y ** 2)
    t = 2 / (np.pi * a) + ln / 2
    return np.sign(y) * np.sqrt(np.sqrt(t ** 2 - ln / a) - t)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--glm", required=True)
    ap.add_argument("--alpha", type=float, default=0.05)
    ap.add_argument("--top", type=int, default=10)
    ap.add_argument("--out", required=True)
    ap.add_argument("--top-out", required=True)
    ap.add_argument("--summary-out", required=True)
    a = ap.parse_args()

    g = pd.read_csv(a.glm, sep="\t", dtype={"#CHROM": str})
    g = g.rename(columns={"#CHROM": "CHROM", "ID": "SNP_ID", "A1": "EFFECT_ALLELE",
                          "OBS_CT": "N", "A1_FREQ": "EFFECT_ALLELE_FREQ"})
    # PLINK usa códigos numéricos 1..16 -> volver a la nomenclatura I..XVI
    roman = ["I", "II", "III", "IV", "V", "VI", "VII", "VIII",
             "IX", "X", "XI", "XII", "XIII", "XIV", "XV", "XVI"]
    g["CHROM"] = g["CHROM"].map(lambda c: roman[int(c) - 1] if str(c).isdigit() and 1 <= int(c) <= 16 else c)
    g["P"] = pd.to_numeric(g["P"], errors="coerce")
    n_all = len(g)
    g = g[g["P"].notna()].copy()
    m = len(g)
    thr = a.alpha / m if m else float("nan")
    g["LOG10P"] = -np.log10(g["P"].clip(lower=1e-300))
    g["BONFERRONI_SIGNIFICANT"] = g["P"] < thr
    # Control genómico: chi2 corregido = chi2 / lambda_GC (si lambda > 1)
    lam = lambda_gc(g["P"].values) if m else float("nan")
    try:
        from scipy.stats import chi2
        g["P_GC"] = chi2.sf(chi2.isf(g["P"].values, 1) / max(lam, 1.0), 1) if m else []
    except Exception:
        g["P_GC"] = np.nan
    g["BONFERRONI_SIGNIFICANT_GC"] = g["P_GC"] < thr
    cols = ["CHROM", "POS", "SNP_ID", "REF", "ALT", "EFFECT_ALLELE", "EFFECT_ALLELE_FREQ",
            "N", "BETA", "SE", "T_STAT", "P", "LOG10P", "BONFERRONI_SIGNIFICANT",
            "P_GC", "BONFERRONI_SIGNIFICANT_GC"]
    cols = [c for c in cols if c in g.columns]
    g[cols].to_csv(a.out, sep="\t", index=False)
    g.sort_values("P")[cols].head(a.top).to_csv(a.top_out, sep="\t", index=False)

    pd.DataFrame([
        {"metric": "variants_in_glm", "value": n_all},
        {"metric": "variants_tested_M", "value": m},
        {"metric": "n_samples", "value": int(g["N"].max()) if m else 0},
        {"metric": "bonferroni_threshold", "value": f"{thr:.3e}"},
        {"metric": "bonferroni_log10", "value": f"{-np.log10(thr):.3f}" if m else "NA"},
        {"metric": "n_significant", "value": int(g["BONFERRONI_SIGNIFICANT"].sum())},
        {"metric": "min_p", "value": f"{g['P'].min():.3e}" if m else "NA"},
        {"metric": "lambda_gc", "value": f"{lam:.3f}"},
        {"metric": "n_significant_after_gc", "value": int(g["BONFERRONI_SIGNIFICANT_GC"].sum())},
        {"metric": "min_p_gc", "value": f"{g['P_GC'].min():.3e}" if m else "NA"},
    ]).to_csv(a.summary_out, sep="\t", index=False)


if __name__ == "__main__":
    main()
