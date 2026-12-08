#!/usr/bin/env python3
"""Módulo 15 — visualización e interpretación de resultados.

Subcomandos:
  variants   variantes antes/después del filtrado + consecuencias funcionales
  dataset    PCA, Manhattan, QQ y genotipo vs fenotipo de una rama del GWAS
  top-vcf    VCF mínimo con las variantes principales (para SnpEff)
  top-table  une las variantes principales con su anotación funcional
  report     resumen en Markdown (results/report/summary.md)
"""
import argparse
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

CHROMS = ["I", "II", "III", "IV", "V", "VI", "VII", "VIII",
          "IX", "X", "XI", "XII", "XIII", "XIV", "XV", "XVI"]
# Paleta validada (categorical slot order) + tintas de texto
BLUE, BLUE_DARK, BLUE_LIGHT = "#257de0", "#0e3d7e", "#84b9f3"
ORANGE, AQUA, RED = "#f47230", "#00b894", "#dc3c3d"
INK, INK2, GRID = "#191919", "#666666", "#e6e6e6"

plt.rcParams.update({
    "figure.dpi": 150, "savefig.dpi": 150, "savefig.bbox": "tight",
    "font.size": 10, "axes.edgecolor": INK2, "axes.labelcolor": INK, "axes.titlecolor": INK,
    "xtick.color": INK2, "ytick.color": INK2, "axes.spines.top": False, "axes.spines.right": False,
    "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.6, "axes.axisbelow": True,
    "axes.titleweight": "bold", "axes.titlesize": 11, "axes.titlelocation": "left",
})


def chrom_order(c):
    return CHROMS.index(c) if c in CHROMS else 99


# ----------------------------------------------------------------------
def plot_variants(a):
    st = pd.read_csv(a.stats, sep="\t")
    fig, ax = plt.subplots(figsize=(7, 3.6))
    y = np.arange(len(st))[::-1]
    ax.barh(y, st["n_variants"], color=BLUE, height=0.6)
    for yi, n in zip(y, st["n_variants"]):
        ax.text(n, yi, f"  {n:,}", va="center", color=INK, fontsize=9)
    ax.set_yticks(y, st["step"].str.replace("_", " "))
    ax.set_xlabel("Número de variantes")
    ax.set_title("Variantes retenidas en cada paso del filtrado")
    ax.grid(axis="y", visible=False)
    ax.set_xlim(0, st["n_variants"].max() * 1.18)
    fig.savefig(a.filtering_out)
    plt.close(fig)

    cn = pd.read_csv(a.counts, sep="\t").sort_values("n", ascending=True)
    impact_color = {"HIGH": RED, "MODERATE": ORANGE, "LOW": AQUA, "MODIFIER": BLUE_LIGHT}
    fig, ax = plt.subplots(figsize=(7, max(2.8, 0.32 * len(cn) + 1)))
    y = np.arange(len(cn))
    ax.barh(y, cn["n"], color=[impact_color.get(i, INK2) for i in cn["impact"]], height=0.65)
    for yi, n in zip(y, cn["n"]):
        ax.text(n, yi, f"  {n:,}", va="center", fontsize=8, color=INK)
    ax.set_yticks(y, cn["consequence"].str.replace("_", " "))
    ax.set_xlabel("Número de variantes")
    ax.set_title("Consecuencias funcionales predichas (SnpEff)")
    ax.grid(axis="y", visible=False)
    ax.set_xlim(0, cn["n"].max() * 1.2)
    handles = [plt.Rectangle((0, 0), 1, 1, color=c) for c in impact_color.values()]
    ax.legend(handles, impact_color.keys(), title="Impacto", frameon=False, loc="lower right")
    fig.savefig(a.consequences_out)
    plt.close(fig)


# ----------------------------------------------------------------------
def plot_dataset(a):
    os.makedirs(a.outdir, exist_ok=True)
    g = pd.read_csv(a.gwas, sep="\t", dtype={"CHROM": str})
    sm = dict(pd.read_csv(a.summary, sep="\t").values)
    thr = float(sm["bonferroni_threshold"])
    lam = sm.get("lambda_gc", "NA")

    # --- PCA -----------------------------------------------------------
    ev = pd.read_csv(a.eigenvec, sep="\t")
    ev.columns = [c.lstrip("#") for c in ev.columns]
    val = np.loadtxt(a.eigenval, ndmin=1)
    pct = 100 * val / val.sum()  # % de la varianza entre los PCs calculados
    matched = pd.read_csv(a.matched, sep="\t", dtype=str)
    ev["in_gwas"] = ev["IID"].isin(matched["genotype_id"])
    fig, ax = plt.subplots(figsize=(5.6, 4.8))
    out = ev[~ev["in_gwas"]]
    ax.scatter(out["PC1"], out["PC2"], s=18, c=INK2, alpha=0.5, label="Excluida del GWAS",
               edgecolor="white", linewidth=0.5)
    inn = ev[ev["in_gwas"]]
    sc = ax.scatter(inn["PC1"], inn["PC2"], s=26 if len(inn) < 50 else 14, c=BLUE, alpha=0.85,
                    edgecolor="white", linewidth=0.6, label="En el GWAS")
    if len(ev) <= 25:
        for _, r in ev.iterrows():
            ax.annotate(r["IID"], (r["PC1"], r["PC2"]), xytext=(4, 3), textcoords="offset points",
                        fontsize=7, color=INK2)
    ax.set_xlabel(f"PC1 ({pct[0]:.1f}%)")
    ax.set_ylabel(f"PC2 ({pct[1]:.1f}%)" if len(pct) > 1 else "PC2")
    ax.set_title(f"PCA — {a.label}")
    if len(out):
        ax.legend(frameon=False, fontsize=8)
    fig.savefig(f"{a.outdir}/pca.png")
    plt.close(fig)

    # --- Manhattan ---------------------------------------------------------
    g = g[g["CHROM"].isin(CHROMS)].copy()
    g["ci"] = g["CHROM"].map(chrom_order)
    g = g.sort_values(["ci", "POS"])
    offsets, ticks, start = {}, [], 0
    for c in CHROMS:
        sub = g[g["CHROM"] == c]
        mx = sub["POS"].max() if len(sub) else 0
        offsets[c] = start
        ticks.append(start + mx / 2)
        start += mx + 2e5
    g["x"] = g["POS"] + g["CHROM"].map(offsets)
    fig, ax = plt.subplots(figsize=(11, 4))
    for i, c in enumerate(CHROMS):
        sub = g[g["CHROM"] == c]
        ax.scatter(sub["x"], sub["LOG10P"], s=6 if len(g) > 5000 else 12,
                   c=BLUE if i % 2 == 0 else BLUE_DARK, linewidths=0, rasterized=True)
    ax.axhline(-np.log10(thr), color=RED, lw=1.2, ls="--")
    ax.text(ax.get_xlim()[1], -np.log10(thr), f" Bonferroni\n p = {thr:.1e}", color=RED,
            va="center", fontsize=8)
    sig = g[g["BONFERRONI_SIGNIFICANT"]]
    if len(sig):
        ax.scatter(sig["x"], sig["LOG10P"], s=20, c=ORANGE, edgecolor="white", linewidth=0.6, zorder=3)
    top = g.nsmallest(1, "P")
    for _, r in top.iterrows():
        ax.annotate(r["SNP_ID"], (r["x"], r["LOG10P"]), xytext=(6, 6), textcoords="offset points",
                    fontsize=8, color=INK)
    ax.set_xticks(ticks, CHROMS)
    ax.grid(axis="x", visible=False)
    ax.set_xlabel("Cromosoma")
    ax.set_ylabel(r"$-\log_{10}(p)$")
    ax.set_ylim(0, max(g["LOG10P"].max(), -np.log10(thr)) * 1.1)
    ax.set_title(f"Manhattan plot — {a.label}  (M = {len(g):,} SNPs, N = {int(g['N'].max())})")
    fig.savefig(f"{a.outdir}/manhattan.png")
    plt.close(fig)

    # --- QQ ------------------------------------------------------------
    p = np.sort(g["P"].values)
    n = len(p)
    exp = -np.log10((np.arange(1, n + 1) - 0.5) / n)
    obs = -np.log10(p)
    fig, ax = plt.subplots(figsize=(4.8, 4.8))
    # banda de confianza del 95% bajo H0 (estadísticos de orden ~ Beta)
    try:
        from scipy.stats import beta
        k = np.arange(1, n + 1)
        ax.fill_between(exp, -np.log10(beta.ppf(0.025, k, n - k + 1)),
                        -np.log10(beta.ppf(0.975, k, n - k + 1)), color=GRID, lw=0, label="IC 95% bajo H0")
    except Exception:
        pass
    ax.scatter(exp, obs, s=8, c=BLUE, linewidths=0, rasterized=True)
    lim = max(exp.max(), obs.max()) * 1.05
    ax.plot([0, lim], [0, lim], color=INK2, lw=1)
    ax.set_xlim(0, lim)
    ax.set_ylim(0, lim)
    ax.set_xlabel(r"Esperado $-\log_{10}(p)$")
    ax.set_ylabel(r"Observado $-\log_{10}(p)$")
    ax.set_title(f"QQ plot — λGC = {lam}")
    fig.savefig(f"{a.outdir}/qq.png")
    plt.close(fig)

    # --- Genotipo vs fenotipo (SNP con menor p) ----------------------------
    raw = pd.read_csv(a.raw, sep=r"\s+")
    snp_col = raw.columns[-1]
    snp_id, counted = snp_col.rsplit("_", 1)
    d = raw[["IID", snp_col]].merge(matched[["genotype_id", "phenotype"]],
                                    left_on="IID", right_on="genotype_id")
    d["phenotype"] = d["phenotype"].astype(float)
    top_ann = pd.read_csv(a.top, sep="\t")
    row = top_ann.iloc[0]
    _, _, ref, alt = snp_id.split(":")
    if counted == ref:  # expresar siempre como dosis del alelo ALT
        d[snp_col] = 2 - d[snp_col]
    labels = {0: f"{ref}/{ref}", 1: f"{ref}/{alt}", 2: f"{alt}/{alt}"}
    fig, ax = plt.subplots(figsize=(5.2, 4.4))
    groups = [d.loc[d[snp_col] == k, "phenotype"].values for k in (0, 1, 2)]
    present = [k for k in (0, 1, 2) if len(groups[k])]
    ax.boxplot([groups[k] for k in present], positions=present, widths=0.5, showfliers=False,
               medianprops=dict(color=INK, lw=1.5), boxprops=dict(color=INK2),
               whiskerprops=dict(color=INK2), capprops=dict(color=INK2))
    rng = np.random.default_rng(1)
    for k in present:
        ax.scatter(k + rng.uniform(-0.12, 0.12, len(groups[k])), groups[k], s=16, c=BLUE,
                   alpha=0.7, edgecolor="white", linewidth=0.5, zorder=3)
    ax.set_xticks(present, [f"{labels[k]}\n(n={len(groups[k])})" for k in present])
    ax.grid(axis="x", visible=False)
    ax.set_xlabel(f"Genotipo — {snp_id}  (dosis del alelo ALT: 0, 1, 2)")
    ax.set_ylabel("Fenotipo (normalizado por YPD)")
    gene = row.get("gene", "")
    gene = gene if isinstance(gene, str) and gene else "intergénica"
    ax.set_title(f"{gene} · β = {row['BETA']:.3f} · p = {row['P']:.2e}")
    fig.savefig(f"{a.outdir}/genotype_phenotype.png")
    plt.close(fig)


# ----------------------------------------------------------------------
def top_vcf(a):
    top = pd.read_csv(a.top, sep="\t", dtype={"CHROM": str})
    fai = pd.read_csv(a.fai, sep="\t", header=None)
    top["ci"] = top["CHROM"].map(chrom_order)
    top = top.sort_values(["ci", "POS"])
    with open(a.out, "w") as fh:
        fh.write("##fileformat=VCFv4.2\n")
        for _, r in fai.iterrows():
            fh.write(f"##contig=<ID={r[0]},length={r[1]}>\n")
        fh.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
        for _, r in top.iterrows():
            fh.write(f"{r['CHROM']}\t{r['POS']}\t{r['SNP_ID']}\t{r['REF']}\t{r['ALT']}\t.\t.\t.\n")


def top_table(a):
    top = pd.read_csv(a.top, sep="\t")
    ann = pd.read_csv(a.ann, sep="\t")[["variant_id", "gene", "locus_tag", "consequence", "impact", "hgvs_p"]]
    t = top.merge(ann, left_on="SNP_ID", right_on="variant_id", how="left", validate="one_to_one")
    t = t.drop(columns=["variant_id"]).sort_values("P")
    t.to_csv(a.out, sep="\t", index=False)


# ----------------------------------------------------------------------
def md_table(df, floatfmt=None):
    df = df.copy()
    for c in df.columns:
        if floatfmt and c in floatfmt:
            df[c] = df[c].map(lambda v: floatfmt[c].format(v) if pd.notna(v) else "")
    head = "| " + " | ".join(map(str, df.columns)) + " |"
    sep = "|" + "|".join(["---"] * len(df.columns)) + "|"
    rows = ["| " + " | ".join("" if pd.isna(v) else str(v) for v in r) + " |" for r in df.values]
    return "\n".join([head, sep] + rows)


def report(a):
    ds_names = {"fastq": "Rama A — 10 cepas desde FASTQ (exploratoria)",
                "published": "Rama B — genotipos publicados (GWAS poblacional)"}
    L = ["# Resumen de resultados", "", f"**Fenotipo analizado:** `{a.phenotype}`", ""]
    fp = pd.read_csv("results/qc/fastp_summary.tsv", sep="\t")
    L += ["## Control de calidad (fastp)", "",
          md_table(fp[["run", "reads_before", "reads_after", "pct_reads_kept", "q30_before", "q30_after"]]), ""]
    bq = pd.read_csv("results/alignment/bam_qc_summary.tsv", sep="\t")
    L += ["## Alineamiento", "",
          md_table(bq[["sample", "mapping_rate", "properly_paired_rate", "mean_depth",
                       "chromosomes_covered", "sm_matches", "qc_pass"]]), ""]
    L += ["## Filtrado de variantes", "",
          md_table(pd.read_csv("results/variants/filtering_statistics.tsv", sep="\t")), ""]
    cn = pd.read_csv("results/annotation/consequence_counts.tsv", sep="\t")
    L += ["## Anotación funcional (top 10 consecuencias)", "", md_table(cn.head(10)), ""]
    for ds in a.datasets.split(","):
        L += [f"## {ds_names.get(ds, ds)}", ""]
        pq = pd.read_csv(f"results/population/{ds}/population_qc.tsv", sep="\t")
        mr = pd.read_csv(f"results/gwas/{ds}/sample_matching_report.tsv", sep="\t")
        sm = pd.read_csv(f"results/gwas/{ds}/gwas_summary.tsv", sep="\t", dtype=str)
        L += ["**Filtrado poblacional**", "", md_table(pq), "",
              "**Integración genotipo-fenotipo**", "", md_table(mr), "",
              "**GWAS**", "", md_table(sm), ""]
        top = pd.read_csv(f"results/gwas/{ds}/top_variants_annotated.tsv", sep="\t")
        cols = [c for c in ["SNP_ID", "gene", "locus_tag", "consequence", "impact", "EFFECT_ALLELE",
                            "EFFECT_ALLELE_FREQ", "BETA", "SE", "P", "P_GC"] if c in top.columns]
        L += ["**Variantes con menor valor p**", "",
              md_table(top[cols], {"BETA": "{:.3f}", "SE": "{:.3f}", "P": "{:.2e}", "P_GC": "{:.2e}",
                                   "EFFECT_ALLELE_FREQ": "{:.3f}"}), ""]
    os.makedirs(os.path.dirname(a.out), exist_ok=True)
    open(a.out, "w").write("\n".join(L) + "\n")


def main():
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="cmd", required=True)
    v = sub.add_parser("variants")
    v.add_argument("--stats"); v.add_argument("--counts")
    v.add_argument("--filtering-out"); v.add_argument("--consequences-out")
    d = sub.add_parser("dataset")
    for x in ("gwas", "summary", "eigenvec", "eigenval", "matched", "raw", "top", "label", "outdir"):
        d.add_argument(f"--{x}")
    t = sub.add_parser("top-vcf")
    t.add_argument("--top"); t.add_argument("--fai"); t.add_argument("--out")
    tt = sub.add_parser("top-table")
    tt.add_argument("--top"); tt.add_argument("--ann"); tt.add_argument("--out")
    r = sub.add_parser("report")
    r.add_argument("--datasets"); r.add_argument("--phenotype"); r.add_argument("--out")
    a = ap.parse_args()
    {"variants": plot_variants, "dataset": plot_dataset, "top-vcf": top_vcf,
     "top-table": top_table, "report": report}[a.cmd](a)


if __name__ == "__main__":
    main()
