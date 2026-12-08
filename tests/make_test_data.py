#!/usr/bin/env python3
"""Genera un dataset SINTÉTICO, pequeño, con la misma forma que los datos reales
del 1002 Yeast Genomes, para probar el pipeline de punta a punta en minutos.

  * referencia con encabezados estilo NCBI (NC_00113x ... chromosome I) + GFF3
  * matriz fenotípica (cepas en filas, varias condiciones)
  * VCF "publicado" con cromosomas llamados chromosome1..16 (prueba el renombrado)
  * metadatos ENA y FASTQ paired-end simulados para algunas cepas

Se planta un SNP causal en un gen del cromosoma IV que afecta a la condición
`TEST_heat_stress`, además de estructura poblacional (3 subpoblaciones).

Uso:  python tests/make_test_data.py --outdir .   (escribe en ./data)
NO usar estos datos para conclusiones biológicas: son simulados.
"""
import argparse
import gzip
import itertools
import os
import random
import subprocess

import numpy as np

ROMAN = ["I", "II", "III", "IV", "V", "VI", "VII", "VIII",
         "IX", "X", "XI", "XII", "XIII", "XIV", "XV", "XVI"]
ACC = ["NC_001133.9", "NC_001134.8", "NC_001135.5", "NC_001136.10", "NC_001137.3",
       "NC_001138.5", "NC_001139.9", "NC_001140.6", "NC_001141.2", "NC_001142.9",
       "NC_001143.9", "NC_001144.5", "NC_001145.3", "NC_001146.8", "NC_001147.6", "NC_001148.4"]
COMP = str.maketrans("ACGT", "TGCA")


def rc(s):
    return s.translate(COMP)[::-1]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--outdir", default=".")
    ap.add_argument("--n-strains", type=int, default=240)
    ap.add_argument("--n-fastq", type=int, default=14, help="cepas con FASTQ simulados")
    ap.add_argument("--coverage", type=float, default=12)
    ap.add_argument("--seed", type=int, default=7)
    a = ap.parse_args()
    rng = np.random.default_rng(a.seed)
    random.seed(a.seed)
    d = lambda *p: os.path.join(a.outdir, "data", *p)  # noqa: E731
    for sub in ("raw", "reference", "phenotypes", "metadata", "published_variants"):
        os.makedirs(d(sub), exist_ok=True)

    # ---------------- referencia + GFF3 --------------------------------
    lengths = [int(x) for x in rng.integers(30_000, 60_000, 16)]
    seqs = ["".join(rng.choice(list("ACGT"), L, p=[0.31, 0.19, 0.19, 0.31])) for L in lengths]
    with gzip.open(d("reference", "GCF_000146045.2_R64_genomic.fna.gz"), "wt") as fh:
        for acc, r, s in zip(ACC, ROMAN, seqs):
            fh.write(f">{acc} Saccharomyces cerevisiae S288C chromosome {r}, complete sequence\n")
            fh.writelines(s[i:i + 80] + "\n" for i in range(0, len(s), 80))
        fh.write(">NC_001224.1 Saccharomyces cerevisiae S288C mitochondrion, complete genome\n")
        fh.write("".join(rng.choice(list("AT"), 5000)) + "\n")
    genes = []  # (chrom_idx, start, end, strand, name)
    with gzip.open(d("reference", "GCF_000146045.2_R64_genomic.gff.gz"), "wt") as fh:
        fh.write("##gff-version 3\n")
        for ci, (acc, L) in enumerate(zip(ACC, lengths)):
            fh.write(f"##sequence-region {acc} 1 {L}\n")
            pos, k = 500, 1
            while pos + 2500 < L:
                glen = int(rng.integers(300, 600)) * 3
                strand = "+" if rng.random() < 0.5 else "-"
                s, e = pos, pos + glen - 1
                name = f"Y{chr(65 + ci)}L{k:03d}{'W' if strand == '+' else 'C'}"
                genes.append((ci, s, e, strand, name))
                gid = f"gene-{name}"
                fh.write(f"{acc}\tRefSeq\tgene\t{s}\t{e}\t.\t{strand}\t.\tID={gid};Name={name};gene_biotype=protein_coding;locus_tag={name}\n")
                fh.write(f"{acc}\tRefSeq\tmRNA\t{s}\t{e}\t.\t{strand}\t.\tID=rna-{name};Parent={gid};gene={name}\n")
                fh.write(f"{acc}\tRefSeq\texon\t{s}\t{e}\t.\t{strand}\t.\tID=exon-{name};Parent=rna-{name}\n")
                fh.write(f"{acc}\tRefSeq\tCDS\t{s}\t{e}\t.\t{strand}\t0\tID=cds-{name};Parent=rna-{name};gene={name}\n")
                pos = e + int(rng.integers(400, 1500))
                k += 1
        fh.write(f"NC_001224.1\tRefSeq\tgene\t10\t300\t.\t+\t.\tID=gene-Q0010;Name=Q0010\n")

    # ---------------- población y genotipos ----------------------------
    names = ["".join(t) for t in itertools.product("ABCDEFGHIJ", repeat=3)][: a.n_strains]
    pop = rng.integers(0, 3, a.n_strains)
    snps = []  # (ci, pos, ref, alt)
    for ci, L in enumerate(lengths):
        for p in sorted(rng.choice(np.arange(200, L - 200), size=L // 350, replace=False)):
            ref = seqs[ci][p - 1]
            snps.append((ci, int(p), ref, rng.choice([b for b in "ACGT" if b != ref])))
    # SNP causal: dentro del primer gen del cromosoma IV
    g4 = [g for g in genes if g[0] == 3][2]
    cpos = g4[1] + 151
    snps = [s for s in snps if not (s[0] == 3 and abs(s[1] - cpos) < 5)]
    snps.append((3, cpos, seqs[3][cpos - 1], "T" if seqs[3][cpos - 1] != "T" else "C"))
    snps.sort()
    causal = snps.index((3, cpos, seqs[3][cpos - 1], "T" if seqs[3][cpos - 1] != "T" else "C"))
    M = len(snps)
    base_af = rng.beta(0.6, 1.2, M).clip(0.03, 0.97)
    pop_af = np.clip(base_af[None, :] + rng.normal(0, 0.12, (3, M)), 0.01, 0.99)
    pop_af[:, causal] = [0.25, 0.35, 0.3]
    G = np.zeros((a.n_strains, M, 2), dtype=int)
    for i in range(a.n_strains):
        f = pop_af[pop[i]]
        G[i, :, 0] = rng.random(M) < f
        # levaduras: alta homocigosidad (ciclo de autodiploidización)
        het = rng.random(M) < 0.15
        G[i, :, 1] = np.where(het, rng.random(M) < f, G[i, :, 0])
    dos = G.sum(axis=2)

    # ---------------- fenotipos -----------------------------------------
    pop_eff = np.array([0.0, 0.25, -0.2])[pop]
    pheno = 0.35 * dos[:, causal] + pop_eff + rng.normal(0, 0.18, a.n_strains)
    conds = {"YPD_14C": rng.normal(0.8, 0.1, a.n_strains),
             "TEST_heat_stress": 0.6 + pheno,
             "YPD_NaCl_1M": rng.normal(0.5, 0.15, a.n_strains),
             "YPD_H2O2_2mM": rng.normal(0.7, 0.12, a.n_strains)}
    with_pheno = rng.random(a.n_strains) > 0.08
    with gzip.open(d("phenotypes", "phenoMatrix_35ConditionsNormalizedByYPD.tab.gz"), "wt") as fh:
        fh.write("Standard_name\t" + "\t".join(conds) + "\n")
        order = rng.permutation(a.n_strains)  # orden distinto al del VCF a propósito
        for i in order:
            if not with_pheno[i]:
                continue
            vals = [("NA" if rng.random() < 0.03 else f"{conds[c][i]:.4f}") for c in conds]
            fh.write(names[i] + "\t" + "\t".join(vals) + "\n")

    # ---------------- VCF publicado ----------------------------------------
    pub_idx = [i for i in range(a.n_strains) if rng.random() > 0.05]
    vcf = d("published_variants", "1011Matrix.gvcf")
    with open(vcf, "w") as fh:
        fh.write("##fileformat=VCFv4.2\n")
        for ci, L in enumerate(lengths):
            fh.write(f"##contig=<ID=chromosome{ci + 1},length={L}>\n")
        fh.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n')
        fh.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(names[i] for i in pub_idx) + "\n")
        for j, (ci, p, ref, alt) in enumerate(snps):
            gts = []
            for i in pub_idx:
                gts.append("./." if rng.random() < 0.01 else f"{G[i, j, 0]}/{G[i, j, 1]}")
            fh.write(f"chromosome{ci + 1}\t{p}\t.\t{ref}\t{alt}\t.\t.\t.\tGT\t" + "\t".join(gts) + "\n")
            if j % 97 == 0 and p + 3 < lengths[ci]:  # un indel de vez en cuando (debe filtrarse)
                fh.write(f"chromosome{ci + 1}\t{p + 2}\t.\t{seqs[ci][p + 1]}\t{seqs[ci][p + 1]}A\t.\t.\t.\tGT\t"
                         + "\t".join("0/0" for _ in pub_idx) + "\n")
    subprocess.run(["bgzip", "-f", vcf], check=True)

    # ---------------- ENA + FASTQ ----------------------------------------
    fq_strains = [i for i in range(a.n_strains) if with_pheno[i]][: a.n_fastq + 4]
    rows, run, runmap = [], 1000001, []
    for k, i in enumerate(fq_strains):
        layout = "SINGLE" if k in (1, 5) else "PAIRED"
        nrun = 2 if k == 3 else 1
        for _ in range(nrun):
            r = f"ERR{run}"
            run += 1
            ftp = (f"ftp.sra.ebi.ac.uk/vol1/fastq/ERR{r[3:6]}/00{r[-1]}/{r}/{r}_1.fastq.gz;"
                   f"ftp.sra.ebi.ac.uk/vol1/fastq/ERR{r[3:6]}/00{r[-1]}/{r}/{r}_2.fastq.gz")
            bases = int(rng.integers(5e8, 3e9))
            # Formato real de ENA: el alias NO contiene el código de 3 letras
            # (sample_BCM_4932_OS_N) y el título usa el nombre original del aislado.
            rows.append([r, f"ERS{run}", f"SAMEA{run}", f"sample_BCM_4932_OS_{100 + k}",
                         f"1002 Saccharomyces cerevisiae genomes project, sample ISO-{k}", layout, "ILLUMINA",
                         str(bases), str(bases // 200), ftp, ""])
            runmap.append((r, names[i]))
            if layout == "PAIRED" and nrun == 1:
                simulate_reads(seqs, snps, G[i], d("raw", r), a.coverage, rng)
    hdr = ["run_accession", "sample_accession", "secondary_sample_accession", "sample_alias",
           "sample_title", "library_layout", "instrument_platform", "base_count", "read_count",
           "fastq_ftp", "fastq_bytes"]
    with open(d("metadata", "ena_runs.tsv"), "w") as fh:
        fh.write("\t".join(hdr) + "\n")
        for r in rows:
            fh.write("\t".join(r) + "\n")
    with open(d("metadata", "scerstrains.tsv"), "w") as fh:
        fh.write("vcfname\tstrainName\tpaper_year\tPRJcode\tclade/population/classification\n")
        for r, nm in runmap:
            fh.write(f"{r}\t{nm}\tPeterandDeChiara_2018\tPRJEB13017\ttest\n")
    ci, p, ref, alt = snps[causal]
    print(f"Dataset sintético en {d('')}: {a.n_strains} cepas, {M} SNPs, "
          f"SNP causal {ROMAN[ci]}:{p}:{ref}:{alt} en {g4[4]} (fenotipo TEST_heat_stress)")


def simulate_reads(seqs, snps, gen, prefix, cov, rng, rl=100, ins=350, err=0.002):
    """Reads paired-end de un diploide (dos haplotipos) con errores de secuenciación."""
    haps = [[list(s) for s in seqs] for _ in range(2)]
    for j, (ci, p, ref, alt) in enumerate(snps):
        for h in range(2):
            if gen[j, h]:
                haps[h][ci][p - 1] = alt
    haps = [["".join(c) for c in h] for h in haps]
    qual = "I" * rl
    with gzip.open(prefix + "_1.fastq.gz", "wt", compresslevel=1) as f1, \
            gzip.open(prefix + "_2.fastq.gz", "wt", compresslevel=1) as f2:
        n = 0
        for ci, s in enumerate(seqs):
            L = len(s)
            for _ in range(int(cov * L / (2 * rl))):
                h = haps[rng.integers(2)][ci]
                isz = int(rng.normal(ins, 30))
                st = int(rng.integers(0, L - isz))
                frag = h[st:st + isz]
                r1, r2 = list(frag[:rl]), list(rc(frag)[:rl])
                for r in (r1, r2):
                    for e in np.nonzero(rng.random(rl) < err)[0]:
                        r[e] = "ACGT"[(("ACGT".index(r[e]) if r[e] in "ACGT" else 0) + 1) % 4]
                q = qual if rng.random() > 0.1 else "I" * 70 + "#" * 30  # colas de baja calidad
                n += 1
                f1.write(f"@r{n}/1\n{''.join(r1)}\n+\n{q}\n")
                f2.write(f"@r{n}/2\n{''.join(r2)}\n+\n{qual}\n")


if __name__ == "__main__":
    main()
