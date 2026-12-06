#!/usr/bin/env python3
"""Resúmenes de calidad: fastp (módulo 4) y BAM (módulo 6)."""
import argparse
import json
import os
import re
import sys

import pandas as pd

CHROMS = ["I", "II", "III", "IV", "V", "VI", "VII", "VIII",
          "IX", "X", "XI", "XII", "XIII", "XIV", "XV", "XVI"]


def fastp_summary(files, out):
    rows = []
    for f in files:
        d = json.load(open(f))
        b, a = d["summary"]["before_filtering"], d["summary"]["after_filtering"]
        run = os.path.basename(f).replace(".fastp.json", "")
        rows.append({
            "run": run,
            "reads_before": b["total_reads"], "reads_after": a["total_reads"],
            "pct_reads_kept": round(100 * a["total_reads"] / max(b["total_reads"], 1), 2),
            "bases_before": b["total_bases"], "bases_after": a["total_bases"],
            "q30_before": round(b["q30_rate"], 4), "q30_after": round(a["q30_rate"], 4),
            "mean_len_before": b.get("read1_mean_length"), "mean_len_after": a.get("read1_mean_length"),
            "adapter_trimmed_reads": d.get("adapter_cutting", {}).get("adapter_trimmed_reads", 0),
            "duplication_rate": round(d.get("duplication", {}).get("rate", float("nan")), 4),
        })
    pd.DataFrame(rows).to_csv(out, sep="\t", index=False)


def parse_flagstat(path):
    txt = open(path).read()
    total = int(re.search(r"^(\d+) \+ \d+ in total", txt, re.M).group(1))
    m = re.search(r"^(\d+) \+ \d+ primary mapped", txt, re.M) or re.search(r"^(\d+) \+ \d+ mapped", txt, re.M)
    primary = re.search(r"^(\d+) \+ \d+ primary$", txt, re.M)
    denom = int(primary.group(1)) if primary else total
    paired = re.search(r"^(\d+) \+ \d+ paired in sequencing", txt, re.M)
    proper = re.search(r"^(\d+) \+ \d+ properly paired", txt, re.M)
    dups = re.search(r"^(\d+) \+ \d+ (primary )?duplicates", txt, re.M)
    return {
        "total_reads": denom,
        "mapping_rate": round(int(m.group(1)) / max(denom, 1), 4),
        "properly_paired_rate": round(int(proper.group(1)) / max(int(paired.group(1)), 1), 4) if paired else None,
        "duplicate_rate": round(int(dups.group(1)) / max(denom, 1), 4) if dups else None,
    }


def bam_summary(samples, d, min_map, min_depth, exclude, out, passing_out):
    rows = []
    for s in samples:
        fs = parse_flagstat(f"{d}/{s}.flagstat.txt")
        cov = pd.read_csv(f"{d}/{s}.coverage.tsv", sep="\t")
        cov = cov[cov["#rname"].isin(CHROMS)]
        length = cov["endpos"] - cov["startpos"] + 1
        mean_depth = float((cov["meandepth"] * length).sum() / length.sum())
        sms = set(re.findall(r"SM:([^\t\n]+)", open(f"{d}/{s}.read_groups.txt").read()))
        sm_ok = sms == {s}
        row = {"sample": s, **fs,
               "mean_depth": round(mean_depth, 2),
               "chromosomes_covered": int((cov["covbases"] > 0).sum()),
               "min_chrom_breadth_pct": round(float(cov["coverage"].min()), 2),
               "sm_in_bam": ",".join(sorted(sms)), "sm_matches": sm_ok}
        reasons = []
        if fs["mapping_rate"] < min_map:
            reasons.append("low_mapping_rate")
        if mean_depth < min_depth:
            reasons.append("low_depth")
        if row["chromosomes_covered"] < 16:
            reasons.append("missing_chromosomes")
        if not sm_ok:
            reasons.append("SM_mismatch")
        row["qc_pass"] = not reasons
        row["qc_fail_reasons"] = ";".join(reasons)
        rows.append(row)
    df = pd.DataFrame(rows)
    df.to_csv(out, sep="\t", index=False)
    if not df["sm_matches"].all():
        sys.exit("[bam_qc] ERROR: el campo SM de algún BAM no coincide con el ID canónico")
    keep = df[df["qc_pass"]] if exclude else df
    if keep.empty:
        sys.exit("[bam_qc] ERROR: ningún BAM pasó los criterios de calidad")
    with open(passing_out, "w") as fh:
        for s in keep["sample"]:
            fh.write(f"{d}/{s}.bam\n")
    sys.stderr.write(f"[bam_qc] {len(keep)}/{len(df)} BAM pasan al llamado conjunto\n")


def main():
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="cmd", required=True)
    f = sub.add_parser("fastp")
    f.add_argument("--out", required=True)
    f.add_argument("files", nargs="+")
    b = sub.add_parser("bam")
    b.add_argument("--samples", required=True)
    b.add_argument("--dir", required=True)
    b.add_argument("--min-mapping-rate", type=float, default=0.8)
    b.add_argument("--min-mean-depth", type=float, default=5)
    b.add_argument("--exclude-failed", action="store_true")
    b.add_argument("--out", required=True)
    b.add_argument("--passing-out", required=True)
    a = ap.parse_args()
    if a.cmd == "fastp":
        fastp_summary(a.files, a.out)
    else:
        bam_summary(a.samples.split(","), a.dir, a.min_mapping_rate, a.min_mean_depth,
                    a.exclude_failed, a.out, a.passing_out)


if __name__ == "__main__":
    main()
