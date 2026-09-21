#!/usr/bin/env python3
"""Compare mapping rate and PCR-duplicate rate across samples, parsed
from samtools flagstat + samtools markdup -s output
(compare_bam_qc_array.sbatch's output in --qc-dir).

Use this to rule out an alignment or PCR-duplication artifact as the
explanation for an outlier aneuploidy result: a sample whose mapping
rate or duplicate rate stands out (>2 SD) from the rest of the batch is
a candidate for a technical explanation; a sample that looks like
everyone else on both metrics is not, and whatever the pipeline found
for it is more likely a real biological signal.

Usage:
    summarize_bam_qc.py --qc-dir /path/to/rundir/qc --out qc_summary.tsv
"""
import argparse
import glob
import os
import re

import pandas as pd


def parse_flagstat(path):
    text = open(path).read()
    m_total = re.search(r"^(\d+)\s*\+\s*\d+ in total", text, re.M)
    m_mapped = re.search(r"^(\d+)\s*\+\s*\d+ (?:primary )?mapped \(([\d.]+)%", text, re.M)
    m_dup = re.search(r"^(\d+)\s*\+\s*\d+ (?:primary )?duplicates", text, re.M)
    total = int(m_total.group(1)) if m_total else None
    mapped_pct = float(m_mapped.group(2)) if m_mapped else None
    dup_flagstat = int(m_dup.group(1)) if m_dup else None
    return total, mapped_pct, dup_flagstat


def parse_markdup(path):
    text = open(path).read()

    def grab(key):
        m = re.search(rf"{key}[:\s]+(\d+)", text, re.I)
        return int(m.group(1)) if m else None

    examined = grab("EXAMINED")
    dup_total = grab("DUPLICATE TOTAL")
    dup_rate = (100 * dup_total / examined) if examined and dup_total is not None and examined > 0 else None
    return examined, dup_total, dup_rate


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                  formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--qc-dir", required=True,
                     help="directory with <sample>.flagstat.txt/.markdup.txt "
                          "from compare_bam_qc_array.sbatch")
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    flagstat_files = sorted(glob.glob(os.path.join(args.qc_dir, "*.flagstat.txt")))
    if not flagstat_files:
        raise SystemExit(f"ERROR: no *.flagstat.txt files found in {args.qc_dir}")

    rows = []
    for fpath in flagstat_files:
        sample = os.path.basename(fpath)[: -len(".flagstat.txt")]
        mpath = os.path.join(args.qc_dir, f"{sample}.markdup.txt")
        total, mapped_pct, dup_flagstat = parse_flagstat(fpath)
        if os.path.exists(mpath):
            examined, dup_total, dup_rate = parse_markdup(mpath)
        else:
            examined, dup_total, dup_rate = None, None, None
        rows.append({
            "sample": sample,
            "total_reads": total,
            "mapped_pct": mapped_pct,
            "duplicate_rate_pct": dup_rate,
            "n_duplicates": dup_total,
        })

    df = pd.DataFrame(rows).sort_values("sample").reset_index(drop=True)
    df.to_csv(args.out, sep="\t", index=False)

    print(df.to_string(index=False))
    print()
    for col, label in [("mapped_pct", "mapping rate"), ("duplicate_rate_pct", "duplicate rate")]:
        if df[col].notna().sum() >= 3:
            mean, sd = df[col].mean(), df[col].std()
            print(f"{label}: mean={mean:.2f}%, sd={sd:.2f}%")
            outliers = df[(df[col] - mean).abs() > 2 * sd]
            if len(outliers):
                print(f"  possible outliers (>2 SD from the batch mean): "
                      f"{outliers['sample'].tolist()}")
            else:
                print("  no outliers >2 SD from the batch mean")

    print(f"\nWrote {args.out}")


if __name__ == "__main__":
    main()
