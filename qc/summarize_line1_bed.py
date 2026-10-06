#!/usr/bin/env python3
"""Tabulate how unevenly LINE-1 subfamilies are represented in the
reference BED built by resources/build_line1_bed.sh (reference.line1_bed
in config.yaml).

Column 4 of that BED is the RepeatMasker repName (e.g. L1HS, L1PA3,
L1MB2) - the specific L1 subfamily/element call, not just "LINE-1" in
general. Subfamily copy number is strongly age-skewed: young subfamilies
like L1HS have a few thousand insertions genome-wide, while old,
fragmented subfamilies like the L1M* family have tens of thousands each.
This script quantifies that skew directly from the BED you actually run
with, instead of reciting it from memory.

The input BED is never uploaded anywhere - this runs wherever the file
already lives (e.g. your HPC rundir).

Usage:
    summarize_line1_bed.py --bed /path/to/line1_elements.hg38.bed --out line1_subfamily_summary.tsv
    summarize_line1_bed.py --config /path/to/rundir/config.yaml --out line1_subfamily_summary.tsv
"""
import argparse
import sys

import pandas as pd
import yaml


def load_bed_path(config_path):
    with open(config_path) as fh:
        cfg = yaml.safe_load(fh)
    path = cfg.get("reference", {}).get("line1_bed")
    if not path:
        raise SystemExit(f"ERROR: reference.line1_bed not set in {config_path}")
    return path


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                  formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--bed", help="line1_elements.hg38.bed (chrom, start, end, repName, score, strand)")
    ap.add_argument("--config", help="config.yaml to read reference.line1_bed from - "
                                      "used only if --bed is not given")
    ap.add_argument("--out", required=True)
    ap.add_argument("--top", type=int, default=15,
                     help="how many of the most/least frequent subfamilies to print (default: 15)")
    args = ap.parse_args()

    bed_path = args.bed or (load_bed_path(args.config) if args.config else None)
    if not bed_path:
        raise SystemExit("ERROR: pass --bed or --config")

    df = pd.read_csv(bed_path, sep="\t", header=None, usecols=[0, 1, 2, 3],
                      names=["chrom", "start", "end", "repname"])
    df["length"] = df["end"] - df["start"]

    total_elements = len(df)
    summary = (
        df.groupby("repname")
        .agg(n_elements=("repname", "size"),
             total_bp=("length", "sum"),
             mean_bp=("length", "mean"),
             min_bp=("length", "min"),
             max_bp=("length", "max"))
        .reset_index()
        .sort_values("n_elements", ascending=False)
    )
    summary["pct_of_all_elements"] = (100 * summary["n_elements"] / total_elements).round(3)
    summary["mean_bp"] = summary["mean_bp"].round(1)
    summary.to_csv(args.out, sep="\t", index=False)

    n_subfamilies = len(summary)
    print(f"{total_elements} elements across {n_subfamilies} distinct subfamily names (repName)", file=sys.stderr)
    print(f"\nMost frequent {args.top} subfamilies:", file=sys.stderr)
    print(summary.head(args.top).to_string(index=False), file=sys.stderr)
    print(f"\nLeast frequent {args.top} subfamilies:", file=sys.stderr)
    print(summary.tail(args.top).to_string(index=False), file=sys.stderr)
    print(f"\nFull table written to {args.out}", file=sys.stderr)


if __name__ == "__main__":
    main()
