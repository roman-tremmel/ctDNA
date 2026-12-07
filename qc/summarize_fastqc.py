#!/usr/bin/env python3
"""Pull the R1-vs-R2 comparison out of FastQC's raw output, instead of
opening N*2 individual HTML reports by hand.

Reads every <sample>_fastqc/fastqc_data.txt FastQC extracted (run with
--extract, as qc/run_fastqc_array.sbatch does) under --fastqc-dir, and
for each sample/read pair reports:
  - total_sequences, pct_gc, sequence_length (Basic Statistics module)
  - mean Phred quality in the first vs. last 10% of cycles, from the
    "Per base sequence quality" module - the standard way to see 3'-end
    quality decay (common on long single-end/R2 reads) at a glance,
    without eyeballing a plot
  - pass/warn/fail status FastQC itself assigned to the quality,
    adapter-content and overrepresented-sequences modules
  - the single most frequent overrepresented sequence itself (and its
    %, and FastQC's own guess at its source) - the status alone says
    R1/R2 differ, this says what's actually there (e.g. a poly-G tail,
    common on two-channel Illumina instruments, would show up here as
    a long high-G sequence with no adapter match)

One row per (sample, read) - group by sample and compare the R1/R2 rows
directly in the output TSV.

Usage:
    summarize_fastqc.py --fastqc-dir /path/to/rundir/qc/fastqc --out fastqc_summary.tsv
"""
import argparse
import glob
import os
import re

import pandas as pd


def parse_fastqc_data(path):
    with open(path) as fh:
        text = fh.read()

    modules = {}
    for block in text.split(">>END_MODULE"):
        m = re.search(r">>(.+?)\t(pass|warn|fail)\n(.*)", block.strip(), re.S)
        if not m:
            continue
        name, status, body = m.groups()
        modules[name] = (status, body)

    stats = {}
    if "Basic Statistics" in modules:
        _, body = modules["Basic Statistics"]
        for line in body.splitlines():
            if line.startswith("#") or not line.strip():
                continue
            key, _, value = line.partition("\t")
            stats[key] = value

    first_q = last_q = None
    if "Per base sequence quality" in modules:
        _, body = modules["Per base sequence quality"]
        rows = [l.split("\t") for l in body.splitlines() if l and not l.startswith("#")]
        means = [float(r[1]) for r in rows if len(r) > 1]
        if means:
            n = max(1, len(means) // 10)
            first_q = sum(means[:n]) / n
            last_q = sum(means[-n:]) / n

    top_seq = top_pct = top_source = None
    if "Overrepresented sequences" in modules:
        _, body = modules["Overrepresented sequences"]
        entries = []
        for line in body.splitlines():
            if not line.strip() or line.startswith("#"):
                continue
            cols = line.split("\t")
            if len(cols) >= 4:
                entries.append((cols[0], float(cols[2]), cols[3]))
        if entries:
            entries.sort(key=lambda e: e[1], reverse=True)
            top_seq, top_pct, top_source = entries[0]

    def status(module):
        return modules.get(module, ("missing", ""))[0]

    return {
        "total_sequences": int(stats.get("Total Sequences", 0)),
        "pct_gc": float(stats.get("%GC", "nan")),
        "sequence_length": stats.get("Sequence length", ""),
        "mean_qual_first_10pct_cycles": round(first_q, 2) if first_q is not None else None,
        "mean_qual_last_10pct_cycles": round(last_q, 2) if last_q is not None else None,
        "per_base_quality_status": status("Per base sequence quality"),
        "adapter_content_status": status("Adapter Content"),
        "overrepresented_seqs_status": status("Overrepresented sequences"),
        "top_overrepresented_seq": top_seq,
        "top_overrepresented_pct": round(top_pct, 3) if top_pct is not None else None,
        "top_overrepresented_source": top_source,
    }


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                  formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--fastqc-dir", required=True,
                     help="directory with <file>_fastqc/fastqc_data.txt "
                          "from qc/run_fastqc_array.sbatch (run with --extract)")
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    data_files = sorted(glob.glob(os.path.join(args.fastqc_dir, "*_fastqc", "fastqc_data.txt")))
    if not data_files:
        raise SystemExit(f"ERROR: no */fastqc_data.txt found in {args.fastqc_dir} "
                          "(FastQC must be run with --extract)")

    rows = []
    for path in data_files:
        report_name = os.path.basename(os.path.dirname(path))[: -len("_fastqc")]
        m = re.match(r"(.+?)_S\d+_L\d+_(R[12])_\d+$", report_name)
        sample, read = m.groups() if m else (report_name, "?")
        row = {"sample": sample, "read": read}
        row.update(parse_fastqc_data(path))
        rows.append(row)

    df = pd.DataFrame(rows).sort_values(["sample", "read"]).reset_index(drop=True)
    df.to_csv(args.out, sep="\t", index=False)
    print(f"Wrote {len(df)} sample/read rows to {args.out}")


if __name__ == "__main__":
    main()
