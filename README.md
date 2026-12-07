# ctDNA Aneuploidy Pipelines (LINE-1 amplicon sequencing)

Two independent, from-scratch FASTQ-to-result pipelines for estimating
tumor-agnostic ctDNA/aneuploidy signal from LINE-1 amplicon sequencing
data (FAST-SeqS chemistry, Kinde et al. 2012: a single primer pair
amplifies retrotransposon LINE-1 loci scattered across the genome from
very little input cfDNA). Each pipeline reimplements a different
published analysis strategy for turning those reads into an aneuploidy
call. They are unrelated code bases - use whichever fits your samples,
or run both and compare.

## [`mfast-seqs/`](mfast-seqs/README.md)

Reimplements **mFAST-SeqS** as used in Verschoor et al. 2023
(*npj Breast Cancer* 9:61) and Belic et al. 2016: per-chromosome-arm
read counts, normalized to library size, Z-scored against a
healthy-control panel-of-normals, summed as squared Z-scores into one
genome-wide **aneuploidy score** (cutoff 5.0 in the paper). Simple,
well-validated in the literature, but the between-sample panel-of-normals
comparison is more sensitive to batch effects.

## [`waldo/`](waldo/README.md)

Reimplements **WALDO** (Douville et al. 2018, *PNAS* 115(8):1871-1876)
following its SI Appendix, SI Materials and Methods: genome divided into
500kb windows, each window's cluster = other windows on *different*
chromosomes that are statistically indistinguishable from it (paired
t-test + F-test) across a reference panel, and a **within-sample** test
- each window's cluster mean/variance are estimated from the *same test
sample's own* values at its cluster members (with iterative outlier
trimming), so a global depth/batch shift cancels out and no arm's own
windows can ever make up its whole comparison group. A significance
threshold is calibrated empirically from a reference panel (max/min
observed Z + margin, per the paper) rather than assumed. Also includes
an optional SVM layer for classifying genome-wide aneuploidy status from
per-arm Z-scores (useful for low-tumor-fraction samples where no single
arm reaches significance). More complex, more tunable, and - since some
of the SI's phrasing is genuinely ambiguous on one point (see
`waldo/README.md`'s "An acknowledged ambiguity") - not guaranteed to be
byte-exact, but built directly from the published methods text rather
than approximated from the main-text summary alone. See
`waldo/README.md`'s "Known limitations" before trusting its output.

## Method comparison

| | mfast-seqs/ | waldo/ |
|---|---|---|
| Resolution | Chromosome arm | 500kb windows -> per-window clusters -> arm |
| Normalization | Between-sample vs. panel-of-normals | Within-sample: test sample's own values at its clusters' member windows |
| Cluster membership | N/A | Reference-panel paired t-test + F-test, restricted to other chromosomes |
| Batch-effect robustness | Lower | Higher (by design) |
| Significance threshold | Fixed literature cutoff (5.0) | Empirically calibrated per arm from a reference panel (max/min Z + margin) |
| Statistics | Sum of squared arm Z-scores -> 1 score | Per-arm Z-test + optional SVM classifier |
| Extra signals | None | (Not implemented here) allelic imbalance, sample fingerprinting, somatic mutations/MSI - see `waldo/README.md` |
| Validated sensitivity | Score >=5 tracks VAF >=5-10% (pre-screening / moderate-to-high ctDNA) | Down to ~1% neoplastic fraction at 99% specificity (SVM, per the paper) |
| Complexity to run/validate | Low | High |

## Requirements

Both pipelines need: `bwa`, `samtools`, `bedtools`, `cutadapt` on PATH,
and Python 3 with `numpy`, `pandas`, `scipy`, `pyyaml` (`waldo/` also
needs `scikit-learn` and `joblib` for its optional SVM layer). The
top-level `environment.yml` covers the union of both (one env for
everything); each subdirectory also has its own `requirements.txt`/
`environment.yml` if you only want one pipeline.

## Installing without root / admin rights: conda or mamba

None of this needs system package managers or sudo. On an HPC cluster
where you can't `apt-get`/`brew` install anything, a user-space
[Miniforge](https://github.com/conda-forge/miniforge) (conda + mamba,
preconfigured for conda-forge/bioconda) installs entirely under your
home directory:

```bash
curl -fsSL -o Miniforge3.sh \
  https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-Linux-x86_64.sh
bash Miniforge3.sh -b -p "$HOME/miniforge3"
source "$HOME/miniforge3/etc/profile.d/conda.sh"

mamba env create -f environment.yml
conda activate ctdna-aneuploidy
```

That's the entire install - `bwa`, `samtools`, `bedtools`, `cutadapt`
and all Python dependencies for both pipelines land in one environment
in under two minutes, no root needed at any step.

## Nothing is ever written inside the git clone

`config/config.yaml` doesn't exist in this repo on purpose - only
[`config/config.example.yaml`](config/config.example.yaml) does. It's a
**single shared config for both pipelines** (they read the same FASTQ
preprocessing and reference settings; pipeline-specific keys are simply
ignored by the other pipeline). **Copy it to an external run directory
and edit the copy there**; the same goes for the reference genome, the
downloaded LINE-1 BED, results, logs, and sample sheets. This way
`git pull` never fights your local setup. Each subproject's README has
a complete "How to run" section at the bottom with the exact commands
([`mfast-seqs/README.md`](mfast-seqs/README.md#how-to-run),
[`waldo/README.md`](waldo/README.md#how-to-run)) - start there.

## Quality control: ruling out alignment/PCR-duplication artifacts

Both pipelines produce a coordinate-sorted, indexed `<sample>.sorted.bam`
per sample (`align_reads.sh`, identical in both). Before trusting an
outlier aneuploidy result as biological, it's worth checking whether it
could instead be explained by that sample's mapping rate or PCR
duplicate rate standing out from the rest of the batch. `qc/` (a
third, independently-usable directory alongside `mfast-seqs/` and
`waldo/`) runs `samtools flagstat` + `samtools markdup -s` per sample
and compares mapping rate and duplicate rate across the batch, flagging
anything more than 2 SD from the mean.

**1. Run flagstat + markdup for every sample (needs each sample's BAM
already produced by either pipeline's `run_pipeline_array.sbatch`):**

```bash
sbatch --array=1-$(wc -l < "$RUNDIR/samples.tsv") \
  --export=ALL,CONDA_ROOT="$CONDA_ROOT",CONDA_ENV_PATH="$CONDA_ENV_PATH" \
  --output="$RUNDIR/logs/%x_%A_%a.out" --error="$RUNDIR/logs/%x_%A_%a.err" \
  "$REPO/qc/compare_bam_qc_array.sbatch" \
  "$RUNDIR/samples.tsv" "$RUNDIR/results" "$RUNDIR/qc"
```

This produces `$RUNDIR/qc/<sample>.flagstat.txt` and
`$RUNDIR/qc/<sample>.markdup.txt` for every sample (honoring
`samples.tsv`'s group-prefix column the same way as either pipeline's
array job).

**2. Summarize and compare across the batch:**

```bash
sbatch --export=ALL,CONDA_ROOT="$CONDA_ROOT",CONDA_ENV_PATH="$CONDA_ENV_PATH" \
  --output="$RUNDIR/logs/%x_%j.out" --error="$RUNDIR/logs/%x_%j.err" \
  "$REPO/qc/run_step.sbatch" \
  python3 "$REPO/qc/summarize_bam_qc.py" \
  --qc-dir "$RUNDIR/qc" --out "$RUNDIR/qc/qc_summary.tsv"
```

Prints a table (mapping rate, duplicate rate per sample) and flags any
sample more than 2 SD from the batch mean on either metric. A clean
result here (no outliers) doesn't prove a signal is real, but it does
rule out the most common *technical* alternative explanation - a sample
with normal mapping/duplicate rates got its aneuploidy score from its
actual read depth distribution, not from an alignment problem.

## Quality control: raw FASTQ (FastQC/MultiQC, including R2)

Both pipelines only ever process R1 (this is a single-end assay by
design - see `mfast-seqs/scripts/make_sample_sheet.sh`'s header
comment), so a problem specific to R2, or to the raw reads before any
trimming/alignment, never shows up anywhere else in this repo's output.
Run this whenever you need to check read quality itself - e.g. before
trusting an unusual result, or when a sequencing run looks off.

**1. FastQC on R1 and its R2 mate for every sample:**

```bash
mkdir -p "$RUNDIR"/qc/fastqc
sbatch --array=1-$(wc -l < "$RUNDIR/samples.tsv") \
  --export=ALL,CONDA_ROOT="$CONDA_ROOT",CONDA_ENV_PATH="$CONDA_ENV_PATH" \
  --output="$RUNDIR/logs/%x_%A_%a.out" --error="$RUNDIR/logs/%x_%A_%a.err" \
  "$REPO/qc/run_fastqc_array.sbatch" \
  "$RUNDIR/samples.tsv" "$RUNDIR/qc/fastqc"
```

R2 is derived from each sample's R1 path in `samples.tsv` by swapping
`_R1_` for `_R2_` (standard bcl2fastq naming) - a missing R2 file warns
and skips just that read, it doesn't fail the array.

**2. Aggregate across samples with MultiQC (one job, not an array):**

```bash
sbatch --export=ALL,CONDA_ROOT="$CONDA_ROOT",CONDA_ENV_PATH="$CONDA_ENV_PATH" \
  --output="$RUNDIR/logs/%x_%j.out" --error="$RUNDIR/logs/%x_%j.err" \
  "$REPO/qc/run_step.sbatch" \
  multiqc "$RUNDIR/qc/fastqc" --outdir "$RUNDIR/qc/fastqc"
```

**3. Or skip straight to the R1-vs-R2 comparison this was built to
answer, as one TSV instead of N*2 HTML reports:**

```bash
sbatch --export=ALL,CONDA_ROOT="$CONDA_ROOT",CONDA_ENV_PATH="$CONDA_ENV_PATH" \
  --output="$RUNDIR/logs/%x_%j.out" --error="$RUNDIR/logs/%x_%j.err" \
  "$REPO/qc/run_step.sbatch" \
  python3 "$REPO/qc/summarize_fastqc.py" \
  --fastqc-dir "$RUNDIR/qc/fastqc" --out "$RUNDIR/qc/fastqc_summary.tsv"
```

One row per sample/read, with total read count, %GC, mean Phred quality
in the first vs. last 10% of cycles (the standard way to see 3'-end
quality decay without eyeballing a plot), and FastQC's own pass/warn/fail
call on per-base quality, adapter content, and overrepresented
sequences. Sort/filter by `read` to compare R1 against R2 directly.

## Running on an air-gapped / offline HPC cluster

Neither pipeline's analysis scripts make any network calls - once a
reference genome (+ bwa index), the LINE-1 element BED, and the conda
environment exist locally, everything runs offline. Three things need
internet at some point, all one-time and all doable on a *different*
machine than the offline cluster if needed:

1. **The reference genome** - or reuse an existing site-wide/HPC-shared
   BWA index (e.g. an iGenomes GATK GRCh38 bundle) and skip this
   entirely; see either subproject's "How to run" section.
2. **The LINE-1 element BED**, built from UCSC's RepeatMasker track
   (`resources/build_line1_bed.sh` in either pipeline).
3. **The conda environment itself**, if even `mamba env create` can't
   reach conda-forge/bioconda from the cluster. Build it once on a
   machine with internet, then ship it as a self-contained archive with
   [`conda-pack`](https://conda.github.io/conda-pack/) - no conda
   install, no internet, and no root needed to unpack and use it on the
   offline machine:

   ```bash
   # on a machine WITH internet access, after `mamba env create -f environment.yml`:
   mamba install -n base -y -c conda-forge conda-pack
   conda pack -n ctdna-aneuploidy -o ctdna-aneuploidy-env.tar.gz

   # transfer ctdna-aneuploidy-env.tar.gz to the offline cluster, then there:
   mkdir -p ~/ctdna-env && tar -xzf ctdna-aneuploidy-env.tar.gz -C ~/ctdna-env
   source ~/ctdna-env/bin/activate
   conda-unpack   # fixes up hardcoded paths for the new location - run once
   # bwa, samtools, bedtools, cutadapt, python + all deps now just work
   ```

   This was built and verified end-to-end in this repo: both pipelines'
   synthetic tests pass when run from a conda-pack archive re-extracted
   to a completely different path, with no conda and no internet
   involved at that point at all.

## Repository layout

```
config/       shared config template (config.example.yaml) for both pipelines
mfast-seqs/   arm-level, between-sample panel-of-normals pipeline
waldo/        window/cluster-based, within-sample pipeline + SVM layer
qc/           BAM-level QC (mapping rate, PCR duplicate rate) shared by both
```

Each pipeline has its own `scripts/`, `resources/`, `tests/`, and
`README.md`, and can be copied/deployed independently of one another -
`resources/` in particular duplicates a few small, static, byte-identical
files (e.g. `chrom_arms.hg38.bed`) rather than sharing them, precisely so
that copying just `mfast-seqs/` or just `waldo/` elsewhere still works.
The top-level `config/` is the one intentional exception: both pipelines
read the same site-specific settings (reference genome, primer, QC
thresholds), so keeping that in sync as two separate files would just
invite drift.
