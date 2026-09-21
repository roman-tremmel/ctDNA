#!/usr/bin/env bash
#SBATCH --job-name=bam-qc
#SBATCH --cpus-per-task=2
#SBATCH --mem=2G
#SBATCH --time=00:20:00
#
# SLURM array job: one task per row in samples.tsv, running `samtools
# flagstat` and `samtools markdup -s` (dry-run: reads duplicate stats,
# writes no output BAM) on that sample's <SAMPLE_ID>.sorted.bam -
# produced identically by either pipeline's run_pipeline_array.sbatch
# (mfast-seqs/ and waldo/ share the same align_reads.sh, same BAM
# naming/layout).
#
# Use this to rule out an alignment or PCR-duplication artifact as the
# explanation for an outlier aneuploidy result: compare mapping rate and
# duplicate rate across samples with summarize_bam_qc.py afterwards - a
# sample with an unusually low mapping rate or high duplicate rate
# (relative to the others) is a candidate technical explanation for its
# score; a sample that looks like everyone else on both metrics is not,
# and whatever the pipeline found is more likely real.
#
# samples.tsv's optional 3rd column (group label, see either pipeline's
# run_pipeline_array.sbatch) is honored the same way here, so this reads
# the correct <group>_<sample> BAM.
#
# --export=ALL,CONDA_ROOT=...,CONDA_ENV_PATH=... and --output/--error
# pointed at your external $RUNDIR are required for the same reasons as
# run_pipeline_array.sbatch in either pipeline (see that script, or
# either README's "How to run", for why - not optional). Full example:
#
#   sbatch --array=1-$(wc -l < "$RUNDIR/samples.tsv") \
#     --export=ALL,CONDA_ROOT="$CONDA_ROOT",CONDA_ENV_PATH="$CONDA_ENV_PATH" \
#     --output="$RUNDIR/logs/%x_%A_%a.out" --error="$RUNDIR/logs/%x_%A_%a.err" \
#     "$REPO/qc/compare_bam_qc_array.sbatch" \
#     "$RUNDIR/samples.tsv" "$RUNDIR/results" "$RUNDIR/qc"
set -eo pipefail
CONDA_ROOT="${CONDA_ROOT:-$HOME/miniforge3}"
CONDA_ENV_NAME="${CONDA_ENV_NAME:-ctdna-aneuploidy}"
CONDA_ENV_PATH="${CONDA_ENV_PATH:-$CONDA_ROOT/envs/$CONDA_ENV_NAME}"

SAMPLE_SHEET="$1"
RESULTS_DIR="$2"
QC_DIR="$3"
if [[ -z "$QC_DIR" ]]; then
  echo "ERROR: 3rd argument must be the QC output directory (got '$QC_DIR')" >&2
  echo "e.g. sbatch ... compare_bam_qc_array.sbatch samples.tsv results qc" >&2
  exit 1
fi
mkdir -p "$QC_DIR"

# Same activation approach as either pipeline's run_pipeline_array.sbatch
# - see that script's comments for why (no `set -u`, mamba.sh preferred,
# full-path activation instead of by-name).
source "$CONDA_ROOT/etc/profile.d/conda.sh"
if [[ -f "$CONDA_ROOT/etc/profile.d/mamba.sh" ]]; then
  export MAMBA_ROOT_PREFIX="${MAMBA_ROOT_PREFIX:-$CONDA_ROOT}"
  source "$CONDA_ROOT/etc/profile.d/mamba.sh"
  mamba activate "$CONDA_ENV_PATH"
else
  conda activate "$CONDA_ENV_PATH"
fi

if ! command -v samtools >/dev/null 2>&1; then
  echo "ERROR: samtools still not on PATH after activating '$CONDA_ENV_PATH'." >&2
  exit 1
fi

LINE=$(sed -n "${SLURM_ARRAY_TASK_ID}p" "$SAMPLE_SHEET")
if [[ -z "$LINE" ]]; then
  echo "ERROR: no line $SLURM_ARRAY_TASK_ID in $SAMPLE_SHEET (check --array range)" >&2
  exit 1
fi
SAMPLE=$(cut -f1 <<< "$LINE")
GROUP=$(cut -f3 <<< "$LINE")   # empty string if samples.tsv has no 3rd column

if [[ -n "$GROUP" ]]; then
  SAMPLE_ID="${GROUP}_${SAMPLE}"
else
  SAMPLE_ID="$SAMPLE"
fi

BAM="$RESULTS_DIR/$SAMPLE_ID/$SAMPLE_ID.sorted.bam"
if [[ ! -f "$BAM" ]]; then
  echo "ERROR: no BAM at $BAM - has run_pipeline_array.sbatch finished for this sample?" >&2
  exit 1
fi

echo "[task $SLURM_ARRAY_TASK_ID] QC for $SAMPLE_ID -> $BAM"
samtools flagstat "$BAM" > "$QC_DIR/$SAMPLE_ID.flagstat.txt"

# -s: print duplicate stats (redirected below) instead of only writing
# them into the discarded output BAM. The reads are single-end (see
# either README's assay description), so no `samtools fixmate` step is
# needed first - fixmate's mate-score tagging is a paired-end-only
# prerequisite for markdup, not required here.
samtools markdup -s "$BAM" /dev/null 2> "$QC_DIR/$SAMPLE_ID.markdup.txt"

echo "Wrote $QC_DIR/$SAMPLE_ID.flagstat.txt and $QC_DIR/$SAMPLE_ID.markdup.txt"
