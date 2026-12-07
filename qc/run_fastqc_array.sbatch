#!/usr/bin/env bash
#SBATCH --job-name=ctdna-fastqc
#SBATCH --cpus-per-task=2
#SBATCH --mem=4G
#SBATCH --time=00:30:00
#
# SLURM array job: one task per sample in samples.tsv, running FastQC on
# BOTH the R1 file listed there AND its R2 mate (derived by swapping
# "_R1_" for "_R2_" in the filename - standard bcl2fastq naming, see
# mfast-seqs/scripts/make_sample_sheet.sh).
#
# The main pipelines only ever process R1 (this is a single-end assay by
# design - see make_sample_sheet.sh's header comment), so nothing
# upstream ever looks at R2 on its own. Use this when you need to check
# whether R2 itself is usable (e.g. for a future paired-end variant, or
# just to rule out a sequencing-side problem that also shows up in R1).
#
# If a sample's R2 file doesn't exist, that task warns and still runs
# FastQC on R1 alone - it does not fail the whole array over a missing
# R2.
#
# --export=ALL,CONDA_ROOT=...,CONDA_ENV_PATH=... and --output/--error
# pointed at your external $RUNDIR are required for the same reasons as
# run_pipeline_array.sbatch (see that script, or the README "How to
# run", for why - not optional). Full example:
#
#   mkdir -p "$RUNDIR"/qc/fastqc
#   sbatch --array=1-$(wc -l < "$RUNDIR/samples.tsv") \
#     --export=ALL,CONDA_ROOT="$CONDA_ROOT",CONDA_ENV_PATH="$CONDA_ENV_PATH" \
#     --output="$RUNDIR/logs/%x_%A_%a.out" --error="$RUNDIR/logs/%x_%A_%a.err" \
#     "$REPO/qc/run_fastqc_array.sbatch" \
#     "$RUNDIR/samples.tsv" "$RUNDIR/qc/fastqc"
#
# Then aggregate across samples with MultiQC (one job, not an array):
#   sbatch --export=ALL,CONDA_ROOT="$CONDA_ROOT",CONDA_ENV_PATH="$CONDA_ENV_PATH" \
#     --output="$RUNDIR/logs/%x_%j.out" --error="$RUNDIR/logs/%x_%j.err" \
#     "$REPO/qc/run_step.sbatch" \
#     multiqc "$RUNDIR/qc/fastqc" --outdir "$RUNDIR/qc/fastqc"
#
# ... and/or pull out the specific R1-vs-R2 comparison this was built to
# answer with qc/summarize_fastqc.py (see that script's docstring).
set -eo pipefail
CONDA_ROOT="${CONDA_ROOT:-$HOME/miniforge3}"
CONDA_ENV_NAME="${CONDA_ENV_NAME:-ctdna-aneuploidy}"
CONDA_ENV_PATH="${CONDA_ENV_PATH:-$CONDA_ROOT/envs/$CONDA_ENV_NAME}"

SAMPLE_SHEET="$1"
OUTDIR="$2"
if [[ -z "$OUTDIR" ]]; then
  echo "ERROR: 2nd argument must be the output directory for FastQC reports" >&2
  echo "e.g. sbatch ... run_fastqc_array.sbatch samples.tsv \"\$RUNDIR/qc/fastqc\"" >&2
  exit 1
fi

# Same activation approach as run_pipeline_array.sbatch - see that
# script's comments for why (no `set -u`, mamba.sh preferred, full-path
# activation instead of by-name).
source "$CONDA_ROOT/etc/profile.d/conda.sh"
if [[ -f "$CONDA_ROOT/etc/profile.d/mamba.sh" ]]; then
  export MAMBA_ROOT_PREFIX="${MAMBA_ROOT_PREFIX:-$CONDA_ROOT}"
  source "$CONDA_ROOT/etc/profile.d/mamba.sh"
  mamba activate "$CONDA_ENV_PATH"
else
  conda activate "$CONDA_ENV_PATH"
fi

if ! command -v fastqc >/dev/null 2>&1; then
  echo "ERROR: fastqc not on PATH after activating '$CONDA_ENV_PATH' - add it to environment.yml and recreate the env." >&2
  exit 1
fi

LINE=$(sed -n "${SLURM_ARRAY_TASK_ID}p" "$SAMPLE_SHEET")
if [[ -z "$LINE" ]]; then
  echo "ERROR: no line $SLURM_ARRAY_TASK_ID in $SAMPLE_SHEET (check --array range)" >&2
  exit 1
fi
SAMPLE=$(cut -f1 <<< "$LINE")
R1_FASTQ=$(cut -f2 <<< "$LINE")
R2_FASTQ="${R1_FASTQ/_R1_/_R2_}"

mkdir -p "$OUTDIR"

echo "[task $SLURM_ARRAY_TASK_ID] sample=$SAMPLE R1=$R1_FASTQ"
fastqc --extract --outdir "$OUTDIR" "$R1_FASTQ"

if [[ -f "$R2_FASTQ" ]]; then
  echo "[task $SLURM_ARRAY_TASK_ID] sample=$SAMPLE R2=$R2_FASTQ"
  fastqc --extract --outdir "$OUTDIR" "$R2_FASTQ"
else
  echo "WARNING: no R2 file at $R2_FASTQ (derived from R1 by swapping _R1_ -> _R2_) - skipping R2 for $SAMPLE" >&2
fi
