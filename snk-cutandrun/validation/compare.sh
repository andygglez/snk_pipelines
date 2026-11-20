#!/bin/bash
# Compare an nf-core results tree with a snk-cutandrun results tree on Rorqual.
# Usage: compare.sh <nfcore_results_dir> <snk_results_dir> [--ignore REGEX ...]
set -euo pipefail
module load apptainer
PORT=/scratch/andygg98/pipelines/snk-cutandrun
IMG=$PORT/containers/depot.galaxyproject.org-singularity-deeptools-3.5.1--py_0.img
OUT=${SLURMER_RUN_DIR:-.}
apptainer exec --bind /scratch/andygg98 $IMG python $PORT/validation/compare_trees.py "$@" | tee "$OUT/compare.txt"
