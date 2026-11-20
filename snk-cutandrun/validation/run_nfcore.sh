#!/bin/bash
# Offline nf-core/cutandrun 3.2.2 reference run on Rorqual (compute node).
# Usage: run_nfcore.sh <samplesheet> [extra nextflow args...]
# Outputs go to $SLURMER_RUN_DIR/{results,work}. Uses the port's images.
set -euo pipefail
unset -f which 2>/dev/null || true
module load apptainer
PROJ=/scratch/andygg98/pipelines
NF=$PROJ/nfcore-cutandrun
REF=/scratch/andygg98/cutandrun_testdata/ref
SHEET=$1; shift
OUT=${SLURMER_RUN_DIR:?}
cd "$OUT"
export NXF_OFFLINE=true
export NXF_VER=24.04.4   # the launcher defaults to the latest; the 24.04.4 jar is in NXF_HOME
export NXF_HOME=$NF/nxf_home
export NXF_SINGULARITY_CACHEDIR=$PROJ/snk-cutandrun/containers
export NXF_APPTAINER_CACHEDIR=$NXF_SINGULARITY_CACHEDIR
export MPLCONFIGDIR=/tmp/mplcfg
export JAVA_OPTS="-Xms1g -Xmx4g"
cat > "$OUT/offline.config" <<CFG
singularity.runOptions = '--bind /scratch/andygg98'
singularity.envWhitelist = 'MPLCONFIGDIR'
CFG
"$NF/nextflow" run "$NF/main.nf" -profile test,singularity \
    -c "$OUT/offline.config" -work-dir "$OUT/work" \
    --outdir "$OUT/results" \
    --input "$SHEET" \
    --fasta $REF/hg38-chr20.fa.gz --bowtie2 $REF/hg38-chr20-bowtie2.tar.gz \
    --gtf $REF/hg38-chr20-genes.gtf.gz --gene_bed $REF/hg38-chr20-genes.bed.gz \
    --spikein_fasta $REF/e_coli_U00096_3.fa.gz --spikein_bowtie2 $REF/e_coli_U00096_3.tar.gz \
    "$@"
find "$OUT/results" -type f | sed "s#^$OUT/results/##" | sort > "$OUT/inventory.txt"
echo "NFCORE_DONE files=$(wc -l < "$OUT/inventory.txt")"
