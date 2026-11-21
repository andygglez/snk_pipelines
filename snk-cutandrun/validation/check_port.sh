#!/bin/bash
# Usage: check_port.sh <results_dir>   (port-format run)
module load apptainer
PORT=/scratch/andygg98/pipelines/snk-cutandrun
R=$1
apptainer exec --bind /scratch/andygg98 $PORT/containers/depot.galaxyproject.org-singularity-deeptools-3.5.1--py_0.img \
    python $PORT/validation/check_port_bw.py $R
echo "--- scale factors (RPM)"; for f in $R/temp_workdir/*/*scale_factor* $R/*/*/*scale_factor*.txt; do [ -f "$f" ] && echo "$f: $(head -c 200 $f)"; done 2>/dev/null | head -20
echo "--- barplot tsv"; cat $R/04_reporting/scale_factors/H3K27me3.scale_factors.tsv
echo "--- scale factor per sample vs spike-in aligned reads (meta) and mapped reads"
for f in $R/temp_workdir/scale_factor/*.txt; do s=$(basename $f .txt)
    m=$R/temp_workdir/meta/${s}_meta_bt2_spikein.awk.txt
    sp=$([ -f $m ] && python3 -c "import csv;print(next(csv.DictReader(open('$m')))['bt2_total_aligned'])" || echo NA)
    echo "$s factor=$(cat $f) spikein_aligned=$sp"
done
