#!/bin/bash
# Run snk-cutandrun on Rorqual (compute node) through `pipeline run`.
# Usage: run_snk.sh <overlay.yaml relative to snk-cutandrun/> [more overlays...]
# Outputs go to $SLURMER_RUN_DIR (results_test/ etc.). A dry run is printed first.
set -euo pipefail
unset -f which 2>/dev/null || true
module load apptainer
module load StdEnv/2023 python/3.11
# snakemake 9.17.1 venv on /scratch (the conda env on /project starts in minutes when Lustre is slow)
source /scratch/andygg98/venv_snk_cutandrun/bin/activate
PROJ=/scratch/andygg98/pipelines
PORT=$PROJ/snk-cutandrun
OUT=${SLURMER_RUN_DIR:?}
cd "$OUT"
# merge the overlays; relative input/samplesheet paths are resolved against the port
python3 - "$PORT" "$@" > run_config.yaml <<'PY'
import os, sys, yaml
port, overlays = sys.argv[1], sys.argv[2:]
cfg = {}
for o in overlays:
    with open(os.path.join(port, o)) as fh:
        cfg.update(yaml.safe_load(fh) or {})
for k in ("input",):
    if cfg.get(k) and not os.path.isabs(cfg[k]):
        cfg[k] = os.path.join(port, cfg[k])
yaml.safe_dump(cfg, sys.stdout, sort_keys=False)
PY
cat run_config.yaml
NCPU=${SLURM_CPUS_PER_TASK:-4}
python3 $PROJ/pipeline.py run cutandrun -c run_config.yaml -t $NCPU -n -- --quiet rules 2>&1 | tail -80
python3 $PROJ/pipeline.py run cutandrun -c run_config.yaml -t $NCPU -- --printshellcmds --show-failed-logs
find results* -type f | sort > inventory.txt
echo "SNK_DONE files=$(wc -l < inventory.txt)"
