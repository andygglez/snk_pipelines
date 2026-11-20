#!/bin/bash
# Run scenarios through nf-core/cutandrun 3.2.2 and snk-cutandrun, then compare.
# Usage: run_scenarios.sh S01_full_small [S02_no_control ...]   (names of config/scenarios/*.yaml)
# Each scenario = config/test_local.yaml + config/scenarios/<S>.yaml; nf-core gets the
# same values as a -params-file over -profile test,singularity.
# Outputs: $SLURMER_RUN_DIR/<S>/{nf,snk}/ and <S>/compare.txt
set -uo pipefail
unset -f which 2>/dev/null || true
module load apptainer
module load StdEnv/2023 python/3.11
# snakemake 9.17.1 venv on /scratch (the conda env on /project starts in minutes when Lustre is slow)
source /scratch/andygg98/venv_snk_cutandrun/bin/activate
PROJ=/scratch/andygg98/pipelines
PORT=$PROJ/snk-cutandrun
NF=$PROJ/nfcore-cutandrun
OUT=${SLURMER_RUN_DIR:?}
NCPU=${SLURM_CPUS_PER_TASK:-4}
export NXF_OFFLINE=true NXF_VER=24.04.4 NXF_HOME=$NF/nxf_home
export NXF_SINGULARITY_CACHEDIR=$PORT/containers NXF_APPTAINER_CACHEDIR=$PORT/containers
export MPLCONFIGDIR=/tmp/mplcfg JAVA_OPTS="-Xms1g -Xmx4g"
cat > $OUT/offline.config <<CFG
singularity.runOptions = '--bind /scratch/andygg98'
singularity.envWhitelist = 'MPLCONFIGDIR'
CFG

for S in "$@"; do
    D=$OUT/$S; mkdir -p $D/nf $D/snk
    echo "=================== $S"
    python3 - "$PORT" "$NF" "$S" "$D" <<'PY'
import os, sys, yaml
port, nf, s, d = sys.argv[1:5]
cfg = {}
for o in ("config/test_local.yaml", f"config/scenarios/{s}.yaml"):
    with open(os.path.join(port, o)) as fh:
        cfg.update(yaml.safe_load(fh) or {})
if cfg.get("input") and not os.path.isabs(cfg["input"]):
    cfg["input"] = os.path.join(port, cfg["input"])
cfg["outdir"] = "results"
with open(os.path.join(d, "snk", "run_config.yaml"), "w") as fh:
    yaml.safe_dump(cfg, fh, sort_keys=False)
params = {}
for k, v in cfg.items():
    if k in ("outdir", "workdir", "resources"):
        continue
    if v == "":
        v = None
    if k == "blacklist" and v and not os.path.isabs(v):
        v = os.path.join(nf, v)
    params[k] = v
params["outdir"] = os.path.join(d, "nf", "results")
with open(os.path.join(d, "nf", "params.yaml"), "w") as fh:
    yaml.safe_dump(params, fh, sort_keys=False)
PY
    cat $D/snk/run_config.yaml
    (cd $D/nf && $NF/nextflow run $NF/main.nf -profile test,singularity -c $OUT/offline.config \
        -params-file params.yaml -work-dir $D/nf/work > nf.log 2>&1; echo "NF_EXIT=$?" >> nf.log)
    tail -4 $D/nf/nf.log
    (cd $D/snk && python3 $PROJ/pipeline.py run cutandrun -c run_config.yaml -t $NCPU -- --printshellcmds \
        --show-failed-logs > snk.log 2>&1; echo "SNK_EXIT=$?" >> snk.log)
    tail -3 $D/snk/snk.log
    bash $PORT/validation/compare.sh $D/nf/results $D/snk/results > $D/compare.txt 2>&1
    grep "== Summary\|^ONLY" $D/compare.txt
    rm -rf $D/nf/work $D/snk/.snakemake/shadow
done
