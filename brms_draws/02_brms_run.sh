#!/usr/bin/env bash
# Run brms_full_draw.R for one seed, all groups one after another.
#
# Usage:
#   ./02_brms_run.sh 1                          # seed 1, all groups
#   ./02_brms_run.sh 2 fungi_mit plants_mit     # seed 2, only these groups
#
# Parallelize by starting one call per seed in separate terminals / nohup jobs.
# A group whose brms_full_row.tsv already exists is skipped (safe to re-run).

if [ $# -lt 1 ]; then
    echo "Usage: $0 <seed> [group ...]"
    exit 1
fi

draw_dir="$(cd "$(dirname "$0")" && pwd)"
R_full="${draw_dir}/brms_full_draw.R"
seed="$1"
shift

# small datasets first, so problems show up before the multi-day fits
default_groups=(
    "green_algae_mit"
    "green_algae_plt"
    "fungi_mit"
    "protists_mit"
    "plants_mit"
    "protists_plt"
    "metazoans_mit"
    "plants_plt"
)
if [ $# -eq 0 ]; then
    groups=("${default_groups[@]}")
else
    groups=("$@")
fi

tnow() { date '+%Y-%m-%d %H:%M:%S'; }

[ -f "$R_full" ] || { echo "R script not found: $R_full"; exit 1; }

echo "[$(tnow)] Seed ${seed} | groups: ${groups[*]}"
start_time=$(date +%s)
failed=""

for group in "${groups[@]}"; do
    dir="${draw_dir}/${group}/seed_${seed}"

    if [ ! -f "${dir}/brms_input.tsv" ]; then
        echo "[$(tnow)] SKIP ${group}: no ${dir}/brms_input.tsv"
        continue
    fi
    if [ -f "${dir}/brms_full_row.tsv" ]; then
        echo "[$(tnow)] SKIP ${group}: already done"
        continue
    fi

    echo "[$(tnow)] Starting ${group} (log: ${dir}/brms_full.log)"
    start=$(date +%s)
    if Rscript "$R_full" \
        "${dir}/tree.nwk" \
        "${dir}/brms_input.tsv" \
        "${dir}/brms_full.txt" \
        "${dir}/brms_model.rds" \
        "${dir}/brms_full_row.tsv" > "${dir}/brms_full.log" 2>&1; then
        status="Finished"
    else
        status="FAILED"
        failed="${failed} ${group}"
    fi
    elapsed=$(( $(date +%s) - start ))
    echo "[$(tnow)] ${status} ${group} in $(( elapsed / 3600 )) h $(( (elapsed % 3600) / 60 )) min"
done

elapsed=$(( $(date +%s) - start_time ))
echo "[$(tnow)] Seed ${seed} ended in $(( elapsed / 3600 )) h $(( (elapsed % 3600) / 60 )) min"

if [ -n "$failed" ]; then
    echo "FAILED groups for seed ${seed}:${failed}"
    exit 1
fi
echo "Done!"
