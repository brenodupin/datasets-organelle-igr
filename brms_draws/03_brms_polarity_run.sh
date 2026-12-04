#!/usr/bin/env bash
# Run brms_polarity_sensitivity.R (polarity-only model) for one seed, all groups
# one after another. Companion to 02_brms_run.sh (full model).
#
# Usage:
#   ./03_brms_polarity_run.sh 2                          # seed 2, all groups
#   ./03_brms_polarity_run.sh 3 fungi_mit plants_mit     # seed 3, only these groups
#
# Parallelize by starting one call per seed in separate terminals / nohup jobs.
# A group whose brms_polarity_row.tsv already exists is skipped (safe to re-run).
#
# Outputs go to the same seed folder as the full model, but every file uses the
# "brms_polarity" prefix, so nothing collides with 02_brms_run.sh:
#   full model (02)                    polarity-only (03)
#   brms_full.log                      brms_polarity.log
#   brms_full.txt                      brms_polarity.txt
#   brms_full_row.tsv                  brms_polarity_row.tsv
#   brms_model_cache_both.rds          brms_polarity_model_cache_polarity.rds
#   brms_model_ppcheck.pdf             brms_polarity_model_ppcheck.pdf

if [ $# -lt 1 ]; then
    echo "Usage: $0 <seed> [group ...]"
    exit 1
fi

draw_dir="$(cd "$(dirname "$0")" && pwd)"
R_pol="$(cd "${draw_dir}/../scripts" && pwd)/brms_polarity_sensitivity.R"
seed="$1"
shift

# small datasets first, so problems show up before the multi-day fits
default_groups=(
    "green_algae_mit"
    "green_algae_plt"
    "fungi_mit"
    "protists_mit"
    "plants_mit"
    #"protists_plt"
    #"metazoans_mit"
    #"plants_plt"
)
if [ $# -eq 0 ]; then
    groups=("${default_groups[@]}")
else
    groups=("$@")
fi

tnow() { date '+%Y-%m-%d %H:%M:%S'; }

[ -f "$R_pol" ] || { echo "R script not found: $R_pol"; exit 1; }

if [ "$seed" = "1" ]; then
    echo "NOTE: seed 1 is already fitted in <group>/brms_polarity_sensitivity;"
    echo "      running it here is only needed as a duplicate check."
fi

echo "[$(tnow)] Polarity model | seed ${seed} | groups: ${groups[*]}"
echo "[$(tnow)] R script: ${R_pol}"
start_time=$(date +%s)
failed=""

for group in "${groups[@]}"; do
    dir="${draw_dir}/${group}/seed_${seed}"

    if [ ! -f "${dir}/brms_input.tsv" ]; then
        echo "[$(tnow)] SKIP ${group}: no ${dir}/brms_input.tsv"
        continue
    fi
    if [ ! -f "${dir}/tree.nwk" ]; then
        echo "[$(tnow)] SKIP ${group}: no ${dir}/tree.nwk"
        continue
    fi
    if [ -f "${dir}/brms_polarity_row.tsv" ]; then
        echo "[$(tnow)] SKIP ${group}: already done"
        continue
    fi

    echo "[$(tnow)] Starting ${group} (log: ${dir}/brms_polarity.log)"
    start=$(date +%s)
    if Rscript "$R_pol" \
        "${dir}/tree.nwk" \
        "${dir}/brms_input.tsv" \
        "${dir}/brms_polarity.txt" \
        "${dir}/brms_polarity_model.rds" \
        "${dir}/brms_polarity_row.tsv" > "${dir}/brms_polarity.log" 2>&1; then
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
