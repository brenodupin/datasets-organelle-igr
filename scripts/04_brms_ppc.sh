#!/usr/bin/env bash
set -eu
project_dir="$(dirname "$(dirname "$(realpath "${BASH_SOURCE[0]}")")")"

###############################################################
# IF YOUR DATA DIRECTORY MOVES, EDIT THIS LINE.
# Every group path is built from it.
base=${project_dir}
# Default points to the dataset-organelle-igr directory.
###############################################################

R_ppc=${project_dir}/scripts/brms_ppc.R

# Override the settings with e.g.:
#   PPC_NDRAWS=200 PPC_N_PER_CLASS=10000 ./04_brms_ppc.sh metazoans_mit
brms_folder_type_length="brms_type_length"
ppc_folder="brms_ppc"
export PPC_NDRAWS="${PPC_NDRAWS:-200}"
export PPC_N_PER_CLASS="${PPC_N_PER_CLASS:-10000}"

default_groups=(
    fungi_mit
    green_algae_mit
    green_algae_plt
    protists_mit
    protists_plt
    plants_mit
    plants_plt
    metazoans_mit
)

failures=()

tnow() { date '+%Y-%m-%d %H:%M:%S'; }

run_ppc() {
    local group="$1"
    local src="${base}/${group}/${brms_folder_type_length}"
    local out="${base}/${group}/${ppc_folder}"
    local log="${out}/brms_ppc.log"
    local start rc status elapsed

    mkdir -p "$out"
    start=$(date +%s)

    echo "[$(tnow)] Starting PPC for $group..." | tee -a "$log"
    Rscript "$R_ppc" \
        "${src}/brms_input.tsv" \
        "${src}/brms_model.rds" \
        "$out" 2>&1 | tee -a "$log"
    rc=${PIPESTATUS[0]}

    status="Finished"
    if [ "$rc" -ne 0 ]; then
        status="FAILED"
        failures+=("$group/PPC")
    fi

    elapsed=$(( $(date +%s) - start ))
    echo "[$(tnow)] $status PPC for $group in $(( elapsed / 60 )) min $(( elapsed % 60 )) sec" | tee -a "$log"
}

if [ $# -eq 0 ]; then
    groups=("${default_groups[@]}")
    echo "[$(tnow)] No groups specified. Processing all groups."
else
    groups=("$@")
    echo "[$(tnow)] Processing specified groups: ${groups[*]}"
fi
echo "[$(tnow)] Draws: ${PPC_NDRAWS}, max IGRs per polarity class: ${PPC_N_PER_CLASS}"

start_time=$(date +%s)
echo "[$(tnow)] Starting PPC runs..."
echo

for group in "${groups[@]}"; do
    echo "## --$group"
    run_ppc "$group"
    echo
done

elapsed=$(( $(date +%s) - start_time ))
echo "[$(tnow)] Finished all PPC runs in $(( elapsed / 3600 )) hr $(( (elapsed % 3600) / 60 )) min $(( elapsed % 60 )) sec"

if [ ${#failures[@]} -gt 0 ]; then
    echo "${#failures[@]} run(s) failed:"
    printf '  %s\n' "${failures[@]}"
    exit 1
fi
echo "Done!"
