#!/bin/bash
#SBATCH --account=def-dsmit242
#SBATCH --job-name=brms_combined
#SBATCH --cpus-per-task=4
#SBATCH --time=7-00:00:00
#SBATCH --mem=64G
#SBATCH --output=%x_%j.out
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=bdupin@uwo.ca


module use "$HOME/modulefiles"
module load def-dsmit242/brms_pipeline

set -u

# sbatch runs a spooled copy of this script, so use the submit directory
dir="${SLURM_SUBMIT_DIR:-$(pwd)}"
cd "$dir" || exit 1

r_script="${dir}/${R_SCRIPT:-brms_combined_custom_stan.R}"
tree="${dir}/tree.nwk"
igr="${dir}/brms_input.tsv"
results_txt="${dir}/brms_combined.txt"
models="${dir}/brms_model.rds"
results_tsv="${dir}/brms_combined_row.tsv"
log="${dir}/brms_combined.log"

tnow() { date '+%Y-%m-%d %H:%M:%S'; }

for f in "$r_script" "$tree" "$igr"; do
    if [ ! -f "$f" ]; then
        echo "[$(tnow)] Missing $f; run prepare_combined.ipynb and copy the folder first." | tee -a "$log"
        exit 1
    fi
done

{
    echo "==================================================================="
    echo "[$(tnow)] Job ${SLURM_JOB_ID:-local} (${SLURM_JOB_NAME:-brms_combined}) on $(hostname)"
    echo "  cpus: ${SLURM_CPUS_PER_TASK:-?}   mem: ${SLURM_MEM_PER_NODE:-?} MB"
    echo "  dir:  $dir"
    echo "==================================================================="
} | tee -a "$log"

start=$(date +%s)
Rscript "$r_script" "$tree" "$igr" "$results_txt" "$models" "$results_tsv" 2>&1 | tee -a "$log"
rc=${PIPESTATUS[0]}
elapsed=$(( $(date +%s) - start ))

status="Finished"
[ "$rc" -ne 0 ] && status="FAILED (exit $rc)"
echo "[$(tnow)] $status in $(( elapsed / 3600 )) h $(( (elapsed % 3600) / 60 )) min" | tee -a "$log"
exit "$rc"
