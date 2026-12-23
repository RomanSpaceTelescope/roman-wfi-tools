#!/bin/bash
# roman-phot on only the SCA holding the standard, for a slice of tasks.csv.
#SBATCH --job-name=absflux0104
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=08:00:00
#SBATCH --requeue
set -uo pipefail
: "${R:?}" "${PER:?}"
source ~/env.sh; cd ~/roman-mast-tools
i0=$(( SLURM_ARRAY_TASK_ID * PER + 2 )); i1=$(( i0 + PER - 1 ))
sed -n "${i0},${i1}p" $R/tasks.csv | while IFS=, read lab vis exp sca std filt; do
  [ -f $R/01009/exposures/$lab/${lab}_summary.csv ] && { echo "skip $lab"; continue; }
  echo "[$(date -u +%T)] $lab SCA $sca ($std $filt)"
  roman-phot --config $R/config.ini --visit-id $vis --exposure $exp --scas $sca \
      --no-zp-correction --crowdphot auto --gaia --workers 1 < /dev/null || echo "FAIL $lab"
done
