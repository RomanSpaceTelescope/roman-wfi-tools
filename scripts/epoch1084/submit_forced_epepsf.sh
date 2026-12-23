#!/bin/bash
# PID 1084: pilot of epoch forced photometry with the epoch's OWN ePSF (scripts/epoch1084/epoch_epsf.py), on the tiles that
# every plan covers. Same forced_full.py / merge_full.py as submit_forced.sh; only --epsf-dir changes
# ($E/epsf_epoch/planNN/epsf holds epsf_<cell>_<band>.npz + stpsf_ee.json) and the output goes to planNN/forced_epepsf.
# env: B (deep catalogue folder, as in submit_forced.sh), E (epoch mosaics root).  Usage: B=... E=... bash submit_forced_epepsf.sh [NPLAN_MIN=10]
set -e
cd /home/mrizzo/roman-mast-tools
source ~/env.sh >/dev/null 2>&1; export MAST_API_TOKEN="$(cat mast_api_token.txt)"
R=/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01084; M=$R/mosaics_full_satjump_20261212
V2=$B/forced_v2/full1084_forced_5band_v2.parquet
DET=$B/01084/mosaic_phot/filter_F158_n213; SHP=$B/forced/full1084_forced_5band_v2.parquet
NMIN=${1:-10}
TL=$E/forced_tasks_epepsf.txt
awk '{print $3}' $E/forced_tasks.txt | sort | uniq -c | awk -v n=$NMIN '$1>=n{print $2}' > $E/pilot_tiles.txt
awk 'NR==FNR{t[$1]=1; next} ($3 in t)' $E/pilot_tiles.txt $E/forced_tasks.txt > $TL
N=$(wc -l < $TL); echo "$N pilot tasks -> $TL"
J1=$(sbatch --parsable --array=1-$N%60 --partition=$PARTITION --ntasks=1 --cpus-per-task=2 --mem=32G --time=2:00:00 \
     -J fepep1084 -o _runs/epoch1084/forcedep-%A_%a.out \
     --wrap "set -- \$(sed -n \${SLURM_ARRAY_TASK_ID}p $TL); PD=\$1; BANDS=\$2; T=\$3; PN=\$(basename \$PD); \
             python scripts/phot1084full/forced_full.py \$PD $DET $E/epsf_epoch/\$PN/epsf $M/exptime_maps \$PD/forced_epepsf --tile \$T --bands \$BANDS \
               --ref-root $M --ref-cat $V2 --shapes $SHP")
J2=$(sbatch --parsable --dependency=afterany:$J1 --partition=$PARTITION --ntasks=1 --cpus-per-task=4 --mem=120G --time=2:00:00 \
     -J mgep1084 -o _runs/epoch1084/mergeep-%j.out \
     --wrap "for PD in $E/plan*/; do [ -d \$PD/forced_epepsf ] && python scripts/phot1084full/merge_full.py \$PD/forced_epepsf notes/figures/depth1084_stack/stpsf_ee.json \
               --kron-corr 0.115 --name epoch_forced.parquet; done")
echo "forced array $J1 ($N tasks), merge $J2"
