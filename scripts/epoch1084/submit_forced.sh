#!/bin/bash
# PID 1084 stage 4b (runs after every epoch mosaic): list (epoch, tile) pairs that hold any epoch data, submit forced
# photometry at the deep v2 catalogue positions as one array, then per-epoch merges and the light-curve table + figures.
# env: E (epoch mosaics root), B (deep catalogue folder), FIG.
set -e
cd /home/mrizzo/roman-mast-tools
source ~/env.sh >/dev/null 2>&1; export MAST_API_TOKEN="$(cat mast_api_token.txt)"
R=/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01084; M=$R/mosaics_full_satjump_20261212
EP=notes/figures/depth1084_stack; V2=$B/forced_v2/full1084_forced_5band_v2.parquet
DET=$B/01084/mosaic_phot/filter_F158_n213; SHP=$B/forced/full1084_forced_5band_v2.parquet
TL=$E/forced_tasks.txt; : > $TL
for PD in $E/plan*/; do
  BANDS=$(cd $PD && ls -d filter_F*_n* 2>/dev/null | sed 's/filter_//' | sort -t_ -k1,1 -r | paste -sd,)   # F184,F158,... F158 order irrelevant with --ref-cat
  [ -z "$BANDS" ] && { echo "no mosaics in $PD"; continue; }
  ls $PD/filter_*/tiles/*.fits | sed 's#.*/##; s/\.fits//; s/.*_\(x[0-9]*y[0-9]*\).*/\1/' | sort -u | \
    while read T; do echo "$PD $BANDS $T" >> $TL; done
done
N=$(wc -l < $TL); echo "$N epoch×tile tasks -> $TL"
J1=$(sbatch --parsable --array=1-$N%60 --partition=$PARTITION --ntasks=1 --cpus-per-task=2 --mem=32G --time=2:00:00 \
     -J fep1084 -o _runs/epoch1084/forced-%A_%a.out \
     --wrap "set -- \$(sed -n \${SLURM_ARRAY_TASK_ID}p $TL); PD=\$1; BANDS=\$2; T=\$3; \
             python scripts/phot1084full/forced_full.py \$PD $DET $EP $M/exptime_maps \$PD/forced --tile \$T --bands \$BANDS \
               --ref-root $M --ref-cat $V2 --shapes $SHP")
J2=$(sbatch --parsable --dependency=afterany:$J1 --partition=$PARTITION --ntasks=1 --cpus-per-task=4 --mem=120G --time=3:00:00 \
     -J lcep1084 -o _runs/epoch1084/merge-%j.out \
     --wrap "for PD in $E/plan*/; do [ -d \$PD/forced ] && python scripts/phot1084full/merge_full.py \$PD/forced $EP/stpsf_ee.json \
               --kron-corr 0.115 --name epoch_forced.parquet; done; \
             python scripts/epoch1084/epoch_lc.py $E $V2 $FIG")
echo "stage4b: forced array $J1 ($N tasks), merges + light curves $J2"
