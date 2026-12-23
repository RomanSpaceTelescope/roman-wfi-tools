#!/bin/bash
# Per-band forced-photometry completeness: inject F087/F106/F129/F184 fakes at the F158 fake positions of each
# ds2snr3 run, run forced_full.py with F158 = that run's injected mosaic + detection, merge, analyse.
# Usage (repo root): bash scripts/completeness1084/run_band_inj.sh
set -e
cd "$(dirname "$0")/../.."
source ~/env.sh >/dev/null 2>&1; export MAST_API_TOKEN="$(cat mast_api_token.txt)"
R=/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01084; M=$R/mosaics_full_satjump_20261212
C=$R/mosaic_phot/completeness_20261218/ds2snr3; OUT=${OUT:-$R/mosaic_phot/completeness_20261218/bands}
EP=notes/figures/depth1084_stack; FIG=${FIG:-notes/figures/completeness1084_bands}
mkdir -p _runs/compl1084 $OUT
LIST=$OUT/forced_tasks.txt; : > $LIST
for S in 1 2; do
  RUN=$C/run$S; B=$OUT/run$S; mkdir -p $B/mroot $B/forced
  ln -sfn $RUN/filter_F158_n213 $B/mroot/filter_F158_n213
  for b in filter_F087_n12 filter_F106_n24 filter_F129_n48 filter_F184_n108; do ln -sfn $B/$b $B/mroot/$b; done
  for T in $(python -c "import pandas as pd;print(' '.join(sorted(pd.read_csv('$RUN/truth.csv').tile.unique())))"); do echo "$S $T" >> $LIST; done
done
N=$(wc -l < $LIST)
J0=$(sbatch --parsable --array=1-2 --partition=$PARTITION --ntasks=1 --cpus-per-task=4 --mem=48G --time=2:00:00 \
     -J binj1084 -o _runs/compl1084/binj-%A_%a.out \
     --wrap "S=\$SLURM_ARRAY_TASK_ID; for b in F087 F106 F129 F184; do \
             python scripts/completeness1084/inject_band.py $M $EP $C/run\$S $OUT/run\$S --band \$b --seed \$S || exit 1; done")
J1=$(sbatch --parsable --dependency=afterok:$J0 --array=1-$N%40 --partition=$PARTITION --ntasks=1 --cpus-per-task=2 --mem=32G --time=1:30:00 \
     -J bfrc1084 -o _runs/compl1084/bforced-%A_%a.out \
     --wrap "set -- \$(sed -n \${SLURM_ARRAY_TASK_ID}p $LIST); S=\$1; T=\$2; \
             python scripts/phot1084full/forced_full.py $OUT/run\$S/mroot $C/run\$S/out/01084/mosaic_phot/filter_F158_n213 $EP $M/exptime_maps $OUT/run\$S/forced --tile \$T")
J2=$(sbatch --parsable --dependency=afterany:$J1 --partition=$PARTITION --ntasks=1 --cpus-per-task=4 --mem=64G --time=1:00:00 \
     -J bana1084 -o _runs/compl1084/bana-%j.out \
     --wrap "for S in 1 2; do python scripts/phot1084full/merge_full.py $OUT/run\$S/forced $EP/stpsf_ee.json --kron-corr 0.115; done && \
             python scripts/completeness1084/analyse_band.py $OUT $M/exptime_maps $EP/paper_depth_table_v2.csv $FIG")
echo "inject $J0, forced array $J1 ($N tasks), merge+analysis $J2"
