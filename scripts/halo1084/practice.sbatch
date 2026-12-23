#!/bin/bash
#SBATCH -J halo1084
#SBATCH -p mem-big-st
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=400G
#SBATCH --time=12:00:00
#SBATCH --array=0-3
#SBATCH -o /mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01084/analysis/halo1084/practice/slurm-%A_%a.out
# Practice for 1084 bright-star mosaic steps (notes/halo1084_bright_star_steps_2026-12-22.md):
# 12'x12' crops on the production grid around two G~8 stars, raw L2 vs halo-subtracted L2
# (scripts/halo1089/halo_l2.py), same flags as mosaics_full_satjump_20261212 but with the
# production self-cal patterns (--selfcal-from) instead of re-fitting them on a crop.
# Array: 0 = star A F158, 1 = star A F184, 2 = star B F158, 3 = star B F184.
set -euo pipefail
cd /home/mrizzo/roman-mast-tools
source ~/env.sh
conda activate roman-mast-tools 2>/dev/null || true
STARS=("264.961734 72.964733 A" "264.961734 72.964733 A" "266.220285 73.162879 B" "266.220285 73.162879 B")
FILTS=(F158 F184 F158 F184)
NAMES=(F158_n213 F184_n108 F158_n213 F184_n108)
i=$SLURM_ARRAY_TASK_ID
read RA DEC TAG <<< "${STARS[$i]}"; F=${FILTS[$i]}; N=${NAMES[$i]}
R=/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01084
P=$R/mosaics_full_satjump_20261212/patterns/filter_$N
OUT=$R/analysis/halo1084/practice/star${TAG}_$F
mkdir -p $OUT/l2_raw $OUT/l2_halo
SCR=/scratch/halo1084_$SLURM_JOB_ID; mkdir -p $SCR
COMMON="--program 1084 --group-by filter --optical-element $F --destripe --selfcal-from $P \
  --sky overlap --sky-anchor plane --saturated-as-jump --no-clean --bin 1 --no-png \
  --grid-from roman-grids/p01084_20261210.json --near $RA $DEC --box 12 12 \
  --scratch-dir $SCR --workers 8"
# 1. raw crop from the full L2 folder
[ -d $OUT/mosaic_raw ] || roman-mosaic $COMMON --l2-dir $R/l2 --out-dir $OUT/mosaic_raw
# 2. the inputs it used -> symlinks -> halo-subtracted copies (every star with >= 50 sat px)
python - "$OUT" "$R/l2" "$F" <<'EOF'
import sys, os, glob, pandas as pd
out, l2, f = sys.argv[1:]
csv = glob.glob(f'{out}/mosaic_raw/**/mosaic_inputs.csv', recursive=True)[0]
t = pd.read_csv(csv, dtype={'visit_id': str})
n = 0
for r in t.itertuples():
    name = f'r{r.visit_id}_{int(r.exposure):04d}_wfi{int(r.in_sca):02d}_{f.lower()}_cal.asdf'
    src = os.path.join(l2, name); dst = os.path.join(out, 'l2_raw', name)
    if os.path.exists(src) and not os.path.exists(dst):
        os.symlink(src, dst); n += 1
print(f'{len(t)} inputs, {n} new links')
EOF
python scripts/halo1089/halo_l2.py $OUT/l2_raw $OUT/l2_halo --min-sat 50 --workers 14
# 3. halo crop
[ -d $OUT/mosaic_halo ] || roman-mosaic $COMMON --l2-dir $OUT/l2_halo --out-dir $OUT/mosaic_halo
rm -rf $SCR
echo DONE
