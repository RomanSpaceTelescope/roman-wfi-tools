#!/bin/bash
#SBATCH -p mem-lg
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=110G
#SBATCH --time=24:00:00
#SBATCH --array=0-3
#SBATCH -J skymask1089
#SBATCH -o /mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01089/analysis/skymask_pilot/slurm-%A_%a.out
# 1089 EP9 P2 box round the 21:04:56 +43:55:45 star: --sky overlap with and without
# --sky-mask-stars, F062/F106, MAST L2 as-is (no star correction).
cd /home/mrizzo/roman-mast-tools
source ~/env.sh
F=(F062 F062 F106 F106 F062 F106 F062 F106 F062 F106 F062 F106 F062 F106 F062 F106 F062 F106 F062 F106 F062 F106 F062 F106 F062 F106); M=(nomask mask nomask mask halo halo halo25 halo25 match match keep keep matchhalo matchhalo halofill halofill halofill4 halofill4 blend25 blend25 blend4 blend4 rblend25 rblend25 match25 match25)
f=${F[$SLURM_ARRAY_TASK_ID]}; m=${M[$SLURM_ARRAY_TASK_ID]}
SKY="--sky overlap"; case $m in match) SKY="--sky match";; keep) SKY="--sky keep";; matchhalo) SKY="--sky match --sky-mask-stars 50 --halo-exclude --halo-exclude-factor 2.5";; esac
extra=""; [ "$m" = mask ] && extra="--sky-mask-stars 50"; [ "$m" = halo ] && extra="--sky-mask-stars 50 --halo-exclude"; [ "$m" = halo25 ] && extra="--sky-mask-stars 50 --halo-exclude --halo-exclude-factor 2.5 --no-halo-fill"; [ "$m" = halofill ] && extra="--sky-mask-stars 50 --halo-exclude --halo-exclude-factor 2.5 --halo-fill"; [ "$m" = halofill4 ] && extra="--sky-mask-stars 50 --halo-exclude --halo-exclude-factor 4 --halo-fill"; [ "$m" = blend25 ] && extra="--sky-mask-stars 50 --halo-exclude --halo-exclude-factor 2.5 --halo-blend"; [ "$m" = blend4 ] && extra="--sky-mask-stars 50 --halo-exclude --halo-exclude-factor 4 --halo-blend"; [ "$m" = rblend25 ] && extra="--sky-mask-stars 50 --halo-exclude --halo-exclude-factor 2.5 --halo-blend"; [ "$m" = match25 ] && extra="--sky-mask-stars 50 --halo-exclude --halo-exclude-factor 2.5 --halo-match"; extra="$SKY $extra"
S=/tmp/skymask_${SLURM_ARRAY_JOB_ID}_${SLURM_ARRAY_TASK_ID}; mkdir -p $S
roman-mosaic --program 1089 --execution-plan 9 --pass 2 --group-by filter --optical-element $f \
  --destripe $extra --grid-from roman-grids/p01089_ep9p2_full.json \
  --near 316.2348083 43.9292111 --box 20 20 --workers 8 --scratch-dir $S \
  --out-dir /mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01089/mosaics/skymask_pilot/$m && ok=DONE || ok=FAILED
rm -rf $S; echo "$(date) $ok $f $m"
