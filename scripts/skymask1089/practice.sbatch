#!/bin/bash
#SBATCH -p mem-lg
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=110G
#SBATCH --time=24:00:00
#SBATCH --array=0-11
#SBATCH -J halomatch1089
#SBATCH -o /mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01089/analysis/skymask_pilot/practice-%A_%a.out
# 1089 EP9 P2: --halo-exclude x3.5 + --halo-match on three bright stars, F062/F106,
# vs plain --sky overlap. 25' boxes, MAST L2 as-is (no star correction).
cd /home/mrizzo/roman-mast-tools
source ~/env.sh
STARS=("orig 316.2348083 43.9292111" "A 315.60271 44.79066" "B 315.54025 44.41006")
i=$SLURM_ARRAY_TASK_ID
read name ra dec <<< "${STARS[$((i / 4))]}"
F=(F062 F106); f=${F[$(( (i / 2) % 2 ))]}
M=(base match35); m=${M[$((i % 2))]}
extra="--sky overlap"
[ "$m" = match35 ] && extra="--sky overlap --sky-mask-stars 50 --halo-exclude --halo-exclude-factor 3.5 --halo-match"
S=/tmp/halomatch_${SLURM_ARRAY_JOB_ID}_${i}; mkdir -p $S
roman-mosaic --program 1089 --execution-plan 9 --pass 2 --group-by filter --optical-element $f \
  --destripe $extra --grid-from roman-grids/p01089_ep9p2_full.json \
  --near $ra $dec --box 25 25 --workers 8 --scratch-dir $S \
  --out-dir /mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01089/mosaics/skymask_practice/$name/$m && ok=DONE || ok=FAILED
rm -rf $S; echo "$(date) $ok $name $f $m"
