#!/bin/bash
#SBATCH -J hips1089e9
#SBATCH -p cpun-2xlg
#SBATCH -N 1 -n 1 -c 8
#SBATCH --mem=64G
#SBATCH -t 04:00:00
#SBATCH -o _runs/hips1089e9_%j.out
source ~/env.sh; conda activate roman-mast-tools 2>/dev/null
cd /home/mrizzo/roman-mast-tools
D=/mnt/roman-science-east-2/mrizzo/01089/mosaics/ep9_pass1_sky_overlap_plane
for F in F062 F087 F106 F158 F184; do
  roman-hips --workers 8 $D/filter_${F}_n04
done
