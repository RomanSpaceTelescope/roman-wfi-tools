#!/bin/bash
#SBATCH -J sn1084cs
#SBATCH -c 8
#SBATCH --mem=60G
#SBATCH -t 03:00:00
#SBATCH -o _runs/sn1084/cs_%j.out
source ~/env.sh; conda activate roman-mast-tools 2>/dev/null
cd /home/mrizzo/roman-mast-tools
R=/mnt/smdc-rom-com-ops/rrn-ops/mrizzo; C=$R/01084/analysis/ice_v5/catalogs
python -I scripts/sn1084/make_control_stars.py alerts.csv $C/full1084_forced_5band_v2_ice.parquet _runs/sn1084/control_stars.csv 6
SN_CTL=_runs/sn1084/control/sn1084_diff_lightcurves.csv python -I scripts/sn1084/sn_lc_cutouts.py _runs/sn1084/control_stars.csv \
  s3-nexus/01084/mosaics_epochs_satjump_20261218 $C/lc1084_epochs_ice.parquet $C/full1084_forced_5band_v2_ice.parquet _runs/sn1084/control_stars
