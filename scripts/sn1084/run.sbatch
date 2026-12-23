#!/bin/bash
#SBATCH -J sn1084lc
#SBATCH -c 8
#SBATCH --mem=60G
#SBATCH -t 01:30:00
#SBATCH -o _runs/sn1084/lc_%j.out
source ~/env.sh; conda activate roman-mast-tools 2>/dev/null
cd /home/mrizzo/roman-mast-tools
R=/mnt/smdc-rom-com-ops/rrn-ops/mrizzo
SN_CTL=_runs/sn1084/control/sn1084_diff_lightcurves.csv SN_CTL_STARS=_runs/sn1084/control_stars/sn1084_diff_lightcurves.csv python -I scripts/sn1084/sn_lc_cutouts.py alerts.csv s3-nexus/01084/mosaics_epochs_satjump_20261218 \
  $R/01084/analysis/ice_v5/catalogs/lc1084_epochs_ice.parquet \
  $R/01084/analysis/ice_v5/catalogs/full1084_forced_5band_v2_ice.parquet notes/figures/sn1084_lc
