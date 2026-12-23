#!/bin/bash
# PID 1084 stage 4a: one mosaic per filter epoch (plan × filter, scripts/epoch1084/epochs.txt), with the recipe of the
# full satjump mosaics (notes/mosaic_1084_full_satjump_2026-12-12.md) on the same 12-10 grid, so pixel (x, y) is the same
# sky as in the deep catalogue. The self-cal pattern is REUSED from the deep run (--selfcal-from; F087 has none, as in the deep run).
# Submitted by scripts/paper1084/make_catalog_v2.sh stage4 with --array=1-24 and env E (output root).
set -euo pipefail
cd /home/mrizzo/roman-mast-tools
source ~/env.sh >/dev/null 2>&1 || true
export MAST_API_TOKEN="$(cat mast_api_token.txt)" ROMAN_PHOT_ENV=$HOME/env.sh
R=/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01084; O=$R/mosaics_full_satjump_20261212
read PLAN FILT <<< "$(grep -v '^#' scripts/epoch1084/epochs.txt | sed -n ${SLURM_ARRAY_TASK_ID}p)"
OUT=$E/plan$PLAN; mkdir -p $OUT
PAT=$(ls -d $O/patterns/filter_${FILT}_n* 2>/dev/null | head -1 || true)
SC=${PAT:+--selfcal-from $PAT}
echo "task $SLURM_ARRAY_TASK_ID: plan $PLAN $FILT -> $OUT  selfcal ${PAT:-none}  $(hostname) $(date -u)"
SCR=/scratch; [ -d $SCR ] || SCR=/tmp
# DUMO=1 in the env adds --dumo (data + dumo, notes/epoch1084_forced_2026-12-18.md)
DU=; [ "${DUMO:-0}" = 1 ] && DU=--dumo
roman-mosaic --program 1084 --execution-plan $((10#$PLAN)) --optical-element $FILT --l2-dir $R/l2 \
  --group-by filter --destripe $SC --sky overlap --sky-anchor plane \
  --saturated-as-jump $DU --no-clean --bin 1 --no-png --no-hips --max-mpix 7000 --tiles full --scratch-dir $SCR --workers 8 \
  --grid-from roman-grids/p01084_20261210.json --out-dir $OUT
echo "done $(date -u)"
