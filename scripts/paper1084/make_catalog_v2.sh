#!/bin/bash
# PID 1084 full-field F158 catalogue v2, end to end on SLURM (notes/catalog1084_v2_shapes_2026-12-18.md, "Replicate").
#   stage1: F158 detection (2σ / SNR 3) + forced 5-band photometry               -> $B/forced/full1084_forced_5band.parquet
#   stage2: adaptive-moment shapes -> forced photometry with Kron for the resolved point class -> Kron-corrected merge
#                                                                                -> $B/forced_v2/full1084_forced_5band_v2.parquet
#   stage3: completeness (injection, same detection) + checks + figures + paper figure
#   stage4: one mosaic per filter epoch (24, same grid/recipe) -> forced photometry at the v2 positions in each epoch
#           -> $E/lc1084_epochs.parquet (light curves) + epoch flux-scale and repeatability figures
# Run each stage after the previous one has finished:  bash scripts/paper1084/make_catalog_v2.sh stage1|stage2|stage3|stage4
# Optional env: TAG (default 20261218) names the output folders; PARTITION comes from ~/env.sh (cpun-2xlg).
set -e
cd "$(dirname "$0")/../.."
source ~/env.sh >/dev/null 2>&1; export MAST_API_TOKEN="$(cat mast_api_token.txt)"
TAG=${TAG:-20261218}
R=/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01084
M=$R/mosaics_full_satjump_20261212                       # full satjump mosaics, one 0.11" grid for all 5 bands
B=$R/mosaic_phot/full_ds2snr3_$TAG                       # this catalogue
OLD=$R/mosaic_phot/full_20261217/forced/full1084_forced_5band.parquet   # default-setting catalogue (for new_vs_default)
EP=notes/figures/depth1084_stack                         # stellar ePSFs + STPSF EE + v2 depth law
DETARGS="--det-sigma 2 --det-sigma-extended 2 --snr-threshold 3"
KCORR=0.115                                              # Kron light deficit from injected galaxies
C=$R/mosaic_phot/completeness_$TAG/ds2snr3
FIGC=notes/figures/completeness1084_ds2snr3; FIGV=notes/figures/catalog1084_v2
mkdir -p _runs/full1084phot _runs/compl1084 $B $FIGC $FIGV
P="--partition=$PARTITION --ntasks=1"
case "$1" in
stage1)
  printf '[paths]\noutput_root = %s/\n' $B > $B/config.ini
  J1=$(sbatch --parsable $P --cpus-per-task=36 --mem=170G --time=8:00:00 -J det1084 -o _runs/full1084phot/det-%j.out \
       --wrap "roman-phot --config $B/config.ini --mosaic-dir $M/filter_F158_n213 --workers 24 $DETARGS")
  DET=$B/01084/mosaic_phot/filter_F158_n213 OUT=$B/forced FIG=notes/figures/phot1084full_ds2snr3 \
    bash scripts/phot1084full/run_forced.sh $J1
  echo "stage1: detection $J1 (+ forced array and merge above)";;
stage2)
  CAT=$B/forced/full1084_forced_5band.parquet; SD=$B/shapes; mkdir -p $SD $B/forced_v2
  J1=$(sbatch --parsable --array=1-162%60 $P --cpus-per-task=1 --mem=16G --time=1:00:00 -J shp1084 -o _runs/full1084phot/shape-%A_%a.out \
       --wrap "python scripts/phot1084full/shapes_full.py $M $CAT $SD --task \$SLURM_ARRAY_TASK_ID")
  J2=$(sbatch --parsable --dependency=afterok:$J1 $P --cpus-per-task=4 --mem=120G --time=1:00:00 -J mshp1084 -o _runs/full1084phot/mshape-%j.out \
       --wrap "python scripts/phot1084full/merge_shapes.py $CAT $SD $OLD")
  J3=$(sbatch --parsable --dependency=afterok:$J2 --array=1-162%40 $P --cpus-per-task=2 --mem=32G --time=2:00:00 -J fv2_1084 \
       -o _runs/full1084phot/forcedv2-%A_%a.out \
       --wrap "python scripts/phot1084full/forced_full.py $M $B/01084/mosaic_phot/filter_F158_n213 $EP $M/exptime_maps $B/forced_v2 \
               --task \$SLURM_ARRAY_TASK_ID --shapes ${CAT%.parquet}_v2.parquet")
  J4=$(sbatch --parsable --dependency=afterany:$J3 $P --cpus-per-task=4 --mem=160G --time=2:00:00 -J mv2_1084 -o _runs/full1084phot/mergev2-%j.out \
       --wrap "python scripts/phot1084full/merge_full.py $B/forced_v2 $EP/stpsf_ee.json --kron-corr $KCORR && \
               python scripts/phot1084full/merge_shapes.py $B/forced_v2/full1084_forced_5band.parquet $SD $OLD")
  echo "stage2: shapes $J1, merge $J2, forced --shapes $J3, merge (Kron corr $KCORR) $J4";;
stage3)
  V2=$B/forced_v2/full1084_forced_5band_v2.parquet; mkdir -p $C
  # 2 seeds × 26 depth-stratified tiles × 500 fakes, same detection options; fakes avoid this catalogue's detections
  OUT=$C CAT=$B/forced/full1084_forced_5band.parquet DETARGS="$DETARGS" NOANA=1 FIG=$FIGC \
    bash scripts/completeness1084/run.sh | tee /tmp/run_$$.txt
  JS=$(grep -o "seeds[:0-9]*" /tmp/run_$$.txt | sed 's/seeds//')
  # forced photometry of the fakes + completeness analysis (run_forced_inj.sh lists tiles from truth.csv: submit it after the seeds)
  J5=$(sbatch --parsable --dependency=afterok$JS $P --cpus-per-task=1 --mem=4G --time=0:10:00 -J finjsub -o _runs/compl1084/finjsub-%j.out \
       --wrap "OUT=$C CAT=$V2 FIG=$FIGC bash scripts/completeness1084/run_forced_inj.sh")
  # checks and figures that need only the catalogue
  J6=$(sbatch --parsable $P --cpus-per-task=4 --mem=120G --time=1:00:00 -J figs1084 -o _runs/full1084phot/figs-%j.out \
       --wrap "python scripts/completeness1084/new_sources_check.py $V2 $OLD $FIGC && \
               python scripts/completeness1084/cutouts_rgb.py $M $V2 $OLD $FIGC && \
               python scripts/phot1084full/plots_v2.py $V2 $B/forced/full1084_forced_5band.parquet $FIGV && \
               python scripts/paper1084/pick_cutouts.py $M $V2 $FIGV/cutout_candidates.csv")
  echo "stage3: completeness seeds$JS, fakes forced + analysis submitted by $J5, checks/figures/pick $J6"
  echo "then: python scripts/paper1084/fig_catalog_money.py $M $V2 $C/recovered.csv $FIGC/completeness_table.csv $M/exptime_maps \\"
  echo "        $FIGV/fig_catalog_money.png --centres \"\$(tail -1 _runs/full1084phot/pick-*.out | sed 's/--centres //')\"   (sbatch, 4 CPU, 120 GB)";;
stage4)
  # needs stage2 (v2 catalogue). Epoch mosaics: same recipe as the deep ones, deep self-cal patterns reused (notes/epoch1084_forced_2026-12-18.md)
  E=$R/mosaics_epochs_satjump_$TAG; FIGE=notes/figures/epoch1084; mkdir -p $E $FIGE _runs/epoch1084
  NE=$(grep -vc '^#' scripts/epoch1084/epochs.txt)
  J1=$(sbatch --parsable --array=1-$NE%6 --partition=mem-big-st --ntasks=1 --cpus-per-task=16 --mem=300G --time=48:00:00 \
       -J epm1084 -o _runs/epoch1084/mosaic-%A_%a.out --export=ALL,E=$E scripts/epoch1084/epoch_mosaics.sbatch)
  J2=$(sbatch --parsable --dependency=afterany:$J1 $P --cpus-per-task=1 --mem=4G --time=0:20:00 -J epsub1084 \
       -o _runs/epoch1084/submit-%j.out --wrap "E=$E B=$B FIG=$FIGE bash scripts/epoch1084/submit_forced.sh")
  echo "stage4: epoch mosaics $J1 ($NE filter epochs), forced photometry + light curves submitted by $J2";;
*) echo "usage: $0 stage1|stage2|stage3|stage4"; exit 1;;
esac
