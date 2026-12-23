#!/bin/bash
# Remake every PID 1084 paper depth product, as one SLURM chain. Run from the repo root on the login node:
#   bash scripts/paper1084/make_depths.sh            # full chain (skycell checks → block QA → law → maps → figures)
#   bash scripts/paper1084/make_depths.sh --maps     # new epoch, same PSF/noise: exposure-time maps → maps → figures only
# Method, results and caveats: notes/depth1084_paper_depths_2026-12-17.md (v2 section).
#
#  [1] cells_array.sh   x5  stellar ePSF + ours vs MAST L3 at 600 empty positions  (scripts/depth1084_stack/compare_cell.py)
#  [2] qa_v2_array.sh   x5  block depths, aperture + PSF fit, local background       (scripts/depth1084_stack/qa_blocks_v2.py)
#  [3] paper_depths_v2.py   law m5(t) = m1h + s log t per filter → paper_depth_table_v2.csv
#  [4] depth_maps_v2.sh     full-field depth maps from the laws (aperture + PSF)    (scripts/depth1084/depth_contours_t.py --law)
#  [5] fig_depth_law.py, fig_depth_area.py, fig_depth_f158_prep.py → DeepField1084/figures/
#  [6] by hand, login node, seconds: footprints + plot of the F158 map (printed at the end)
# --maps also needs the exposure-time maps rebuilt first (scripts/depth1084/exptime_map.py; see notes/exptime_map_1084_2026-12-10.md).
set -e
cd "$(git rev-parse --show-toplevel)"
source ~/env.sh; export MAST_API_TOKEN="$(cat mast_api_token.txt)"
R=/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01084
MD=$R/mosaics_deep1deg2_satjump_20261211; MF=$R/mosaics_full_satjump_20261212; D=notes/figures/depth1084_stack
L=_runs/depth1084_stack; mkdir -p $L
S="sbatch --parsable --partition=$PARTITION --ntasks=1"
dep() { [ -n "$1" ] && echo "--dependency=afterok:$1"; }
J3=""
if [ "$1" != "--maps" ]; then
  J0=$($S --cpus-per-task=4 --mem=16G --time=1:00:00 -J stpsfee -o $L/stpsf-%j.out \
       --wrap="python -I scripts/depth1084_stack/stpsf_wings.py $D/stpsf_ee.json")
  J1=$($S $(dep $J0) --array=0-4 --cpus-per-task=4 --mem=120G --time=2:00:00 -J dcell1084 -o $L/cells-%A_%a.out scripts/depth1084_stack/cells_array.sh)
  J2=$($S $(dep $J1) --array=0-4 --cpus-per-task=4 --mem=48G --time=6:00:00 -J qav2_1084 -o $L/qav2-%A_%a.out scripts/depth1084_stack/qa_v2_array.sh)
  J3=$($S $(dep $J2) --cpus-per-task=2 --mem=16G --time=0:30:00 -J law1084 -o $L/law-%j.out \
       --wrap="python -I scripts/depth1084_stack/paper_depths_v2.py $MD/qa_v2 $MD/exptime_maps $D $D")
  echo "stpsf=$J0 cells=$J1 qa=$J2 law=$J3"
fi
J4=$($S $(dep $J3) --cpus-per-task=4 --mem=64G --time=1:00:00 -J dmapv2 -o $L/dmapv2-%j.out scripts/paper1084/depth_maps_v2.sh)
J5=$($S --dependency=afterok:$J4 --cpus-per-task=2 --mem=16G --time=0:30:00 -J figarea2 -o $L/figarea2-%j.out \
     --wrap="python scripts/paper1084/fig_depth_area.py $MF/depth_v2 DeepField1084/figures/fig_depth_area $MF/depth_v2_psf && \
             python -I scripts/paper1084/fig_depth_law.py $MD/qa_v2 $MD/exptime_maps $D DeepField1084/figures/fig_depth_law")
J6=$($S --dependency=afterok:$J4 --cpus-per-task=4 --mem=64G --time=1:00:00 -J figf158v2 -o $L/figf158v2-%j.out \
     --wrap="python scripts/paper1084/fig_depth_f158_prep.py $MF/filter_F158_n213 $MF/depth_v2/depth5_F158_bin8.fits \
             $MF/depth_v2/area_deg2_deeper_than_F158.json $MF/depth_v2/fig_depth_F158_layers.npz $MF/exptime_maps $R/prism/prism_sca_footprints.csv 2")
echo "maps=$J4 area+law figs=$J5 f158 prep=$J6"
echo "When $J6 is done, run: bash scripts/paper1084/finish_depth_f158.sh"
