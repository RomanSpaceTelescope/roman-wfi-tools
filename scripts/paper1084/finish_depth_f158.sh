#!/bin/bash
# Last step of make_depths.sh (login node, < 1 min): spectroscopy footprints onto the v2 F158 layers, then the figure.
set -e
cd "$(git rev-parse --show-toplevel)"; source ~/env.sh
R=/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01084; NPZ=$R/mosaics_full_satjump_20261212/depth_v2/fig_depth_F158_layers.npz
O=$R/spec_overlap; T=_scratch/spec1084/all.csv
python scripts/paper1084/fig_depth_f158_addfoot.py $NPZ p1084_prism $R/prism/prism_sca_footprints.csv --program 1084 --element PRISM --times $T
for p in 1088 1033; do for e in grism prism; do
  python scripts/paper1084/fig_depth_f158_addfoot.py $NPZ p${p}_$e $O/${e}_sca_footprints.csv --program $p --element ${e^^} --times $T
done; done
# v2 depths reach ~28.7 in F158: add a 28.5 contour
echo '{"depth": {"levels": [27.0, 27.5, 28.0, 28.5], "colors": ["#f9a825", "#f46d43", "#c51b1b", "#6a0d0d"], "lw": 1.2}}' > _runs/depth1084_stack/f158_style_v2.json
python scripts/paper1084/fig_depth_f158_plot.py $NPZ DeepField1084/figures/fig_depth_F158 _runs/depth1084_stack/f158_style_v2.json
