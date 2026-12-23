#!/bin/bash
#SBATCH --job-name=vega-chain
#SBATCH --partition=mem-lg
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=4:00:00
#SBATCH --output=_runs/vega1085/chain_%j.out
# PID 1085 Vega: every analysis + money-plot step, all filters in scripts/vega1085/common.py
# (order matters: edges -> dispersion refit -> spectra on the refit scale -> products)
set -e
cd /home/mrizzo/roman-mast-tools
source ~/env.sh                     # STPSF_PATH: per-SCA throughput
O=/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01085/analysis/vega_grating
F=notes/figures/vega1085
S=scripts/vega1085
echo "== platescale";          python $S/platescale.py $O
echo "== analyze tmpl (edges)"; mv -f $O/dispersion_refit.json $O/dispersion_refit_prev.json 2>/dev/null || true
python $S/analyze.py $O $F --mode tmpl > /dev/null
echo "== refit dispersion";    python $S/refit_dispersion.py $O $F
echo "== analyze tmpl, lin";   python $S/analyze.py $O $F --mode tmpl | tail -5; python $S/analyze.py $O $F --mode lin | tail -2
echo "== money tmpl";          python $S/money.py $O $F tmpl
echo "== distortion";          python $S/distortion_money.py $O $F tmpl
echo "== edge λ vs SCA";       python $S/edges_lambda_vs_sca.py $O $F; python $S/edges_lambda_fpa.py $O $F
echo "== contrast (tmpl)";     python $S/contrast.py $O $F
echo "== trace width";         python $S/trace_width.py $O $F | tail -40
echo "== matched (mf_glow)";   python $S/matched_extract.py $O $F
echo "== money mf_glow";       python $S/money_glow.py $O $F; python $S/money_contrast_glow.py $O $F
echo "== eta power law";       python $S/eta_powerlaw.py $O $F
echo "== done"
