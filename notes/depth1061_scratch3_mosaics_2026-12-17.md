# Depth of the 1061 stacked mosaics in `scratch3/mosaics` (2026-12-17)

Question: do the stacked mosaics (F062 n36, F106/F146/F158/F213 n18) reach the depth √N predicts?

```mermaid
flowchart LR
  M[mosaic tiles SCI/ERR/NEXP] --> A[3000 empty r=0.25″ apertures per tile<br/>roman-stack-depth mosaic]
  X[6 single exposures per filter<br/>streamed from MAST] --> B[same apertures on L2 SCAs<br/>roman-stack-depth exposures]
  A & B --> R[roman-stack-depth report<br/>σ(NEXP) vs σ1/√N and vs covering-exposure prediction]
```

## Commands (login node only submitted; SLURM `--partition=$PARTITION`, 1 task, 8 CPUs, 60 G, 3 h / 2 h)
```bash
source ~/env.sh; export MAST_API_TOKEN="$(cat mast_api_token.txt)"
D=s3-nexus/scratch3/mosaics/filter_F158_n18   # repeated for F062_n36 F106_n18 F146_n18 F213_n18
roman-stack-depth mosaic $D --out-dir $D/depth --workers 8                      # jobs 96309-96313
roman-stack-depth exposures s3-nexus/01061/exposures --filter F158 --n-exp 6 \
    --out-dir $D/depth --workers 8                                              # jobs 96314-96318
roman-stack-depth report --out-dir $D/depth
```
Outputs: `<mosaic>/depth/{depth_vs_nexp.csv,depth_vs_nexp.png,depth_money.png}`; logs `_runs/depth1061/`.

## Result (deepest bin, 5σ aperture r=0.25″)
| filter | N | depth AB | gain over 1 exp (mag) | √N expects | measured / predicted noise |
|---|---|---|---|---|---|
| F062 | 36 | 28.24 | 1.77 | 1.95 | 1.17 |
| F106 | 18 | 27.58 | 1.49 | 1.57 | 1.07 |
| F146 | 18 | 28.02 | 1.40 | 1.57 | 1.15 |
| F158 | 18 | 27.57 | 1.47 | 1.57 | 1.09 |
| F213 | 18 | 26.40 | 1.49 | 1.57 | 1.08 |

![F158](figures/depth1061/money_F158.png)
(other filters: `figures/depth1061/money_F*.png`)

- Stacking is close to √N: shortfall 0.08–0.18 mag at the deepest bin, growing with N (noise 1–17 % above prediction). F146 and F062 are worst.
- The >3σ positive tail also grows with N (e.g. F146 1.7 %), consistent with faint undetected sources, as seen on 1084 (notes/deep1deg2_1084_qa_2026-12-11.md).
- Caveat: baseline is only 6 exposures per filter; the point-source (`depth_ps`) column is empty in the deepest bins of several filters, so quote aperture depths.
