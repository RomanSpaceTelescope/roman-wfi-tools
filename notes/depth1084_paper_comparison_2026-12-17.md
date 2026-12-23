# 1084 depth: why arXiv:2612.25342 (PFAC-z8) quotes ~0.7 mag deeper than us (2026-12-17)

> **Superseded in part (2026-12-17 evening):** the ePSF/aperture correction here was built from all bright isolated sources, mostly compact galaxies. Absolute depths and PSF-fit numbers are off by 0.2–0.5 mag. Use notes/depth1084_paper_depths_2026-12-17.md (v2 section).

Paper Table 1, 5σ at the PFAC-z8 position (264.067583, +73.340056): F087 28.2, F106 27.8, F129 28.4, F158 28.9, F184 28.2.
Ours (notes/deep1deg2_1084_qa_2026-12-11.md): F158 ≈ 28.0–28.2 at the same exposure time.

## Their method (as written in the paper)
- Mosaics drizzled by romancal 1.2.0 from L2 (square kernel, pixfrac 1, 0.055″ skycell grid, inverse median-sky-variance weights).
- Per-skycell ePSFs (Anderson & King). Total fluxes from a PSF profile fit. "5σ depths and uncertainties come from the same fit at 400 empty positions".
- The paper does **not** say whether σ is the scatter of the 400 fitted fluxes or their formal error, or how the ePSF is normalised (stamp sum vs total).
- Exposure times at PFAC-z8 match ours for F129 (2.21 h) and F184 (5.39 h), and nearly for F158 (12.2 vs 11.55 h). Our 12-11 deep mosaic has less F087 (0.98 vs 1.31 h) and much less F106 (0.25 vs 1.16 h) there.

## What I ran
```mermaid
flowchart LR
  M[our deep bin1 mosaic<br/>0.11 px, satjump 12-11] --> C[5.5' cut at PFAC-z8<br/>keep NEXP within 15 %]
  C --> E[ePSF: median of 186-626<br/>isolated stars, norm r=1.1"]
  C --> P[400 empty positions<br/>source mask 3σ, dilated 4 px]
  E & P --> F[fit amp + const at fixed centre<br/>11x11 px]
  F --> Cs[C: NMAD of fitted fluxes]
  F --> D[D: formal error, pixel σ, independent]
  D --> DS[D/EE_stamp: PSF normalised to its stamp]
  P --> A[A: r=0.33" apertures (ours), B: r=0.15"]
```
```bash
source ~/env.sh; M=s3-nexus/01084/mosaics_deep1deg2_satjump_20261211
sbatch --partition=$PARTITION --ntasks=1 --cpus-per-task=2 --mem=24G --time=1:00:00 --job-name=dep1084p \
  --output=_runs/depth1084_paper/%j.out \
  --wrap="python -I scripts/depth1084_paper/depth_methods.py $M $M/qa notes/figures/depth1084_paper"   # job 96289, ~3 min
python -I scripts/depth1084_paper/plot_methods.py notes/figures/depth1084_paper/depth_methods.json notes/figures/depth1084_paper/depth_methods.png
```
(The `source` in `--wrap` failed under sh. Harmless here: the job inherited the submitting shell's environment.)

## Result (money plot)
![methods](figures/depth1084_paper/depth_methods.png)

| filter | N | A ours r=0.33″ | B r=0.15″ | C PSF scatter | D PSF formal | D, stamp-normalised | paper |
|---|---|---|---|---|---|---|---|
| F087 | 12 | 27.37 | 27.65 | 27.56 | 27.88 | **28.12** | 28.2 |
| F106 | 3 | 26.60 | 26.95 | 26.89 | 27.23 | 27.44 | 27.8 (4.6× our time) |
| F129 | 27 | 27.61 | 27.83 | 27.77 | 28.10 | **28.34** | 28.4 |
| F158 | 132 | 28.18 | 28.51 | 28.55 | 28.71 | **28.98** | 28.9 |
| F184 | 66 | 27.63 | 27.71 | 27.63 | 27.94 | **28.17** | 28.2 |

The gap of about 0.7 mag splits into three parts:
1. **Real gain from PSF weighting (C − A): +0.2 to +0.37 mag** (0 in F184). An r=0.33″ aperture holds only 57 % of the flux in F158 but all the noise of a big aperture. Our quoted numbers are fair aperture depths but not optimal point-source depths. A PSF-fit depth for us would be F158 ≈ 28.55 at this spot.
2. **Formal error instead of measured scatter (D − C): +0.16 to +0.34 mag.** The resampling correlates pixels: the real scatter of the fits is 1.16–1.37× the formal error. The paper says it scales flux errors to empty-sky noise, so it may have avoided this.
3. **PSF normalised to its stamp rather than to total flux: +0.22 to +0.27 mag.** An 11×11 px (1.2″) stamp holds 78–83 % of the r=1.1″ flux, and even less of the true total.

Steps 2 and 3 together reproduce Table 1 to ≤ 0.08 mag in F087, F129, F158 and F184 on our own data. F087 even matches with 25 % less time than the paper. The data are not deeper; the depth definition is.

## Caveats
- This is a reproduction from the paper's prose. It shows that the paper's numbers follow if both choices 2 and 3 were made. I cannot prove they were (their code is not public), and their 0.055″ drizzle might correlate noise differently.
- F106 is not comparable: our 12-11 deep mosaic has 3 exposures at PFAC-z8. Scaling by √(1.16/0.25) gives honest C ≈ 27.7, close to their 27.8.
- The "total" here is r = 1.1″. True total fluxes would make every depth ~0.05–0.1 mag shallower.
- Our QA apcorr r3/r10 (0.668 in F158, from bright stars) is larger than the ePSF's EE(0.33″)/EE(1.1″) (0.569). This makes A optimistic by ~0.17 mag relative to the ePSF. Worth a follow-up.
