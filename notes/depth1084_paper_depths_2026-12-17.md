# 1084 paper depths: a defensible, cheap recipe (2026-12-17)

Goal: depth numbers for the 1084 paper that are fair, defendable, quick, and easy to redo when the next epoch arrives.
Follows notes/depth1084_stack_vs_l3_2026-12-17.md (F158 skycell test). No numbers from other papers are used.

## Recipe
```mermaid
flowchart TD
  QA[QA blocks of the deep mosaic<br/>512x512 px, r=0.33'' random apertures] --> FIX[re-base on ePSF EE + STPSF total]
  CELL[one skycell per filter: ours vs MAST L3<br/>same 600 empty positions] --> FIX
  CELL --> DPSF[d_psf = PSF-fit depth − aperture depth]
  CELL --> CHK[ours − L3: is our stack fair?]
  ST[STPSF EE(1.1'')/EE(6'')] --> FIX
  FIX --> LAW[fit m5(t) = m1h + s log t per filter]
  EXP[exposure-time maps bin8] --> MAP[depth map = law(t)]
  LAW --> MAP --> AREA[area vs depth, median, 16-84 %]
  DPSF --> AREA
  NEW[(next epoch)] -.->|rebuild exptime map only, 3 min| EXP
```

## Commands
```bash
source ~/env.sh; export MAST_API_TOKEN="$(cat mast_api_token.txt)"
# skycell checks F087 (261p72x38y70, the one F087 L3 near the deep area), F106/F129/F184 (261p72x37y67); F158 = job 96296
sbatch --partition=$PARTITION --array=0-3 --ntasks=1 --cpus-per-task=4 --mem=64G --time=2:00:00 --job-name=dcell1084 \
  --output=_runs/depth1084_stack/cells-%A_%a.out scripts/depth1084_stack/cells_array.sh          # 96319, 10-25 min each
# STPSF encircled energy per filter (WFI01 centre, 12'' field, oversample 4)
sbatch --partition=$PARTITION --ntasks=1 --cpus-per-task=4 --mem=16G --time=1:00:00 --job-name=stpsfee \
  --output=_runs/depth1084_stack/stpsf-%j.out \
  --wrap="python -I scripts/depth1084_stack/stpsf_wings.py notes/figures/depth1084_stack/stpsf_ee.json"   # 96320
# law + table + figure (1.5 min, login node)
M=s3-nexus/01084/mosaics_deep1deg2_satjump_20261211
python -I scripts/depth1084_stack/paper_depths.py $M/qa $M/exptime_maps notes/figures/depth1084_stack notes/figures/depth1084_stack
```
`compare_cell.py` now uses the romancal drizzle only where the cell exists (F158). Figure: area curves thinned to 2000 points (the full
curves OOM-killed the login-node plot), and exposure-time pixels below one 294 s exposure (footprint-edge slivers) are excluded.

## Skycell checks: is our stack fair, in every filter?
| filter | N | ours ap / PSF | MAST L3 ap / PSF | ours − L3 (ap / PSF) | FWHM ours / L3 |
|---|---|---|---|---|---|
| F087 | 12 | 27.28 / 27.75 | 27.32 / 28.00 | **−0.04 / −0.24** | 0.28″ / 0.18″ |
| F106 | 15 | 27.15 / 27.56 | 27.10 / 27.40 | +0.05 / +0.16 | 0.28″ / 0.22″ |
| F129 | 33 | 27.61 / 27.90 | 27.46 / 27.67 | +0.16 / +0.23 | 0.28″ / 0.26″ |
| F158 | 145 | 28.36 / 28.61 | 28.18 / 28.32 | +0.18 / +0.29 | 0.28″ / 0.28″ |
| F184 | 75 | 27.67 / 27.82 | 27.53 / 27.54 | +0.15 / +0.27 | 0.37″ / 0.28″ |
(r=1.1″ flux, our calibration; star fluxes agree to 0.6–2.6 %. FWHM from the half-maximum area, coarse at 0.11″/px.)

- Our stack is equal to or deeper than the MAST L3 in F106–F184.
- **F087 is the exception.** Our 0.11″ bilinear grid blurs the undersampled blue PSF (0.28″ vs 0.18″), so the PSF-fit depth loses 0.24 mag against the L3 at 0.055″. A 0.055″ mosaic would fix it for F087 (and probably F106).

## Result: law and field depths (aperture = r=0.33″ corrected to total; PSF = aperture + d_psf)
![law](figures/depth1084_stack/paper_depth_law_area.png)

| filter | area [deg²] | t median / 99.5 % [h] | m₅(1 h) ap | slope [mag/dex] | d_psf | ap median (16–84 %) | ap deepest 1 % | PSF median | PSF deepest 1 % |
|---|---|---|---|---|---|---|---|---|---|
| F087 | 0.40 | 0.49 / 0.98 | 27.11 | 1.15 | +0.48 | 26.75 (26.74–27.10) | 27.10 | 27.23 | 27.57 |
| F106 | 0.86 | 0.25 / 1.31 | 26.92 | 1.08 | +0.40 | 26.26 (26.07–26.95) | 27.02 | 26.67 | 27.43 |
| F129 | 0.84 | 0.74 / 3.19 | 26.95 | 1.03 | +0.29 | 26.82 (26.14–27.31) | 27.47 | 27.10 | 27.76 |
| F158 | 0.99 | 2.81 / 17.0 | 26.83 | 0.94 | +0.25 | 27.26 (26.26–27.84) | 27.98 | 27.51 | 28.24 |
| F184 | 0.85 | 1.96 / 7.68 | 26.46 | 1.09 | +0.14 | 26.78 (25.79–27.28) | 27.42 | 26.92 | 27.56 |
CSV: `notes/figures/depth1084_stack/paper_depth_table.csv`. Corrections applied to the QA blocks: −0.22 to −0.28 mag
(bright-star apcorr 0.62–0.80 → ePSF EE 0.56–0.65, then STPSF EE(1.1″) 0.90–0.95 to total).

## ⚠ The law is too shallow at large depth: the QA block method has to be redone
At the skycell positions the direct measurement (local annulus background, strict mask) is deeper than the law at the same exposure time:

| filter | t [h] | cell (total) | law | cell − law |
|---|---|---|---|---|
| F106 | 1.23 | 27.09 | 27.02 | +0.07 |
| F087 | 0.98 | 27.23 | 27.10 | +0.13 |
| F129 | 2.70 | 27.54 | 27.39 | +0.14 |
| F184 | 6.13 | 27.57 | 27.32 | +0.25 |
| F158 | 13.4 | 28.27 | 27.89 | +0.38 |

The gap grows with depth. The QA blocks subtract one median per 512×512 block and mask at 3σ dilated by 4 px. In deep data,
sky structure on arcsecond scales and faint undetected galaxy light then enter σ. A local annulus removes them, as any real
photometry does. So part of the "N^−0.42 shortfall" and the low F158 slope (0.94) is the measurement, not the data.
The cell's own L3 k-stack (same annulus method) still gives N^−0.45, so some of the shortfall is real.

**Fix (not run yet):** rerun `scripts/deep1084/qa_filter.py` with the cell method: local annulus 1.1–1.65″, mask dilated 0.44″,
positions eroded 1.7″, and EE from each block's ePSF. Same 5-task array as job 90343 (4 CPU, 48 GB, ≤ 4 h each, ≈ 20 CPU-h).
Until then the table above is conservative, by up to 0.4 mag at F158's deepest.

## Other caveats
- STPSF is much narrower than the mosaic PSF: EE(0.33″)/EE(1.1″) is 0.82–0.88 for STPSF but 0.56–0.65 measured. Its EE(1.1″) → total
  correction (0.05–0.12 mag) is therefore a lower limit. Alternative: quote depths "within r = 1.1″" and the STPSF correction separately.
- d_psf is from one skycell per filter. It is larger in the blue (+0.48 F087), where the PSF is most compact relative to a 0.33″ aperture.
- One F087 L3 visit only; F087 law covers 0.08–1 h.

## Update: the "broad PSF" was galaxies, not the PSF (job 96324)
Question (user): why is our PSF broader than STPSF? Test: `scripts/depth1084_stack/psf_broadening.py 261p72x37y67 F158`
(`sbatch --partition=$PARTITION --ntasks=1 --cpus-per-task=4 --mem=96G --time=2:00:00`, ~20 min). 683 isolated sources
(no neighbour within 3″) in the ivar stack of the 45 MAST L3 visits. Concentration c = F(0.33″)/F(1.1″) with a local
annulus. Stars = median single-visit c ≥ 0.78 in ≥ 5 visits (88 sources).
```mermaid
flowchart LR
  V[45 L3 visits] --> S[ivar stack] --> D[683 isolated sources]
  D --> CV[c per visit] --> ST[stars: median c_visit ≥ 0.78]
  D --> OFF[centroid per visit − stack] --> SA[stack with offsets removed]
  ST --> C[c in: visit, stack, shifted stack, our mosaic]
```
| image | c (88 stars) |
|---|---|
| STPSF | 0.871 |
| single L3 visit (median) | 0.865 |
| L3 ivar stack | 0.860 |
| L3 stack, visit offsets removed | 0.859 |
| **our mosaic** | **0.856** |
| all 683 isolated sources, stack | 0.643 |

- Visits are registered to **2.3 / 1.9 mas rms** (max 7 mas); per-star residual 3 mas. Registration costs nothing.
- Stacking costs < 1 % of c, and our mosaic is within 2 % of STPSF. **The PSF is not broad.**
- The "broad ePSF" (EE 0.56–0.65) of `compare_cell.py` and the QA bright-star apcorr (0.62–0.80) were built from all bright
  isolated sources. At this depth and latitude most of them are compact galaxies. This is probably also the "extra light at
  0.4–1.1″" in notes/phot1084_deep_2026-12-11.md §5 (single exposures agreed with STPSF there).
- **Consequence for the table above: invalid.** Aperture depths are too shallow by about 2.5 log10(0.856/ee033) ≈ +0.3–0.4 mag. The PSF-fit
  depths used a galaxy-broadened PSF. Redo: build the ePSF and apcorr from stars selected by single-visit concentration
  (or STPSF), then rerun the cells, the QA and the law. The ours − L3 ranking stands (same contamination in both).

## Our coadd vs "inverse-variance coadd + 5σ outlier rejection"
Deep run = `roman-mosaic ... --destripe --selfcal --selfcal-mask strong --sky overlap --sky-anchor plane --saturated-as-jump --no-clean --bin 1`
(job 88412, commit 7babbb7; full command in `filter_*/roman_commands.log`). Per input SCA:
| step | ours | plain ivar + 5σ clip |
|---|---|---|
| weight | one 1/median(err²) per input SCA (no per-pixel Poisson weighting, so star peaks aren't pulled down) | inverse variance |
| rejection | DQ flags; JUMP_DET and SATURATED pixels at weight × 1e-10 where any other input covers the pixel; **no σ-clipping** | 5σ where ≥ 3 inputs |
| extra corrections | row destripe, fixed detector pattern (selfcal), per-SCA sky offsets solved on overlaps, registration (median 0.025 px) | background subtraction |
| resampling | bilinear onto a 0.11″ grid | drizzle (romancal), 0.055″ |
Measured (this note, same positions): ours − (MAST L3 ivar stack) = −0.04 (F087), +0.05, +0.16, +0.18, +0.15 mag (aperture).
The L3 stack has no clipping, but 5σ clipping changes Gaussian noise by ~1e-6, so it would not change depth. It removes
CRs and artefacts, which our JUMP/SATURATED weighting already does (CR streaks gone, notes/deep1deg2_1084_qa_2026-12-11.md).

## v2: redone with a stellar ePSF and local background (2026-12-17) ← use this
The earlier table above is wrong and superseded. Its outputs are kept in `notes/figures/depth1084_stack/v1_galaxy_epsf/`.
```mermaid
flowchart LR
  C1[cells_array.sh x5: ePSF from STARS<br/>c ≥ c_STPSF − 0.08, local annulus] -->|afterok| Q[qa_v2_array.sh x5: blocks_v2<br/>annulus bkg, strict mask,<br/>aperture + PSF fit per block]
  Q --> L[paper_depths_v2.py: law per filter,<br/>area curves, cell−law check]
```
```bash
source ~/env.sh; export MAST_API_TOKEN="$(cat mast_api_token.txt)"
J1=$(sbatch --parsable --partition=$PARTITION --array=0-4 --ntasks=1 --cpus-per-task=4 --mem=120G --time=2:00:00 \
     --job-name=dcell1084v2 --output=_runs/depth1084_stack/cellsv2-%A_%a.out scripts/depth1084_stack/cells_array.sh)      # 96325
sbatch --dependency=afterok:$J1 --partition=$PARTITION --array=0-4 --ntasks=1 --cpus-per-task=4 --mem=48G --time=6:00:00 \
     --job-name=qav2_1084 --output=_runs/depth1084_stack/qav2-%A_%a.out scripts/depth1084_stack/qa_v2_array.sh            # 96326
M=s3-nexus/01084/mosaics_deep1deg2_satjump_20261211
python -I scripts/depth1084_stack/paper_depths_v2.py $M/qa_v2 $M/exptime_maps notes/figures/depth1084_stack notes/figures/depth1084_stack
```
Block outputs: `$M/qa_v2/<label>_blocks_v2.csv` (879–1627 blocks per filter). Table: `paper_depth_table_v2.csv`.

![v2](figures/depth1084_stack/paper_depth_v2.png)

5σ point source, total flux (stellar ePSF EE(0.33″)/EE(1.1″) = 0.80–0.86, STPSF EE(1.1″) → total):
| filter | area [deg²] | t median / 99.5 % [h] | m₅(1 h) ap / PSF | slope ap / PSF [mag/dex] | median ap / PSF | 16–84 % ap | deepest 1 % ap / PSF |
|---|---|---|---|---|---|---|---|
| F087 | 0.40 | 0.49 / 0.98 | 27.53 / 28.25 | 1.22 / 1.20 | 27.15 / 27.87 | 27.14–27.52 | 27.52 / 28.24 |
| F106 | 0.86 | 0.25 / 1.31 | 27.42 / 28.03 | 1.11 / 1.15 | 26.75 / 27.33 | 26.55–27.45 | 27.53 / 28.14 |
| F129 | 0.84 | 0.74 / 3.19 | 27.47 / 27.97 | 1.12 / 1.17 | 27.32 / 27.81 | 26.59–27.86 | 28.04 / 28.56 |
| F158 | 0.99 | 2.81 / 17.0 | 27.39 / 27.76 | 1.09 / 1.17 | 27.88 / 28.29 | 26.72–28.55 | 28.72 / 29.19 |
| F184 | 0.85 | 1.96 / 7.68 | 27.00 / 27.36 | 1.18 / 1.22 | 27.34 / 27.72 | 26.27–27.88 | 28.03 / 28.44 |
Scatter of blocks about the law: 0.08–0.10 mag.

Checks:
- **Aperture law vs the direct skycell measurements: −0.05 to +0.03 mag** in all filters (v1: up to +0.38). The v1 flattening came from the measurement (galaxy apcorr, block median sky).
- The slopes are now 1.09–1.22 mag/dex (ideal 1.25). F158 still flattens most.
- PSF: the skycell values are 0.08–0.20 mag deeper than the block law. `compare_cell.py` shifts each stamp to the exact sub-pixel position
  with linear interpolation before fitting, which smooths the noise. The blocks fit at pixel centres, so **quote the block (law) values**.
- Ours − MAST L3 ivar stack, star-based apcorr: aperture +0.09 to +0.16 in every filter (F087 +0.16, no longer −0.04). PSF fit: +0.14, +0.12, 0.00, −0.04, +0.06.
  Ours − romancal drizzle of our L2 (F158): +0.07 ap, −0.05 PSF. **For PSF photometry the 0.055″ products are as good as ours or slightly better**;
  for apertures ours is deeper.
- To refresh after the next epoch: rebuild the exposure-time maps (`scripts/depth1084/exptime_map.py`, ~3 min), then rerun `paper_depths_v2.py`.
  Rerun one skycell if the PSF or exposure times change much.

## How to remake the paper depths (one place)
```mermaid
flowchart LR
  A[stpsf_wings] --> B[cells_array x5] --> C[qa_v2_array x5] --> D[paper_depths_v2<br/>law table] --> E[depth_maps_v2<br/>full field ap+psf]
  E --> F[fig_depth_law + fig_depth_area] & G[fig_depth_f158_prep] --> H[finish_depth_f158.sh<br/>footprints + plot, login]
  X[(new epoch)] -.->|exptime_map.py, then --maps| E
```
```bash
bash scripts/paper1084/make_depths.sh          # whole chain on SLURM (~3 h wall), prints job ids
bash scripts/paper1084/make_depths.sh --maps   # after a new epoch: rebuild exptime maps first, then maps + figures only
bash scripts/paper1084/finish_depth_f158.sh    # when the f158 prep job is done (login node, < 1 min)
```
Outputs: law table `notes/figures/depth1084_stack/paper_depth_table_v2.csv`; maps `<full mosaics>/depth_v2/` (aperture) and
`depth_v2_psf/` (PSF fit); paper figures `DeepField1084/figures/fig_depth_law`, `fig_depth_area`, `fig_depth_F158`.
The old v1 maps in `<full mosaics>/depth/` are left as they were.
