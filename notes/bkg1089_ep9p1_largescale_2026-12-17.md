# 1089 EP9 pass 1 (Helix): large-scale background (2026-12-17)

Problem: the 5-filter colour mosaic (`--sky overlap --sky-anchor plane`) shows an elevated,
patchy large-scale background (yellow-brown cast on the outer SCAs, visible SCA-shaped blocks).
`--sky overlap` only fits one constant per SCA, so a smooth gradient *inside* an SCA or
across an exposure's focal plane survives.

```mermaid
flowchart LR
 A[mosaic bin1 FITS] --> B[bin_mosaic.py: bin 8, job 96909]
 B --> C[plot_bkg.py: bin 32 + median filter, job 96924]
 C --> D[look: is the excess per exposure or per SCA?]
 D --> E[TODO: per-exposure smooth background, subtract before stacking]
```

## Done
- Mosaics (all 5 ok, HiPS complete) in
  `s3-nexus/01089/mosaics/ep9_pass1_sky_overlap_plane_nexus/filter_F*_n04`
  (array 96826, mem-big-st, 8 CPU, 200G; command in
  notes/mosaic_1089_ep9_pass1_sky_overlap_plane_2026-12-17.md; the s3-east2 copy has no
  HiPS because the export failed there with `Bad file descriptor`, hips job 96825 cancelled).
- Bin-8 FITS (`<label>_bin8.fits`, SCI + NEXP, WCS binned): `scripts/bkg1089/run_bin.sbatch`
  = 5 parallel `python -I scripts/bkg1089/bin_mosaic.py DIR 8` (cpun-2xlg, 5 CPU, 32G), job 96909.
- Chained (afterok:96909): job 96924 `scripts/bkg1089/run_plot.sbatch` -> money plot
  `notes/figures/bkg1089/bkg_largescale_ep9p1.png` (large-scale background per filter, bin 32,
  median filter 15 px so stars drop out).

## NOT done yet (next step)
Per-exposure background removal before stacking. Planned method, to implement in
`roman_mosaic.py` or as a pre-pass:
1. Per exposure, bin each SCA by 8 and put its 18 SCAs on one focal-plane grid.
2. Residual = exposure − (mosaic of the other exposures) on that footprint (leave-one-out, so
   real nebula emission common to all exposures cancels; a plain polynomial over the field
   would eat the Helix's own large-scale light).
3. Fit a smooth surface (low-order polynomial or heavy median/Gaussian smoothing, sources
   clipped) to the residual, subtract it from that exposure's SCAs, then restack.
4. Check that gradients drop in the plot above; compare the colour mosaic.
Caveat: with only 4 dithers per filter the per-exposure term is partly degenerate with the
sky; keep `--sky overlap` for the per-SCA constants and fit only the smooth part.
First read the plot: if the pattern follows SCA boundaries it is per-SCA (flat/pedestal), if
it follows the exposures' footprint it is a per-exposure term (scattered light/zodi).

## Reading of the plot (2026-12-18, `notes/figures/bkg1089/bkg_largescale_ep9p1.png`)
- Every filter shows SCA-shaped blocks and smooth gradients away from the Helix; the ring
  itself is real emission. Peak-to-peak (2-98 %) outside the ring: F062 0.30, F087 0.07,
  F106 0.10, F158 0.06, F184 0.25 MJy/sr (F062/F184 are mostly the nebula).
- The brightest patches sit at the mosaic edges: F158 left edge and bottom-left (0.70 vs
  0.66 MJy/sr in the middle, +6 %), F106 bottom-left (0.77 vs 0.68, +13 %). There NEXP = 1
  (left edge 2, middle 2): `--sky overlap` has no overlap to tie a single-exposure corner
  to, so a per-exposure gradient (scattered light/zodi/edge of the focal plane) lands in
  the mosaic unchecked. F087 bottom-left goes the other way (dark), same location.
- So the excess is mainly a per-exposure smooth term, plus residual SCA steps: the plan in
  the previous section (leave-one-out residual, smooth fit, subtract per exposure) applies.
  With NEXP = 1 corners the leave-one-out residual does not exist there; the fit must be
  anchored by the SCAs of the same exposure that do overlap others and extrapolated.

## Implemented (2026-12-18): `--sky-surface DEG` in roman-mosaic
`--sky overlap[-gain] --sky-surface DEG`: besides one offset per SCA, one smooth surface per
exposure (polynomial of degree DEG over the whole grid, no constant) fitted jointly from the
block differences of all overlapping pairs (`_solve_surface`, `_surface_on_window` in
roman_mosaic.py); sky common to all exposures (the Helix) cancels in the differences. Gauge:
mean offset = 0, mean surface coefficient = 0; `--sky-anchor plane` still sets the mosaic-wide
trend. Surface coefficients are written to mosaic_inputs.csv (`sky_surface`). One job only (no
`--split`, `--sky-solve-only`, `--outlier-reject`). Default off.
Synthetic test (3 exposures x 2x2 SCAs, planted planes + a common bright blob): planes recovered
to 0.01 (up to the gauge), block-difference MAD 0.147 -> 0.018 (noise 0.014).

Real run (same command as the nexus run plus `--sky-surface 2`), all 5 filters:
```
OUT=/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01089/mosaics/ep9_pass1_sky_surf2
ROMAN_PHOT_ENV=_runs/env_membig.sh MEM=200G CPUS=8 ROMAN_SCRATCH=$OUT/tmp slurm/submit_groups.sh roman-mosaic \
  --program 1089 --execution-plan 9 --pass 1 --group-by filter --destripe --bin 1 \
  --sky overlap --sky-anchor plane --sky-surface 2 --out-dir $OUT
```
SLURM: mem-big-st, 8 CPU, 200G, 8 h limit; array 98014, report 98015; then bin 8 (job 98021,
`scripts/bkg1089/run_bin_surf2.sbatch`) and the background plot (job 98022) ->
`notes/figures/bkg1089/bkg_largescale_ep9p1_surf2.png`, to compare with the plot above.
Not yet checked: whether the corner excess drops, and whether degree 2 is enough (try 3) or eats
real structure. No HiPS check yet (the s3-east2 failure did not recur on s3-nexus).

## 2026-12-18 (b): surf2 result, and a per-SCA surface (`--sky-surface-per sca`)

**surf2 plot.** The first chained bin job (98021) failed: `run_bin_surf2.sbatch` had no `D=`
line (empty path). Fixed and resubmitted: bin job 98093, then plot job 98094 (afterok) →
`notes/figures/bkg1089/bkg_largescale_ep9p1_surf2.png`.

![surf2](figures/bkg1089/bkg_largescale_ep9p1_surf2.png)

Compared with the plot without surf2, almost nothing changes: peak-to-peak 0.103 → 0.096
(F106), 0.064 → 0.065 (F158), 0.072 → 0.077 (F087). The SCA-shaped blocks, each with its own
gradient, are still in every filter. **A per-exposure surface cannot remove a pattern that
breaks at every SCA edge.** The pattern belongs to the detectors.

**Why a per-SCA surface can be measured from 1089 itself.** From `mosaic_inputs.csv` (x0, y0):
the 4 exposures form a 2×2 dither of about **one SCA pitch** (≈ 3740 px in x and y). So every
piece of sky is seen by up to 4 *different* SCAs. The per-SCA offsets `sky_offset` follow the
SCA number, not the exposure (SCAs 10/11/13/14: +0.012 to +0.027 MJy/sr in all 4 exposures;
SCAs 6–9: −0.005 to −0.028), as in 1060/1061 (notes/hips_color_match_1060_1061_2026-12-05.md §13).

**Model.** For each overlapping pair of inputs i, j (SCAs s(i), s(j)), at each 32-px block:

  g_i·a − g_j·b = (o_i + T_s(i)(u_i, v_i)) − (o_j + T_s(j)(u_j, v_j))

with T_s a degree-DEG polynomial with no constant, in the input's own window coordinates
u, v ∈ [−1, 1] (≈ detector frame: one roll in a pass). It is shared by the 4 exposures of that
SCA. The Helix is in both a and b, so it cancels. The fit is the same sparse least squares with
4 rounds of 4-MAD clipping as the per-exposure surface.

```mermaid
flowchart TD
  A[input SCAs, 32-px block means on the grid lattice] --> B[pairs that overlap]
  B --> C[block differences a - b: Helix cancels]
  C --> D{--sky-surface-per}
  D -- exposure --> E[S_e u,v over the whole grid]
  D -- sca --> F[T_s u,v in each input's own window; same T for every exposure of SCA s]
  E --> G[sparse lsqr + offsets o_i, clip 4 MAD x4]
  F --> G
  G --> H[subtract o_i + T from each input, stack]
  H --> I[--sky-anchor plane: mosaic-wide tilt]
```

Limit (a gauge): when the dither equals the SCA pitch, the two SCAs of an overlap sit at the
*same* local coordinates. Only the **differences** of the patterns between SCAs are measured, and
a pattern common to all 18 SCAs is not constrained. It is set to zero (mean coefficient over SCAs
= 0). The differences are what make the visible blocks. A common dome would need an external
template (§13 plan of the 1060/1061 note).

**Synthetic test** (`tests/test_sky_surface_sca.py`, login node, 3 s): 3×3 SCAs, 4 exposures
dithered by one pitch, a different quadratic planted on each SCA (σ 0.02 per coefficient), a
+0.8 common blob, random offsets, noise 0.005:

| mode | block-difference MAD | per-SCA coefficients (mean over SCAs removed) |
|---|---|---|
| none | 0.0270 | — |
| `--sky-surface 2` (exposure) | 0.0187 | — |
| `--sky-surface 2 --sky-surface-per sca` | **0.0071** (noise floor 0.005·√2) | max error 0.0004 |

**Real run** (same as surf2 + `--sky-surface-per sca`):
```
source ~/env.sh; export MAST_API_TOKEN="$(cat mast_api_token.txt)"
OUT=/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01089/mosaics/ep9_pass1_sky_sca2
ROMAN_PHOT_ENV=_runs/env_membig.sh MEM=200G CPUS=8 ROMAN_SCRATCH=$OUT/tmp slurm/submit_groups.sh roman-mosaic \
  --program 1089 --execution-plan 9 --pass 1 --group-by filter --destripe --bin 1 \
  --sky overlap --sky-anchor plane --sky-surface 2 --sky-surface-per sca --out-dir $OUT
```
SLURM: array 98095 (5 filters; mem-big-st, 8 CPU, 200G), report 98096; then
`sbatch --dependency=afterok:98095 scripts/bkg1089/run_bin_sca2.sbatch` (98101) and
`sbatch --dependency=afterok:98101 scripts/bkg1089/run_plot_sca2.sbatch` (98102) →
`notes/figures/bkg1089/bkg_largescale_ep9p1_sca2.png`.

### Result of the first per-SCA run (sca2): overlaps better, mosaic worse

![sca2](figures/bkg1089/bkg_largescale_ep9p1_sca2.png)

Block-difference MAD (log of each task), MJy/sr:

| filter | none | per exposure (surf2) | per SCA (sca2) |
|---|---|---|---|
| F062 | 0.0165 | 0.0080 | 0.0062 |
| F106 | 0.0172 | 0.0066 | 0.0059 |
| F158 | 0.0162 | 0.0060 | 0.0055 |
| F184 | 0.0132 | 0.0071 | 0.0066 |
| F087 | 0.0133 | 0.0071 | 0.0055 |

The overlaps agree better, but **every SCA now carries the same gradient** (a sawtooth across
the mosaic; peak-to-peak F062 0.30 → 0.51, F158 0.065 → 0.084). This is the gauge limit
above: the pattern common to all SCAs is almost unconstrained because the dither (≈3744 px) is
close to the SCA pitch. The mean-coefficient condition was only a weak ridge (λ = 1e-3), so it
did not pin the common mode, and lsqr filled it with something that is not real.
**Fix:** in `per='sca'` mode the gauge rows on the surface coefficients get ×1e5 weight
(effectively exact: mean over SCAs = 0). Synthetic test unchanged (passes).
Rerun: same command with `--out-dir .../ep9_pass1_sky_sca2b`, array 98105 (report 98106),
bin 98111, plot 98112 → notes/figures/bkg1089/bkg_largescale_ep9p1_sca2b.png.

### sca2b (common mode pinned): the money plot

![sca2b](figures/bkg1089/bkg_largescale_ep9p1_sca2b.png)

Large-scale background peak-to-peak (2–98 %, bin 32 + median 15, includes the Helix), MJy/sr:

| filter | original (overlap + plane) | + surf2 (per exposure) | + sca2b (per SCA) |
|---|---|---|---|
| F062 | 0.298 | 0.298 | **0.289** |
| F087 | 0.072 | 0.077 | **0.058** |
| F106 | 0.103 | 0.096 | **0.081** |
| F158 | 0.064 | 0.065 | **0.048** |
| F184 | 0.247 | 0.249 | **0.241** |

(F062/F184 ranges are mostly the nebula itself.) Block-difference MAD after the fit: 0.0056–0.0067
MJy/sr (sca2 0.0055–0.0066, surf2 0.0060–0.0080).
- The bright corners and edge gradients (F106 and F158 bottom-left/left edge +6–13 %, F087 dark
  bottom-left) are gone. The F106 background is now flat to about ±0.01 outside the ring.
- Faint SCA-sized patches of ±0.005–0.01 MJy/sr (< 1.5 % of sky) are left, best seen in F158/F087.
  They are smaller than a quadratic can follow, or they are the common dome (it is set to zero).
- Helix ring and halo unchanged by eye.

Recommended for 1089-type 2×2 one-pitch dithers:
`--sky overlap --sky-anchor plane --sky-surface 2 --sky-surface-per sca`.
Next, if needed: degree 3; a colour mosaic/HiPS from sca2b; the external per-SCA template (1060/1061
note §13) for the common dome.

## 2026-12-18 (c): step 2, per-input residuals from the finished mosaic — inconclusive

Script `scripts/bkg1089/hand_offsets.py` (SLURM `run_hand_offsets.sbatch`, cpun-2xlg, 2 CPU, 32G, ~15 min;
jobs 98129 and 98131). On the bin-8 sca2b mosaic (bin 32, Helix masked within 0.2°) it fits
`mosaic = cubic(x, y) + weighted mean over covering inputs of (d_i + a_i u_i + b_i v_i)`, 3-sigma clipped.

```mermaid
flowchart LR
 M[sca2b bin-8 mosaic] --> B[bin 32, mask Helix r<0.2 deg]
 F[footprints + x0,y0 per input] --> W[which inputs cover each pixel]
 B --> S[sparse lsqr: cubic + d,a,b per input, ridge 0.01]
 W --> S
 S --> P[maps, per-input table, SCA x exposure heat map]
```

Run 1 (no ridge; job 98129): SCA 6 exp 3 came out at −0.8 MJy/sr, because its pixels are all inside the mask
and the parameters drifted. Run 2 (ridge prior 0.01; job 98131; `figures/bkg1089/hand/hand2_*.png`) removes that.

Result: the fit residual outside the ring is at the noise floor (MAD 0.0017–0.0031 vs noise 0.0015–0.0026
MJy/sr), but **the fitted input terms are concentric around the nebula**
(`hand2_resid_maps.png`, middle column), i.e. they absorb the real Helix halo, which a cubic cannot follow.
d rms: F106 0.014, F158 0.019, F087 0.030, F184 0.029, F062 0.045 MJy/sr (the halo-dominated filters
are the worst). The SCA-mean pattern correlates across F106/F158/F184 (r = 0.77–0.89) but SCAs 10–14 are
also the ones around the ring, so instrument and halo are confounded.
**So a hand-correction list cannot be read off the finished mosaic**: per-input terms are not separable
from the nebula there. The overlap block differences (where the nebula cancels exactly) are the
clean information; that is what `--sky-surface-per sca` already uses (remaining MAD 0.0056–0.0067).

Better next steps: (a) plot `mosaic_overlaps.csv` residuals per SCA pair on the footprint to see which
inputs still disagree; (b) degree 3 per SCA; (c) if hand tuning is still wanted, do it on those
overlap residuals, not on the mosaic.

## 2026-12-18 (d): overlap residuals after the per-SCA fit — little left to tune by hand

`_solve_surface` now returns the median data − model per overlapping pair, and `sky_overlap` writes it to
`mosaic_overlaps.csv` (`resid`; before it was the offset-only residual, so it could not show what the
surface fit leaves). Rerun with the sca2b command into `.../ep9_pass1_sky_sca2c` (array 98137, report 98138,
mem-big-st 8 CPU 200G), then `scripts/bkg1089/overlap_resid.py` (job 98143, cpun-2xlg 1 CPU 8G):
per input, x_i from x_i − x_j = resid_ij (weighted lsq, mean 0) = the offset one would add by hand.

![overlap residuals](figures/bkg1089/overlap_resid_sca2c.png)

| filter | pair resid rms / max (1e-3 MJy/sr) | per-input hand offset rms / max (1e-3) |
|---|---|---|
| F062 | 3.4 / 13.5 | 1.15 / 3.5 |
| F087 | 1.9 / 9.3 | 1.11 / 3.6 |
| F106 | 1.3 / 7.7 | 0.48 / 1.5 |
| F158 | 1.3 / 5.7 | 0.53 / 2.4 |
| F184 | 1.4 / 6.6 | 0.38 / 1.1 |

Largest: F087 exp 1 SCA 9 −3.6, F062 exp 2 SCA 18 −3.5, F062 exp 3 SCA 6 +3.0 (table:
`figures/bkg1089/overlap_resid_sca2c.csv`). Sky is ~0.6 MJy/sr, so these are ≤ 0.6 %, mostly < 0.2 %.
**Conclusion: per-input constant offsets are already solved to ~1e-3 MJy/sr; hand-tuning them gains almost
nothing.** The ±0.005–0.01 MJy/sr patches in the large-scale plot are therefore within-SCA structure finer than
a quadratic, or the dome common to all SCAs (not measurable from overlaps). Remaining options: degree 3 per
SCA, or the external per-SCA sky template (1060/1061 note §13).

## 2026-12-18 (e): overlap-gain + feather 100 on top of the per-SCA surface

Question: does a gain per input (flat-field error scaling with the sky) and a feathered edge remove the
rest? Same as sca2b/c with `--sky overlap-gain --feather 100` (gain per input; the 1083 recipe):
```
OUT=/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01089/mosaics/ep9_pass1_sky_sca2d_gain_f100
ROMAN_PHOT_ENV=_runs/env_membig.sh MEM=200G CPUS=8 ROMAN_SCRATCH=$OUT/tmp slurm/submit_groups.sh roman-mosaic \
  --program 1089 --execution-plan 9 --pass 1 --group-by filter --destripe --bin 1 \
  --sky overlap-gain --feather 100 --sky-anchor plane --sky-surface 2 --sky-surface-per sca --out-dir $OUT
```
SLURM: array 98273 (mem-big-st, 8 CPU, 200G), report 98274; bin job 98283, plot job 98284
(→ figures/bkg1089/bkg_largescale_ep9p1_sca2d.png), overlap residual job 98285
(→ figures/bkg1089/overlap_resid_sca2d.png). Compare with sca2b/sca2c.

## 2026-12-18 (f): why SCA-sized tiles are still visible in the sca2c colour HiPS, and what fixes them

User report: the 5-filter colour view of sca2c still shows SCA-sized tiles at the level of the faint halo.

Diagnosis (from sections c-d, no new runs):
- Overlap residuals are at 1e-3 MJy/sr (section d): neighbouring inputs already **agree with each other**.
- What is left is the pattern **common to all 18 SCAs** (the gauge set to zero in sca2b). With a 2x2 dither of one
  SCA pitch, every sky point sees the same local SCA coordinates, so that pattern repeats at the SCA period across
  the mosaic = the tiles. Overlaps cannot see it, in any mode (offset, gain, degree 3, feather).
- Amplitude ±0.005-0.01 MJy/sr (≈1-1.5 % of sky), the same as the outer halo, so a hard colour stretch shows it.

```mermaid
flowchart LR
 D[common SCA pattern T] -->|dither = 1 pitch| R[T repeats on sky at SCA period]
 R --> O[overlaps: T - T = 0, invisible]
 R --> V[visible tiles in colour stretch]
 X[external per-SCA sky template from sparse fields] -->|subtract before stacking| F[tiles gone, Helix kept]
```

Options, best first:
1. **External per-SCA sky template** (1060/1061 note §13 plan, `--sky-template`, not built): median of masked,
   sky-subtracted L2 SCAs from sparse fields in F062/F087/F106/F158/F184, 64x64 per SCA. Only fix that measures
   the common mode without touching the nebula.
2. Degree 3 per SCA / overlap-gain + feather (sca2d, array 98273 running): can only shrink SCA-to-SCA
   differences, not the common mode. Expect a small gain.
3. Picture-only fallback: fit the periodic pattern on the mosaic outside r>0.2 deg of the Helix (one 64x64 map at
   the dither period, folded over all tiles) and subtract it. Not for photometry.

## 2026-12-18 (g): reuse the 1084 self-cal patterns as the external per-SCA template

The 1084 full satjump run saved `--selfcal` patterns (`s3-nexus/01084/mosaics_full_satjump_20261212/patterns/filter_<F>_n<N>/pattern_scaNN.fits`,
4088², DN/s, median over 24-48 pointings with sources masked, own median removed). Since 1084 dithers widely
(48 pointings), the common-to-all-SCAs pattern is in them. Large-scale content (128-px block medians, 2-98 % p2p):
per SCA 0.002-0.009 DN/s, common part F106 0.0043, F158 0.0056, F184 0.0028 DN/s: the size of the 1089 tiles.
Only F106/F158/F184 exist (1084 has no F062/F087; F129 not in 1089).

```mermaid
flowchart LR
 P[1084 pattern_scaNN.fits, DN/s] -->|--selfcal-from| S[subtract from each 1089 input on the detector grid]
 S --> O[--sky overlap + plane + per-SCA quadratic as sca2c]
 O --> C[compare tiles with sca2c]
```

Command, one per filter (F106 n24, F158 n213, F184 n108):
```
source ~/env.sh; export MAST_API_TOKEN="$(cat mast_api_token.txt)"
P=$(realpath s3-nexus/01084/mosaics_full_satjump_20261212/patterns)
OUT=/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01089/mosaics/ep9_pass1_sca2c_pat1084
ROMAN_PHOT_ENV=_runs/env_membig.sh MEM=200G CPUS=8 ROMAN_SCRATCH=$OUT/tmp slurm/submit_groups.sh roman-mosaic \
  --program 1089 --execution-plan 9 --pass 1 --filter F106 --group-by filter --destripe --bin 1 \
  --sky overlap --sky-anchor plane --sky-surface 2 --sky-surface-per sca \
  --selfcal-from $P/filter_F106_n24 --out-dir $OUT
```
SLURM: mem-big-st, 8 CPU, 200G. F106 array 98322 (report 98323), F158 98324 (98325), F184 98326 (98327).
Caveats: additive only (1084 NEP sky is lower than 1089's, so a flat-type term scaling with sky would be under-corrected);
the patterns also carry small-scale detector structure (warm pixels, flat residuals), which should help too;
1084 calibration context must match 1089's (both reprocessed after 2026-11-30?) — check CRDS in the headers.

### Result (e): overlap-gain + feather 100 does not help on 1089

![sca2d](figures/bkg1089/bkg_largescale_ep9p1_sca2d.png) ![ovres sca2d](figures/bkg1089/overlap_resid_sca2d.png)

| filter | gain range | ring p99.9 vs sca2b | large-scale ptp sca2b → sca2d (MJy/sr) | pair resid rms sca2c → sca2d (1e-3) |
|---|---|---|---|---|
| F062 | 0.58–1.90 | −3.4 % | 0.289 → 0.229 | 3.4 → 4.0 |
| F087 | 0.77–1.19 | +0.2 % | 0.058 → 0.058 | 1.9 → 1.8 |
| F106 | 0.82–1.11 | −0.2 % | 0.081 → 0.080 | 1.3 → 1.4 |
| F158 | 0.88–1.22 | +0.1 % | 0.048 → 0.046 | 1.3 → 1.4 |
| F184 | 0.91–1.07 | −0.3 % | 0.241 → 0.241 | 1.4 → 1.4 |

Gains of 0.6–1.9 are not flat-field errors (expected ≈ 1 %): the solver uses them to rescale the bright,
varying Helix between inputs. They do not improve the overlaps (resid rms unchanged or worse) nor the
background; F062's ring changes by 3.4 %, so photometry of the nebula would be hurt. The F062 ptp drop is
the gain scaling the ring, not a flatter sky. **Keep `--sky overlap` (offsets only) with the per-SCA
surface.** If gains are wanted, use `--sky-gain-per sca --sky-gain-prior 0.02` (one gain per detector,
prior σ 2 %); not tried.

## 2026-12-19: proposal for the tiles left in sca2c_pat1084 (no runs yet)

What the sca2c_pat1084 colour view shows: SCA-sized tiles, each brighter/greener at one edge, same look on
every tile. Overlaps already agree to 1e-3 MJy/sr (section d), so this is the **common-to-all-SCAs mode**
(the gauge), which the 2x2 one-pitch dither cannot see. The 1084 additive patterns did not remove it, which
suggests it scales with the sky/pointing (1089 sky is higher than NEP: zodi ∝ flat error, or stray light).

```mermaid
flowchart TD
 A[EP9 pass1 alone: common mode unobservable] --> B{other 1089 visits with different roll / offset?}
 B -- yes --> C[1. joint per-SCA surface fit over all passes: rotation breaks the gauge]
 B -- no --> D[2. sky-scaled template: T_s = A_s + k_s x sky, from many sparse fields]
 C --> E[3. check: fold mosaic outside r>0.2 deg at the dither period -> must be flat]
 D --> E
 E --> F[fallback: fit only one amplitude per filter of the template on the folded map]
```

1. **Joint self-calibration over several 1089 passes** (ep9 pass2, pass43-46 exist). If their roll or dither
   offset differs, the same SCA pattern lands at different sky positions and the common mode becomes
   measurable from overlaps. Change: let `--sky-surface-per sca` share T_s across all passes in one solve
   (group by filter over several passes). Cheapest and uses only 1089 data. First check rolls and x0/y0 in
   each pass's mosaic_inputs.csv.
2. **Sky-scaled per-SCA template**: from many sparse-field exposures (1084, 1042, 1096, 1006...) at a range of
   sky levels, regress 64x64 block medians per SCA on the exposure's sky: T_s = A_s (additive, dark/pedestal)
   + k_s·sky (multiplicative, flat for diffuse light). Apply A_s + k_s·sky_1089. Extends `--selfcal-from`
   with a slope term. Needs F062/F087 from other programs (1084 has neither).
3. **Diagnostic / guard**: fold the mosaic outside r>0.2° of the Helix at the dither period (one map per SCA
   cell). This directly measures the residual common mode; use it to verify 1-2, and, if needed, to fit
   only a single amplitude per filter of the template (one number cannot absorb the nebula).

### 2026-12-19 (b): only one pass exists -> use the edges the eye sees
Option 1 above is out (EP9 pass 1 is the only visit). The common pattern T(u,v) cancels in overlaps but NOT
across an SCA edge line: there u jumps from +1 to -1 while the true sky (Helix included) is continuous, so the
mosaic jumps by T(+1,v) - T(-1,v). Odd terms of T (gradients u, v, u·v², ...) are measurable from those jumps;
even terms (u², v²: a dome/scallop with no jump) need the fold-away-from-the-Helix map + a smooth-sky prior.
Plan: add "continuity across input edge lines" rows (strips ±N blocks each side, local linear sky) to
`_solve_surface`, solving T_common jointly with the per-SCA surfaces; test on the synthetic case with a planted
common gradient, then rerun sca2c.

### 2026-12-19 (c): implemented `--sky-edge-common` (roman_mosaic `_solve_edge_common`)
After the per-SCA solve, build the block-lattice mosaic M = M0 − C·Φ̄ (M0 = weighted mean of corrected
inputs, Φ̄ = mean basis at each input's own u, v). At every lattice edge where the covering set changes
(and each side agrees with its outer neighbour), J = jump − local slope is linear in the common pattern C;
robust lstsq (4 MAD, 5 rounds), weak ridge holds jump-free terms (u², v²) at 0. C is added to every T_s.

```mermaid
flowchart LR
 S[per-SCA solve: o_i, T_s, mean T = 0] --> M[block mosaic M0 and mean basis]
 M --> E[edges where covering set changes]
 E --> J[J = jump - local slope = P·C]
 J --> C[robust lstsq for C, ridge on u², v²]
 C --> A[T_s += C, apply, stack]
```
Synthetic (tests/test_sky_edge_common.py, planted common u/v/uv on top of the per-SCA test): fit
u 0.0400 / v −0.0109 / uv −0.0026 vs true 0.0416 / −0.0125 / −0.0025; jump MAD 0.067 → 0.011;
u², v² flagged unconstrained. Per-SCA test still passes.
Real run (sca2c + `--sky-edge-common`): OUT=.../01089/mosaics/ep9_pass1_sca2e_edge, array 99690 (report
99691; mem-big-st, 8 CPU, 200G), bin 99698, plot 99699 → figures/bkg1089/bkg_largescale_ep9p1_sca2e.png.
Command = section (b) real-run command with `--sky-edge-common` added.

### 2026-12-19 (d): sca2e removes the steps; bowl left -> kink rows, + edge trim/feather
User (sca2e colour view): steps gone, SCAs still brighter at their edges (bowl = u², v², no jump).
A bowl has no step but its slope flips at the edge: each side is now a line fitted over 4 blocks
(128 px); rows = step + kink (slope change). Synthetic with a planted bowl: u² 0.0198 vs 0.0184,
v² 0.0112 vs 0.0095, odd terms unchanged; all 5 terms constrained.
Also `--edge-trim 24` (default 7; WFI01 bad edge) and `--feather 100` (existing options).
```
OUT=.../01089/mosaics/ep9_pass1_sca2f_bowl
... roman-mosaic (as sca2e) --sky-edge-common --edge-trim 24 --feather 100 --out-dir $OUT
```
SLURM array 100291 (report 100292; mem-big-st 8 CPU 200G), bin 100297, plot 100298 →
figures/bkg1089/bkg_largescale_ep9p1_sca2f.png.

### 2026-12-19 (e): sca2f "approaches greatness"; crop + 1084 self-cal pattern, no feather
Crop = the user's Pixel Clarity crop (centre RA 337.39675 Dec −20.80290, 20150×17128 HiPS px at
0.1006″ = 33.8×28.7 arcmin; view rotation −11.9° = grid rotation, so box along grid axes).
```
P=$(realpath s3-nexus/01084/mosaics_full_satjump_20261212/patterns)
OUT=/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01089/mosaics/ep9_pass1_sca2g_crop_pat
COMMON="--program 1089 --execution-plan 9 --pass 1 --group-by filter --destripe --bin 1 \
  --sky overlap --sky-anchor plane --sky-surface 2 --sky-surface-per sca --sky-edge-common \
  --edge-trim 24 --near 337.39675 -20.80290 --box 33.8 28.7 --out-dir $OUT"
# F106 n24 / F158 n213 / F184 n108: + --selfcal-from $P/filter_<F>_<n>;  F062, F087: no pattern
ROMAN_PHOT_ENV=_runs/env_membig.sh MEM=200G CPUS=8 ROMAN_SCRATCH=$OUT/tmp slurm/submit_groups.sh roman-mosaic $COMMON --filter <F> [...]
```
SLURM (mem-big-st 8 CPU 200G): F106 100415, F158 100418, F184 100422, F062 100424, F087 100426;
bin 100428, plot 100429 → figures/bkg1089/bkg_largescale_ep9p1_sca2g.png.
