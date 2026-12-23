# AUDIT PACKAGE: 1084 F158, MAST-style skycells (`f158_v2`) vs our satjump mosaic (2026-12-21)

Written for: an independent AI/reviewer who must check the work below without trusting it. Every claim lists the
command, script and output so it can be re-run. **Status of each item is stated honestly; items marked UNVERIFIED have not been checked.**

## 0. Question and inputs

Compare, then photometer, two independent F158 coadds of PID 1084:

| | A = "theirs" | B = "ours" |
|---|---|---|
| path | `s3-eschlafly/01084/f158_v2/<skycell>/r01084_p_full_<skycell>_f158_coadd.asdf` (9 skycells `261p72x36..38y66..68`) | `s3-nexus/01084/mosaics_full_satjump_20261212/filter_F158_n213/` (`filter_F158_n213_bin8.fits`, `tiles/*_xNNyNN.fits`, 213 exposures) |
| made by | romancal `MosaicPipeline` (`strun roman_mos`, `skymethod offset_file`, `ivm-sky` weights; see each `mos.log`) | `roman-mosaic` (destripe/selfcal, zp table, L-flat, sky matching, satjump) |
| grid | skycell TAN, 5000², 0.055″/px (`pixel_scale` 1.527e-5 deg), rotated 3.35° | one TAN, 0.11″/px, 4096² tiles |
| units | MJy/sr (assumed from the values, ~0.117–0.121 sky; **UNVERIFIED in the asdf meta**) | MJy/sr (tile header BUNIT) |

```mermaid
flowchart TD
  A[9 skycell asdf] -->|raw asdf read, wcsinfo -> TAN WCS| B1[bin 8x8 nanmean]
  O[our bin8 FITS] -->|reproject_interp onto skycell grid| C[pixel diff / fits]
  B1 --> C
  A -->|bin 2x2, weight>0 -> NEXP| T[9 roman-mosaic-style tiles]
  T --> P[roman-phot --mosaic-dir : point sources]
  O2[our roman-phot F158_n213 catalogue] --> X[sky cross-match 0.3 arcsec]
  P --> X
  T --> F[forced apertures at deep v2 catalogue positions]
  O3[our tiles] --> F
  F --> R[ratio per source]
```

## 1. Technical workarounds you should scrutinise

1. **gwcs cannot read these asdf** (`AttributeError: 'TaggedDict' object has no attribute 'name'`, gwcs/asdf version mismatch in the
   `roman-mast-tools` env). So files are opened with `asdf.open(..., _force_raw_types=True)` and arrays read directly from asdf blocks
   (`af._blocks.blocks[node['source']].data.view('<f4').reshape(shape)`). The `data`/`weight`/`err` nodes were checked only for dtype float32 and shape 5000×5000; **not verified that block index → array mapping is right for `err` and `weight`** (the images look right, which only covers `data`).
2. **WCS is reconstructed, not read.** TAN centred at `wcsinfo.ra,dec`, CRPIX = (n+1)/2, scale = `pixel_scale`×bin, CD = scale · diag(−1,1) · R(orientation), orientation 3.354°. Check done: the 4 corners agree with `wcsinfo.s_region` to ~1e-3 deg
   (`compare.py` prints them; e.g. skycell 36y66 corners RA 264.650/264.404, Dec 73.035/73.116 vs s_region 264.6505/73.0348 …). A sign error in orientation would show as a rotation of 2×3.35°; the star-by-star overlay in the figure is the other check. **Sub-bin-8 (0.44″) astrometry agreement was not measured**; the roman-phot cross-match gives median separation 28.5 mas (point sources, 0.11″ tiles) which supports it.
3. `wcsinfo.ra/dec` was taken as the skycell *centre*. It matched s_region, so accepted.

## 2. Step 1: image-level comparison (bin 8)

Commands (SLURM, `-p mem-med -c 4 --mem=48G`, wrapper `bash -lc 'source ~/env.sh; conda activate roman-mast-tools; python -I …'`):
- `scripts/cmp1084_l3/compare.py` → job 103292 (log `_runs/cmp1084_l3.out`; first attempt 103290 failed: `sh` has no `source`, raw-asdf array read).
- `scripts/cmp1084_l3/fit.py` → job 103293 (`_runs/cmp1084_fit.out`).
Figures: `notes/figures/cmp1084_l3/skycell_grid_bin8.png`, `flux_scatter_bin8.png`.

Method of `fit.py`: skycell pixels with weight 0 → NaN; 8×8 nanmean (a bin-8 pixel is NaN if any of 64 is NaN? **No: nanmean ignores NaNs, so partially masked bins are averaged over what remains**; this biases bins that contain saturated/masked pixels). Diff = theirs − ours. Plane fit (offset + x,y gradients) on pixels with |ours − median| < 0.003 MJy/sr. Source slope = Σ(theirs−bkg)(ours−sky)/Σ(ours−sky)² for pixels with 0.01 < ours−sky < 0.5 MJy/sr.

Result (all 9 skycells):

| skycell | offset (MJy/sr) | dy | source slope |
|---|---|---|---|
| 36y66 / 36y67 / 36y68 | −0.0027 / −0.0008 / +0.0012 | +0.0020 / 0.0020 / 0.0020 | 0.869 / 0.869 / 0.847 |
| 37y66 / 37y67 / 37y68 | −0.0038 / −0.0017 / +0.0003 | 0.0023 / 0.0021 / 0.0023 | 0.909 / 0.899 / 0.847 |
| 38y66 / 38y67 / 38y68 | −0.0040 / −0.0020 / +0.0000 | 0.0018 / 0.0021 / 0.0021 | 0.862 / 0.882 / 0.843 |

**Caveats an auditor should weigh (my own concerns):**
- The slope (~0.87) is a *regression on blurred bin-8 pixels*. Bright-pixel selection is on `ours`, noise in `ours` is small, so regression-dilution is not the likely cause, but **bin-8 mean of a PSF-core pixel is dominated by saturated/filled cores, and the two stacks treat those differently** (ours: satjump + core fill; theirs: weight-0 holes averaged out). The slope may therefore be a saturation/treatment effect, not a flux scale. **Step 4 below contradicts it for faint sources.**
- The `m` mask test `b-sky>0.01` uses the global median sky, not local.
- A line `s=np.polyfit(...)` in `fit.py` is computed then overwritten by the explicit formula; harmless dead code.

## 3. Step 2: roman-phot on their tiles, source-to-source vs ours

Their coadds were converted to roman-mosaic-style tiles so the *same code* runs on both:
`scripts/cmp1084_l3/make_tiles.py` → `/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01084/cmp_f158_v2_tiles/tiles/mast_F158_x{00..08}y00.fits`
(2×2 mean binning to 0.11″/px so pixel scale = ours; SCI NaN where weight ≤ 0 or non-finite; NEXP = 1 only where all 4 sub-pixels good;
ERR = 2×2 mean of their ERR, **not correlated-noise-correct, so errors are not comparable**; headers fake `MOSX0 = i·1e5`, `NCOMBINE = 192` (the `pointings` count, **not** an exposure count), `FILTER=F158`).

Command (job 103294, `-p cpun-2xlg --cpus-per-task=16 --mem=64G -t 3:00:00`, script `_runs/cmp1084_phot.sh`):
```
export MAST_API_TOKEN="$(cat mast_api_token.txt)"   # after: source ~/env.sh; conda activate roman-mast-tools; cd repo
python -I scripts/cmp1084_l3/make_tiles.py $T && roman-phot --mosaic-dir $T --workers 9 --mosaic-pad 0
```
`--mosaic-pad 0` because the padding logic assumes tiles abut on a shared pixel grid (they don't; skycells overlap and are rotated), so **sources within ~1 aperture of each tile edge are partly measured** and skycell overlaps give **duplicate detections** (not de-duplicated before cross-match). All other roman-phot options default (det-sigma 5, so the ~15σ effective threshold of the completeness note applies to both sets only if the same thresholds hold; ours was `filter_F158_n213` default-run). Outputs: `…/mosaic_phot/mast_skycell_f158_v2/mast_skycell_f158_v2_*.csv`.
Which roman-phot run of ours was used: `…/mosaic_phot/filter_F158_n213/*_point_sources.csv` **(was it the default run or the `--det-sigma 2 --snr-threshold 3` rerun? UNVERIFIED: auditor, check `roman_commands.log` there)**; 429 732 rows vs 25 687 on their 9 tiles, which is far more than the area ratio suggests, so *the ours catalogue covers the whole mosaic* and matching by sky position handles that.

Cross-match (`scripts/cmp1084_l3/xmatch_phot.py`, run on the login node: reads CSVs only): 0.3″ nearest neighbour, their→ours. 23 201 of 25 687 matched, median separation 28.5 mas. Figure `notes/figures/cmp1084_l3/roman_phot_xmatch.png`.

| ours mag_ab | N | median(theirs − ours) | NMAD |
|---|---|---|---|
| 18–22 | 364 | **+0.096** | 0.115 |
| 22–24 | 1261 | +0.011 | 0.085 |
| 24–26 | 6779 | −0.008 | 0.084 |
| 26–28 | 14775 | +0.001 | 0.128 |
(`mag_psf` gives the same numbers within 0.005.)

Reading: faint sources (the vast majority) agree to ~1 %, **which does not support a 13 % flux-scale difference**; the bright end (<22) is 0.1 mag fainter in theirs, consistent with a saturation/bright-star treatment difference (and the diff image shows halos/spikes). Scatter 0.085 mag at 24–26 is larger than photon noise would suggest for the shared data and is not explained (different noise realisations of the same exposures should correlate; sky/resampling/PSF differences are candidates). **Selection bias**: binned by *our* mag, matches require detection in both.
The 8.7 % unmatched (2 486) and the duplicate/edge issues above were not examined.

## 4. Step 3: forced photometry on their tiles (requested by the user)

Catalogue used (pre-ice-correction, as asked): `…/mosaic_phot/full_ds2snr3_20261218/forced_v2/full1084_forced_5band_v2.parquet` (1 695 514 rows, v2). Columns used: `id, ra, dec, det_class, class_v2, star, mag_f158_det, conc_f158, n_nbr_10px, flux_f158_r3/r5/r10, resolved`. Cut `mag_f158_det < 27.5`. This is the **deep-mosaic F158 catalogue; I did not run the ice correction** (`scripts/ice1084/` untouched), so "pre-ice" is by construction. **UNVERIFIED that `forced_v2` is indeed pre-ice**: the ice note says corrections are applied by `scripts/ice1084/apply1084.py`; auditor should confirm that file was not already applied to this parquet.

`scripts/cmp1084_l3/forced_both.py` (job 103297, `-p mem-med -c 4 --mem=48G`, `_runs/cmp1084_forced.sh`): at each catalogue ra/dec, **same code on both images**: circular apertures r = 3, 5, 10 px (0.33/0.55/1.1″), sky = σ-clipped (3σ, 5 iter) median of a 20–30 px annulus, flux in µJy via pixel area (MJy/sr × sr × 1e12). No neighbour masking, **no aperture correction, no PSF fit** (so it is simpler than `scripts/phot1084full/forced_full.py`, which masks neighbours; not reused because it needs exptime/ePSF dirs and the deep tile layout). Edge cut 34 px. For each of their tiles, ours is measured on whichever of our tiles contains the source. Sources in skycell overlaps are measured twice (once per skycell).
Output: `/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01084/cmp_f158_v2_tiles/forced_compare.parquet` (columns `mast_r3/5/10`, `ours_r3/5/10`, `*_sky`, `skycell`).
**RESULT (job 104040, resubmitted 2026-12-22; first run 103297 crashed: photutils renamed `sum_aperture_area` → `sum_aper_area`, fixed in `forced_both.py`).**
Command: `sbatch -p mem-med -c 4 --mem=48G -o _runs/cmp1084_forced.out _runs/cmp1084_forced.sh` (`source ~/env.sh; conda activate roman-mast-tools` then `python -I scripts/cmp1084_l3/forced_both.py <tiles dir>`; the "No module named conda" line at the top of the log is harmless, the env python is used anyway). 41 951 rows (9 skycells), 40 535 with both measurements, **39 762 unique ids** (773 are skycell-overlap duplicates, kept).
Analysis: `python -I scripts/cmp1084_l3/analyze_forced.py <tiles dir> notes/figures/cmp1084_l3` → `notes/figures/cmp1084_l3/forced_ratio.png`.

Median flux ratio theirs/ours, same apertures, same sky recipe (NMAD in brackets), `mag_f158_det` = deep-catalogue magnitude (independent of both images being compared):

| F158 | r = 3 px | r = 5 px | r = 10 px |
|---|---|---|---|
| 18–22 | 0.996 (0.012) | 0.996 (0.007) | 0.997 (0.004) |
| 22–24 | 1.001 (0.008) | 1.000 (0.004) | 0.999 (0.006) |
| 24–25 | 1.002 (0.009) | 0.999 (0.007) | 0.999 (0.013) |
| 25–26 | 1.001 (0.013) | 0.999 (0.015) | 0.996 (0.030) |
| 26–27 | 1.000 (0.025) | 0.998 (0.036) | 0.986 (0.071) |
| 27–27.5 | 1.004 (0.045) | 0.998 (0.072) | 0.974 (0.136) |

Stars only (`star` flag, 277 sources, F158 < 25): r = 5 px ratio 0.990 (18–22), 0.994 (22–23), 0.997 (23–24), i.e. theirs 0.3–1 % fainter on the bright ones; no star/resolved split beyond that.

Self-check of my simplified aperture code against the catalogue's own `forced_full.py` fluxes on our image: ours/catalogue = 0.986 (r3), 0.973 (r5), 0.931 (r10) with NMAD 0.017/0.033/0.083. So the simple code agrees to 1.4–3 % for small apertures; the r = 10 px deficit (7 %) is expected from neighbour masking in `forced_full.py` versus none here, and means r = 10 px numbers are contaminated by neighbours (annulus and aperture) in both images.

![forced ratio](figures/cmp1084_l3/forced_ratio.png)

**Conclusions (what I would defend):**
1. **The two coadds share a flux scale to better than 1 % from F158 = 18 to 27.5** in 3 and 5 px apertures. The 13 % "slope 0.87" of §2 is therefore **not** a flux-scale difference: it is a bin-8 artefact (saturated/masked-sub-pixel averaging in `nanmean`, bright-pixel selection on ours), as suspected in §5.1. Do not quote 0.87.
2. The bright-end 0.1 mag offset of §3 (roman-phot, ours mag 18–22) is **not seen in forced photometry** (−0.004 mag at r = 5 px). It is therefore a roman-phot effect (detection/centroiding/PSF-fit differences, or selection by our mag), not the images. Stars are 0.3–1 % fainter in theirs, the only (small) systematic.
3. Sky: median (theirs − ours) of the local annulus sky = −0.0014 MJy/sr, i.e. the −0.001…−0.004 offsets of §2 are real but irrelevant for local-sky photometry.
4. Scatter of the ratio is what the noise implies (NMAD grows from 0.4 % to 7 % at r = 5 px between F158 22 and 27.5); the roman-phot scatter of 0.085 mag at 24–26 in §3 is much larger than the forced-photometry scatter (0.007–0.015) at the same magnitudes, so **it comes from the source extraction, not from the data**.

Still not done: the r = 10 px decline at F158 > 26 (0.986, 0.974) is not explained (neighbour light in a 20–30 px annulus differs between a 0.055″-resampled and our grid? sky-estimator bias on noise with different correlation?); duplicates are not removed; `forced_v2` being pre-ice still unconfirmed (§4).

## 5. Known gaps / what I would check first

1. Reconcile §2 (slope 0.87 at bin 8) with §3 (faint agree to 1 %). Likely bin-8 means of saturated/masked regions; check by restricting slope to bins with no masked sub-pixels.
2. Confirm units of the skycell `data` (MJy/sr) and that `err`/`weight` blocks were read correctly (compare `weight>0` footprint with the `data` NaN footprint).
3. Sky offset (−3 % in south) and the common +0.002 y-gradient: not diagnosed. Could be our sky matching or their `offset_file`; skycell-fixed vs sky-fixed not separated.
4. Which of our roman-phot catalogues was matched (default vs `--det-sigma 2`); duplicates in skycell overlaps; edge sources with `--mosaic-pad 0`.
5. The 2×2 binning of their 0.055″ data discards resolution; PSF-based quantities (ePSF, PSF mags) on their tiles are therefore for a 2× coarser resampling than their native product (flux conservation of the mean is fine; PSF shape is not like ours).
6. Nothing here was checked against an external reference (Gaia saturated, per `notes/phot1084_deep_2026-12-11.md`).

## 6. File index

- scripts: `scripts/cmp1084_l3/{compare,fit,make_tiles,xmatch_phot,forced_both,analyze_forced}.py`, `_runs/cmp1084_{phot,forced}.sh`
- earlier summary: `notes/cmp_f158_v2_vs_satjump_2026-12-21.md`
- figures: `notes/figures/cmp1084_l3/`
- jobs: 103290 (failed), 103292, 103293, 103294, 103297 (failed, photutils attr), 104040 (forced, ok)
- Not yet done: `CLAUDE.md` one-line link, commit (user did not ask).
