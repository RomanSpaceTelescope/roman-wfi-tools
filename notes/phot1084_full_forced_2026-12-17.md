# PID 1084 full field: F158 detection + forced 5-band photometry (2026-12-17)

Goal (user): paper products for the **whole** 1084 dataset. Detect in F158, then measure every source in all five filters at the
same position, using all recent photometry findings. Earlier catalogues covered only the deep 1 deg² box
(notes/phot1084_deep_2026-12-11.md §5f–5g, `forced_deep1deg2_20261212/`).

## Input: which mosaics
`01084/mosaics_full_satjump_20261212` (array 90866, notes/mosaic_1084_full_satjump_2026-12-12.md). It holds all 405
exposures, same recipe as the deep box (destripe, selfcal strong, sky overlap + plane anchor, SATURATED-as-jump, L-flat,
no clean), on the 12-10 grid `p01084_20261210.json`: 89300 × 80276 px at 0.11″, **one grid for all five filters**
(tile origins checked: same tile name = same pixels in every band). The v2 depth maps (`depth_v2/`, `depth_v2_psf/`) and
exposure-time maps (`exptime_maps/`) were made on it. Tiles: F087 44, F106 128, F129 126, F158 162, F184 128.

## What changed with respect to the deep-box pipeline (the "recent findings")
| finding (note) | old deep-box catalogue | here |
|---|---|---|
| The "broad PSF" in deep tiles was compact galaxies in the star sample; true stars ≈ STPSF to 2 % (depth1084_paper_depths v2, job 96324) | STPSF apcorr ± `ap_corr_sys_mag` (measured from all bright sources, 0.1–0.35 mag) | apcorr r=0.33″ → 1.1″ **measured per tile on concentration-selected bright stars**; STPSF only for 1.1″ → total. sys = σ(c_star) ⊕ 0.02 mag |
| roman-phot PSF fluxes in deep tiles off by up to 0.75 mag (`psf_flux_scale` 1.6–2.1), ePSF from galaxies | `mag_best` = aperture in those tiles | forced PSF fit with the **stellar** ePSF of each band (v2 cells), normalised per tile on bright stars (`psf_norm`) |
| Correlated noise: aperture σ ≠ ERR; local annulus matters (v2 depth) | one ratio per tile (roman-phot summary), same for all radii | ratio per tile, band **and method** (r3, r5, r10, PSF) from ~400 random clear positions measured with the same code |
| roman-phot point/extended split is not a star/galaxy split in deep coadds (§7c–7d) | `det_class` only | `star` flag from F158 concentration ±0.08 of STPSF + F129−F184 < 0.25 + F158 < 24.5 |
| Bright galaxies became "bright stars" in deep tiles (§7b fix) | fixed in the 12-12 rerun | in roman-phot already (100σ of one input + shape gate) |
| Kron grows with depth (§7d) | Kron only in F158 | **forced Kron ellipse** defined in F158, the same ellipse in all bands (galaxy colours consistent) |
| PSF model vs data shifting (v2: shifting the data smooths noise, too-deep PSF depths) | — | the PSF model is shifted to the sub-pixel position, the data are not |

## Pipeline
```mermaid
flowchart TD
  M[full satjump mosaics, 5 bands<br/>one 0.11'' grid] --> D[roman-phot --mosaic-dir F158<br/>job 96354, 162 tiles, 24 workers]
  D -->|x12y05 crashed: empty seed table| FX[fix roman_pointext_demo debug print<br/>rerun that tile 96371, append 3+7 rows]
  D --> F[forced_full.py, one task per F158 tile<br/>array 96643]
  EP[stellar ePSFs + STPSF EE<br/>notes/figures/depth1084_stack] --> F
  EX[exptime maps bin8] --> F
  F --> T[per tile: forced_T.parquet fluxes µJy<br/>tile_T.json: error ratios, psf_norm, c_star, σ_rand]
  T --> MG[merge_full.py: errors × ratio, totals, mags,<br/>star flag, flags → full1084_forced_5band.parquet]
  MG --> PL[plots_full.py: full_calib.png, full_money.png]
```
Per source and band, in `forced_full.py`:
```mermaid
flowchart LR
  P[x, y on the grid] --> MK[mask: all detections painted by size<br/>+ band's >3σ pixels dilated 4 px]
  MK --> S[sky: clipped median, annulus 20–30 px]
  S --> A[apertures r = 3, 5, 10 px]
  S --> K[Kron ellipse k=2.5 from F158<br/>extended only]
  P --> PF[PSF fit: amp + const, r ≤ 5 px,<br/>stellar ePSF shifted to x, y;<br/>other sources' pixels masked]
  R[400 random clear positions] --> RA[same code → NMAD / formal error]
```

## Commands
```bash
cd ~/roman-mast-tools; source ~/env.sh; export MAST_API_TOKEN="$(cat mast_api_token.txt)"
R=/mnt/smdc-rom-com-ops/rrn-ops/mrizzo; M=$R/01084/mosaics_full_satjump_20261212
# 1. F158 detection. A separate config whose output_root is $R/01084/mosaic_phot/full_20261217/, because the default
#    <root>/01084/mosaic_phot/filter_F158_n213 already holds the deep-box catalogue (same label).
sbatch --partition=cpun-2xlg --ntasks=1 --cpus-per-task=36 --mem=170G --time=6:00:00 -J det1084full \
  -o _runs/full1084phot/det-%j.out \
  --wrap "roman-phot --config scripts/phot1084full/config_full.ini --mosaic-dir $M/filter_F158_n213 --workers 24"   # 96354, ~50 min
# 1b. tile x12y05 (footprint sliver) crashed; after the fix, rerun alone into a scratch root and append its rows
sbatch --partition=cpun-2xlg --ntasks=1 --cpus-per-task=4 --mem=24G --time=1:00:00 -J x12y05 \
  --wrap "roman-phot --config _runs/full1084phot/config_x12y05.ini --mosaic-dir $M/filter_F158_n213 --mosaic-tiles x12y05 --workers 1"  # 96371
#    (appended with pandas; originals kept as *.before_x12y05.csv)
# 2-3. forced array (162 tasks, 40 at a time, 2 CPU / 24 GB / 1.5 h each) -> merge + figures (4 CPU, 120 GB)
bash scripts/phot1084full/run_forced.sh          # → forced array 96643, merge+plots 96644
```
`run_forced.sh` submits, with `PARTITION=cpun-2xlg` from `~/env.sh`:
`sbatch --array=1-162%40 --ntasks=1 --cpus-per-task=2 --mem=24G --time=1:30:00 --wrap "python scripts/phot1084full/forced_full.py $M $DET notes/figures/depth1084_stack $M/exptime_maps $OUT --task $SLURM_ARRAY_TASK_ID"`,
then `merge_full.py $OUT notes/figures/depth1084_stack/stpsf_ee.json` and `plots_full.py ...` with `--dependency=afterany`.
Outputs: `$R/01084/mosaic_phot/full_20261217/` (`01084/mosaic_phot/filter_F158_n213/` detection, `forced/` tiles + catalogue).

## Pilot (two tiles: x07y10 deep, F158 ≈ 14 h; x08y05 shallow, ≈ 0.25 h)
Jobs 96355 / 96575 / 96645, output `$R/_tests/full1084_pilot_20261217/`. Three problems found and fixed:
1. **Speed.** The Kron loop rebuilt full-tile arrays per source: the shallow tile (4389 extended) took > 50 min per band.
   Precomputed once: **97 s** for the whole shallow tile.
2. **Galaxies in the calibration stars, again.** In the deep tile the concentration cut with SNR > 30 reaches F158 ≈ 26, where
   compact galaxies pass it: c_star = 0.838 and every bright star had PSF − aperture = **−0.15 mag**. Calibrating on stars with
   F158 < 23.5 only: c_star 0.854 (deep) and 0.855 (shallow), psf_norm 1.20 / 1.22, PSF − aperture ≤ 0.01 mag from 20 to 24.
3. Fainter than 24.5 the "stars" in deep tiles are galaxies (PSF − aperture +0.2): the `star` flag now stops at F158 = 24.5.

Pilot numbers (deep tile x07y10 / shallow x08y05):
| band | error ratio PSF | r3 | r10 | c_star (STPSF) | psf_norm |
|---|---|---|---|---|---|
| F087 | 0.98 / – | 1.14 / – | 1.75 / – | 0.878 (0.881) | 1.04 |
| F106 | 0.85 / 1.00 | 1.01 / 1.15 | 1.45 / 1.31 | 0.875 / 0.868 (0.877) | 1.09 / 1.08 |
| F129 | 0.96 / 1.03 | 1.22 / 1.04 | 1.63 / 1.35 | 0.871 / 0.859 (0.876) | 1.15 / 1.14 |
| F158 | 1.07 / 0.97 | 1.38 / 1.01 | 2.87 / 1.42 | 0.854 / 0.855 (0.871) | 1.20 / 1.22 |
| F184 | 1.04 / 1.03 | 1.35 / 1.14 | 2.00 / 1.36 | 0.807 / 0.790 (0.820) | 1.08 / 1.06 |
- **PSF-fit formal errors are right** (ratio ≈ 1). Aperture errors need 1.0–2.9 × ERR, growing with radius and depth. The deep-box
  catalogue used one ratio for all radii, so its r10 errors were too small by up to ×2.
- Stellar concentration is within 0.003–0.017 of STPSF (0.2–2 %) in all bands and both depths, as job 96324 found for F158.
- psf_norm 1.04–1.22 = (stellar ePSF flux within 1.1″) / (r10 aperture). It is about the same in the deep and the shallow tile, so it is
  the ePSF stamp normalisation, not the PSF changing over the field.
- The per-tile 5σ PSF limits sit on the v2 depth law (`paper_depth_table_v2.csv`) within ~0.1 mag in all bands.

![pilot calibration](figures/phot1084full/pilot_calib.png)

## Results (full field)
Array 96643: 161 of 162 tiles wrote a file (the 162nd has no detections; source total = detection total). About 1 h wall.
Merge + figures 96644. Catalogue: **`$R/01084/mosaic_phot/full_20261217/forced/full1084_forced_5band.parquet`**
(+ `_summary.json`, `full_tiles_calibration.csv` = one row per tile and band).

| | N |
|---|---|
| F158 detections | 971 499 (470 975 point, 481 225 extended, 19 299 bright stars) |
| stars (flag `star`) | 19 243 |
| flag = 0 | 799 962 |
| covered in all 5 bands / > 3σ (PSF) in all 5 | 372 260 / 258 816 |

| band | covered | > 5σ (PSF) | error ratio PSF / r3 (median) | c_star (STPSF) | psf_norm | median 5σ PSF limit at the sources |
|---|---|---|---|---|---|---|
| F087 | 372 505 | 215 037 | 1.00 / 1.15 | 0.874 (0.881) | 1.04 | 28.06 |
| F106 | 765 349 | 547 322 | 1.00 / 1.06 | 0.870 (0.877) | 1.08 | 27.56 |
| F129 | 757 405 | 664 857 | 1.00 / 1.10 | 0.864 (0.876) | 1.13 | 28.06 |
| F158 | 971 224 | 947 376 | 1.04 / 1.26 | 0.847 (0.871) | 1.19 | 28.19 |
| F184 | 770 503 | 693 631 | 1.00 / 1.19 | 0.795 (0.820) | 1.06 | 27.72 |

![calibration](figures/phot1084full/full_calib.png)
- (a) **Stars: PSF − aperture total = 0.00 ± 0.01 mag from F158 = 20 to 24.2, in deep (> 10 h) and shallow tiles alike.** The deep-tile
  PSF problem of the old catalogue (up to −0.75 mag) is gone. The rise fainter than 24.3 is the star-flag edge (galaxies).
- (b) PSF error ratios are 0.8–1.2 everywhere. r3 ratios grow with NEXP to ~1.6 in the deepest F158. A few sliver tiles at NEXP = 1
  reach 3.6 (few random positions).
- (c) Stellar concentration is 1–3 % below STPSF in every band and nearly flat with depth. F158 and F184 are lowest. F184 has the
  most tile-to-tile scatter (0.77–0.81).
- (d) The per-tile 5σ PSF limits follow the v2 depth law (lines) in all bands, at 0.03 to 20 h.

![money](figures/phot1084full/full_money.png)
- (a) 971 k sources over 2.05 deg² of F158; the deep centre stands out. (b) F158-selected counts per band (area = band ∩ F158).
  F087 covers only the deep centre, so its faint end is deeper. (c) Star CMD: a narrow locus at F106 − F158 ≈ 0.15 to F158 ≈ 24.
  (d) Colour–colour: stars form the usual narrow locus, separate from the galaxy cloud.

### Check against the deep-box catalogue (job 96807)
`python scripts/phot1084full/check_vs_deep.py NEW OLD notes/figures/phot1084full/check_vs_deep.png` (2 CPU, 48 GB, 2 min).
589 946 sources match within 0.1″ (the deep box is a subset).
| band | r = 0.55″ new − old, 20–24 mag (median / NMAD) | stars: new PSF total − old total | new r3 total − old total |
|---|---|---|---|
| F087 | −0.001 / 0.002 | −0.006 | −0.003 |
| F106 | −0.002 / 0.003 | −0.001 | −0.000 |
| F129 | −0.002 / 0.003 | −0.006 | −0.005 |
| F158 | −0.002 / 0.003 | **−0.025** | −0.026 |
| F184 | −0.002 / 0.003 | **−0.055** | −0.054 |
- The same aperture on the two mosaics (different grids and runs) agrees to 0.002 mag. The full-field mosaic and the deep box are
  photometrically the same.
- New totals are brighter than the old STPSF totals by the measured stellar concentration offset (c_star vs STPSF: 0.03 mag in
  F158, 0.03–0.04 in F184 plus tile-to-tile scatter). This is the intended change: the old catalogue applied STPSF's EE(0.33″), which is too
  high for our stars. PSF and aperture totals agree with each other to ≤ 0.001 mag.

![check](figures/phot1084full/check_vs_deep.png)

## Catalogue columns (`full1084_forced_5band.parquet`)
Per band `<b>` = f087 … f184:
| column | what it means |
|---|---|
| `flux_<b>_{r3,r5,r10}` (+`_err`) | sky-subtracted aperture flux (µJy) in r = 0.33″, 0.55″, 1.1″; errors already × the tile's ratio |
| `flux_<b>_psf` (+`_err`) | forced stellar-ePSF fit, normalised to the 1.1″ aperture on bright stars (`psf_norm_<b>`) |
| `flux_<b>_kron` (+`_err`) | forced Kron ellipse from F158 (extended class only) |
| `fluxtot_<b>_{psf,ap3,auto}`, `mag_<b>_{psf,ap3,auto}` (+`_err`) | totals: psf / EE(1.1″); ap3 = r3 / (c_star · EE(1.1″)); auto = Kron (extended) or r10 / EE(1.1″). psf/ap3 errors include `sys_<b>` |
| `mag_<b>_r5` (+`_err`), `snr_<b>_{r5,psf}` | 0.55″ aperture magnitude, no correction (galaxy colours) |
| `mag_<b>_best` | PSF for `star`, auto otherwise |
| `lim5_<b>_{psf,r3}` | local 5σ limit (total, the tile's random positions) |
| `nexp_<b>`, `texp_<b>` | number of exposures, exposure time (s) at the source |
| `err_ratio_<b>_*`, `psf_norm_<b>`, `c_star_<b>`, `sys_<b>` | calibration used (per tile) |
| `flag_<b>` | 1 r10 partly uncovered, 2 > 30 % of the PSF fit masked |
| `id, tile, x_mosaic, y_mosaic, ra, dec, det_class, mag_f158_det` | detection (roman-phot F158) |
| `conc_f158`, `star_c`, `star` | F158 f(0.33″)/f(1.1″); concentration-only star; final star flag (F158 < 24.5) |
| `flag` | 1 near a bright star, 2 neighbour within 1.1″, 4 bright star (saturated in singles), 8 F158 r10 partly uncovered |
| `n_nbr_10px, kron_r1, kron_area_px, n_bands_cov, n_bands_det` | neighbours, Kron first moment (units of a), area, bands covered / > 3σ (PSF) |

## Caveats
- **ePSF per band from one deep skycell** (F087: 261p72x38y70; others 261p72x37y67). The per-tile `psf_norm` absorbs the flux
  scale. Shape differences in the shallow outskirts (other SCAs and epochs) are not modelled.
- **F087 on the 0.11″ grid** blurs the undersampled PSF (0.28″ vs 0.18″ in the L3): PSF depth −0.24 mag against a 0.055″ product.
- **Epoch-to-epoch zero-point jumps** (pipeline bug, ≤ 5 % per epoch, §7e of the deep note) are not in the errors. In a coadd they
  average into a field-dependent ≲ 0.02–0.05 mag offset.
- Kron on the extended class only. Galaxies that roman-phot calls point get the 1.1″ total (STPSF-corrected), which is too faint for
  resolved ones.
- Bright stars (`det_class = bright_star`) are saturated in single exposures. Their mosaic cores come from the SATURATED-as-jump
  weighting, so treat their photometry as indicative.
- No completeness correction yet (injection tests are next).
- roman-phot mosaic mode: tiles with no bright-star seeds crashed in a debug print (`roman_pointext_demo.py`, `[D1]` block). Fixed by
  skipping empty columns.
