# PID 1084 F158 catalogue v2: measured shapes, a new star / galaxy / compact class, Kron totals (2026-12-18)

Follows notes/completeness1084_injection_2026-12-18.md (the deeper 2σ / SNR 3 detection and its completeness) and
notes/phot1084_full_forced_2026-12-17.md (the forced 5-band photometry code).

## The story in five steps
1. **Cutouts looked wrong.** On the 33″ colour cutouts of the > 10 h area, only 13–20 of the 127–186 detections per
   cutout had an ellipse, because only roman-phot's "extended" class was drawn. Drawing everything gave circles
   on objects that are clearly elongated.
2. **The point class has no shape.** roman-phot stores second-moment axes only for its extended class. Its "point" class
   (909 k of 1.70 M sources) has none, and only 2 % of it carries the `star` flag.
3. **Most "point" sources are galaxies.** F158 concentration f(0.33″)/f(1.1″) < 0.75 (stars ≈ 0.85) for 96 % of non-star
   point-class sources at F158 22–23, 93 % at 24–25, 76 % at 26–27 and 63 % at 27–28. In a deep coadd roman-phot's
   point/extended split is not a star/galaxy split. The deep-photometry note (§7c–7d) already pointed at this.
4. **So (we expected) the old totals of these galaxies are too faint.** `mag_<b>_best` used Kron only for the extended
   class. Point class got the r = 1.1″ aperture with a point-source correction, which misses the outer light of a resolved
   galaxy. *The test (step 3) showed the opposite for most of them, and found a bigger problem: our Kron totals.*
5. **Fix (with the twist from step 3):**
   - measure an adaptive-moment shape for every source;
   - call a source resolved if it is wider than the stars of its own tile;
   - give resolved point-class sources a forced Kron ellipse of their own shape in all five bands;
   - add `class_v2` (star / galaxy / compact / bright_star) and rebuild `mag_<b>_best` from it;
   - **correct every Kron total by −0.115 mag**, measured on injected galaxies (step 3). This applies to the old extended class too.

```mermaid
flowchart TD
  C1[catalogue 2σ / SNR 3<br/>full1084_forced_5band.parquet] --> SH[shapes_full.py, 162 tasks<br/>adaptive moments in F158, local sky]
  M[F158 mosaic tiles] --> SH
  SH --> MS[merge_shapes.py → _v2.parquet<br/>ad_*, resolved, streak, new_vs_default, conf_other]
  MS --> FF[forced_full.py --shapes, 162 tasks<br/>resolved point class → Kron ellipse from ad_*,<br/>masked like extended sources]
  FF --> MF[merge_full.py → class_v2, mag_best<br/>+ merge_shapes.py again]
  MF --> V2[forced_v2/full1084_forced_5band_v2.parquet]
  V2 --> FIG[plots_v2.py + paper fig_catalog_money.py]
```

## Step 1 — shapes for every source (`scripts/phot1084full/shapes_full.py`)
**Adaptive moments** (the method behind HSM and SExtractor's windowed moments): weight the pixels with an elliptical
Gaussian W, measure the weighted second moments M, set the weight's covariance to 2M and repeat until it converges (≤ 40
iterations). For a Gaussian object the weight then matches the object, and sqrt(eig(2M)) = its σ along the major and
minor axes. The PSF is included, and the weight keeps neighbours and noise down.
- Stamp: 31 × 31 px of the F158 mosaic (0.11″ px). Each source's forced-photometry annulus sky (`sky_f158`) is
  subtracted. The centroid is free but must stay within 3 px of the detection, otherwise the measurement is rejected.
- **PSF size per tile:** median sqrt(σ_maj σ_min) of the tile's `star` sources with F158 < 23.5.
- **resolved** = sqrt(σ_maj σ_min) > 1.3 × PSF size. **streak** = σ_min/σ_maj < 0.2 and σ_maj > 2 × PSF size.

```bash
R=/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01084; M=$R/mosaics_full_satjump_20261212; B=$R/mosaic_phot/full_ds2snr3_20261218
sbatch --array=1-162%60 --partition=cpun-2xlg --ntasks=1 --cpus-per-task=1 --mem=16G --time=1:00:00 \
  --wrap "python scripts/phot1084full/shapes_full.py $M $B/forced/full1084_forced_5band.parquet $B/shapes --task \$SLURM_ARRAY_TASK_ID"   # 97686
sbatch --dependency=afterany:97686 --partition=cpun-2xlg --ntasks=1 --cpus-per-task=4 --mem=120G --time=1:00:00 \
  --wrap "python scripts/phot1084full/merge_shapes.py $B/forced/full1084_forced_5band.parquet $B/shapes \
          $R/mosaic_phot/full_20261217/forced/full1084_forced_5band.parquet"                                          # 97687
```
Test tile x08y05 (shallow): 25 s for 9 674 sources, 86 % measured, PSF σ = 0.83 px (FWHM ≈ 0.21″), stellar axis ratio 0.92.

Results (all 1.70 M sources, `forced/full1084_forced_5band_v2.parquet`, summary in `_v2_summary.json`):
| | value |
|---|---|
| measured (converged, centroid ≤ 3 px) | 82.7 % (failures: faint sources the fit wanders off) |
| PSF size, median over tiles | σ = 0.854 px = 0.094″ |
| `star` sources that come out resolved | 2.6 % (so the PSF yardstick works) |
| resolved, roman-phot extended / point / bright_star | 75 % / **61 %** / 0.6 % |
| streak | 6 528, of which **94 % are only in the 2σ detection** |

## Step 2 — Kron totals for resolved point-class galaxies (`forced_full.py --shapes`)
New option. Sources with `resolved & ~star & det_class == point` (column `kron_v2`):
- take semimajor/semiminor/orientation from their adaptive moments (the same convention as roman-phot's extended axes:
  σ in px, angle counterclockwise from +x);
- get the same forced Kron measurement as the extended class: Kron radius measured in F158 within 6 a, ellipse
  k = 2.5 × R1 × (a, b), at least 3.5 px, applied unchanged to all five bands;
- in the object mask (sky annuli, PSF-fit neighbour masking) they get the extended-source radius 2.5 a instead of 4 px.

`merge_full.py` then counts `kron_v2` sources as extended for `mag_<b>_auto` (Kron), and writes
`class_v2` = bright_star / star (the `star` flag) / galaxy (extended or kron_v2) / compact (the rest). Without `--shapes`
both scripts behave as before.
```bash
sbatch --array=1-162%40 --partition=cpun-2xlg --ntasks=1 --cpus-per-task=2 --mem=32G --time=2:00:00 \
  --wrap "python scripts/phot1084full/forced_full.py $M $B/01084/mosaic_phot/filter_F158_n213 notes/figures/depth1084_stack \
          $M/exptime_maps $B/forced_v2 --task \$SLURM_ARRAY_TASK_ID --shapes $B/forced/full1084_forced_5band_v2.parquet"    # 97849
sbatch --dependency=afterany:97849 --partition=cpun-2xlg --ntasks=1 --cpus-per-task=4 --mem=160G --time=2:00:00 \
  --wrap "python scripts/phot1084full/merge_full.py $B/forced_v2 notes/figures/depth1084_stack/stpsf_ee.json && \
          python scripts/phot1084full/merge_shapes.py $B/forced_v2/full1084_forced_5band.parquet $B/shapes \
          $R/mosaic_phot/full_20261217/forced/full1084_forced_5band.parquet"                                          # 97850
```
Array 97849: 162 tiles, **552 963** point-class sources got a Kron ellipse (`kron_v2`). Merge 97850.

| class_v2 | N | what it is |
|---|---|---|
| galaxy | 1 319 313 | roman-phot extended (767 k) + resolved point class (553 k) |
| compact | 338 567 | unresolved, not a star: mostly faint galaxies near the limit (median F158 ≈ 26–27) |
| star | 18 440 | `star` flag (concentration + colour, F158 < 24.5) |
| bright_star | 19 194 | saturated in single exposures |

## Step 3: the twist. Which total is right? (test on the injected galaxies)
First comparison: for the 538 k reclassified galaxies, the Kron total was **fainter** than the old 1.1″ total by
+0.09 (F158 20–22) to +0.20 (24–26). That is the opposite of step 4's expectation. To find out which is right, compare
both with the truth on the injected fake galaxies of the completeness test
(`completeness_20261218/ds2snr3/run*/forced`, 2 seeds; true total = the injected magnitude; the 1.1″ total is unbiased for
point fakes, so the injection convention cancels):

| fake galaxies | old 1.1″ total − true | Kron − true (extended class) |
|---|---|---|
| F158 21–23 | +0.01 | **+0.11** |
| F158 23–25 | 0.00 | **+0.12** |
| r_e < 0.15″ (1.5 px) | 0.00 | +0.12 |
| r_e 0.15–0.33″ | +0.01 | +0.11 |
| r_e 0.33–0.66″ | +0.06 | +0.11 |
| r_e > 0.66″ | **+0.32** | +0.15 |

- **Our Kron totals were 0.115 mag too faint** (median of 2 605 fakes with F158 < 24.5, NMAD 0.03). The light outside a k = 2.5
  Kron ellipse (galaxy wings + PSF wings) was never corrected. This is the same at every depth (0.121 / 0.116 / 0.107 for
  < 0.5 / 0.5–2 / > 2 h), and depends on the profile: n = 1 0.11, n = 4 0.17. **It affects every extended-class Kron
  magnitude in the 12-17 and 2σ catalogues too.**
- The 1.1″ point-source total is right for small galaxies (r_e ≲ 0.33″, most of the reclassified ones) and too faint for
  big ones. So for the reclassified galaxies the old numbers were mostly fine. The real error was in the extended class.
- Fix: `merge_full.py --kron-corr 0.115` multiplies Kron fluxes (and errors) by 10^(0.4 × 0.115) in every band. It is only a
  merge, not a forced rerun (job 98013, then `merge_shapes.py`, `plots_v2.py`, the paper figure).
- After the correction, Kron − old 1.1″ for the reclassified galaxies = −0.02 (F158 20–22), +0.02 (22–24), +0.09 (24–26),
  +0.06 (26–28). The two methods agree to ≤ 0.1 mag. The remaining faint-end difference is noise in the smaller Kron
  ellipses vs the r = 10 px aperture (Kron flux has less noise but finds less of a faint source's wings).

## Step 3 — figures (job 97918, after 97850)
- `scripts/phot1084full/plots_v2.py` → `notes/figures/catalog1084_v2/v2_classes.png`, `v2_streaks.png`, `v2_summary.json`.
- `scripts/paper1084/fig_catalog_money.py` → `notes/figures/catalog1084_v2/fig_catalog_money.png/.pdf`: the paper figure.
  - (a, b) two 20″ cutouts with every detection drawn by `class_v2`;
  - (c) completeness per depth zone;
  - (d) completeness-corrected galaxy counts per depth zone.

![classes](figures/catalog1084_v2/v2_classes.png)
(Remade in job 98013, so panel (c) is after the Kron correction. Before it, the curve sat 0.115 higher: +0.09 to +0.20.)
- (a) Concentration f(0.33″)/f(1.1″) of non-star sources: roman-phot "point" (median 0.35–0.45) and "extended" (0.33–0.5) are
  the same population to F158 ≈ 26. Stars sit at 0.85 (STPSF 0.871).
- (b) Adaptive-moment size: point and extended both lie well above the PSF (σ = 0.094″) and the resolved line
  (1.3 × PSF) to F158 ≈ 28. Point class is ~15 % smaller at fixed magnitude.
- (c) Kron (corrected) − old 1.1″ total for the reclassified galaxies: within ±0.1 mag to F158 ≈ 27. Before the correction it was +0.1–0.2, which is what started step 3.
- (d) The galaxy count rises from 767 k (roman-phot extended) to 1.32 M. Compact sources take over only near the limit.

![streaks](figures/catalog1084_v2/v2_streaks.png)
- 6 528 sources have σ_min/σ_maj < 0.2 and σ_maj > 2 × PSF. 94 % of them are only in the 2σ detection, and only 39 % are
  confirmed in another band (other resolved sources: 43 % new, 96 % confirmed). They are spike and trail fragments: drop
  them with `~streak`. 10 sources have σ_min = 0 (degenerate fits) and should be ignored.

### Paper figure
**Cutout choice (2026-12-18, after the first version):** the first two fields (hand-picked, x07y12 / x06y12) had bright galaxies
whose centres lay just outside the box. They had no ellipse, because only sources centred inside were drawn, and one big
galaxy was cut into small pieces. Two fixes:
- `fig_catalog_money.py` now draws sources centred up to 40 px outside (clipped) and skips `streak` sources.
- `scripts/paper1084/pick_cutouts.py` (job 98020, 4 CPU, 120 GB, ~25 min) chooses the fields objectively. On a 150 px
  lattice in tiles with F158 > 10 h, it rejects any 20″ field with:
  - a > 6σ peak of the smoothed (σ = 1.5 px) F158 image more than 3 px from every catalogue source;
  - a bright (F158 < 23) or big (σ_maj > 6 px) source crossing the edge;
  - a galaxy with σ_maj > 10 px inside;
  - a streak;
  - a star brighter than 20 within 300 px.

  It then ranks the rest by how many 1-mag bins (21–29) have a galaxy, then by the number of galaxies.

  **Only 506 of 7 281 fields (7 %) pass**: most deep fields have at least one uncatalogued 6σ peak (mostly knots inside
  large galaxies and pieces near bright neighbours, not isolated faint sources; check before quoting). Chosen:
  `--centres 33818,44560;31522,43960` (x08y10, 16 h; x07y10, 18 h; 9 magnitude bins each, 50 / 47 galaxies). Top 12:
  `figures/catalog1084_v2/cutout_candidates.csv`. Figure job 98023.
![money](figures/catalog1084_v2/fig_catalog_money.png)

`python scripts/paper1084/fig_catalog_money.py MOSAIC V2_CAT RECOVERED.csv COMPL_TABLE.csv EXPTIME_DIR OUT.png [--centres x,y;x,y]
[--size 20]` (here in job 98013; 4 CPU, 120 GB because it reads the whole catalogue). PNG at 300 dpi + PDF, 7.1″ wide (two columns).

Draft caption:
> **Figure N.** The F158-selected catalogue of PID 1084. (a, b) 20″ × 20″ cutouts in the deepest area (F158 integration 11–12 h;
> RGB = F184, F158, F106 on a common flux scale). Every detection is shown, coloured by its F158 total magnitude:
> galaxies as ellipses of 3× their adaptive second moments, unresolved non-stellar sources as circles, stars as crosses.
> (c) Fraction of artificial point sources (solid) and Sérsic galaxies (dashed) recovered by the detection, in five
> zones of F158 integration time, with logistic fits. The plateau below 1 is the area lost under the light of bright stars
> and large galaxies. (d) Galaxy number counts in each zone, raw (thin) and corrected for completeness where C > 0.5 (points).

## Paper text (methods, to merge with the completeness paragraph)
> **Shapes and classification.** roman-phot's point/extended split is unreliable in the deep coadds: most sources it
> classes as point-like have light profiles much less concentrated than stars. We therefore measure adaptive second
> moments in F158 for every detection, and call a source resolved when sqrt(σ_maj σ_min) exceeds 1.3× that of the stars in
> the same mosaic tile (σ_PSF = 0.094″). This holds for 2.6 % of stars and for 61 % of the sources classed point-like.
> Stars are selected by concentration and F129 − F184 colour to F158 = 24.5. Resolved sources are galaxies. Their total
> fluxes come from a forced Kron ellipse (k = 2.5) defined by their F158 shape and applied unchanged in every band. The
> remaining unresolved sources (compact; 20 % of the catalogue, mostly fainter than F158 = 26) use a 1.1″-radius
> aperture corrected to total with the stellar encircled energy. From the same artificial galaxies used for the
> completeness we find that the Kron aperture misses 0.115 mag (NMAD 0.03; 0.11 for exponential and 0.17 for de Vaucouleurs
> profiles), independent of depth. We correct all Kron fluxes by this amount. Thin, elongated detections (axis ratio < 0.2,
> major axis > 2× PSF; 0.4 %), almost all fragments of diffraction spikes and satellite trails, are flagged.

## Caveats
- The Kron correction is one number for a 70/30 mix of n = 1 / n = 4. Bulge-dominated galaxies are short by
  ~0.05 mag more, and very extended ones (r_e > 0.66″) by a little more. The same correction is applied in every band. PSF
  wings grow toward F184, so the true per-band value differs by a few 0.01 (not measured: fakes only in F158).
- `class_v2 = compact` mixes faint galaxies and faint stars fainter than 24.5 (no star flag there).
- The 12-17 (5σ) catalogue was not re-merged with `--kron-corr`. Its extended-class `mag_*_best` are still 0.115 too
  faint. Rerun `merge_full.py <dir> stpsf_ee.json --kron-corr 0.115` on it if it is used again.
- Files: v2 catalogue `$R/01084/mosaic_phot/full_ds2snr3_20261218/forced_v2/full1084_forced_5band_v2.parquet` (use this);
  the first 2σ catalogue (`forced/`, no shapes, no Kron correction) is kept.

## New columns (v2)
| column | what it means |
|---|---|
| `ad_sig_maj`, `ad_sig_min`, `ad_theta` | F158 adaptive-moment σ along the axes (px, PSF included), angle (deg counterclockwise from +x) |
| `ad_size`, `ad_q` | sqrt(σ_maj σ_min), σ_min/σ_maj |
| `psf_size_tile` | median `ad_size` of the tile's stars (F158 < 23.5) |
| `resolved` | `ad_size` > 1.3 × `psf_size_tile` |
| `streak` | `ad_q` < 0.2 and σ_maj > 2 × PSF: thin features along spikes or trails |
| `kron_v2` | point class, resolved, not a star → forced Kron from its own shape |
| `class_v2` | bright_star / star / galaxy / compact |
| `new_vs_default` | no default-setting (5σ / SNR 5) detection within 2 px |
| `conf_other` | forced PSF SNR > 2 in at least one of F106, F129, F184 (NaN: none covers) |


## Replicate (everything from the mosaics to the paper figure)
Inputs that must exist (all made earlier):
| input | made by |
|---|---|
| `$R/01084/mosaics_full_satjump_20261212/filter_*` (5 bands, one 0.11″ grid) + `exptime_maps/` | notes/mosaic_1084_full_satjump_2026-12-12.md; notes/exptime_map_1084_2026-12-10.md |
| `notes/figures/depth1084_stack/` (stellar ePSFs, `stpsf_ee.json`, `paper_depth_table_v2.csv`) | notes/depth1084_stack_vs_l3_2026-12-17.md, notes/depth1084_paper_depths_2026-12-17.md |
| `$R/01084/mosaic_phot/full_20261217/forced/full1084_forced_5band.parquet` (default-setting catalogue, only for `new_vs_default`) | notes/phot1084_full_forced_2026-12-17.md |

One driver, three stages. Start each after the previous one has finished, because some steps read files when they are
submitted. Every stage sources `~/env.sh` (PARTITION=cpun-2xlg) and exports the MAST token itself:
```bash
cd ~/roman-mast-tools
bash scripts/paper1084/make_catalog_v2.sh stage1   # detection + forced 5-band          (~1 h + ~1.5 h)
bash scripts/paper1084/make_catalog_v2.sh stage2   # shapes → Kron for resolved point class → merge  (~2 h)
bash scripts/paper1084/make_catalog_v2.sh stage3   # completeness, checks, figures, cutout pick       (~1.5 h)
# then the paper figure with the picked centres (the command is printed by stage3):
sbatch --partition=cpun-2xlg --ntasks=1 --cpus-per-task=4 --mem=120G --time=0:40:00 --wrap \
  "python scripts/paper1084/fig_catalog_money.py $M $V2 $C/recovered.csv notes/figures/completeness1084_ds2snr3/completeness_table.csv \
   $M/exptime_maps notes/figures/catalog1084_v2/fig_catalog_money.png --centres '33818,44560;31522,43960'"
```
`TAG=YYYYMMDD` writes to new folders (`full_ds2snr3_$TAG`, `completeness_$TAG`) instead of overwriting.

```mermaid
flowchart TD
  subgraph S1[stage1]
    D[roman-phot --mosaic-dir F158<br/>--det-sigma 2 --det-sigma-extended 2 --snr-threshold 3<br/>36 CPU 170 GB, ~1 h] --> F[run_forced.sh: forced_full.py ×162<br/>2 CPU 32 GB each + merge_full.py]
  end
  subgraph S2[stage2]
    SH[shapes_full.py ×162<br/>1 CPU 16 GB, 25 s–3 min] --> MS[merge_shapes.py → _v2]
    MS --> FK[forced_full.py --shapes ×162]
    FK --> MK[merge_full.py --kron-corr 0.115<br/>+ merge_shapes.py → forced_v2/_v2.parquet]
  end
  subgraph S3[stage3]
    IJ[completeness run.sh: inject.py + roman-phot<br/>same DETARGS, 2 seeds × 26 tiles × 500] --> FI[run_forced_inj.sh: forced fakes ×52<br/>+ analyse.py]
    CH[new_sources_check.py, cutouts_rgb.py,<br/>plots_v2.py, pick_cutouts.py]
  end
  F --> SH
  MK --> IJ
  MK --> CH
  FI --> PF[fig_catalog_money.py]
  CH --> PF
```

What each step was run as here (job IDs, so the logs in `_runs/` can be found; `roman-cmdlog --find PATH` lists roman-phot runs):
| step | script | jobs (2026-12-18) |
|---|---|---|
| detection 2σ / SNR 3 | `roman-phot --mosaic-dir ... --det-sigma 2 --det-sigma-extended 2 --snr-threshold 3` | 97442 |
| forced 5-band + merge | `scripts/phot1084full/run_forced.sh` (env DET, OUT, FIG) | 97443, 97444 |
| completeness at the default setting (first look) | `scripts/completeness1084/run.sh`, `run_forced_inj.sh` | 97036–97038, 97111–97112 |
| threshold scan (10 settings × injected / negated tiles) | `scripts/completeness1084/run_thresh.sh`, `make_neg.py`, `thresh_analyse.py` | 97094–97107, 97366–97374 |
| completeness at 2σ / SNR 3 | thr/ds2_snr3 (seed 1) + 97446 (seed 2), `run_forced_inj.sh` | 97101, 97446, 97447, 97448 |
| new-source checks, first cutouts | `new_sources_check.py`, `cutouts_rgb.py` | 97681, 97680, 97682–97685 |
| shapes + merge | `shapes_full.py`, `merge_shapes.py` | 97686, 97687 |
| forced with `--shapes` + merge | `forced_full.py --shapes`, `merge_full.py`, `merge_shapes.py` | 97849, 97850 |
| Kron-corrected merge + figures | `merge_full.py --kron-corr 0.115`, `plots_v2.py`, `fig_catalog_money.py` | 98013 |
| cutout pick + final paper figure | `pick_cutouts.py`, `fig_catalog_money.py --centres ...` | 98020, 98023 |
The driver reproduces the final path only, not the default-setting look or the threshold scan. Rerun those with
`run.sh` (empty DETARGS) and `run_thresh.sh` if needed.

Decisions, and why (so a rerun can change them on purpose):
| choice | value | why (section) |
|---|---|---|
| detection | `--det-sigma 2 --det-sigma-extended 2 --snr-threshold 3` | the default 5σ is ~15σ in the smoothed image; 2/3 gives m50 ≈ 5σ depth − 0.2–0.4 with noise false < 0.1 %; 1.5σ loses to blending; SNR 2 adds 0.05 mag (completeness note, part 2) |
| resolved | ad_size > 1.3 × tile PSF size | 2.6 % of stars pass it |
| streak | q < 0.2 and σ_maj > 2 × PSF | 94 % new, 39 % confirmed in other bands |
| Kron correction | 0.115 mag, all bands | median of 2 605 injected galaxies (F158 < 24.5), the same at every depth |
| fakes | 50 % ePSF points, 50 % Sérsic (70 % n = 1), r_e median 0.20″ at F158 = 24 | matches measured sizes; galaxy mix sets the Kron correction |

Checks that a rerun should reproduce (± seeds and SLURM noise):
- stage1: 1 695 514 detections; median 5σ PSF limit at the sources ≈ 28.1 (F158).
- stage2: 82.7 % with shapes; PSF σ = 0.854 px; 61 % of point class resolved; 6 528 streaks; 552 963 `kron_v2`;
  class_v2 = 1 319 313 galaxy / 338 567 compact / 18 440 star / 19 194 bright_star.
- stage3: point m50 = 26.69 / 26.96 / 27.65 / 28.22 / 28.68 in the five depth bins; galaxy Kron − true ≈ 0 after correction.

Known gaps:
- Completeness only in F158 (fakes are injected in F158 only).
- `run_forced_inj.sh` lists its tasks from `truth.csv` when it is submitted. stage3 therefore submits it from a short job that waits for the seeds.
- That short job calls `sbatch` from a compute node. If a cluster does not allow this, run `run_forced_inj.sh` by hand after the seeds.
