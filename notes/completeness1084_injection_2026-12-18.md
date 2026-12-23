# PID 1084 F158 detection completeness from source injection (2026-12-18)

Follow-up to notes/phot1084_full_forced_2026-12-17.md. That note's money plot, panel (b), showed F158-selected counts
summed over the whole 2.05 deg². That mixes depths from 0.08 h to 14 h, so the turnover at F158 ≈ 25.5 is "where the
shallow outskirts (most of the area) stop", not a property of the sky. Here we (1) split the counts by depth and (2) measure
the detection completeness C(m, t) by injecting artificial sources into the real mosaic and rerunning the same detection.

## Why injection, and what "completeness" means here
C(m, t, type) = the fraction of sources of total magnitude m, type (point / galaxy), in a region of F158 integration time t,
that the F158 roman-phot detection (`--mosaic-dir`, same options as job 96354) finds within 0.22″ (2 px) of the true position.
Fakes go into the **real pixels** (real correlated noise, real neighbours, real sky residuals), so the test includes
everything that makes the detection lose sources: noise, blending with real neighbours, masking near bright stars, and the
deblending and classification steps.

## Method
```mermaid
flowchart TD
  CAT[full forced catalogue<br/>texp_f158 per source] --> SEL[select_tiles.py: 26 tiles,<br/>5–6 per depth bin, most-filled first]
  SEL --> INJ
  EP[F158 stellar ePSF P0<br/>+ STPSF EE 1.1''] --> INJ[inject.py per seed:<br/>500 fakes per tile, m 21–30 uniform<br/>50 % points, 50 % Sérsic galaxies]
  M[full satjump F158 mosaic tiles] --> INJ
  INJ --> RUN[RUN/filter_F158_n213/tiles:<br/>26 modified copies + 137 symlinks]
  RUN --> RP[roman-phot --mosaic-dir RUN --mosaic-tiles 26 tiles<br/>same config as the real run]
  RP --> AN[analyse.py: match ≤ 2 px,<br/>C per depth bin, logistic fit, m50 / m90,<br/>flux bias, corrected counts]
  EX[exptime map F158 bin8] --> AN
```
Details of the fakes (`scripts/completeness1084/inject.py`):
- **Points**: the F158 stellar ePSF used by the forced photometry (cell 261p72x37y67, 21 × 21 native 0.11″ px), normalised
  so its r ≤ 1.1″ sum = F · EE(1.1″) (STPSF, `stpsf_ee.json`). The model is cubic-shifted to a random sub-pixel position.
- **Galaxies**: Sérsic n = 1 (70 %) or n = 4 (30 %). Intrinsic half-light radius is log-normal, median 0.20″ at F158 = 24 and
  0.02″ smaller per magnitude fainter, with 0.2 dex scatter. Axis ratio U(0.3, 1), random angle. The model is rendered 5×
  oversampled, convolved with the same ePSF, and scaled to F · EE(1.1″) like the points. These sizes are chosen to match the
  measured F158 second-moment sizes of the extended detections (median semi-major σ 1.7 px at 24, 0.9 px at 26, PSF
  included).
- **Positions**: at least 150 px inside the tile, because roman-phot pads each tile with 128 px of its neighbours and the
  neighbours carry no fakes. Also NEXP > 0, ≥ 12 px from every real detection, and ≥ 25 px from other fakes. So a detection
  within 2 px of a fake is that fake, and the fakes add only ~8 % to a tile's source count.
- Magnitudes are drawn uniform in 21–30 (total AB).
- Check (smoke test, x07y11, 20 fakes): the flux added to the tile = injected total + 0.09 mag, i.e. F · EE(1.1″), as intended.

## Commands
```bash
cd ~/roman-mast-tools; source ~/env.sh; export MAST_API_TOKEN="$(cat mast_api_token.txt)"
bash scripts/completeness1084/run.sh          # SEEDS="1 2" by default
```
`run.sh` does, with `PARTITION=cpun-2xlg` from `~/env.sh`:
- `select_tiles.py CATALOG` → 26 tiles:
  - 0–0.25 h: x01y11 x11y06 x06y07 x11y09 x02y14
  - 0.25–0.5 h: x03y11 x03y13 x04y09 x05y08 x06y15
  - 0.5–2 h: x11y11 x05y09 x11y10 x03y12 x04y14
  - 2–8 h: x04y11 x04y12 x09y12 x06y14 x07y13
  - 8–40 h: x07y11 x08y10 x07y12 x06y12 x08y11 x06y11
- per seed S (jobs 97036, 97037): `sbatch --partition=cpun-2xlg --ntasks=1 --cpus-per-task=36 --mem=170G --time=4:00:00
  --wrap "python inject.py M CAT EP RUN --tiles ... --seed S --n 500 && roman-phot --config RUN/config.ini --mosaic-dir
  RUN/filter_F158_n213 --mosaic-tiles ... --workers 26"`. Here `RUN = $R/01084/mosaic_phot/completeness_20261218/runS`, and
  its `config.ini` sets `output_root = RUN/out/`.
- analysis (job 97038, `--dependency=afterany`, 4 CPU, 64 GB): `analyse.py OUT CAT exptime_maps paper_depth_table_v2.csv
  notes/figures/completeness1084`.

## Results, part 1: the original detection setting (roman-phot defaults, `--det-sigma 5 --snr-threshold 5`)
Two seeds × 26 tiles × 500 = 26 000 fakes; 14 094 found. Forced photometry of the fakes with the paper-catalogue code
(`run_forced_inj.sh`: forced array 97111, merge + analysis 97112, after a first try 97039 died on a `/bin/sh` syntax error).

![curves](figures/completeness1084/completeness_curves.png)

| depth bin | median t | points m50 | galaxies m50 | plateau (pt / gal) | 5σ PSF depth law |
|---|---|---|---|---|---|
| 0–0.25 h | 0.16 h | 25.68 | 25.34 | 0.96 / 0.92 | 26.84 |
| 0.25–0.5 h | 0.33 h | 25.97 | 25.61 | 0.94 / 0.92 | 27.19 |
| 0.5–2 h | 1.24 h | 26.62 | 26.36 | 0.94 / 0.89 | 27.87 |
| 2–8 h | 5.1 h | 27.26 | 26.96 | 0.91 / 0.89 | 28.59 |
| 8–40 h | 12.8 h | 27.75 | 27.54 | 0.84 / 0.81 | 29.06 |

What we learned:
1. **The default detection is ~1.4 mag shallower than the data.** m50 is 1.2–1.5 mag brighter than the 5σ PSF depth
   at every depth. Cause: roman-phot puts its `--det-sigma` threshold (5) on the **smoothed** image but in units of the
   **unsmoothed** per-pixel rms (`roman_photometry.py` `detect_sources_segmentation`). Smoothing with the FWHM kernel
   cuts the noise by ~3×, so "5σ" is really a ~15σ cut in the smoothed image.
2. **The plateau (< 100 % at F158 = 21–24) is light from bright sources, not blending.** Missing bright fakes are,
   if anything, further from real detections (median 30 px vs 24 px) and are in the image (checked pixel by pixel). They
   sit on raised background:

   ![plateau](figures/completeness1084/plateau_background.png)

   On clean sky (< 0.5σ above the sky) 97–98 % of bright fakes are found at every depth. The deepest tiles have 21 % of their
   area > 1σ above the sky (stacked bright-star halos and spikes), which gives their 0.83 plateau. Real sources there are lost
   in the same way, so this is a true incompleteness (an effective-area loss). Write it as C = A_eff(t) × C_clean(m, t).
3. **Catalogue magnitudes of the fakes**:

   ![bias](figures/completeness1084/flux_bias.png)

   - Bright end: catalogue − injected = +0.13. **Corrected 2026-12-18 (notes/catalog1084_v2_shapes_2026-12-18.md):**
     the explanation first written here ("+0.09 is my injection convention") was wrong. The 1.1″ totals of the fakes
     come out unbiased (0.00 ± 0.01 for galaxies with r_e < 0.33″), so the convention cancels. For galaxies the +0.12 is the
     **Kron deficit**: light outside the Kron ellipse. It is now corrected with `merge_full.py --kron-corr 0.115`. For
     point sources the offset comes from `psf_norm` (≈ 1.19 in F158). The fakes are the ePSF model itself, while real stars
     need that rescaling, so fake points cannot test the PSF totals. The stars test those instead (PSF − aperture
     = 0.00 ± 0.01, phot1084_full note).
   - Near the limit: −0.2 to −0.5 mag (Eddington: only upward-scattered sources get detected).
   - roman-phot's own `mag_ab` is bimodal (+0.13 shallow, −0.28 deep): the known deep-tile PSF-scale problem of
     roman-phot mosaic mode. It is not used in the paper catalogue.
4. **Depth-split counts** (the fix for panel (b) of the phot1084_full money plot): each depth zone turns over at its own
   limit; they agree at the bright end within ~20 %.

   ![counts](figures/completeness1084/counts_depth_split.png)

## Results, part 2: going deeper (user request 2026-12-18: "pick the sources down to the bottom of the depth")
### Threshold scan
`run_thresh.sh` runs roman-phot on the same 26 tiles for each setting, twice:
- on the run-1 injected tiles → completeness;
- on **negated** original tiles (`make_neg.py`: data → 2·sky − data) → false detections. Real sources become holes, so
  every positive detection there is noise. Count only detections > 150 px inside a negated tile.

```mermaid
flowchart LR
  I[run1 injected tiles] --> RP1[roman-phot --det-sigma X --det-sigma-extended X --snr-threshold Y]
  N[negated original tiles] --> RP2[same settings]
  RP1 --> C[m50, plateau per depth bin]
  RP2 --> F[false detections / real detections]
  C --> P[choose setting]
  F --> P
```
Jobs: negated tiles 97094; scan 97095–97106 (5/5, 3.5/5, 2.5/5, 2/5, 1.5/5, 2/3), 97366–97373 (2.5/3, 2.5/2, 2/2, 3/3);
each `sbatch --partition=cpun-2xlg --ntasks=1 --cpus-per-task=36 --mem=170G --time=3:00:00`, ~10 min; analysis 97107 / 97374
(`thresh_analyse.py`).

![scan](figures/completeness1084/threshold_scan.png)

m50 − 5σ PSF depth (mag) and false-detection fraction (noise, all magnitudes):
| det-sigma / snr | 0–0.25 h | 0.25–0.5 | 0.5–2 | 2–8 | 8–40 h | false (%) | plateau 8–40 h |
|---|---|---|---|---|---|---|---|
| 5 / 5 (old default) | −1.37 | −1.35 | −1.38 | −1.46 | −1.40 | 0 | 0.82 |
| 3.5 / 5 | −0.88 | −1.04 | −0.97 | −1.09 | −1.02 | ≤ 0.004 | 0.79 |
| 3 / 3 | −0.68 | −0.84 | −0.78 | −0.92 | −0.86 | ≤ 0.008 | 0.77 |
| 2.5 / 3 | −0.54 | −0.63 | −0.53 | −0.71 | −0.67 | ≤ 0.013 | 0.75 |
| 2 / 5 | −0.65 | −0.63 | −0.54 | −0.70 | −0.61 | ≤ 0.07 | 0.72 |
| **2 / 3 (chosen)** | **−0.32** | **−0.34** | **−0.33** | **−0.51** | **−0.45** | **≤ 0.09** | **0.72** |
| 2 / 2 | −0.27 | −0.30 | −0.32 | −0.49 | −0.45 | ≤ 0.18 | 0.72 |
| 1.5 / 5 | −0.61 | −0.60 | −0.46 | −0.58 | −0.58 | ≤ 0.73 | 0.68 |

- Lowering both cuts gains ~1.0 mag at every depth: m50 = 28.60 in the deepest tiles (was 27.65).
- Pure-noise false detections stay below 0.1 % of the catalogue (worst in the shallowest tiles).
- The price is blending: at a low threshold the segments grow and merge neighbours, so the bright plateau drops by 4–10
  points. At 1.5σ this costs more than the threshold gains.
- The SNR cut (formal errors, which are 1.0–1.4× too small for apertures) is what binds below det-sigma 2.5. SNR 2 adds only 0.05 mag.
- The m50 that remains is ≈ the 5σ depth of the 0.33″ aperture (m5_ap ≈ m5_psf − 0.45). That is about as deep as a
  detection can go without a PSF-matched filter.
- **Not tested by the negative image:** positive-only artefacts (spike and halo fragments, ghosts). Check the new faint
  sources in the other bands (below).

### Full field with `--det-sigma 2 --det-sigma-extended 2 --snr-threshold 3`
```bash
R=/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01084; M=$R/mosaics_full_satjump_20261212; NEW=$R/mosaic_phot/full_ds2snr3_20261218
sbatch --partition=cpun-2xlg --ntasks=1 --cpus-per-task=36 --mem=170G --time=8:00:00 -J det1084ds2 \
  --wrap "roman-phot --config scripts/phot1084full/config_full_ds2snr3.ini --mosaic-dir $M/filter_F158_n213 --workers 24 \
          --det-sigma 2 --det-sigma-extended 2 --snr-threshold 3"                                   # 97442
DET=$NEW/01084/mosaic_phot/filter_F158_n213 OUT=$NEW/forced FIG=notes/figures/phot1084full_ds2snr3 \
  bash scripts/phot1084full/run_forced.sh 97442                       # forced 97443 (2 CPU, 32 GB, 2 h each), merge 97444
# completeness with the same setting: run 1 = scan output thr/ds2_snr3, run 2 = new detection 97446, forced fakes 97447, analysis 97448
OUT=$C/ds2snr3 CAT=$NEW/forced/full1084_forced_5band.parquet FIG=notes/figures/completeness1084_ds2snr3 \
  bash scripts/completeness1084/run_forced_inj.sh 97446:97444
```

### Results with `--det-sigma 2 --det-sigma-extended 2 --snr-threshold 3`
New catalogue: **`$R/01084/mosaic_phot/full_ds2snr3_20261218/forced/full1084_forced_5band.parquet`**, 1 695 514 sources
(909 k point, 767 k extended, 19 k bright stars), against 971 k at the default setting. Same columns as the 12-17
catalogue (notes/phot1084_full_forced_2026-12-17.md). Figures: `notes/figures/completeness1084_ds2snr3/`, `notes/figures/phot1084full_ds2snr3/`.

Completeness (2 seeds, 26 000 fakes; run 1 = scan job 97101, run 2 = 97446; forced 97447; analysis 97448):

![curves ds2](figures/completeness1084_ds2snr3/completeness_curves.png)

| depth bin | median t | points m50 (old) | m50 − m5 PSF | galaxies m50 (old) | m50 − m5 PSF | plateau pt / gal | plateau, clean sky |
|---|---|---|---|---|---|---|---|
| 0–0.25 h | 0.16 h | **26.69** (25.68) | −0.15 | **26.36** (25.34) | −0.48 | 0.94 / 0.88 | 0.95 |
| 0.25–0.5 h | 0.33 h | **26.96** (25.97) | −0.23 | **26.77** (25.61) | −0.42 | 0.90 / 0.84 | 0.95 |
| 0.5–2 h | 1.24 h | **27.65** (26.62) | −0.21 | **27.34** (26.36) | −0.53 | 0.87 / 0.83 | 0.94 |
| 2–8 h | 5.1 h | **28.22** (27.26) | −0.37 | **27.91** (26.96) | −0.68 | 0.84 / 0.77 | 0.92 |
| 8–40 h | 12.8 h | **28.68** (27.75) | −0.37 | **28.47** (27.54) | −0.58 | 0.73 / 0.71 | 0.90 |

![m50 vs depth](figures/completeness1084_ds2snr3/completeness_vs_depth.png)

- **m50 for point sources is now 0.15–0.37 mag from the 5σ PSF-fit depth**, at the 5σ 0.33″ aperture line. Galaxies are
  ~0.3 mag brighter (their light is spread). The gain over the default is 0.9–1.2 mag at every depth.
- The plateau dropped by 2–11 points. On clean sky it is still 0.90–0.95 (was 0.97–0.98): the lower threshold makes
  segments merge more often. The rest of the plateau loss is again the area under bright light.

Depth-split counts (raw, and ÷ galaxy completeness where C > 0.5):

![counts ds2](figures/completeness1084_ds2snr3/counts_depth_split.png)

- Raw counts now peak at F158 ≈ 26.9 in the > 8 h zone (was 26.0). Corrected counts follow one power law down to each
  zone's m50, with the deepest zone reaching ≈ 28.2.
- **Open:** at F158 = 22–25 the deep zones sit ~1.3× above the shallow ones even before correction. Candidates: Kron
  totals that grow with depth (phot1084_deep note §7d), more deblended pieces in deep coadds, and cosmic variance (0.3 vs
  0.75 deg²). This is not a completeness effect (C ≈ plateau there). Look at it before using the counts for science.
  **Resolved (notes/counts1084_deep_excess_2026-12-18.md):** this is a magnitude-scale effect of the pre-v2 `mag_best`
  (class mix × class-dependent totals changes with depth). In a fixed 0.55″ aperture the ratio is 0.99, and in v2 it is 1.08. Remake this figure from v2.

### Are the new sources real? (job 97681, `new_sources_check.py`)
"New" = no default-setting detection within 2 px: 895 k of 1.70 M (53 %).

![new check](figures/completeness1084_ds2snr3/new_sources_check.png)

- (a) **Faint new sources are mostly real.** Where F106, F129 and F184 all cover, the fraction with forced SNR > 2 in at
  least one of them is 83 % (F158 26–27), 89 % (27–28) and 92 % (28–29). The chance rate for pure noise is 7 %, and old
  sources sit at 99.7 %. If every unconfirmed new source were junk, the faint new sample would be ≈ 85–90 % pure. That is
  a lower limit: the other bands are shallower than F158, so some real F158 sources are below 2σ in all of them.
- (a) "New" sources at F158 = 22–25 (50–65 % confirmed) are mostly **not new objects**. They are bright galaxies cut up
  differently at the lower threshold: a shifted centroid (> 2 px), a merged group, or a shredded piece. Cutout (e)
  below has one example (a group in one dashed ellipse).
- (c) New sources are 2.5–3.4× over-represented within 5″ of bright stars and ~1.5× out to 40″: halo and
  spike fragments, which the negative image cannot test. They are still only 0.7 % of the new sources (old: 1.0 %), because the area is small.
- **Recommendation for paper samples:** keep the full catalogue, but select faint galaxies with (i) `flag & 1 == 0`
  (not near a bright star), (ii) confirmation in another band, or the F158 PSF SNR > 5, and (iii) the completeness of the
  depth zone. A `new_vs_default` column and a confirmation flag in the merged catalogue would make this one line (not done yet).

### Multi-colour cutouts (job 97680, `cutouts_rgb.py`)
Six 33″ cutouts in tiles with F158 ≥ 10 h, chosen for the widest range of extended-source magnitudes, > 650 px from
tile edges, no star brighter than F158 = 18 within 250 px. RGB = F184 / F158 / F106, Lupton asinh on **one flux scale for
all bands** (MJy/sr in units of the F158 noise, so the colours are physical; a first version scaled each band by its own
noise and came out all green). Ellipses = 3 × the second-moment axes; colour = mag_f158_best; dashed = only in the new detection.

![cutouts](figures/completeness1084_ds2snr3/cutouts_rgb_deep.png)

- The dashed magenta and blue ellipses (F158 27–28.4) sit on faint but visible smudges. Most have colour in
  F106/F184 too (they are not green-only).
- Panel (c): two faint new detections lie along a faint diagonal streak (a spike or trail). That is the artefact
  class from check (c).
- Panel (e): a large dashed ellipse around a galaxy pair is a deblending change at the low threshold, not a new object.
- **This figure draws only the extended class (13–20 per cutout), not every detection (127–186 per cutout).** 90 % of
  the detections here are roman-phot "point" class, but only 0–1 per cutout have the `star` flag. The point class in deep
  coadds is mostly compact faint galaxies (median F158 ≈ 26). Version with every detection (circles = point class,
  ellipses = extended, + = star), job 97682:

![cutouts all](figures/completeness1084_ds2snr3/cutouts_rgb_deep_all.png)

  - With all classes drawn, every smudge visible at this stretch is marked. The undrawn objects are the cores of bright
    stars (marked +).
  - About half the detections per cutout are new (54–89), mostly F158 > 27 (magenta and blue). Many of the > 28 ones
    are not visible at this stretch. That is expected near the 5σ limit, but it is the place to look for junk.
  - **Update (jobs 97683–97685): point-class sources get their own shape.** The catalogue has no axes for point class
    (`semimajor_axis` empty), so the first version drew fixed circles. The script now measures adaptive second moments
    (an elliptical Gaussian weight iterated to 2 × the weighted moments, 31 × 31 px F158 stamp) for every non-extended source.
    Sources with sqrt(σ_maj σ_min) > 1.3 × the median of the stars in view get an ellipse of 3 σ; the others stay circles.
    Per cutout: 31–106 point-class sources are resolved, 54–88 are PSF-sized.
  - **roman-phot's point class in the deep mosaic is mostly resolved galaxies.** Concentration f(0.33″)/f(1.1″) < 0.75
    (stars ≈ 0.85) for 96 % of non-star point-class sources at F158 22–23, 93 % at 24–25, 76 % at 26–27 and 63 % at 27–28. Don't
    use `det_class` as a galaxy-shape or size class. Use `conc_f158`, or add adaptive-moment shapes to the catalogue (follow-up).
  - The long thin dashed ellipses along faint diagonal streaks ((c), (d)) are new faint detections on spike or trail
    features. Their adaptive-moment axis ratio (≳ 5) is a useful artefact cut.
  - (a) The bright edge-on galaxy at lower left now has only a dashed point-class circle: at 2σ its segment was split, and
    the main piece moved > 2 px and became "point". This is the bright-end "new" population from check (a).

```bash
sbatch --partition=cpun-2xlg --ntasks=1 --cpus-per-task=2 --mem=32G --time=0:30:00 --wrap "python scripts/completeness1084/cutouts_rgb.py \
  $R/mosaics_full_satjump_20261212 $NEW/forced/full1084_forced_5band.parquet $R/mosaic_phot/full_20261217/forced/full1084_forced_5band.parquet \
  notes/figures/completeness1084_ds2snr3"                                                    # 97680
sbatch --partition=cpun-2xlg --ntasks=1 --cpus-per-task=2 --mem=64G --time=0:30:00 --wrap "python scripts/completeness1084/new_sources_check.py \
  $NEW/forced/full1084_forced_5band.parquet $R/mosaic_phot/full_20261217/forced/full1084_forced_5band.parquet notes/figures/completeness1084_ds2snr3"  # 97681
```
◊
**Continued in notes/catalog1084_v2_shapes_2026-12-18.md:** shapes for every source, `class_v2`, Kron totals for the resolved point class.

## Paper paragraph (draft)
> **Detection and completeness.** Sources are detected in the F158 mosaic with a segmentation algorithm run on the image
> smoothed by a Gaussian of the PSF FWHM. We keep sources with at least five connected pixels above 2σ (σ = the per-pixel
> rms of the unsmoothed image) and an aperture signal-to-noise ratio above 3. This gives 1.70 × 10⁶ sources over 2.05 deg². We
> measured the completeness by injecting 26 000 artificial sources into 26 mosaic tiles that span the full range of F158
> integration time (0.08–14 h). Half were point sources modelled with the empirical stellar PSF; half were Sérsic profiles
> (n = 1 or 4, half-light radii 0.1–0.4″) convolved with it. We then ran the same detection and photometry. Fakes were
> placed away from existing detections, so the test measures losses to noise and to the light of bright neighbours, not
> confusion between fakes. The fraction recovered follows a logistic function of magnitude. For point sources the 50 %
> completeness limit is F158 = 26.7, 27.0, 27.7, 28.2 and 28.7 mag at median integration times of 0.16, 0.33, 1.2, 5.1 and 12.8 h. That is
> 0.15–0.37 mag brighter than the 5σ PSF-fit depth at the same exposure time (Section X). For galaxies the limits are 0.2–0.4 mag
> brighter (26.4–28.5 mag). At bright magnitudes the recovered fraction levels off at 0.90–0.95 on clean sky. It falls to
> 0.71–0.94 when the area covered by the extended halos and diffraction spikes of bright stars and large galaxies is included,
> since 8–21 % of the area lies more than 1σ above the sky. Over the full survey this loss is an effective-area correction
> rather than a magnitude-dependent one. Running the same detection on the negated mosaic gives a false-detection rate from
> noise below 0.1 %. Of the sources fainter than F158 = 26 that the low threshold adds, 83–92 % are detected at > 2σ in at
> least one of F106, F129 or F184, against 7 % expected by chance. The remainder are concentrated around bright stars and flagged.
> Galaxy total fluxes (Kron, corrected by 0.115 mag for the light outside the aperture, measured on the same artificial
> galaxies) are unbiased at bright magnitudes, and scatter brighter by 0.2–0.5 mag at the completeness limit (Eddington bias). We correct number counts by the completeness of each depth zone and use only magnitudes where C > 0.5.

## Things to know
- The plateau is mostly an area effect. Quote C_clean(m, t) together with the bright-light area fraction per depth zone
  (`plateau_vs_depth.csv`), or C(m, t) directly, but don't apply both.
- Completeness is measured at F158 only. In the other bands, F158-selected sources are measured with forced photometry,
  so their completeness = F158 detection × colour distribution. That is not simulated (the fakes were injected in F158 only).
- Fake galaxy sizes follow a simple assumed size–magnitude relation. Larger real galaxies at fixed magnitude are less
  complete than measured here.
- roman-phot's own `mag_ab` for mosaic tiles is still biased in deep tiles (PSF scale). Always use the forced catalogue.
- Costs: one injection seed (26 tiles) = one 36-CPU, 170 GB job of ~10 min. Forced photometry of the fakes = 52 tasks of
  2 CPU, a few min each. Full-field detection at 2σ ≈ 1 h; forced photometry of 1.7 M sources ≈ 1.5 h (40 tasks at a time).
