# PID 1084 catalogue: the three Section-5 TODOs of the paper (2026-12-18)

The paper section on the catalogue (DeepField1084/main.tex, Section 5) had three open items after
notes/counts1084_deep_excess_2026-12-18.md:
1. compare our counts with published near-infrared counts;
2. completeness in the bands not used for detection (the fakes were injected in F158 only);
3. is the shortage of bright sources in the deep centre real sky (pointing, Galactic latitude) or the catalogue?
Plus: remake the cutout figure from the v2 catalogue.

```mermaid
flowchart TD
  T1[1. counts vs literature] --> C1[CANDELS F160W catalogues from MAST HLSP<br/>GOODS-S Guo+13, UDS Galametz+13] --> R1[counts_vs_candels.py]
  T2[2. per-band completeness] --> I2[inject_band.py: F087/F106/F129/F184 fakes at the F158 fake positions] --> F2[forced_full.py with the F158 fake detection] --> R2[analyse_band.py]
  T3[3. bright-star deficit] --> G3[Gaia DR3 within 2.5 deg, 21 dec strips] --> R3[gaia_star_deficit.py: density vs b, per zone, cross-match]
  T4[cutouts] --> R4[cutouts_rgb.py on the v2 catalogue]
  R1 & R2 & R3 & R4 --> P[paper: figs candels, compbands, gaia, cutouts]
```

## 1. Counts vs CANDELS F160W
Reference data: `hlsp_candels_hst_wfc3_{goodss,uds}-tot-multiband_f160w_v1_cat.fits` from
`https://archive.stsci.edu/hlsps/candels/<field>/catalogs/v1/`, saved in `$R/01084/external/candels/`. VizieR was down
(404 on every catalogue), so the catalogues came from MAST. Areas are the published 173 and 201.7 arcmin². Cuts: photometry flag 0;
stars removed (CLASS_STAR > 0.9 and F160W < 24); used to F160W 26 (GOODS-S) and 25.5 (UDS).
```bash
R=/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01084
sbatch --partition=cpun-2xlg --ntasks=1 --cpus-per-task=2 --mem=96G --time=0:30:00 -J cand1084 --wrap \
 "python scripts/counts1084/counts_vs_candels.py $R/mosaic_phot/full_ds2snr3_20261218/forced_v2/full1084_forced_5band_v2.parquet \
  notes/figures/completeness1084_ds2snr3/completeness_table.csv $R/mosaics_full_satjump_20261212/exptime_maps $R/external/candels \
  notes/figures/counts1084_excess $R/mosaic_phot/full_20261217/forced/full1084_forced_5band.parquet"     # 98668 (variants 98662)
```
Ratio of our galaxy+compact counts (no streaks) to the mean of GOODS-S and UDS, median at F158 21–24
(`counts_vs_candels_variants.csv`):
| our counts | ratio |
|---|---|
| ÷ full completeness C (the paper's Fig. catalog d) | 1.27 |
| ÷ C / plateau (shape only; area under bright light not restored) | **1.08** |
| raw | 1.08 |
| FoF 1″ groups, ÷ C/plateau | 1.09 |
| without the 0.115 Kron correction, ÷ C/plateau | **0.99** |
| 5σ default catalogue, raw | 0.94 |

- Compared like with like (CANDELS restores no area under bright objects and, as far as I know, uses uncorrected Kron totals), **our counts match CANDELS to 1 %**.
  The Kron correction adds 8 %. Dividing by the plateau adds a further 17 %: that is correct for the sky density, but not comparable with CANDELS.
- The shape-only correction also makes the five depth zones agree **3× better** (3–7 % at F158 20.5–23, against 9–14 % with the full C). The plateau
  differs between zones, so dividing by it adds zone-to-zone differences. **Recommendation:** quote counts ÷ C/plateau and give the area loss per zone
  separately, as the completeness note already said ("don't apply both").
- GOODS-S and UDS differ from each other by 3–11 % (field-to-field). Fainter than 24.5 ours rise to 1.25–1.3×, where the CANDELS wide parts are no longer complete.
- Not done: Euclid Q1 H_E counts (EDF-N does not cover this field; no table at hand).

![candels](figures/counts1084_excess/counts_vs_candels.png)

## 2. Per-band (forced) completeness
The other bands are forced at the F158 positions, so C_X = C_F158-detection × P(S/N_X > 5 | detected, m_X). The second factor is measured
by injecting a fake at every F158 fake position (the ds2snr3 runs 1 and 2) in each band. Each fake has the same kind and shape, the band's stellar ePSF
(F087 from 261p72x38y70) and an independent m_X ~ U(21, 30). Forced photometry then uses that run's F158 detection.
```bash
bash scripts/completeness1084/run_band_inj.sh     # inject 98418 (2 × 4 CPU, 48 GB), forced array 98419 (52 × 2 CPU, 32 GB), analysis 98420
# re-analysis with the aperture S/N for galaxies and the figure labels: 98611, 98677 (analyse_band.py)
```
Outputs: `$R/01084/mosaic_phot/completeness_20261218/bands/` (`run1|2/filter_*`, `truth_<band>.csv`, `forced/`, `recovered_bands.csv`), figure and
table in `notes/figures/completeness1084_bands/`. 76 465 band fakes, of which 37 211 are usable (F158-detected, F158 < 26.5, covered in the band).

| band | points: m50 − m5(PSF law) | galaxies (0.55″ S/N): m50 − m5 | bias < 24 mag |
|---|---|---|---|
| F087 | −0.07 to −0.10 | −1.34 to −1.43 | ≤ 0.01 |
| F106 | −0.09 to −0.17 | −1.19 to −1.25 | ≤ 0.05 |
| F129 | −0.05 to −0.09 | −1.01 to −1.14 | ≤ 0.08 |
| F184 | −0.13 to −0.18 | −0.85 to −1.08 | ≤ 0.05 |
- Points: the S/N > 5 point sits on the 5σ PSF depth law within 0.05–0.18 mag in every band and zone. This independently confirms the depth table.
- Galaxies are ~1 mag brighter: their light is spread beyond the 0.55″ aperture (and the PSF S/N is worse still: −0.6 to −1.15).
- Zones with < 250 fakes are dropped (e.g. F129 0.25–0.5 h, 114 fakes, gave a nonsense m50).

![bands](figures/completeness1084_bands/completeness_bands.png)

## 3. Bright sources in the deep centre: Gaia
Gaia DR3 within 2.5° of (265.768, 73.153), G < 20.7, queried from the ESA archive in 21 strips of 0.25° in Dec, because anonymous jobs are capped at
50 000 rows. A 4° query failed with HTTP 500 midway. 119 894 stars, in `$R/01084/external/gaia_strips/`.
```bash
sbatch --partition=cpun-2xlg --ntasks=1 --cpus-per-task=4 --mem=96G --time=0:40:00 -J gaia1084 --wrap \
 "python scripts/counts1084/gaia_star_deficit.py $R/external/gaia_strips roman-grids/p01084_20261210.json \
  $R/mosaics_full_satjump_20261212/exptime_maps $R/mosaic_phot/full_ds2snr3_20261218/forced_v2/full1084_forced_5band_v2.parquet notes/figures/counts1084_excess"
```
(First run 98610 had a bug: stars on the grid but outside F158 coverage, t = 0, were counted in the 0–0.25 h zone, giving ratio 7.4. Fixed with t > 0 in the rerun.)
- Gaia density per depth zone / prediction from the b-gradient fitted outside the footprint: **0.92–1.09 at G = 12–20.7**, no trend with depth.
  The zones differ in mean b by 0.05°. **The sky has no bright-star deficit.**
- Gaia stars G 16–19.5 are matched (< 3 px) for 89–93 %, 84–88 % as `bright_star`. Their `mag_f158_r5` is NaN for **57 % (0–0.25 h) → 93 %
  (8–40 h)**: the saturated core leaves the 0.55″ aperture without valid pixels more often in deep coadds. That is the r5 18–22 deficit of
  notes/counts1084_deep_excess_2026-12-18.md. It is a catalogue effect, and galaxy counts (which exclude saturated stars) are not affected.
- Our `bright_star` density rises with depth (9.0k → 10.8k per deg², 1.24× vs Gaia): some bright galaxies in deep coadds become `bright_star`
  (deep note §7b). The `star` class at 22–25 falls with depth (10.3k → 6.5k): the concentration+colour selection loses stars in deep, crowded tiles. Both are known gaps, not fixed here.

![gaia](figures/counts1084_excess/gaia_star_deficit.png)

## 4. Cutouts from the v2 catalogue
`cutouts_rgb.py` with the v2 catalogue as "new" (job 98422) → `notes/figures/cutouts1084_v2/`. The field selection ranks on mag_best, so 4 of the 6
fields are the same and the order changed. None of them shows streaks now, so the caption no longer mentions them.

## Paper changes (DeepField1084/main.tex)
- Section 5.3: per-band completeness paragraph + Fig. `fig:compbands`.
- Section 5.4: the Gaia paragraph replaces the "deep centre holds half the saturated stars" text (that was wrong) + Fig. `fig:gaia`. CANDELS comparison + Fig. `fig:candels`.
- `fig:cutouts` = v2 cutouts, caption updated. New bib entries: Gaia2023, Guo2013, Galametz2013.
- Left as TODO: Euclid H_E counts; confirm that the CANDELS F160W totals are uncorrected Kron fluxes. The epoch flux-scale TODO is unchanged.
