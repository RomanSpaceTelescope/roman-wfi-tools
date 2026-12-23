# PID 1084 epoch forced photometry on data + dumo, 2026-12-19

The same as notes/epoch1084_forced_2026-12-18.md, but each epoch mosaic is built from **data + dumo** instead of `data`.
`dumo` is the uniform-weight ramp fit correction stored in every 1084 L2. roman-mosaic `--dumo` sets dumo = 0 on SATURATED pixels.
On JUMP_DET pixels where dumo disagrees, it keeps `data` (`roman_dumo.uniform_delta jumps='clip'`).
Everything else is unchanged: the 12-10 grid, the satjump recipe, the deep self-cal patterns, the deep v2 catalogue (positions, Kron radius, star flag) and the deep ePSF.
Only the epoch pixels change, so differences against the `data` run come from dumo alone.

```mermaid
flowchart LR
  L2["L2 data + dumo"] --> M["epoch_mosaics.sbatch DUMO=1 (array 100361, 24)"] --> F["submit_forced.sh (100362) → forced array → merge + epoch_lc.py"]
  F --> C["compare with the data run: epoch zp, repeatability, per-star Δmag"]
```

## Commands sent
```bash
source ~/env.sh; export MAST_API_TOKEN="$(cat mast_api_token.txt)"
R=/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01084; E=$R/mosaics_epochs_dumo_20261219
B=$R/mosaic_phot/full_ds2snr3_20261218; FIG=notes/figures/epoch1084_dumo
sbatch --array=1-24%6 --partition=mem-big-st --ntasks=1 --cpus-per-task=16 --mem=300G --time=48:00:00 \
  -J epmdumo -o _runs/epoch1084_dumo/mosaic-%A_%a.out --export=ALL,E=$E,DUMO=1 scripts/epoch1084/epoch_mosaics.sbatch   # 100361
sbatch --dependency=afterany:100361 --partition=$PARTITION --cpus-per-task=1 --mem=4G --time=0:20:00 -J epsubdumo \
  -o _runs/epoch1084_dumo/submit-%j.out --wrap "E=$E B=$B FIG=$FIG bash scripts/epoch1084/submit_forced.sh"           # 100362
```
`scripts/epoch1084/epoch_mosaics.sbatch` gained the `DUMO=1` switch, which adds `--dumo`. The default behaviour is unchanged.
The forced and merge logs go to `_runs/epoch1084/` (the paths are fixed in submit_forced.sh). Tell them apart by job id.
Expect the 7 plan-13 off-deep tiles to fail harmlessly again.

## Run log
- Epoch mosaics 100361: 24/24 done. Forced array + merge (merge job 100792) done, with the same 7 harmless plan-13 failures on tiles outside the deep mosaic.
  `lc1084_epochs.parquet` and `lc1084_epoch_zp.csv` are in `$E`. The stage-4 figures for this run are in `notes/figures/epoch1084_dumo/`.

## Comparison: data + dumo minus data (2026-12-20)
Script `scripts/epoch1084/compare_dumo.py`. It joins both light-curve tables on (id, plan, band) and keeps flag == 0 and flag_band == 0 in both runs.
That leaves 10.5 M points. It ran as one SLURM job:
```bash
sbatch --partition=$PARTITION --cpus-per-task=4 --mem=120G --time=1:00:00 -J dumocmp -o _runs/epoch1084_dumo/compare-%j.out \
  --wrap "python scripts/epoch1084/compare_dumo.py $R/mosaics_epochs_satjump_20261218 $R/mosaics_epochs_dumo_20261219 \
          $R/mosaic_phot/full_ds2snr3_20261218/forced_v2/full1084_forced_5band_v2.parquet notes/figures/epoch1084_dumo"   # job 102343, ~5 min
```
(`source` in the `--wrap` failed under /bin/sh. The run was fine anyway because the environment came from the submitting shell. This is the same POSIX-sh lesson as before.)

```mermaid
flowchart LR
  A[data lc table] --> J["join on id, plan, band<br/>clean in both"]
  D[dumo lc table] --> J
  V[deep v2: class_v2] --> J
  J --> P1[Δmag vs mag] & P2[Δ per epoch + flux scale] & P3[star rms ratio] & P4["cutouts plan 10 F158<br/>from both runs' tiles"]
```

### Money plots
![](figures/epoch1084_dumo/dumo_dmag_vs_mag.png)
**Δmag vs magnitude.** For stars and galaxies, in every band, with PSF and ap3 photometry, the median Δ is 0 within about 2 mmag
from the bright end down to about 25 mag. The spread grows only at the faint end, where dumo changes the noise realisation of single
sky pixels (the 16–84 % band reaches ±50 mmag at 27). There is no trend with flux, so dumo does not change the linearity of the flux scale.

![](figures/epoch1084_dumo/dumo_dmag_per_epoch.png)
**Per epoch.** The median shift per filter epoch is between −0.8 and +1.3 mmag. Stars brighter than 22 shift slightly positive (dumo is fainter
by ≤ 1 mmag), and galaxies at 22–25 scatter around 0. The epoch flux scale (right panel) is the same in both runs to ≤ 1.5 mmag.
**The F158 plan 13 +29 mmag outlier is still there (+29.9 with dumo), so it is not a ramp-fitting effect.**

![](figures/epoch1084_dumo/dumo_repeatability.png)
**Repeatability.** The star rms across epochs is unchanged: the dumo/data ratio is 0.99–1.02 at 21–24.5 mag in F158 and F184.
It is +5–7 % only in the brightest bin (< 21, few stars, near saturation).

![](figures/epoch1084_dumo/dumo_cutouts.png)
**Cutouts** (plan 10 F158, 51 × 51 px of the epoch tiles, rows: data, data + dumo, difference):
- The four largest |Δ| sources are not ordinary stars. Two are saturated stars, with white masked cores and PSF mags of 22 that are wrong because the
  core is gone. In these, dumo moves the edge of the masked/saturated zone: dumo = 0 on SATURATED pixels plus the JUMP clip, which gives the ring in the difference.
  One is a close bright pair with a ±8.8 DN/s dipole, and one is a bright star with a dipole.
- Typical stars (20.4, 20.7) differ by 1–2 mmag, but the difference image shows a small **dipole in the core**. The data+dumo image is
  shifted by a fraction of a pixel. A likely reason: the uniform-weight ramp fit weights the late reads more than the optimal fit does,
  so any drift of the star during the exposure (guiding) moves the centroid. This hypothesis is not checked here. Forced photometry at fixed positions is not affected at the mmag level.
- Typical galaxies (23.7) show only noise in the difference.

### Bottom line
dumo does not change the 1084 epoch photometry beyond about 1 mmag. It does not change the epoch flux scales or the star repeatability (the ~20 mmag floor is the same),
and it does not explain the F158 plan 13 offset. The only large changes are on saturated stars and bright pairs, which the light-curve analysis should flag out anyway.
Keeping `data` for the 1084 light curves is fine.

### Follow-ups
- Measure the centroid shift dumo − data on unsaturated stars against the guiding (NEA) of each exposure, to test the drift hypothesis.
- Add `mag_psf` brighter than the saturation limit (or a deep `sat` flag) to the light-curve cuts, so saturated cores with fake 22 mag PSF fluxes are dropped.
