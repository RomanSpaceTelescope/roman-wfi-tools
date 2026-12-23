# 1084 SN candidates (alerts.csv): light curves and cutouts, 2026-12-21

Written for: a graduate student who knows photometry but not this repo.

## What was done
For the 15 candidates in `alerts.csv`, a difference-flux light curve per filter from the 24 epoch mosaics
(`s3-nexus/01084/mosaics_epochs_satjump_20261218/planNN/filter_*/tiles`), ice-corrected with the v5 factors
(`ice_v5/catalogs/lc1084_epochs_ice.parquet`, column `P_ice`; flux = flux / P_ice), plus the v5 catalogue PSF light
curve where the alert lies within 0.35" of a deep source (7 of 15).

```mermaid
flowchart LR
  A[alerts.csv] --> B[stamps 33" from epoch tiles<br/>MJy/sr -> uJy, / P_ice]
  B --> C[template = median of pre-alert epochs,<br/>dropping epochs already >4 sigma above the earliest]
  C --> D[PSF-matching: fit epoch = sum of blurred template<br/>+ shift + plane, excluding r<7 px]
  D --> E[r=3 px aperture flux at the SN centroid x aperture correction]
  E --> F[errors: random apertures + floor from 30 control galaxies]
  F --> G[figures + CSV]
```

Run (SLURM, partition from `~/env.sh`, 8 CPUs, 60 GB, 1.5 h limit; ~10 min):
```
sbatch -p $PARTITION scripts/sn1084/run_control.sbatch   # 30 random galaxies -> error floor (_runs/sn1084/control)
sbatch -p $PARTITION scripts/sn1084/run.sbatch           # candidates; reads the control CSV through SN_CTL
```
Outputs in `notes/figures/sn1084_lc/`: `sn1084_lc_grid.{png,pdf}` (all 15), `RT26xxx_lc_stamps.{png,pdf}`
(light curve, catalogue panel, epoch + difference stamps), `sn1084_diff_lightcurves.csv`,
`sn1084_catalog_lightcurves.csv`, `sn1084_matches.csv`, `stamps_*.npz`.

![grid](figures/sn1084_lc/sn1084_lc_grid.png)

## Lessons / caveats
- `first_seen` in the alerts can be later than the rise (RT26adhk rises at day 13, alert says day 28): the template
  must exclude such epochs, otherwise later points go negative. Fixed by the 4-sigma epoch screen.
- F087 and most F106 have no pre-alert epoch, so no difference light curve (not plotted).
- Control galaxies show a subtraction residual of 1.4-5 % of the host flux per band (F129 worst, 5 %), added in
  quadrature to the errors. F106/F129 control scatter is larger than F158/F184.
- RT26hmb, izw, lzv, mvv, vbl rise through the last epoch (day 61): no peak is covered, and the nearest deep source
  is 1-3" away (no catalogue panel). The wide-open-circle points are the template epochs.
- Aperture flux (r = 0.33") x the per-epoch median fluxtot_ap3/flux_r3 of the forced catalogue; not a PSF fit.
- RT26wqw is noisy (high scatter in template epochs): treat as unconfirmed.

## Control sources (added 2026-12-21)
Each candidate's panel shows a shaded 16-84 % band (dashed median) of its 6 nearest control sources (F158 23-25.5 AB,
flag 0, any class; median distance 13") put through the same template, PSF matching and aperture. Commands:
```
sbatch -p $PARTITION scripts/sn1084/run_control_stars.sbatch   # make_control_stars.py + pipeline -> _runs/sn1084/control_stars
sbatch -p $PARTITION scripts/sn1084/run.sbatch                  # SN_CTL (galaxy error floor) + SN_CTL_STARS (overlay)
```
(8 CPUs, 60 GB, 3 h / 1.5 h limits.) Result on the 90 controls, post-template epochs: median flux +0.007 (F158), +0.012
(F129), +0.014 (F184), +0.019 (F106) uJy; NMAD of S/N 0.8-1.4. But 13-16 % of F158/F184 points exceed 3 sigma, so tails exist
(some controls are probably variable or sit next to bright neighbours); the quoted errors are not Gaussian in the tails.
First attempt used stars at F158 19-22 AB: residuals ~100x the SN flux and a +0.1 uJy offset, so it was not a fair control
(dropped). Sparse early-epoch bands (e.g. RT26hox, phl, acfg) come from 1-2 control sources having data there.

## Catalogue membership and time-ordered cutouts (2026-12-22)
Catalogue match = deep v5 source within 0.35" (`sn1084_matches.csv`, column `id` ≥ 0). Matched: RT26hox (compact, 0.04"),
ipf (galaxy, 0.13"), lzv (compact, 0.07"), kxa (galaxy, 0.29"), kxl (star, 0.11"), adhk (galaxy, 0.17") = 6 of 15; the other
9 have no deep source (nearest 0.4-3.2"), as expected for a transient on a faint or undetected host.
Cutouts: `python -I scripts/sn1084/time_cutouts.py notes/figures/sn1084_lc` (login node, seconds) reads the saved stamps and
writes `RT26xxx_time_cutouts.png`: per band an image row and a minus-template row, epochs left to right by day (grey title = template epoch,
σ = aperture S/N), 4.4" box, green circle 0.8" at the alert position.
