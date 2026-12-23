# Statistical errors in the 1084 ice-corrected catalogues (2026-12-21)

Covers the two ice-corrected products:

- **Deep catalogue**: `$R/01084/analysis/ice_v5/catalogs/full1084_forced_5band_v2_ice.parquet`
- **Multi-epoch light curves**: `$R/01084/analysis/ice_v5/catalogs/lc1084_epochs_ice.parquet`

Sources checked: `scripts/phot1084full/merge_full.py` (lines 8, 66, 77, 97–98), `scripts/epoch1084/submit_forced.sh:26`,
`scripts/ice1084/apply1084.py`, and notes `phot1084_full_forced_2026-12-17.md`, `epoch1084_forced_2026-12-18.md`,
`ice_v5_1043_flatfix_2026-12-21.md`. No new jobs were run; this is a reading of the code and the notes.

## 1. How an error is built

The deep and the epoch catalogues use the same code. `forced_full.py` measures each tile, then `merge_full.py` combines
the tiles (the epoch run calls it once per plan, see `submit_forced.sh:26`). The ice step comes last.

```mermaid
flowchart TD
  A[forced_full.py per tile<br/>formal flux error σ_formal<br/>from the ERR array] --> B[× error ratio per tile, band, method<br/>= NMAD at ~400 empty positions / σ_formal]
  B --> C[flux_b_*_err in µJy<br/>statistical only]
  C --> D[mag error = 1.0857 σ/F]
  D --> E{method}
  E -- psf, ap3 --> F[⊕ sys_b = c_star scatter/√n ⊕ 0.02 mag]
  E -- auto Kron --> G[no sys term]
  F --> H[mag_b_best_err<br/>psf_err for stars, auto_err otherwise]
  G --> H
  H --> I[ice step apply1084.py:<br/>flux and error ÷ ⟨F⟩ for the same source<br/>so mag errors stay the same]
```

### Term by term

| term | where it lives | what it means |
|---|---|---|
| σ_formal | from the ERR array | photon + read noise, assuming the pixels are independent |
| error ratio | `err_ratio_<b>_{psf,r3,r5,r10}` | resampling correlates the noise, so the true scatter is larger. The ratio is measured per tile, band and method at ~400 empty sky positions. PSF ≈ 1.0 (0.8–1.2), apertures 1.1–2.9 (it grows with radius and with NEXP) |
| `flux_<b>_*_err` | catalogue | σ_formal × ratio. **The pure statistical error.** |
| `sys_<b>` | catalogue | √[(NMAD(c⋆)/√n)² + 0.02²] mag. The first part is the statistical error of the per-tile aperture correction. The 0.02 mag is the stellar EE(1.1″) difference between our stars and STPSF (job 96324; `merge_full.py:8`) |
| `mag_<b>_{psf,ap3}_err` | catalogue | statistical ⊕ `sys_<b>`. **The floor is ≥ 20 mmag.** |
| `mag_<b>_auto_err` | catalogue | statistical only. The +0.115 mag Kron correction has **no** error attached |
| `mag_<b>_best_err` | catalogue | `psf_err` for `star`, `auto_err` otherwise (`merge_full.py:98`) |
| `lim5_<b>_{psf,r3}` | catalogue | local 5σ limit from the same random positions |

## 2. What the ice correction does to the errors

For each source, `apply1084.py` divides flux and flux error by the weighted mean response ⟨F⟩ of the inputs that cover
it. **The magnitude errors therefore do not change**, and nothing is added for the ice model itself. For the
`_best_ice` magnitudes, use the old `mag_<b>_best_err`. There is no separate `_ice` error column.

Size of the uncertainties the ice step leaves out (none of these are in the errors):

| left out | size | source |
|---|---|---|
| SED assumption (true SED vs flat F_ν) | σ ≈ 4 mmag per star, ≈ 0 on the median, ±30–50 mmag for extreme colours | 1043 test |
| ice model fit (v5.1-rcs, from RCS data) | not propagated. After correction, plan offsets in the median star are 0.6 / 1.2 / 0.3 mmag (F129 / F158 / F184) | money plot below |
| one scalar weight per input, registration < 1″ ignored | not quantified, expected ≪ 1 mmag | ice note |
| **absolute zero point** after stripping `ice_norm` | deep F106 +35 mmag, F158 −10 mmag | ice note. Re-anchor on WDs / Gaia before quoting AB mags |

![ice money plot](figures/ice1084_v5/money_ice1084.png)

*Median star offset per epoch before (grey) and after (black) the ice correction. The flat line after the correction is
the "0.3–1.2 mmag" above. It is a validation of the correction, not a per-source error.*

## 3. The multi-epoch catalogue: the 20 mmag floor, and what it was hiding

`epoch1084_forced_2026-12-18.md` left open why the light-curve errors have a flat ~20 mmag floor. **It is the
0.02 mag term in `sys_<b>`.** The epoch catalogues go through `merge_full.py` (`submit_forced.sh:26`), so
`mag_psf_err` and `mag_ap3_err` include it: the median `sys_<b>` is 20.1 mmag in every band and plan. The term is the
same at every epoch, so it does not belong in light-curve errors.

**Fix (done 2026-12-21).** `scripts/epoch1084/add_stat_err.py` adds to `lc1084_epochs_ice.parquet`:
`sys_epoch` and `mag_{psf,ap3}_err_stat` = √(err² − sys_epoch²). The file before the change is kept as
`lc1084_epochs_ice.before_stat.parquet`. For future runs, `merge_full.py` writes `mag_<b>_*_err_stat`, and
`epoch_lc.py` carries it and plots against it.

```bash
source ~/env.sh; export MAST_API_TOKEN="$(cat mast_api_token.txt)"
R=/mnt/smdc-rom-com-ops/rrn-ops/mrizzo; C=$R/01084/analysis/ice_v5/catalogs
cp $C/lc1084_epochs_ice.parquet $C/lc1084_epochs_ice.before_stat.parquet
sbatch -p mem-big-st --ntasks=1 --cpus-per-task=4 --mem=120G -t 00:40:00 -J staterr1084 \
  -o _runs/epoch1084/staterr_%j.out --export=ALL --wrap \
  "python -I scripts/epoch1084/add_stat_err.py $R/01084/mosaics_epochs_satjump_20261218 $C/lc1084_epochs_ice.parquet \
   $R/01084/mosaic_phot/full_ds2snr3_20261218/forced_v2/full1084_forced_5band_v2.parquet notes/figures/errors1084/errors1084"
# job 103234, ~1 min, 16.35 M rows, all with sys
```

**Result: the floor was hiding a real excess scatter.** Unsaturated stars (deep `class_v2` star, flag 0, ≥ 4 epochs,
ice-corrected PSF mags):

![repeatability](figures/errors1084/errors1084_epoch_repeatability_stat.png)

*Points: one star's rms across epochs. Solid: median rms. Dashed: the catalogue error (with the 0.02 mag term).
Dotted: the statistical error alone. Data: `figures/errors1084/errors1084_epoch_repeatability_stat.csv`.*

| band | at 21–23 mag: median rms | statistical error | rms / stat |
|---|---|---|---|
| F129 | 20–23 mmag | 0.7–2.4 mmag | 9–30 |
| F158 | 21–22 mmag | 0.6–1.9 mmag | 11–39 |
| F184 | 16–18 mmag | 1.3–4.2 mmag | 4–12 |

The rms is flat with magnitude, so this is a systematic of ~15–22 mmag per star per epoch, not photon noise. The old
"rms ≈ error" agreement was a coincidence with the 0.02 mag term. The ice correction removes the *common* offset of each
epoch (median ≤ 1.2 mmag), not this per-star scatter. Candidates, not tested: the ePSF core changes between plans by
up to 9 % (`epsf_per_epoch_1084_2026-12-14.md`) while the fit uses one PSF, and per-SCA flat residuals that differ
between dithers. **Until it is explained, add ~20 mmag (F129/F158) or ~16 mmag (F184) in quadrature to light-curve
errors before any variability cut.**

## 4. Things a user of the catalogue should know

1. **Bands are correlated.** Every band uses the same F158 positions and the same Kron ellipse. A colour from `ap3` or
   `psf` shares the 0.02 mag EE term (it partly cancels), and positional errors move all bands together.
   Colour errors added in quadrature are therefore conservative for `psf`/`ap3` and roughly right for `r5`.
2. **Kron (`auto`) errors are statistical only.** The 0.115 mag Kron correction came from fakes, and its scatter is not
   in the error.
3. **Deep vs epoch.** The deep and epoch errors use the same recipe, each calibrated on its own mosaic's random
   positions.
4. **Absolute AB level.** The ±10–35 mmag zero-point shift from the ice step is not in any error column.

## 5. Recommendation (paper and catalogue README)

| item | recommendation |
|---|---|
| ice error column | don't add one. Quote the ice as a systematic in the text: SED σ 4 mmag, residual epoch offsets ≤ 1.2 mmag |
| 0.02 mag EE term | kept in the deep totals; **done:** `_err_stat` columns for the light curves (§3) |
| zero point | **decided: trust the SOC calibration** (traced to standard stars); no Gaia/WD re-anchor. The +35 / −10 mmag shift is quoted in the paper as the uncertainty of the absolute level |
| paper §5.1 | add one sentence each on: what `best_err` inherits, Kron errors being statistical only, correlated colours |

## Commands

None run (code and notes reading only: `grep` over `scripts/phot1084full/merge_full.py`, `scripts/epoch1084/*`,
`scripts/ice1084/*`).

## 6. Done 2026-12-21 (second pass)

- Paper (`DeepField1084/main.tex`, the errors paragraph at the end of §5): how errors are built, what `best` uses, Kron
  errors being statistical only, correlated colours, the ice as a systematic, the absolute level = SOC, the epoch floor.
  Open `\todo`s: the shift in all five bands, and the source of the floor.
- Code: `merge_full.py` and `epoch_lc.py` now write and use `mag_*_err_stat`; new `scripts/epoch1084/add_stat_err.py`.

## 7. The two paper to-dos (2026-12-21, third pass)

```bash
source ~/env.sh; export MAST_API_TOKEN="$(cat mast_api_token.txt)"; C=$R/01084/analysis/ice_v5/catalogs
sbatch -p mem-big-st --ntasks=1 --cpus-per-task=4 --mem=120G -t 00:40:00 -J floor1084 \
  -o _runs/epoch1084/floor_%j.out --export=ALL --wrap \
  "python -I scripts/epoch1084/floor_diag.py $C/lc1084_epochs_ice.parquet $C/full1084_forced_5band_v2_ice.parquet notes/figures/errors1084/floor1084"
# 103243 (numbers; figure crashed on d.corr), 103246 (rerun with the fix), ~2 min
```

```mermaid
flowchart LR
  R[epoch residual r = mag_ice − star median<br/>stars 20.5–23, ≥ 4 epochs] --> A[A: PSF vs apertures]
  R --> B[B: per plan]
  R --> C[C: vs exposures in epoch]
  R --> D[D: pair correlation vs separation]
  A --> P[PSF part ≈ 13 mmag]
  B --> P
  C --> S[sky-coherent part ≈ 9–10 mmag]
  D --> S
```

**Absolute-level shift from the ice step, all bands** (`figures/errors1084/floor1084_deep_shift.csv`, dmag_ice):

| band | median, all sources | 5–95 % | median, stars |
|---|---|---|---|
| F087 | −2.0 mmag | −23 … +34 | −7.7 |
| F106 | +34.7 | +16 … +38 | +35.4 |
| F129 | −5.8 | −42 … +17 | −38.8 |
| F158 | −10.1 | −24 … +7 | −10.1 |
| F184 | −2.6 | −14 … +17 | +14.5 |

**Epoch floor: two parts** (`floor1084_{method,plan,nexp,paircorr}.csv`):

![floor diagnostics](figures/errors1084/floor1084_floor_diag.png)

*A: NMAD of epoch residuals per method; dotted lines = statistical error. B: per plan. C: against the exposures in that
epoch at the star; dotted = 1/√N. D: correlation of the residuals of star pairs in the same epoch, against separation.*

1. **PSF-fit excess, ≈ 13 mmag (cause NOT the single deep PSF, see §8).** The PSF-fit scatter is 17 / 17 / 13 mmag (F129 / F158 / F184), but r = 0.33″ and 0.55″
   apertures give only 9–10 mmag. It is worst in the plans whose PSF differs most (F158 plan 04: 35 mmag; plans 02–06,
   12–13: 15–25) and best in plans 08–10 (8–10 mmag). This fits `epsf_per_epoch_1084_2026-12-14.md`: the core changes by
   up to 9 % between plans, while the fit uses one deep PSF.
2. **Sky-coherent, ≈ 9–10 mmag.** Residuals of stars in the same epoch are correlated (0.2–0.35 below 1′; amplitude
   ≈ 11 mmag), falling to 0 by ≈ 5′ (one SCA ≈ 7.5′). The scatter drops only slowly with N exposures (C), so it doesn't
   average out like independent per-exposure noise. It looks like per-SCA flat / flux-scale residuals that differ between
   visits. The maps show patches of tens of mmag:

![F158 residual maps](figures/errors1084/floor1084_resid_maps_f158.png)

**For light curves:** use aperture magnitudes (`mag_ap3_ice`), and add ≈ 10 mmag in quadrature to `mag_ap3_err_stat`.
Possible follow-ups: per-plan PSFs for the epoch fits; a per-epoch, per-SCA flux-scale fit on the stars (self-calibration).

## 8. Per-epoch ePSF test (2026-12-22): it does not help

Question: is the PSF-fit excess (17 vs 10 mmag for apertures) because every epoch is fitted with the one deep ePSF?

```mermaid
flowchart LR
  S[deep v2 stars, mag 19.5–22.5,<br/>12 central tiles of each epoch] --> P[epoch_epsf.py:<br/>median stamp per plan × filter<br/>24 ePSFs, 140–300 stars]
  P --> F[submit_forced_epepsf.sh:<br/>forced_full.py with the plan's own ePSF<br/>16 tiles × 10 plans = 160 tasks]
  F --> C[epoch_epsf_compare.py:<br/>same stars, epochs, ice factors]
```

```bash
source ~/env.sh; export MAST_API_TOKEN="$(cat mast_api_token.txt)"; R=/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01084
# 1. ePSFs, array of 10 plans (job 104559, ~2 min each; wrap shell is dash: no bash arrays)
sbatch --array=0-9 -p cpun-2xlg --ntasks=1 --cpus-per-task=4 --mem=48G -t 1:30:00 -J epsfep1084 --export=ALL --wrap \
  "set -- 2 3 4 5 6 8 9 10 12 13; shift \$SLURM_ARRAY_TASK_ID; python -I scripts/epoch1084/epoch_epsf.py $R/mosaics_epochs_satjump_20261218 $V2 notes/figures/depth1084_stack $R/mosaics_epochs_satjump_20261218/epsf_epoch --plans \$1"
# 2. forced photometry on the 16 tiles every plan covers (array 104570, merge 104571)
B=$R/mosaic_phot/full_ds2snr3_20261218 E=$R/mosaics_epochs_satjump_20261218 bash scripts/epoch1084/submit_forced_epepsf.sh 10
# 3. comparison (job 104734, mem-big-st, 120 GB, 4 CPUs)
python -I scripts/epoch1084/epoch_epsf_compare.py $E $C/lc1084_epochs_ice.parquet $V2 notes/figures/errors1084/epepsf
```

| band | NMAD, one deep ePSF | NMAD, epoch ePSF | aperture r = 0.33″ (control) |
|---|---|---|---|
| F129 | 16.4 mmag | 17.5 | 8.5 (identical in both runs) |
| F158 | 17.4 | **19.1** | 10.5 |
| F184 | 13.2 | 13.6 | 9.3 |

825 stars, 14 870 star-epochs, same ice factors. Plan by plan the new scatter is the same or larger (F158 plan 04: 35.8 → 43.4).
The per-plan table is `figures/errors1084/epepsf_by_plan.csv`; the figure `figures/errors1084/epepsf_epsf_compare.png`.

- **The control works:** apertures are unchanged, as they must be (no PSF enters).
- **What the epoch ePSFs do change:** epoch offsets by ≤ 1.8 mmag, because `psf_norm` re-normalises each epoch. The per-star scatter is untouched.
- **The ePSFs themselves:** within a band they differ by ≤ 1.2 % in EE(0.33″) between plans, much less than the 9 % core change that roman-phot sees per SCA,
  because a mosaic PSF blends the dithers. All epoch ePSFs are 3–4 % more concentrated (F158) than the deep ePSF.
- **Conclusion:** the one-PSF mismatch is **not** the cause. The excess is something that varies star to star within an epoch, e.g. the PSF changing across
  the field and with each location's mix of SCAs and dithers (not testable with one ePSF per epoch), centroid error in the forced position, or the sub-pixel phase.
  Not tested. A cheaper test is to check the PSF-fit residual against position on the detector grid and against the number of exposures, or to fit with a local
  (per-tile) ePSF.
- **Recommendation unchanged:** use aperture magnitudes (`mag_ap3_ice`) for light curves and add ~10 mmag.
