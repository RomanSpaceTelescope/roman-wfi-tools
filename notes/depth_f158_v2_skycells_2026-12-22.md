# Depth of the oversampled f158_v2 skycells (PID 1084 F158), 2026-12-22

Question: how deep are the 9 romancal skycell coadds in `s3-eschlafly/01084/f158_v2/` (0.055″/px, `roman_mos`, drizzle
pixfrac 0.5, ivm-sky weights, 194 pointings), compared with our satjump mosaic
(`s3-nexus/01084/mosaics_full_satjump_20261212/filter_F158_n213_bin1.fits`, 0.11″/px) at the **same sky positions**?

```mermaid
flowchart LR
  A[skycell asdf, raw blocks<br/>data/err/weight/context] --> W[TAN WCS from wcsinfo<br/>same as make_tiles.py]
  O[our bin1 + NEXP cut-out] --> M
  W --> M[source masks both images<br/>3σ, dilate 0.44″, clear 1.7″]
  M --> P[≤4000 random empty positions per cell]
  W & O --> E[ePSF from STARS only<br/>c ≥ c_STPSF−0.08]
  P & E --> R[r=0.33″ ap − annulus 1.1–1.65″, /EE<br/>PSF fit amp+const r≤0.55″<br/>σ = 1.4826·MAD]
  R --> D[5σ AB per cell and per NEXP bin<br/>+ err-array prediction]
```

Method = the v2 paper-depth method (`scripts/depth1084_stack/compare_cell.py`, notes/depth1084_paper_depths_2026-12-17.md v2).
Their flux scale is put on ours by matched-star r=0.55″ fluxes (ratio 0.996–1.000, so it makes no difference).
Their per-pixel N comes from the popcount of `context`.

Commands:
```bash
source ~/env.sh   # wrapper also did `conda activate roman-mast-tools` (printed a harmless "No module named conda"; the env python ran)
sbatch --partition=mem-med --ntasks=1 --cpus-per-task=4 --mem=48G --time=2:00:00 --array=0-8 \
  --job-name=dv2_1084 --output=_runs/depth_v2/%A_%a.out \
  --wrap="bash -lc '... python -I scripts/cmp1084_l3/depth_v2.py /mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01084/analysis/depth_f158_v2 \${C[\$SLURM_ARRAY_TASK_ID]}'"   # job 104044, ~15 min/cell
python -I scripts/cmp1084_l3/plot_depth_v2.py /mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01084/analysis/depth_f158_v2 notes/figures/depth_f158_v2
```
Outputs: `depth_<cell>.json` (summary + NEXP bins), `raw_<cell>.npz` (per-position fluxes) in the S3 folder above.

## Result

![money](figures/depth_f158_v2/depth_f158_v2_vs_ours.png)

| cell | 5σ ap theirs | ap ours | 5σ PSF theirs | PSF ours | from `err` (theirs) | noise corr. theirs | ours |
|---|---|---|---|---|---|---|---|
| 36y66 | 28.59 | 28.69 | 29.40 | 29.34 | 28.95 | 1.83 | 1.59 |
| 36y67 | 28.56 | 28.68 | 29.42 | 29.34 | 28.99 | 1.88 | 1.56 |
| 36y68 | 28.60 | 28.67 | 29.45 | 29.35 | 29.01 | 1.79 | 1.53 |
| 37y66 | 28.60 | 28.70 | 29.38 | 29.37 | 29.02 | 1.78 | 1.61 |
| 37y67 | 28.67 | 28.73 | 29.40 | 29.28 | 28.99 | 1.73 | 1.53 |
| 37y68 | 28.60 | 28.70 | 29.51 | 29.41 | 29.09 | 1.76 | 1.44 |
| 38y66 | 28.51 | 28.63 | 29.39 | 29.42 | 29.03 | 1.68 | 1.38 |
| 38y67 | 28.51 | 28.59 | 29.38 | 29.28 | 28.98 | 1.86 | 1.61 |
| 38y68 | 28.57 | 28.68 | 29.46 | 29.41 | 29.05 | 1.91 | 1.49 |
| **median** | **28.59** | **28.68** | **29.40** | **29.35** | 29.01 | 1.79 | 1.53 |

(N ≈ 105–190 exposures; "noise corr." = measured aperture σ / (pixel σ·√area), 1 = uncorrelated.)

- **Aperture (r=0.33″): the oversampled tiles are 0.09 mag shallower** than ours (all 9 cells, 0.06–0.12).
- **PSF fit: they are 0.05 mag deeper** (7 of 9 cells). Their PSF is sharper (FWHM ≈ 0.19″ vs 0.25–0.28″ by the coarse half-max
  area; EE(0.33″) 0.87 vs 0.83), because drizzle at pixfrac 0.5 doesn't add the bilinear smoothing ours has.
  Same ranking as the romancal drizzle of our own L2 (notes/depth1084_paper_depths_2026-12-17.md: −0.07 ap, +0.05 PSF).
- **Their `err` array is too optimistic by 0.43 mag (×1.5 in σ)** for aperture photometry: drizzle correlates neighbouring
  pixels (correlation factor 1.8 vs our 1.5). Depths or SNRs computed from `err`/`var_*` alone overstate the depth. Scale σ by ~1.5.
- Depth rises with N as expected in both; scatter between bins is ±0.1 mag (≈650 positions per bin).
- These numbers agree with the v2 depth law at this N (deepest F158 28.72 ap / 29.19 PSF).

Caveats: positions must be empty in both masks; ePSF from 73–100 stars per cell (theirs) / 140–214 (ours); WCS is rebuilt
(see notes/audit_f158_v2_vs_ours_2026-12-21.md §1); FWHM is coarse (pixel-quantised).
