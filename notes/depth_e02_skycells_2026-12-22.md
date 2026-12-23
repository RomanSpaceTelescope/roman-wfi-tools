# Depth of the e02 skycells (PID 1084 F158 + F184), 2026-12-22

> **Use the like-for-like section at the bottom ("e02 vs our plan-02 epoch mosaic").** The first part compares e02 with our
> *all-visit* mosaic. That mixes in exposure count and leans on our m5(N) fit.

Same analysis as notes/depth_f158_v2_skycells_2026-12-22.md, on `s3-eschlafly/01084/e02/{f158,f184}/<cell>/*_coadd.asdf`:
111 skycells per filter, romancal `roman_mos` drizzle 0.055″, **pixfrac 0.7**, ivm-sky weights, skymatch `offset_file`.
**e02 holds the plan-02 visits only** (asn: F158 passes 002 + 003 = 81 L2 in 37y67, F184 pass 001), so per position it
has ~1/4 (F158) and ~1/5 (F184) of the exposures of our full satjump mosaics (`filter_F158_n213`, `filter_F184_n108`).

```mermaid
flowchart LR
  T[e02 asn + coadd per cell] --> J[SLURM array 104058<br/>222 tasks = 111 cells × 2 filters]
  J --> D[depth_v2.py per cell<br/>same positions in e02 and ours]
  D --> P1[plot_depth_e02.py<br/>same-position comparison]
  D --> P2[plot_depth_e02_ownN.py<br/>vs each stack's own N]
```

Commands:
```bash
source ~/env.sh
B=s3-eschlafly/01084/e02; O=/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01084/analysis/depth_e02
ls $B/f158/*/*coadd.asdf $B/f184/*/*coadd.asdf | awk -F/ '{print $(NF-2), $(NF-1)}' > _runs/depth_v2/e02_tasks.txt   # 222 lines
sbatch --partition=mem-med --ntasks=1 --cpus-per-task=4 --mem=48G --time=2:00:00 --array=1-222%60 \
  --job-name=de02_1084 --output=_runs/depth_v2/e02_%A_%a.out \
  --wrap="bash -lc '... read F C <<< \$(sed -n \${SLURM_ARRAY_TASK_ID}p _runs/depth_v2/e02_tasks.txt); \
          python -I scripts/cmp1084_l3/depth_v2.py $O/\$F --base $B/\$F --filter \$F \$C'"        # job 104058, ~1 h total
python -I scripts/cmp1084_l3/plot_depth_e02.py      $O notes/figures/depth_e02 F158 F184
python -I scripts/cmp1084_l3/plot_depth_e02_ownN.py $O notes/figures/depth_e02 F158 F184
```
`depth_v2.py` got `--base`/`--filter` options (default = the f158_v2 run) and skips failing cells.
204/222 tasks succeeded; the 18 failures are 9 edge/low-coverage cells (both filters: no stars for an ePSF, or no overlap with ours).

## Result

![money](figures/depth_e02/depth_e02_ownN.png)

Left/middle: 5σ depth vs the number of exposures in each stack (blue: ours, all visits; red: e02). Right: e02 minus our
m5(N) relation evaluated at e02's N (i.e. *per-exposure* efficiency), and how optimistic e02's `err` array is.

| | F158 | F184 |
|---|---|---|
| cells / NEXP bins | 102 / 533 | 102 / 515 |
| median N: e02 / ours at the same positions | 36 / 116 | 12 / 60 |
| 5σ ap, e02 / ours (same positions) | 27.96 / 28.57 | 27.01 / 27.86 |
| 5σ PSF, e02 / ours (same positions) | 28.66 / 29.24 | 27.53 / 28.41 |
| **e02 − our law at the same N, ap** | **−0.07** (16–84 %: −0.18, +0.01) | **−0.04** (−0.11, +0.04) |
| **e02 − our law at the same N, PSF** | **−0.06** (−0.14, +0.02) | **−0.04** (−0.10, +0.03) |
| `err` prediction − measured (ap) | +0.31 | +0.17 |
| noise correlation e02 / ours | 2.02 / 1.43 | 1.84 / 1.42 |
| flux ratio e02 / ours (stars) | 0.994 | 0.988 |

- The 0.6–0.9 mag gap at the same positions is just exposure count (e02 is one plan).
- **At equal N, e02 is 0.04–0.07 mag shallower than ours**, for both the aperture and the PSF fit. Unlike f158_v2 (pixfrac 0.5),
  the PSF fit gains nothing here: pixfrac 0.7 smooths more (noise correlation 2.0 vs 1.8 for f158_v2), and with only 12–36
  exposures drizzle fills the 0.055″ grid less well.
- e02's `err` array overstates the depth by 0.31 mag (F158) / 0.17 mag (F184): σ is ×1.33 / ×1.17 too small (aperture).
- Flux scales agree to 0.6 % (F158) and 1.2 % (F184).
- Our F158 m5(N) slope is 0.93 mag/dex, flatter than √N (1.25), the known flattening (notes/depth1084_paper_depths_2026-12-17.md).
  The e02 F158 points at N = 18–36 sit on the same relation, so e02 shows the same flattening when it goes from 1 to 2 passes.
- A few e02 F158 bins at N = 9–18 are 0.5–1 mag low: edge cells with few positions and bright-star wings.

Caveats: the same as the f158_v2 note (WCS rebuilt from `wcsinfo`, coarse FWHM, positions empty in both masks).
"Same N" means our NEXP vs e02's context popcount; both count L2 inputs.

## e02 vs our plan-02 epoch mosaic (same exposures): the like-for-like comparison

Our mosaic built from the same plan-02 exposures: `s3-nexus/01084/mosaics_epochs_satjump_20261218/plan02/filter_F158_n36`,
`filter_F184_n12` (satjump, 0.11″, from `make_catalog_v2.sh stage4`). `depth_v2.py` got `--ours DIR`. Per-position N matches
(median N ratio e02/ours = 1.00).

```bash
O=/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01084/analysis/depth_e02_vs_plan02; OU=s3-nexus/01084/mosaics_epochs_satjump_20261218/plan02
sbatch --partition=mem-med --ntasks=1 --cpus-per-task=4 --mem=48G --time=2:00:00 --array=1-222%60 \
  --job-name=dp02_1084 --output=_runs/depth_v2/p02_%A_%a.out \
  --wrap="bash -lc '... python -I scripts/cmp1084_l3/depth_v2.py $O/\$F --base $B/\$F --filter \$F --ours $OU \$C'"   # job 104283
python -I scripts/cmp1084_l3/plot_depth_matched.py $O notes/figures/depth_e02_plan02 F158 F184
```
204/222 ok (the same 9 edge cells fail).

![matched](figures/depth_e02_plan02/depth_e02_vs_plan02.png)

| | F158 (N 9–36) | F184 (N 3–12) |
|---|---|---|
| **e02 − ours, r=0.33″ aperture** | **−0.12** (16–84 %: −0.16, −0.08) | **−0.07** (−0.10, −0.04) |
| **e02 − ours, PSF fit** | **−0.05** (−0.09, −0.01) | **−0.03** (−0.06, 0.00) |
| per N (F158 18/27/36), ap | −0.13 / −0.12 / −0.11 | (6/9/12) −0.07 / −0.08 / −0.05 |
| per N, PSF | −0.05 / −0.05 / −0.04 | −0.04 / −0.03 / −0.03 |
| e02 `err` prediction − measured (ap) | +0.31 (σ ×1.33 too small) | +0.18 (×1.18) |
| noise correlation e02 / ours | 2.05 / 1.44 | 1.88 / 1.33 |
| flux ratio e02 / ours (stars) | 0.994 | 0.989 |
| FWHM / EE(0.33″) e02 vs ours | 0.19″ / 0.86 vs 0.21″ / 0.84 | EE 0.81 vs 0.79 |

- **Our epoch mosaic is deeper than e02 from the same data**: by 0.12 (F158) and 0.07 mag (F184) in apertures, and 0.05 and 0.03 mag
  in PSF fits. The offset hardly changes with N; nearly every bin is below the 1:1 line.
- The PSF fit gap is smaller because e02's PSF is a little sharper (EE 0.86 vs 0.84), which helps a fit more than a fixed aperture.
- With f158_v2 (pixfrac 0.5, all visits) the PSF fit came out +0.05 *in favour* of romancal. Here, with pixfrac 0.7 and one epoch,
  it is −0.05. Both are small. Ours wins in apertures in every case (−0.09 to −0.12).
- e02's `err` is too optimistic in both filters. For SNR from `err`/`var_*`, multiply σ by ≈1.3 (F158) / 1.2 (F184).
