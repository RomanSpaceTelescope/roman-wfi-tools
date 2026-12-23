# Is Table 4 (tab:depth) valid for the full 1084 mosaic? (2026-12-20)

Question: the paper now releases the whole mosaic; Table 4's caption says "in the 1 deg² box".

```mermaid
flowchart LR
  A[main.tex Table 4] --> B{column type}
  B -->|law: m1h, s| C[fit to 56'' blocks in box -> valid, extrapolated outside]
  B -->|distribution: Area, t_med, Median, 16-84%| D[box-only -> NOT valid for full mosaic]
  B -->|Deepest 1%, t99.5| E[deep core is inside box -> ~valid, but 1% of a larger area]
```

Sources compared: `notes/figures/depth1084_stack/paper_depth_table_v2.csv` (box), `DeepField1084/figures/fig_depth_area.csv`
(full-field depth maps `depth_v2/`, `depth_v2_psf/`), main.tex lines 268-275, 375-401.

| Filter | Table area (box) | Full-field area (m5≥26, PSF) | main.tex §2 coverage |
|---|---|---|---|
| F087 | 0.40 | 0.40 | 0.40 |
| F106 | 0.86 | 1.47 | ~1.15 |
| F129 | 0.84 | 1.46 | ~1.15 |
| F158 | 0.99 | 2.05 | 1.50 |
| F184 | 0.85 | 1.48 | ~1.15 |

Full-field F158 median t is 0.33 h (main.tex l.270) vs 2.81 h in the box -> median m5(ap) ≈ 27.39 + 1.09 log10(0.33) ≈ 26.9,
not 27.88. Also inconsistent in the text: coverage 1.50 / 1.15 deg² (§2) vs 2.05 / 1.38-1.40 (§4) vs 1.47 (csv).
No new computation was run; a full-field version needs the median/percentiles of the depth_v2 maps (one SLURM job).

## Follow-up: which area to tell the story on (2026-12-20)
- Fig. 5 (fig_depth_F158) shows the whole field and does NOT draw the 1 deg² box; only Fig. 4 (fig_exptime, cyan) does.
- The box (chosen for max F158 time) has shallow corners: F087 covers 40 %, others 86-87 %, F158 median 2.8 h but 56 % < 4 h.
- The deep, repeated region is a blob: F158 m5≥27 = 0.68 deg², ≥27.5 = 0.59, t≥2 h = 0.54 deg²; it coincides with the 1084 prism
  footprint (0.57 of the 0.59 deg²) and with the multi-epoch area.
- Recommendation: define a "deep field" by depth/time contour (e.g. F158 m5≥27.5 or t≥2 h), use it for Table 4 statistics and the
  catalogue zones; keep the box only as the pixel grid of the co-aligned products; full 2 deg² mosaics released with the m5(t) law.

## Done: Table 4 on the deep field, F158 m5(ap) ≥ 27.5 (2026-12-20)
```mermaid
flowchart LR
  A[depth_v2/depth5_F158_bin8.fits<br/>smoothed ap depth] -->|>= 27.5| M[mask 0.587 deg2<br/>deepfield_mask_F158ap_ge27.5.fits]
  E[exptime_maps/*_bin8.fits] --> S[t >= 290 s inside mask]
  M --> S --> L[law m1h + s log t<br/>paper_depth_table_v2.csv] --> T[paper_depth_table_deepfield275.csv -> main.tex Table 4]
```
Command (login node, job 102347):
`sbatch --partition=$PARTITION --ntasks=1 --cpus-per-task=2 --mem=16G --time=0:20:00 -J tabdeep --wrap="python scripts/paper1084/tab_depth_deepfield.py <mosaics_full_satjump_20261212> notes/figures/depth1084_stack/paper_depth_table_v2.csv notes/figures/depth1084_stack/paper_depth_table_deepfield275.csv 27.5"`

| Filter | area | cover | t_med h | median ap/PSF (box→deep) |
|---|---|---|---|---|
| F087 | 0.40 | 67 % | 0.49 | 27.15/27.88 (same) |
| F106 | 0.58 | 99 % | 0.65 | 26.75→27.21 / 27.33→27.82 |
| F129 | 0.58 | 99 % | 1.39 | 27.32→27.63 / 27.81→28.14 |
| F158 | 0.59 | 100 % | 8.07 | 27.88→28.38 / 28.29→28.82 |
| F184 | 0.59 | 100 % | 3.66 | 27.34→27.66 / 27.72→28.05 |

main.tex backup: DeepField1084/writing_log_main_before_deepfield_2026-12-20.tex.bak. Still on "1 deg² box": Fig. 3/4 captions, l.401, l.640 (products), §2 box paragraph.

## Figures 1 and 4 redrawn on the deep field (2026-12-20)
```mermaid
flowchart LR
  M[deepfield_mask_F158ap_ge27.5.fits] -->|scripts/paper1084/deepfield_outline.py, job 102362| N[DeepField1084/figures/deepfield_outline.npz<br/>16 polygons, 0.587 deg2]
  N -->|fig_exptime.py ... DEEP_NPZ, job 102364| F4[fig_exptime: full mosaic, 180 deg turn, cyan = deep field]
  N -->|make_deepfield_skyplot.py --deep, login node| F1[deepfield_skyplot: (b),(c) deep field; (c) comparison fields moved below]
```
Commands:
```bash
M=/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01084/mosaics_full_satjump_20261212
sbatch --partition=$PARTITION --ntasks=1 --cpus-per-task=2 --mem=16G --time=0:15:00 -J dfout --wrap="python scripts/paper1084/deepfield_outline.py $M/depth_v2/deepfield_mask_F158ap_ge27.5.fits DeepField1084/figures/deepfield_outline.npz"
sbatch --partition=$PARTITION --ntasks=1 --cpus-per-task=2 --mem=32G --time=0:20:00 -J figexpt --wrap="python scripts/paper1084/fig_exptime.py $M/exptime_maps $M DeepField1084/figures/fig_exptime DeepField1084/figures/deepfield_outline.npz"
cd DeepField1084/figures && python make_deepfield_skyplot.py --good /tmp/_good.npy --grid /tmp/p01084.json --f158 f158_outline.npz --deep deepfield_outline.npz --out deepfield_skyplot
```
- Fig. 4 now uses the full-mosaic exposure maps (medians in the titles are full-field: F184 0.25 h, all 0.80 h).
- Sky plot keeps only the main deep polygon (> 1000 points); the 1084 marker centre moved slightly (separations 7.4° unchanged).
- Captions of Fig. 1 and Fig. 4 updated in main.tex. Still on the box: Fig. 3 caption (colour composite), l.277 paragraph, l.401, l.640.
