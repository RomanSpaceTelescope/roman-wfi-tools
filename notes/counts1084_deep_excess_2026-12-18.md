# PID 1084: why deep zones had ~1.3× more F158 = 22–25 sources than shallow ones (2026-12-18)

Open item from notes/completeness1084_injection_2026-12-18.md (depth-split counts): at F158 = 22–25 the > 2 h zones sat
~1.3× above the < 0.5 h zones before any completeness correction. Completeness is ≈ plateau there, so it is not a
detection effect. The candidates were: totals that change with depth, extra deblended pieces in deep coadds, cosmic
variance (0.3 vs 0.75 deg²), or the area.

**Answer: it is a magnitude-scale effect, not extra objects.** With a fixed 0.55″ aperture (`mag_f158_r5`, no corrections)
the 22–25 density is flat with depth: deep/shallow = **0.99** in the v2 catalogue and 1.05 in the 5σ default catalogue. The excess
comes from `mag_f158_best`, whose offset from the aperture magnitude changed with depth in the pre-v2 catalogues:
1. roman-phot's "extended" fraction at 22.5 < r5 < 24.5 falls from 92 % (< 0.5 h) to 14–20 % (> 8 h) (§7c–7d of the deep note).
2. The two classes got different totals: Kron for extended, the 1.1″ point-source total for point.
3. Both totals lie further from r5 in deep data (Kron grows with depth; deep "point" sources are resolved galaxies).

So the same galaxies come out 0.15–0.17 mag brighter in deep zones (median best − r5: −0.22 shallow → −0.39 deep, 5σ default),
and on the steep counts that moves ~1.4× more of them into 22–25. **In v2 (`class_v2`, Kron for resolved point class, Kron correction)
the median best − r5 is flat with depth (−0.36 to −0.40)**, and the excess drops to 1.08×. That is inside the field-to-field scatter (below).

## Commands
```bash
cd ~/roman-mast-tools; source ~/env.sh; export MAST_API_TOKEN="$(cat mast_api_token.txt)"
R=/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01084; M=$R/mosaics_full_satjump_20261212; P=$R/mosaic_phot
# 1. density per depth zone under 16 variants (mag type, class, flags, area, FoF groups, 5σ vs 2σ), cell map   (job 98320, ~5 min)
sbatch --partition=cpun-2xlg --ntasks=1 --cpus-per-task=4 --mem=120G --time=1:00:00 -J excess1084 -o _runs/counts1084/excess-%j.out \
  --wrap "python scripts/counts1084/deep_excess.py $P/full_ds2snr3_20261218/forced_v2/full1084_forced_5band_v2.parquet \
          $P/full_20261217/forced/full1084_forced_5band.parquet $M/exptime_maps notes/figures/counts1084_excess"
# 2. mag_best − mag_r5 and class mix per zone in three catalogues                                              (job 98321, ~3 min)
sbatch --partition=cpun-2xlg --ntasks=1 --cpus-per-task=4 --mem=96G --time=0:30:00 -J best1084 -o _runs/counts1084/best-%j.out \
  --wrap "python scripts/counts1084/best_vs_depth.py $M/exptime_maps notes/figures/counts1084_excess \
          default5s=$P/full_20261217/forced/full1084_forced_5band.parquet ds2_prev2=$P/full_ds2snr3_20261218/forced/full1084_forced_5band.parquet \
          v2=$P/full_ds2snr3_20261218/forced_v2/full1084_forced_5band_v2.parquet"
```
```mermaid
flowchart LR
  C[catalogues: 5σ default, 2σ pre-v2, 2σ v2] --> Z[depth zone per source<br/>F158 exptime map bin8]
  Z --> D[density 22–25 per zone<br/>16 variants] --> R[deep/shallow ratio]
  Z --> O[median mag_best − mag_r5<br/>per zone and class]
  O --> X[offset drifts with depth → excess<br/>flat in v2 → excess gone]
  R --> X
```
Zones: 0–0.25, 0.25–0.5, 0.5–2, 2–8, 8–40 h of F158. Area = bin8 pixels of the exptime map in the zone (0.75, 0.65, 0.13, 0.24, 0.30 deg²).
"deep/shallow" = mean density of the two deepest zones ÷ mean of the two shallowest.

## Results
| variant (22 ≤ m < 25) | 0–0.25 h | 0.25–0.5 | 0.5–2 | 2–8 | 8–40 h | deep/shallow |
|---|---|---|---|---|---|---|
| **5σ default, mag_best** (≈ the open item) | 183 k | 184 k | 199 k | 253 k | 280 k | **1.45** |
| 5σ default, mag_r5 | 174 k | 166 k | 162 k | 176 k | 180 k | 1.05 |
| v2, mag_best | 241 k | 218 k | 204 k | 236 k | 258 k | 1.08 |
| **v2, mag_r5** | 162 k | 154 k | 146 k | 155 k | 160 k | **0.99** |
| v2, mag_best, same-zone interior only (27″ from zone edges) | 241 k | 219 k | 202 k | 236 k | 260 k | 1.08 |
| v2, FoF 1″ groups (summed r5 flux) | 168 k | 156 k | 145 k | 151 k | 156 k | 0.94 |
| v2, roman-phot mag_det | 203 k | 191 k | 179 k | 173 k | 168 k | 0.86 |
| v2, stars only | 4.8 k | 6.0 k | 6.1 k | 5.1 k | 4.5 k | 0.88 |
| v2, mag_r5 20–22 | 18.0 k | 17.3 k | 15.8 k | 15.1 k | 14.8 k | 0.85 |
(densities per deg²; full table `notes/figures/counts1084_excess/excess_tests.csv`)

Median mag_best − mag_r5 at 22.5 < r5 < 24.5 (all classes), and the roman-phot extended fraction:
| catalogue | 0–0.25 h | 0.25–0.5 | 0.5–2 | 2–8 | 8–40 h |
|---|---|---|---|---|---|
| 5σ default | −0.22 | −0.22 | −0.30 | −0.37 | −0.39 |
| 2σ pre-v2 (`forced/`, used in the counts figure) | −0.26 | −0.26 | −0.32 | −0.38 | −0.39 |
| **v2** | **−0.36** | **−0.37** | **−0.40** | **−0.39** | **−0.37** |
| extended fraction | 0.92 | 0.92 | 0.73–0.79 | 0.35–0.39 | 0.14–0.20 |

![tests](figures/counts1084_excess/deep_excess.png)
- (a) Map of 22–25 (r5) density in 56″ cells: the deep centre is not visibly denser than the outskirts.
- (b) Cell density vs depth: flat (red medians 147–163 k/deg²).
- (c) Every fixed-aperture variant stays within ±10 % of the shallowest zone. Only `mag_best` rises in the deep zones.

![best](figures/counts1084_excess/best_vs_depth.png)
- (a) Per class, the total − aperture offset grows with depth in every catalogue. That is selection: deep "extended" are the big
  galaxies, deep "point" are resolved galaxies.
- (b) The class mix changes from extended-dominated to point-dominated.
- In the pre-v2 catalogues (a) × (b) gives a depth-dependent median. In v2 the mix of totals cancels it (table above).

## Other checks
- **Area / edges:** using only pixels 27″ inside a zone (or inside the coverage) changes nothing (1.08 → 1.08). Not the area.
- **Deblending:** FoF members per group (1″ link) at 22–25 grow from 1.08 (shallow) to 1.40 (deep). Deep coadds do split or crowd
  more, but grouping lowers the deep density by only ~5 % (0.99 → 0.94). This is a small effect, not the 1.3×.
- **Cosmic variance:** the cell-to-cell scatter (56″ cells) is 26 % shallow to 41 % deep, against 16 % from Poisson alone. So there is
  clustering, plus deblending scatter in the deep cells. A residual of ±5–8 % between 0.3 and 0.7 deg² zones is plausible.
- **Bright end (r5 18–22) is 15–45 % lower in deep zones. Update (same day, notes/catalog1084_paper_todos_2026-12-18.md): not sky (Gaia flat across zones); saturated cores leave r5 NaN for 57 → 93 % of stars with depth.** Bright stars (the `bright_star` class, 3.7 k → 1.9 k per deg²) and
  roman-phot "extended" at 18–20 (540 → 3 sources) almost vanish there. Stars at 22–25 are also 0.88×. The deep centre has
  fewer bright stars (likely by pointing design, or a latitude gradient; not checked). Bright galaxies in deep tiles end up in
  `bright_star` or in pieces (§7b of the deep note). **Not resolved here: do not use counts brighter than F158 ≈ 22 from
  deep zones without checking.**

## Conclusion and what to use
- Use the **v2** catalogue for counts. Its `mag_f158_best` has a depth-independent offset from a fixed aperture. The deep/shallow
  ratio is 1.08 (mag_best) and 0.99 (r5), consistent with clustering.
- The 1.3× in the completeness note's counts figure came from the pre-v2 2σ catalogue (`forced/`). Remake that figure from v2
  (`analyse.py` with the `_v2.parquet` as CAT) before quoting counts.
- For a depth-robust cross-check, quote counts in a fixed aperture too (r5) next to totals.
