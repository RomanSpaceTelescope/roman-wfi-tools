# PID 1085 Vega grating edges and spectra in all 8 filters (2026-12-18)

**Goal.** Redo the 2026-12-11 analysis
([vega1085_grating_spectra_2026-12-11.md](vega1085_grating_spectra_2026-12-11.md), F062/F087/F146 from MAST L2)
for the five filters that were reduced locally from L1: F106, F129, F158, F184, F213 (passes 9–18).
Same edges, same spectra, same products, now for all 8 filters.

**Money plots** (all in `notes/figures/vega1085/`, now 8 filters; the 3-filter versions of 2026-12-11 are in `v3filters_20261211/`):
[spectra (mf_glow)](figures/vega1085/money_vega_grating_mfglow.png) ·
[edge λ vs SCA](figures/vega1085/money_edge_lambda_vs_sca.png) ·
[edge λ focal-plane maps](figures/vega1085/money_edge_lambda_fpa.png) ·
[field distortion](figures/vega1085/money_field_distortion_tmpl.png) ·
[η power law](figures/vega1085/money_eta_powerlaw.png) ·
[contrast](figures/vega1085/money_grating_contrast_mfglow.png) ·
[dispersion refit](figures/vega1085/dispersion_refit.png)

## Summary of findings

1. **All 288 exposures were extracted** (8 filters × 36): 576 traces, 4 arms per exposure.
   **None of the new arms saturate.** The median saturated fraction in band is 0 and the worst single trace is 8 %, the same as F087.
   F062 A is still the only arm left out. The 4× longer exposures (155 s) do not hurt, because Vega is fainter in photons/s in the red.
2. **Vega matches CALSPEC × λ⁻¹ × T_SCA to ±5 % in band in every new filter** ([spectra](figures/vega1085/money_vega_grating_mfglow.png)).
   - Lines seen: Pδ/Pγ (F106), Pβ (F129), Br10–Br13 (F158), Pα + Br10 (F184), Brγ (F213).
   - The leftover slopes p (data/model ∝ λ^p, mf_glow) are small: F106 −0.25/+0.49 (A/B), F129 −0.24/−0.36, F158 +0.42/**−1.17**, F184 +0.48/−0.16, F213 +0.12/−0.38.
   - F158 B is the only bad one: it falls 20 % across the band. F158 A does not, so this is not the filter curve.
3. **One fixed sky angle per µm, in every filter.** Blue edges: k × local pixel scale is constant over the 18 SCAs to 0.16–0.23 %, against 0.6 % (B) and 1.8 % (A) for the raw k. θ from the blue edges: A 40.40–40.62″/µm, B 64.49–64.87″/µm.
   - Red edges agree to 0.15–0.22 %, except a few with many failed edges (F129 B, F146 A/B, F184 A red: 1.6–1.9 %). Those come from outliers, not from a trend.
   - Blue edges again give θ about 0.5 % below the red ones in every filter (§4 of the old note).
4. **The band edges per SCA reproduce the STPSF saw-tooth in every filter** ([edge λ vs SCA](figures/vega1085/money_edge_lambda_vs_sca.png)).
   - The STPSF peak-to-peak grows from 45 Å (F087/F106 blue) to 110 Å (F213). The measured rms about STPSF is 4–10 Å on the blue edges and 5–19 Å on the red edges, except F213 A red at 31 Å.
   - The absolute offsets are +1…+16 Å, larger on the red edges (F106/F129/F158/F184 A red +14…+16 Å). F146 red (+67/+43 Å) and F213 A red (+40 Å) stand out.
5. **The grating efficiency is ≈ λ⁻² inside every filter, but F146 is the odd one out** ([η power law](figures/vega1085/money_eta_powerlaw.png)).
   - With a common slope and one scale per filter, q = −1.82/−1.73 (A1/A2) and −2.08/−2.12 (B1/B2), with rms 0.03–0.04 dex.
   - Relative to F146, all seven other filters sit 0.20–0.41×: F062 0.40, F087 0.28–0.35, F106 0.34–0.38, F129 0.31, F158 0.30, F184 0.22, F213 0.20.
   - **Without F146, the filters line up on one smooth curve, with steps of ≤ 20 % between neighbours.** So the "η depends on the filter element" of 2026-12-11 is mostly *F146 being 3–4× brighter*, plus F087 sitting about 15 % low.
   - F146 is the only wide filter. One possible reason is that its element (coating or substrate) scatters differently, but that is a guess and has not been checked.
6. **Absolute contrast** (one arm, in band, tmpl): C_A / C_B = F106 5.7e-6 / 1.1e-6, F129 3.6e-6 / 6.8e-7, F158 2.4e-6 / 4.6e-7,
   F184 1.2e-6 / 2.1e-7, F213 8.1e-7 / 1.4e-7. That is Δm ≈ 13.1 (F106 A) to 17.1 (F213 B) below Vega. The spread over exposures is 9–13 %.
7. **Dispersion refit** (`full` variant, edges + lines):
   - θ_A = 40.33–40.62″/µm and θ_B = 64.72–65.07″/µm for F106/F129/F158/F213.
   - F184 comes out high (41.08/65.57) with ρ0 = −0.8/−1.1″: θ and ρ0 trade off when the band has only one strong line (Pα).
   - The line offsets after the lines-only fit are 0–30 Å for strong lines (Pγ, Pβ, Pα, Brγ in B) and up to 60–70 Å for the weak Br12/Br11 in A.
   - Use the edge-based θ (point 3) for the scale. The refit is only good for λ registration inside a filter.

## 2. What was run

```mermaid
flowchart TD
    L1[MAST L1 passes 9-18] -->|roman-l1-batch, run l1-vega1085-20261217T193454Z| L2[180 local L2 + catalogs<br/>01085/l2/]
    L2 -->|fetch_local.py, 12-task array, job 97397| C[cache: data+dq of Vega's SCA]
    C -->|extract.py, 18 tasks, job 97398| P[parts/*.npz: 288 exposures]
    S[STPSF LSF, 15 tasks, job 97410] --> M
    P -->|chain_all.sbatch, job 97451| A[platescale → analyze edges → refit_dispersion<br/>→ analyze tmpl/lin → money, distortion, edge λ, contrast, trace width]
    A --> M[matched_extract mf_glow → money_glow, money_contrast_glow, eta_powerlaw]
```

All from the repo root, after `source ~/env.sh; export MAST_API_TOKEN="$(cat mast_api_token.txt)"`:

```bash
# 1. cache Vega's SCA from the local L2 (mem-lg, 2 CPU, 12 GB, 1 h, array 0-11; job 97397, ~5 min)
J1=$(sbatch --parsable scripts/vega1085/fetch_local.sbatch)
# 2. per-exposure extraction, skips the 108 done before (mem-lg, 2 CPU, 12 GB, 2 h, array 0-17; job 97398)
sbatch --dependency=afterok:$J1 scripts/vega1085/extract.sbatch
# 3. STPSF cross-dispersion profiles, 5 new filters × WFI01/09/17 (mem-lg, 4 CPU, 16 GB, 2 h, array 0-14; job 97410)
sbatch scripts/vega1085/stpsf_lsf_new.sbatch
# 4. the whole analysis chain (mem-lg, 4 CPU, 32 GB, 4 h; job 97451, ~1 h); 97449 failed, see below
sbatch --dependency=afterok:<2>:<3> scripts/vega1085/chain_all.sbatch
```

Outputs: `/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01085/analysis/vega_grating/` (same files as before, now for 8 filters).
The 3-filter outputs of 2026-12-11 are in `vega_grating/v3filters_20261211/`.

**Code changes** (`scripts/vega1085/`):
- `common.py` (new) holds the filter list, colours, saturated arms (`SAT`), the line list (Brackett lines, Pα and Brγ added), and the 4-column figure grid.
  Every analysis and money script now reads it instead of the hard-coded F062/F087/F146.
  `VEGA_FILTERS=F062,F087,F146` reproduces the old run.
- `fetch_local.py` (new): the same cache as `fetch.py`, read from local `_cal.asdf`. `platescale.py` falls back to the `01085/l2/` catalogs.
- `distortion_money.py`: edges are used if found in ≥ 50 % of exposures (this reproduces the old hand-picked list).
- `eta_powerlaw.py`: the scale relative to F146 was taken from the last filter in the list. That was correct only while F146 was last; it now looks F146 up by name.
- `analyze.py`: the first pass (before any dispersion refit) skips the "refit" curve of the mapping-scatter plot. The first chain (job 97449) crashed there, because the 3-filter refit had been moved aside on purpose. It was fixed and rerun as 97451.

## 3. Things to know / follow-ups

- **F146 ×3–4 brighter grating features than every other filter**: worth checking against a second star or program (e.g. 1028 F129 vs a F146 field) before quoting it.
- **F158 B**: the −1.17 slope is in feature B only. Look at the per-SCA traces (`traces_F158_B_tmpl.npz`) for a glow-template problem near 1.4 µm.
- F213: the thermal sky is higher, so the single-trace noise is the largest of the new filters (B), and the red-edge rms is 19–31 Å.
- θ from the dispersion refit is degenerate with ρ0 in single-line bands (F184). Prefer the edge θ.

## 1. The new data

The L1 → L2 run is `_runs/l1-vega1085-20261217T193454Z` (`roman-l1-batch`, 36 tasks × 5 files; romancal 1.2.0,
CRDS roman_0104). It reduced only Vega's SCA of every exposure (visit N → WFI N), 180 files, all `ok`.
The L2 land in `/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01085/l2/<exp_label>/` with the `_cat.parquet` catalogs.

| passes | filter | exposures | effective exposure time |
|---|---|---|---|
| 9, 10 | F106 | 18 + 18 | 155 s |
| 11, 12 | F129 | 18 + 18 | 155 s |
| 13, 14 | F158 | 18 + 18 | 155 s |
| 15, 16 | F184 | 18 + 18 | 155 s |
| 17, 18 | F213 | 18 + 18 | 155 s |

The old MAST L2 were made with the same romancal 1.2.0 and roman_0104, and use the same photometry convention
(`conversion_megajanskys`, the same pixel area). So the absolute contrast (§8 of the old note) carries over without changes.
The new exposures are 155 s, compared with 41 s before.

## 4. Edge-wavelength maps per filter (2026-12-18, later)

`scripts/vega1085/edges_lambda_fpa.py` now also writes one figure per filter,
`notes/figures/vega1085/edge_lambda_fpa/edge_lambda_fpa_<F>.png`. Each has two rows (blue edge, red edge) and three focal-plane maps per row:
measured Δλ, the STPSF per-SCA prediction, and measured − STPSF. Δλ is the shift from the median over SCAs.
The combined sheet `money_edge_lambda_fpa.png` is still made.
Command: `source ~/env.sh; srun -p mem-lg -c 1 --mem 4G -t 15 --export=ALL python scripts/vega1085/edges_lambda_fpa.py OUT notes/figures/vega1085` (a few seconds).

[F062](figures/vega1085/edge_lambda_fpa/edge_lambda_fpa_F062.png) · [F087](figures/vega1085/edge_lambda_fpa/edge_lambda_fpa_F087.png) ·
[F106](figures/vega1085/edge_lambda_fpa/edge_lambda_fpa_F106.png) · [F129](figures/vega1085/edge_lambda_fpa/edge_lambda_fpa_F129.png) ·
[F146](figures/vega1085/edge_lambda_fpa/edge_lambda_fpa_F146.png) · [F158](figures/vega1085/edge_lambda_fpa/edge_lambda_fpa_F158.png) ·
[F184](figures/vega1085/edge_lambda_fpa/edge_lambda_fpa_F184.png) · [F213](figures/vega1085/edge_lambda_fpa/edge_lambda_fpa_F213.png)

**Are the Vega lines fitted per field (SCA)?** No. The λ scale has two parts:

```mermaid
flowchart LR
    S[all 36 exposures of one filter<br/>18 SCAs × 2 passes, 72 traces] -->|stack on sky radius ρ = r × s_i| F[refit_dispersion.py: ONE fit per filter and feature<br/>edges + lines vs CALSPEC → θ, ρ0]
    W[per exposure: local pixel scale s_i<br/>from that SCA's L2 catalog + WCS] --> L
    F --> L[λ = r × s_i − ρ0 / θ for every exposure]
    L --> E[band-edge λ per SCA → maps]
```

- θ (″/µm) and ρ0 are fitted **once per filter and feature**, on the median of all 72 traces stacked in sky radius.
  The absorption lines only enter that joint fit (and the `lines` variant).
- The only thing that changes per SCA is the measured local pixel scale s_i. So each SCA's edge λ is "where the edge falls, in sky
  arcsec, divided by one common θ".
- That is what makes the maps a test: if each SCA's λ scale had been fitted to its own lines, the filter-edge shifts (±20–60 Å)
  would be absorbed into the per-SCA fit and the STPSF pattern could not be measured.
- A per-SCA line fit is possible as a check. It would show whether the measured − STPSF residuals (rms 6–20 Å) are dispersion errors or
  real filter shifts. But single exposures have only 1–4 lines (F129/F213: one line), so per-SCA θ would be noisy. Fixing θ and fitting a
  per-SCA ρ0 from the lines is the more robust version.

## 5. Per-SCA fit to Vega's lines, θ fixed (2026-12-18, later)

`scripts/vega1085/lines_per_sca.py`. θ and ρ0 stay at the per-filter `full` fit. For every exposure (2 arms averaged) the
continuum-divided spectrum is fitted to the continuum-divided CALSPEC model, using ±0.012 µm windows round each in-band H line.
The free parameters are a shift δλ (equivalent to a per-exposure ρ0) and a line-depth scale. Fits with a depth scale outside 0.3–3 or |δλ| > 75 Å are rejected
(410 of 540 pass). Per SCA, δλ is the mean of the 2 passes, relative to the median over SCAs.
Command: `source ~/env.sh; srun -p mem-lg -c 2 --mem 16G -t 40 --export=ALL python scripts/vega1085/lines_per_sca.py OUT notes/figures/vega1085`
→ [lines_per_sca.png](figures/vega1085/lines_per_sca.png), [lines_vs_edges.png](figures/vega1085/lines_vs_edges.png),
[lines_per_sca_fpa.png](figures/vega1085/lines_per_sca_fpa.png), `OUT/lines_per_sca{.csv,_summary.csv,.json}`.

**Result: at this S/N the lines cannot check the per-SCA λ scale. The edges are the more precise measurement.**
- Features A and B on the same SCA must share one λ zero point, so their difference measures the noise. Per feature (robust σ of A − B, ÷ √2):

  | | F087 | F106 | F129 | F146 | F158 | F184 | F213 |
  |---|---|---|---|---|---|---|---|
  | line shift (Å) | 5.5 | 6.7 | 20 | 8.3 | 7.9 | 17 | 40 |
  | edge residual (Å) | 3.4 | 4.1 | 4.7 | 9.1 | 7.8 | 5.4 | 10.6 |

- The 2 passes agree to 1–3 Å. That is not the real error: the same SCA puts the same pixels and artefacts on the same lines.
- Line shift vs edge residual: r = +0.16 (A), +0.24 (B) over all SCAs. Only F087 (4 Paschen lines) reaches the ±5 Å of the edges.
  F129, F184 and F213 rest on one or two lines (Pβ; Pα + Br10; Brγ), and a single exposure cannot centre them to better than 20–40 Å.
- So the measured − STPSF edge residuals (rms 6–20 Å) cannot be split into "λ scale" and "filter" parts with the lines.
  What would help: stacking all SCAs of one ring of field angle, or a star with sharp lines.

## 6. Sanity check: do all filters blueshift the same way with field position? Yes.

An interference filter seen at angle of incidence α transmits at λ(α) = λ0 √(1 − sin²α/n²) ≈ λ0 (1 − α²/2n²).
So the **fractional** shift Δλ/λ depends on field position only: it is the same for every filter (same effective n) and both edges, and ∝ r²
from the point of normal incidence.

`scripts/vega1085/blueshift.py` uses the measured edge λ per SCA (features A and B on a common zero point, median of passes) as Δλ/λ relative to
the SCA median. It fits Δλ/λ = c(filter, edge) + b·[(x−x0)² + (y−y0)²] to all 16 filter edges together, with (x, y) the SCA centres on the
focal plane (mm, `roman_phot._WFI_SCA_LAYOUT`) and (x0, y0) found by a grid search. Then b is fitted alone per filter and edge, with the centre fixed. The same is done on the STPSF per-SCA edges.
Command: `source ~/env.sh; srun -p mem-lg -c 1 --mem 4G -t 15 --export=ALL python scripts/vega1085/blueshift.py OUT notes/figures/vega1085` (seconds)
→ **[money_blueshift_allfilters.png](figures/vega1085/money_blueshift_allfilters.png)**, `OUT/blueshift{.json,_per_sca.csv}`.

```mermaid
flowchart LR
    E[edge λ per SCA, 8 filters × 2 edges] --> F[Δλ/λ vs SCA median]
    F --> J[one fit: offset per filter & edge + b·r², centre free]
    J --> C{same b for all?}
    S[STPSF per-SCA edges] --> J
```

- **All 8 filters and both edges follow one r² law.** Common b = **−3130 ppm per (100 mm)²** measured, against −3575 ppm in STPSF.
  The outer SCAs (7, 9, 16, 18) are blueshifted by −40…−50×10⁻⁴ (≈ −0.5 %: −50 Å at 1 µm, −110 Å at 2.3 µm), and SCAs 1/10 by ≈ −2×10⁻⁴.
- Per filter and edge, b = −2870…−3670 ppm (the black dashed line in the bar panel). The one outlier is F062 blue, −2310 ppm, measured on feature B only (feature A is saturated).
  There is no trend with λ, so one effective index serves every filter.
- The centre of the law is at (0, −10) mm measured and (0, −4) mm in STPSF: on the axis of symmetry, just below SCAs 1/10.
- **The measured blueshift is ≈ 12 % weaker than STPSF.** measured − STPSF rises outward to +5…+11×10⁻⁴ (SCAs 6, 9, 16, 18).
  That is either the filter (a higher effective n than STPSF assumes) or a radial error of ≈ 0.05–0.1 % in our λ scale: λ ∝ r × local pixel scale, and
  a pixel-scale error that grows with r² would look the same. The lines (§5) are too noisy to tell these apart.
- The STPSF tables follow the law with rms 345 ppm, so STPSF itself is not exactly r². F062/F087 blue are its worst points.
