# 1089 EP9 P2 mosaic: "missing tiles" and bright stars (2026-12-20)

Mosaic: `s3-nexus/01089/mosaics/ep9_pass2_full_gain/filter_{F062,F106,F184,F213}_n84` (array 98894,
`--destripe --sky overlap-gain`, no gain prior; commands in notes/mosaic_1089_ep9_pass2_2026-12-18.md).
Reported hole: RA 316.284273, Dec +43.913520 (21:05:08.2 +43:54:49), next to a very bright star.

## 1. What the hole is: not WCS, not missing data, a broken sky gain

```mermaid
flowchart TD
  A[hole at 316.2843 +43.9135] --> B{tile file exists?}
  B -- yes, x19y19 in all 4 filters --> C{pixels NaN / NEXP 0?}
  C -- no: NEXP 1-3, finite values F062/F106/F184 --> D[mosaic_inputs.csv: inputs covering it]
  D --> E[SCA 17, exposures 2 and 3 of visit 006/023:<br/>sky_gain 0.18-0.45, F062 -0.48 / -0.59]
  E --> F[clean_stars.csv: same SCAs hold a star with<br/>80-97k saturated px, r_core ~240 px]
  F --> G[overlap slope fit dominated by the star's halo and filled core<br/>-> data x0.2 or sign-flipped -> below the black point]
```

Checks (login node, small reads):
- Tiles: 26×24 grid, 614 tile files per filter; the 10 absent ones are empty corners of the top row
  (y23), the same in all filters. **No tile is missing inside the footprint.**
- At the hole, tile `x19y19` pixel (3079, 27): F062/F106/F184 NEXP = 1 (0 % NaN within ±400 px), F213
  has 12 % NEXP = 0 there (a real gap between SCAs in that filter only).
- The inputs on the spot, from `mosaic_inputs.csv` (d → g·d − o):

| filter | input | sky_gain | sky_offset | max n_sat on that SCA |
| --- | --- | --- | --- | --- |
| F062 | 0108909002001001006 exp 2 / 3, SCA 17 | −0.48 / −0.59 | 0 / −0.34 | 45k / 49k |
| F106 | 0108909002001002023 exp 2 / 3, SCA 17 | 0.30 / 0.21 | 0 / −0.21 | 84k / 91k |
| F184 | 0108909002001003006 exp 2 / 3, SCA 17 | 0.26 / 0.18 | 0 / −0.22 | 91k / 97k |
| F213 | 0108909002001004023 exp 2 / 3, SCA 17 | 0.45 / 0.40 | −0.65 / −0.70 | 79k / 85k |

The sky positions of these two inputs (≈ 316.18–316.21, +43.91–43.98) are the black L-shaped blocks
in the screenshot. In F106/F184/F213 these are the **only** inputs with |g − 1| > 0.5 (plus F106 visit
008 exp 3 SCA 17, g = 0.20, at ≈ 314.51 +42.83, the next place to look for a second hole).

## 2. Bigger problem found along the way: the gain solve drifts across the whole mosaic

![gain vs visit](figures/halo1089/gain_vs_visit.png)
![gain map](figures/halo1089/gain_map.png)

The median gain per visit traces a smooth wave along the 28-visit dither chain in **every** filter:
±25 % in F106/F184/F213, 0.4–1.6 in F062 (gain MAD 0.19–0.21, F062 0.41). On the sky it is one
north–south gradient: the bottom of the mosaic is scaled ×1.2–1.3, the top ×0.75. Real detector
gains don't do that. Gains are only constrained relative to each other through overlaps ("mean g = 1
per connected set"), so small per-pair slope biases (stars, halos, sky structure) add up along the
chain like a random walk. Consequence: **fluxes in `ep9_pass2_full_gain` are wrong by up to ±25 %
(F062 ±60 %)** across the field, and colours vary N–S. Fix options, cheapest first:
1. `--sky overlap` (offsets only; flux scale = calibration + the WFI zp table).
2. `--sky overlap-gain --sky-gain-prior 0.01` (gains pulled to 1 unless the overlaps need them).
3. Leave stars/halos out of the overlap blocks (code change: mask r < r_halo of saturated stars
   in the 8×8 block values), which also stops the local failure in §1.

The practice run (§4) compares 1 against the production setting.

## 3. Proposal: bright stars, iteratively, halos removed before stacking

```mermaid
flowchart TD
  S0[all L2 of a filter] --> S1[Pass 1: roman-halo per SCA<br/>empirical ring profile + radial-only angular term<br/>= halo + spikes + grating streaks, core -> DO_NOT_USE]
  S1 --> S2[mosaic of halo-subtracted L2<br/>sky overlap, no gain or gain prior]
  S2 --> S3[Pass 2: per bright star, stack all exposures' residual<br/>+ models in sky coords -> one bright-PSF model per filter<br/>radial profile x flux, spikes at each exposure's PA]
  S3 --> S4[subtract that model from EVERY SCA it touches,<br/>including SCAs without the saturated core<br/>roman-halo cannot model those]
  S4 --> S5[re-mosaic; also mask r < r_halo in the sky/gain overlap fit]
  S5 --> S6{residual ring medians < 0.1 sky sigma?}
  S6 -- no --> S3
  S6 -- yes --> S7[display: core fill + Pixel Clarity stars dim/spikes for the colour picture only]
```

Why per L2 and not on the mosaic: the spikes and grating streaks are fixed to the focal plane,
so each exposure has them at its own position angle and dither. In a stack they blur into the
fan of mismatched spikes seen in the screenshot. The halo also crosses SCA gaps, where
one-sided models fail. roman-halo already does pass 1 on L2 arrays (`remove_halos`,
docs/reference/halo.md): r⁻³ profile to ±30 %, spikes to r_cap, leaves 0.4–3 % inside 3 r_sat.
What it lacks for this star (n_sat 91k → r_sat 170 px, r_cap = 60 r_sat capped at 3000 px):
- SCAs that see only the halo or spikes (no saturated core) are not modelled → pass 2 uses the
  star's sky position and a flux scaled from the SCAs that have the core;
- the star sits at SCA corners in some exposures (SCA 16 exp 1 at (311, 477)), where the polar
  model only sees one side → pass 2's shared model fills in the missing angles.

## 4. Practice run on this star (F106) — job 102344

`scripts/halo1089/practice.sbatch` (partition cpun-2xlg, 1 task × 16 CPUs, 150 GB, 8 h):
1. `roman-asdf --program 1089 --execution-plan 9 --pass 2 --observation 2 --visit V --scas S`
   for the 33 F106 inputs within ~10′ of the star (visits 020 4,5,7,8,9; 021 6,9; 022 15,18;
   023 13–18) → `01089/analysis/halo_practice/raw/01089/l2/`.
2. `python scripts/halo1089/halo_l2.py raw halo_l2`: `roman_halo.remove_halos` (defaults: extent 60,
   r_max 3000) per file, CLEAN written back into a copy of the `_cal.asdf`, core pixels → data 0 +
   DQ DO_NOT_USE; models in `halo_l2/models/`, stars in `halo_l2/halo_stars.csv`.
3. Four `roman-mosaic --l2-dir {raw,halo_l2} --optical-element F106 --destripe --grid-from
   roman-grids/p01089_ep9p2_full.json --near 316.234 43.926 --box 10 10 --sky {overlap-gain,overlap}`
   → `halo_practice/mosaic_{raw,halo}_{overlap-gain,overlap}`.

Results (job 102345, 45 L2, halo step ~25 min at 12 workers, each mosaic 3–6 min, 5457² px, ≥2 exp on 94 %):

![4 panels](figures/halo1089/practice_4panel.png)
![profile](figures/halo1089/practice_profile.png)

| mosaic | gains min–max | ring median − sky at 30″ / 100″ |
| --- | --- | --- |
| raw, overlap-gain (= production) | **0.12**–1.31 | ~30 σ / ~1.5 σ (halo partly hidden by the bad gain) |
| raw, overlap | 1 | ~100 σ / ~4 σ, SCA-shaped steps in the halo |
| halo, overlap-gain | 0.79–1.19 | 0.2 σ / 0.15 σ |
| halo, overlap | 1 | 0.2 σ / 0.15 σ |

- Removing halos before stacking cuts the halo by ×100–500 beyond 20″ (to ≤ 0.2 sky σ) and
  removes the SCA-shaped steps. The halo is what broke the gain fit: with it gone, the worst
  gain goes 0.12 → 0.79.
- Left over: a ~1–4 σ ring inside 10″ (the inner 0.4–3 % roman-halo leaves); the inner spikes;
  and spike/grating-streak segments far out (> r_cap = 3000 px or on SCAs without the core,
  §3 pass 2). Their angles differ per exposure, which confirms they must be done per L2.
- In this small box the gains with halo removal still span 0.79–1.19. That is the chain mode of
  §2 again, so the production rerun should use `--sky overlap` (or a gain prior) on top.

Commands: `sbatch scripts/halo1089/practice.sbatch` (cpun-2xlg, 16 CPU, 150 G, 8 h), then
`python scripts/halo1089/plot_practice.py` (login node, 1 min).

## Next steps (2026-12-20, superseded below)
1. Rerun the full EP9 P2 mosaic (4 filters) from halo-subtracted L2 with `--sky overlap`:
   halo step ≈ 1500 inputs × ~2 min / 12 workers ≈ 4 h per filter on one node (an array over files is better).
2. Pass 2 of §3 (shared per-star model applied to SCAs without the core, larger r_cap for spikes).
3. Code: leave saturated-star discs out of the overlap blocks in roman-mosaic.

### Run log
- Job 102344: downloads ok (45 L2: roman-asdf fetches every exposure of the requested visit × SCA).
  Halo step serial: the first file (visit 020 exp 1 SCA 4) has 1417 saturated stars and took 1830 s,
  so 45 files ≈ 23 h > 8 h. Cancelled.
- Job 102345: same script, `halo_l2.py ... --min-sat 50 --workers 12` (process pool, one file per
  worker; only stars with ≥ 50 saturated px, the faint ones are irrelevant here). The first file,
  already done with min-sat 4, is kept (skipped on rerun).

## 5. Saturated cores from STPSF, image by image

Why: `--clean` (roman_clean) already fills cores with a PSF fit on the ring just outside them,
but its CRDS ePSF stamp is small, so for this star (core radius ~240 px) it falls back to a flat
'plateau' disc (`clean_stars.csv` method = plateau). The idea: a large STPSF per filter × SCA ×
detector position (detector frame, so each exposure gets spikes at its own angle), scaled to
the star's first unsaturated wing.

```mermaid
flowchart LR
  A[raw L2] --> H[halo_l2.py: data - halo model,<br/>core -> 0 + DO_NOT_USE]
  A --> F[ring r_in..r_in+max 20, 0.3 r_in on raw:<br/>flux = median of data-sky / STPSF]
  P[STPSF WFI SCA, filter, x,y<br/>fov 1201, oversample 2, DET_DIST] --> F
  H --> W[add flux x STPSF x taper,<br/>core DQ -> JUMP_DET tie-break]
  F --> W
  W --> M[roman-mosaic --l2-dir, --sky overlap / overlap-gain]
```

Stars with n_sat ≥ 5000 in the practice set (4 images; `halo_l2/halo_stars.csv`):

| image | star | n_sat | r_in (px) | fitted flux (DN/s) | ring scatter |
| --- | --- | --- | --- | --- | --- |
| 020 exp 1 SCA 7 | target (same RA/Dec to 2″; v2 grouped it), at the SCA edge | 21.8k | 83 | 2.3e9 | 0.59 |
| 023 exp 1 SCA 16 | target, at the SCA corner | 28.1k | 94 | 3.7e9 | 0.21 |
| 023 exp 2 SCA 17 | target | 84.0k | 163 | 3.3e10 | 0.27 |
| 023 exp 3 SCA 17 | target | 91.2k | 170 | 3.7e10 | 0.30 |

"Ring scatter" = 1.4826 × MAD of (data − sky)/(flux × PSF) − 1 on the fit ring: how far STPSF's
wing shape is from the data. The same star reads 10× fainter from the SCA 16 corner ring
(r_in 94) than from SCA 17 (r_in 163–170). STPSF has no scattered light, so the fitted flux
depends on where the ring is. **The filled core is a model: display only, never photometry.**

### v1 (job 102365, `scripts/halo1089/stpsf_core.py`, `practice_stpsf.sbatch`)
Per image: its own fitted flux; model added inside r_in at full weight, faded to 0 at 1.5 r_in.
STPSF ~1–2 min per star; mosaics 5.6 min each (same 15 inputs, 94 % ≥ 2 exposures).

![v1 zoom](figures/halo1089/practice_stpsf_zoom.png)

The core gets a PSF shape with spikes, but two artifacts appear:
1. a **bright ring** at ~1–2 r_in: the model's wing stops at 1.5 r_in;
2. a **dark ring** at the core edge: core sizes and positions differ per exposure, and in the
   stack a real (halo-subtracted ≈ sky) pixel of another exposure wins over a filled one
   (JUMP_DET tie-break). So the model only shows where every exposure is saturated.
Both come from mixing two descriptions of the star (STPSF inside, empirical halo removed outside).

### v2 (job 102375, `scripts/halo1089/stpsf_core_v2.py`, `practice_stpsf_v2.sbatch`)
- Pass 1: fit flux per image as v1, and the star's RA/Dec (L2 gwcs).
- Stars matched on the sky within 2″ → one group per star; every image of the group gets the
  **median** fitted flux (target: 4 images, median of 2.3e9, 3.7e9, 3.3e10, 3.7e10 = **1.85e10**; corrected 2026-12-21, earlier text said 3 images and 3.3e10). Chosen over a Gaia
  anchor to avoid an external query; the two SCA 17 fits agree to 11 %.
- Pass 2: in every image of the group, data − halo model + flux × STPSF out to 3 r_in, faded over
  its last third (smoothstep), so all exposures carry the same model star.
- Same SLURM settings (cpun-2xlg, 1 task × 16 CPU, 150 G, 4 h), then the same two mosaics
  → `halo_practice/mosaic_halostpsf2_{overlap,overlap-gain}`.

Results v2 (job 102375 DONE; both mosaics 5.6 min, 15 inputs, 94.4 % ≥ 2 exposures). Figures:
`python scripts/halo1089/plot_stpsf_v2.py` (login node, ~1 min; same stretch and sky 0.52 as v1).

![v2 zoom](figures/halo1089/practice_stpsf_v2_zoom.png)
![v2 profile](figures/halo1089/practice_stpsf_v2_profile.png)

| radius | raw − sky | halo removed | v1 | v2 (MJy/sr, azimuthal median) |
| --- | --- | --- | --- | --- |
| 8″ | 170 (saturated plateau) | 0.25 | 682 | 1040 |
| 17″ | 73 | 0.10 | 39 | **155** |
| 35″ | 19 | −0.06 | −0.06 | 13 |
| 74″ | 2.2 | −0.06 | −0.06 | −0.06 |

- Both v1 artifacts are gone: no bright ring at 1.5 r_in, no dark ring at the core edge (every
  exposure now carries the same model star, so the JUMP_DET tie-break no longer exposes sky).
- New artifact: a **round disc edge at 3 r_in ≈ 55″**. Outside it the empirical halo has been
  subtracted (≈ sky); inside, STPSF is put in. The picture shows a star in a hole-free but
  clearly bounded glow.
- STPSF is **2× too bright at 17″** (155 vs 73 raw) and 1.5× too faint at 35″: the group
  median flux (3.3e10 DN/s) comes from the SCA 17 rings at 18–21″, but STPSF's profile shape
  (no scattered light, aliased beyond ~45″ at fov 1201 px) is not the star's. The fitted flux
  is a display scale, not a measurement.

## Next steps (updated 2026-12-21)
1. **v3 core fill (proposed)**: keep the star's own light outside r_in (do not subtract the
   halo model there, or add the halo model back), and use STPSF only inside r_in, scaled so it
   joins the halo model at r_in (continuity, not a ring fit). Then no disc edge and no
   profile mismatch; the halo removal stays the default for the *science* mosaic, the filled
   version is a display product.
2. Rerun the full EP9 P2 mosaic (4 filters) from halo-subtracted L2 with `--sky overlap` (§4).
3. Pass 2 of §3 and leaving saturated discs out of the overlap blocks (unchanged).


### v3 (job 102388, `scripts/halo1089/stpsf_core_v3.py`, `practice_stpsf_v3.sbatch`)
Idea: never mix two descriptions of the star at large radius. Per image and star:

```mermaid
flowchart LR
  H[halo-subtracted L2] --> S[+ halo MODEL back<br/>= star's own smooth light]
  M[halo_l2/models/*_halo.fits] --> S
  P[STPSF filter, SCA, x,y] --> K[k = median halo model / STPSF<br/>on ring r_in..1.2 r_in]
  M --> K
  S --> C[core r < r_in: k x STPSF<br/>blend STPSF to halo model over r_in..1.3 r_in]
  K --> C
  C --> Mo[roman-mosaic --sky overlap]
```

- k is set by continuity with the halo model, not by a fit to data, so no fitted "flux" and no
  radius where the description changes abruptly; outside 1.3 r_in the image is raw with the
  halo replaced by its smooth model (residual spikes kept).
- Only `--sky overlap`: the halo is back in the images, and it is what broke `overlap-gain` (§4).
- SLURM: cpun-2xlg, 1 task × 16 CPU, 150 G, 4 h; same mosaic options as v2.

Results v3 (job 102388 DONE, mosaic 5.6 min, 15 inputs, 94.4 % ≥ 2 exp). Figures:
`python scripts/halo1089/plot_stpsf_v3.py` (login node, ~1 min).

![v3 zoom](figures/halo1089/practice_stpsf_v3_zoom.png)
![v3 profile](figures/halo1089/practice_stpsf_v3_profile.png)

| radius | raw − sky | v2 | v3 (MJy/sr, azimuthal median) |
| --- | --- | --- | --- |
| 17″ | 73 | 155 | **69** |
| 35″ | 19 | 13 | **19** |
| 74″ | 2.2 | −0.06 | **2.2** |

Continuity scales k (DN/s): 2.5e9 (020/1 SCA 7, other star), 3.6e9 (023/1 SCA 16, corner),
3.3e10 and 3.6e10 (023/2–3 SCA 17).
- The disc edge and the 2× profile error of v2 are gone: beyond ~15″ v3 equals the raw star.
- Still visible: a **darker scalloped annulus at ~10–20″**. It is in the raw mosaic too: the
  exposures disagree on where saturation starts (r_in 94 px on SCA 16 vs 163–170 on SCA 17), and the
  SCA 16 halo model joins its core at a 10× lower k (the corner image sees one side only, §3).
  In the stack the low-k exposure wins in that annulus.
- The halo is back, so the faint SCA-shaped sky steps of the raw `overlap` mosaic come back far out.
  v3 is therefore a **display** product; the science mosaic stays halo-subtracted (§4).

Next for the core: one k per star group (median over images, as in v2) and the halo model
of the image with the largest r_in used for all, which should remove the dark annulus.


**Correction (2026-12-21): v3 was the wrong direction.** It put the real halo back to hide v2's edge,
which undoes the halo removal. v2's 'halo' was not the real one either: STPSF out to 3 r_in at
the star's true flux brings its own bright wings. A true-flux star cannot sit in a halo-free image
without an edge, so the model must be made halo-free too (v4).

### Why the star does not look centrally symmetric (2026-12-21)
`python scripts/halo1089/plot_coverage_star.py` (login node, 1 min): for circles of 5–80″ round the
star, which L2 (of the 15 mosaic inputs) cover each position angle.

![coverage](figures/halo1089/star_coverage.png)

- **Only 4 exposures contain the star** (020/1 SCA 7; 023/1 SCA 16; 023/2 and 023/3 SCA 17). The
  SCA 7 image has the star 90 px from its edge (x = 3997) and sees only position angles 90–325°;
  beyond 20″ some directions have 2–3 exposures, others 4. So different directions are averages of
  different exposure subsets.
- Those exposures disagree strongly: saturated radius r_in 83, 94, 163, 170 px, and STPSF ring fits
  2.3e9 … 3.7e10 DN/s (×16). Each version filled each image's own core (v1, v3) or used its own r_in
  (v2), so the stack is a patchwork of discs of different size and brightness, cut by the SCA 7 edge.
- The spikes are 6 strut pairs plus grating streaks; with 3–4 exposures at slightly different
  dithers and the distortion (DET_DIST) they stack as several close copies, not one clean star.
Taken together: the asymmetry comes from coverage and from per-exposure differences in r_in,
not from the PSF. v4 uses one flux for all 4 images; the different r_in still matter.

### v4 (job 102393, `scripts/halo1089/stpsf_core_v4.py`, `practice_stpsf_v4.sbatch`)

```mermaid
flowchart LR
  P[STPSF filter, SCA, x,y] --> HF[subtract its smooth radial halo<br/>azimuthal median, faded in 8 to 20 px<br/>keeps core + spikes]
  HF --> SC[x group flux F = 1.85e10<br/>v2 csv, same for all 4 images]
  SC --> T[fade to 0 from 0.8 r_in to r_in]
  H[halo-subtracted L2] --> C[core r < r_in := model<br/>DQ: JUMP_DET tie-break]
  T --> C
  C --> M[roman-mosaic --sky overlap / overlap-gain]
```
SLURM: cpun-2xlg, 1 task × 16 CPU, 150 G, 4 h. Outside r_in the images are exactly the halo-subtracted ones.

Results v4 (job 102393 DONE; both mosaics 5.6 min; overlap-gain: 39/39 pairs, gains rms 0.10,
pair σ 0.092 → 0.026 MJy/sr). Figures: `python scripts/halo1089/plot_stpsf_v4.py` (login node, 1 min).
The halo-free model at r_in is −0.5 DN/s (≈ sky), as intended.

![v4 zoom](figures/halo1089/practice_stpsf_v4_zoom.png)
![v4 profile](figures/halo1089/practice_stpsf_v4_profile.png)

| radius | raw | halo removed | v2 | v4 overlap | v4 overlap-gain (MJy/sr) |
| --- | --- | --- | --- | --- | --- |
| 4″ | 190 (sat.) | 0.9 | 3300 | 500 | 540 |
| 8″ | 170 | 0.25 | 1040 | 107 | 113 |
| 17″ | 73 | 0.10 | 155 | **0.11** | **0.11** |
| 35″ | 19 | −0.06 | 13 | −0.06 | −0.07 |

- **The halo stays removed** (≤ 0.1 MJy/sr from 17″ out, the same as the halo-subtracted mosaic):
  no synthetic halo, no disc edge at 3 r_in, no SCA steps. `overlap-gain` works again.
- The core is now a compact star with spikes. At the 66″ zoom the filled disc (r < r_in ≈ 9–19″)
  still reads as a **grainy disc**: between the spikes, STPSF minus its radial median leaves
  ± structure of ~100 MJy/sr, and the four images have different r_in (§ symmetry), so the
  edge is a patchwork of 9″ and 19″ discs.
- Possible v5 (cosmetic): fade the model out over 0.4–1 r_in instead of 0.8–1, and
  use the smallest r_in of the group for all images (pixels between that and an image's own r_in are
  then from that image's halo-subtracted data or masked), so every exposure gives the same disc.


### v5 (job 102465, `scripts/halo1089/stpsf_core_v5.py`, `practice_stpsf_v5.sbatch`)
Same as v4 except, per star group (the 4 images of the target):
- **one fill radius r_use = smallest r_in of the group** (83 px, the SCA 7 image) for every image;
  the halo-free model is faded out over 0.4–1 r_use (v4: 0.8–1 r_in), so it reaches sky softly;
- pixels between r_use and an image's own r_in (saturated in that image) are set to the local sky
  and flagged JUMP_DET, so a real pixel of another exposure wins there;
- the local sky (median of the halo-subtracted ring r_in..1.2 r_in) is added under the model
  (v4 put the model on zero).

```mermaid
flowchart LR
  G[group: 4 images, r_in 83/94/163/170] --> R[r_use = 83 px]
  R --> W[model x smoothstep 0.4..1 r_use]
  S[local sky ring r_in..1.2 r_in] --> O[core := sky + model<br/>r_use..r_in := sky, JUMP_DET]
  W --> O --> M[roman-mosaic --sky overlap / overlap-gain]
```
SLURM as v4 (cpun-2xlg, 1 × 16 CPU, 150 G, 4 h), same mosaic options.

Results v5 (job 102465 DONE). Figures: `python scripts/halo1089/plot_stpsf_v5.py` (login node, 1 min).
Local sky added per image: 0.43, 0.49, 0.96, 1.72 DN/s (SCA 7, 16, 17, 17).

![v5 zoom](figures/halo1089/practice_stpsf_v5_zoom.png)
![v5 profile](figures/halo1089/practice_stpsf_v5_profile.png)

| radius | v4 | v5 overlap | v5 overlap-gain (MJy/sr) |
| --- | --- | --- | --- |
| 0″ | 162 | 40 | 39 |
| 4″ | 500 | 118 | 132 |
| 8″ | 107 | **4.4** | 4.8 |
| 17″ | 0.11 | 0.07 | 0.07 |

- The core is smaller (r_use 83 px = 9″) and fades in smoothly; at 8″ it is 25× fainter than v4,
  and beyond 17″ the image is the halo-subtracted one, as required. Same in both sky modes.
- **New artifact: a dark crescent at 9–19″ on the west/right side.** There, the SCA 17 images
  (r_in 163–170 px) only give the 'local sky' fill, and the SCA 7 image, the one with real pixels
  between 83 and 170 px, does not cover these position angles (it sees 90–325°, coverage plot).
  So those pixels carry only the sky estimate. Its neighbours just outside 19″ are real
  halo-subtracted pixels that still hold roman-halo's +0.4–3 % inner residual, so the sky-only
  crescent looks darker next to them (likely cause; not yet measured pixel by pixel).
- Fix options: fill r_use..r_in with the halo-free model tail + the same residual level as the ring
  (not bare sky), or keep v4's own-r_in fill but with v5's soft fade. The fade size (0.4 r_use = 3.6″) is the main
  visual gain over v4.

