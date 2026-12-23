# 1084 full mosaics: sharp steps around very bright stars (2026-12-22)

**Problem.** In `01084/mosaics_full_satjump_20261212` (all five filters), the brightest stars sit in large patches
of raised "sky" that end in **straight lines**. Examples (user): 17:39:50.634 +72:57:51.50 (Gaia DR3
1652297218970667904, G = 8.19) and 17:44:52.910 +73:09:44.82 (Gaia DR3 1652398992516066176, G = 8.82).
A halo is round, so a straight edge has to come from the detectors: some SCA images carry more halo light
(or a sky offset fitted on halo light) than the exposures next to them.

**Plan.** Use the recipe that fixed the same thing on 1089 (notes/mosaic1089_holes_bright_stars_2026-12-20.md):
subtract each saturated star's halo + spikes in every L2 *before* stacking (`roman_halo` via
`scripts/halo1089/halo_l2.py`), then re-mosaic with the production flags. Practice on two crops first.

```mermaid
flowchart TD
  G[Gaia DR3 strips, G<10] --> L[list of bright stars on each mosaic<br/>gaia_bright_g10.csv: 23 stars]
  L --> P[practice array 104519: 2 stars x F158/F184<br/>12'x12' crop on the production grid]
  P --> R[crop from raw L2] --> I[mosaic_inputs.csv -> those L2]
  I --> H[halo_l2.py --min-sat 50: data - halo model]
  H --> C[crop from halo L2]
  R & C --> M[money plot: raw vs halo, radial profile + steps]
  M --> F{steps gone?}
  F -->|yes| FULL[full re-mosaic, all filters, --l2-replace]
  F -->|no| X[look at off-chip halos / sky offsets]
```

## 1. Which stars

Gaia DR3 G < 10 from the cached strips (`01084/external/gaia_strips/*.fits`; the ESA archive returned
503 "server overloaded" today), kept if any mosaic has data at the star or 150 px from it (bin1 memmap
lookup). Output: `01084/analysis/halo1084/gaia_bright_g10.csv`.
23 stars G < 10, 13 with G < 9, 6 with G < 8. Brightest: G = 6.61 at (266.0869, +72.6254), F158 only.

| G | RA | Dec | filters |
| --- | --- | --- | --- |
| 6.61 | 266.0869 | 72.6254 | F158 |
| 7.39 | 261.6138 | 72.8062 | F106 F129 F158 F184 |
| 7.62 | 266.9099 | 73.1324 | F106 F129 F158 F184 |
| 7.70 | 263.9490 | 73.0778 | all 5 |
| 7.77 | 265.5160 | 73.4617 | F106 F129 F158 F184 |
| 8.00 / 8.36 | 264.9324 | 72.9283 | pair, 1″ apart, F106–F184 |
| 8.06 | 266.8872 | 72.6452 | F158 |
| **8.19** | 264.9617 | 72.9647 | all 5 (user example A) |
| 8.65 | 261.2899 | 72.8616 | F106 F129 F184 |
| 8.80 | 265.3239 | 72.7111 | F158 |
| **8.82** | 266.2203 | 73.1629 | F106–F184 (user example B) |
| 8.84–9.90 | … | … | 11 more, see the CSV |

## 2. Practice (array 104519)

```bash
cd /home/mrizzo/roman-mast-tools
source ~/env.sh; export MAST_API_TOKEN="$(cat mast_api_token.txt)"
sbatch scripts/halo1084/practice.sbatch     # job 104519, array 0-3
```
SLURM: `-p cpun-2xlg --ntasks=1 --cpus-per-task=16 --mem=150G --time=12:00:00 --array=0-3`
(0 = A F158, 1 = A F184, 2 = B F158, 3 = B F184). Each task:
```bash
roman-mosaic --program 1084 --group-by filter --optical-element $F --destripe \
  --selfcal-from 01084/mosaics_full_satjump_20261212/patterns/filter_$N \
  --sky overlap --sky-anchor plane --saturated-as-jump --no-clean --bin 1 --no-png \
  --grid-from roman-grids/p01084_20261210.json --near $RA $DEC --box 12 12 --l2-dir 01084/l2 --out-dir .../mosaic_raw
python scripts/halo1089/halo_l2.py l2_raw l2_halo --min-sat 50 --workers 14   # l2_raw = links to the inputs used
roman-mosaic ...same... --l2-dir l2_halo --out-dir .../mosaic_halo
```
`--selfcal-from` reuses the production self-cal patterns, because a 12′ crop has too few inputs to
refit them. Output: `01084/analysis/halo1084/practice/star{A,B}_{F158,F184}/`.

Known limit going in: `roman_halo` finds stars by their saturated DQ pixels, so an SCA that holds only
the halo of a star just off its edge is not corrected.

### Update: first submission 104519 failed (scratch)
`--sky overlap` stores every input that reaches the crop: 1024–2520 SCA images in this deep field →
138–338 GB of scratch per crop, and `/tmp` on cpun-2xlg has 86 GB. Resubmitted as **104523** with
`-p mem-big-st --mem=400G` and `--scratch-dir /scratch/halo1084_$SLURM_JOB_ID` (node NVMe), otherwise unchanged.
(The "inputs reach 51 Mpx" log line is the crop canvas, not the input count. Star B F184 really has only
29 input SCAs: the star is ~1° east of the deep zone.)

## Diagnosis on the production mosaics (before any fix)

Background maps: 32-px block medians − sky, in units of the block-to-block σ, 11′×11′ around each star,
all five production mosaics (`practice/production_bkgmaps_allfilters.png`):

![](figures/halo1084/production_bkgmaps_allfilters.png)

There are two causes, not one:
1. **Star A (G 8.19): the F087 footprint edge runs through the star.** F087 (12 exposures) ends on a
   straight line across the halo. In the 5-filter colour view the halo is blue on one side and green on the other.
   This is a coverage edge, not a sky-matching error. The cosmetic fix is still to remove the halo in
   every filter, so that nothing changes colour across the edge.
2. **Star B (G 8.82): only the F158 halo is truncated** (flat, straight top); F106/F129/F184 are round.
   So some F158 SCA images carry much more halo than their neighbours: an SCA where the star is just
   off the chip (`roman_halo` does not see it), or a sky offset fitted on halo light.

Production vs the re-made raw crop (star B, F184, `practice/starB_F184_bkgmaps.png`): they differ only by
per-SCA sky offsets of ±0.003 MJy/sr (≈ 1.5 block σ). The crop's own sky solution is not the same as the
full-field one, so always compare raw crop vs halo crop, not crop vs production.

![](figures/halo1084/starB_F184_bkgmaps.png)

## Results
(pending: halo crops of 104523)
