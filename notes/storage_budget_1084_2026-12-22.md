# PID 1084: storage needed to host the 0.055" deep-field and epoch products (2026-12-22)

Written for: the 1084 team deciding how much disk to ask for. Only measured sizes and counted files were used; nothing was run on SLURM.

## Method
```mermaid
flowchart LR
  A[measured: one 0.055" skycell, F158<br/>coadd 678 MB, segm 102 MB, cat 5.7 MB] --> C[x number of skycells]
  B[counted: skycells touched per filter<br/>rc_deep1deg2/plan_F*.json] --> C
  D[counted: epoch tiles on the 0.11" grid<br/>forced_tasks.txt, x 2.9 skycells/tile] --> C
  C --> E[deep ~0.74 TB, epochs ~3.7 TB]
  F[measured: 0.11" HiPS 7-8 GB/filter, colour PNG 1.8 GB] -->|x4 pixels| G[zoom scenarios]
```
- Skycell file sizes are constant (659-687 MB over the 10 F158 cells in `eschlafly/01084/f158_v2`, arrays are dense), so size depends only on the number of skycells.
- Tile = 4096 px x 0.11" = 450"; skycell = 4800 px x 0.055" = 264" (the 4800 px offset in notes/rc_drizzle_1084_deep1deg2_2026-12-11.md). One tile = 2.9 skycells. This is an assumption; check it against an epoch skycell once epoch drizzles exist.

## Deep field (60' x 60' box, skycells touched by any input)
| filter | skycells | coadd (GB) | segm (GB) | cat (GB) |
|---|---|---|---|---|
| F087 | 111 | 75 | 11 | 0.6 |
| F106 | 205 | 139 | 21 | 1.2 |
| F129 | 201 | 136 | 21 | 1.1 |
| F158 | 219 | 148 | 22 | 1.2 |
| F184 | 206 | 140 | 21 | 1.2 |
| **total** | **942** | **638** | **97** | **5** |

**Deep total = 0.74 TB** (0.64 TB without segmentation maps). The F087 plan is the same for the box and the whole field, so this is its full size.

## Epochs (24 filter-epochs, 10 plans)
Tiles per plan from `mosaics_epochs_satjump_20261218/forced_tasks.txt` x filters in that plan = 1650 tile-filters = about 4800 skycell-filters.

| item | size |
|---|---|
| coadds | 3.25 TB |
| segm | 0.49 TB |
| catalogues (~2 MB per skycell, shallower than deep) | ~10 GB |
| **epoch total** | **~3.75 TB** (3.25 TB without segm) |

Plans 10 (162 tiles) and 13 (125 tiles) are 40 % of it. Epoch tiles reach beyond the 1 deg2 box, so restricting epochs to the box would cut this to roughly 2-2.5 TB (not measured).

## Catalogues at the 0.11" grid (already on disk)
5-band forced v2 catalogue 1.74 GB; epoch light curves `lc1084_epochs.parquet` 1.27 GB; per-epoch forced tables are small by comparison. About 3-5 GB in all.

## roman-zoom products (estimates: current 0.11" products x 4 pixels)
| product | measured now (0.11") | at 0.055" |
|---|---|---|
| FITS HiPS, per filter | 7-8 GB (F087 3.4) | ~28-32 GB; 5 filters ~140 GB |
| colour tile pyramid, 8-bit | bin1 PNG 1.8 GB | ~10 GB per colour product |
| epoch zoom, 8-bit pyramid, per filter-epoch | - | ~5-10 GB; 24 of them 120-240 GB |
| epoch zoom as FITS HiPS | - | ~30 GB each, ~0.7 TB |

## Budget
| scenario | size |
|---|---|
| deep coadds + segm + cats | 0.74 TB |
| + epoch coadds + segm + cats | 4.5 TB |
| + zoom, 8-bit only (deep colour + per filter + epochs) | ~4.9 TB |
| + zoom incl. FITS HiPS for deep and epochs | ~5.5 TB |
| **ask for** (10-15 % headroom, no copies) | **~6 TB**; 1.5 TB if epochs are not hosted |

Big levers: skip segm (-0.6 TB), host epochs as 8-bit zoom only (-3.2 TB), compress ASDF (not tested; float arrays with noise compress ~10-20 %).

![](figures/storage1084/storage_budget.png)
