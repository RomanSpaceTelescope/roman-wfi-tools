# roman-mast-watch L3 search and mosaicing: audit (2026-12-17)

Read-only audit of `roman_mast_watch.py` (`query_coadd_tiles`, `assemble_tiles`, `canvas_wcs`, `merge_cells`, `do_l3`) against live MAST. No code changed.

```
group visits -> wildcard fileSetName search (1 query) -> >= 5000 rows? -> yes: 1 query per visit, latest 12 only
             -> tiles per filter -> thin (2 visits / pointing) -> select (<= max_tiles)
             -> thumbs -> paste per projection cell (north up) -> merge cells (reproject) -> PNG
```

## Checked and fine

- **633 tiles in every filter** of the 1091 pass 4 and pass 8 groups: each filter has 4 visits of 144, 155, 159 and 175 skycells (= 633), same dither in every filter. Not a duplicate-counting bug.
- **Registration**: the TAN WCS built from `x_ref`, `y_ref` reproduces MAST's tile-centre RA/Dec to < 0.005" for all 633 tiles of the 1091 F087 group (4 projection cells: 149p00, 149p03, 152p00, 152p03).
- Filter attribution (`optical_element`) matches the filter of each visit.

## Open items

1. **Program 1400 shows "none yet"** (checked 11:04 UTC) but MAST now has L3 for the visits I probed (e.g. 148 tiles for 0140001142022001001, started 00:51 UTC). Probably staleness (poll every ~6 h, job 96280 pending), not a search bug. Could not date the tile files (no filedate column, thumbnail HEAD returns 405). Re-check after the next poll.
2. **Cap fallback drops visits silently.** If the one wildcard search returns 5000 rows (tested by giving a 23-visit list; also true program-wide for 1009, 1042, 1043, 1028, 1400), only the latest 12 visits are searched. Early visits, possibly a whole filter, vanish with only a log line. Not seen in current W51 groups.
3. `--l3-max-tiles` is "at most N" in the help but every skycell of the latest visit is always kept (436 pasted with the default 400). By design, docs wording only.
4. `L3_AVERAGE` and `L3_MATCH` are off by default, so the pictures show per-tile stretch seams (see `mast-watch/l3_compare/`).

## Cause of the "weird" 1091 pass 8 F087 picture (holes, patchwork)

`select_tiles` keeps the latest visit's tile of every skycell first (436 here) and fills the rest of the `max_tiles` budget (400) with earlier visits: budget 400 < 436, so **no earlier-visit tile was added**. Where the latest visit covers a skycell only partly, the earlier visits that would fill it were dropped: black holes and square patches. Overlaying all 12 F087 pointings' SCA outlines on a canvas of all 633 tiles shows full coverage and tiles matching the outlines (geometry right). Fix: default `--l3-max-tiles` 400 -> 1000 (~85 MB of thumbs for the biggest groups). The next poll redraws the picture because the tile set (hence `tiles_key`) changes.
