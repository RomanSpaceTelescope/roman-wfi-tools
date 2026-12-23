# roman-mosaic on local L2 from several programs (2026-12-22)

Goal: make the p1084 super-mosaic from 1084 plus the other programs' L2
being downloaded by job 105040 (notes/supermosaic1084_candidates_2026-12-22.md)
into the same folder, `s3-nexus/01084/l2/`.

## What was missing

`--l2-dir` already read any `_cal.asdf` without a program filter. Four gaps:

1. `--program` took one number only.
2. `--group-by dither` (the default) always adds *program* to the group key,
   so the same 1084 pointing seen by 1035 became a separate group.
3. The vetted candidate list (CSV with `use`) could not be used for selection.
4. Output folder and `PROGRAM` header were those of the group's first exposure.

## What changed

```
--program 1084,1035,1036 ──► MAST: one search per program ─► merged DataResults
                         └─► --l2-dir: file names whose program is in the set
                                   │
--exposure-list CSV/TXT  ──────────┤ keep listed exposures (rows use=False dropped);
 [--exposure-list-keep-other-programs: programs not in the list kept whole]
                                   ▼
roman-mosaic --group-by dither --mix-programs   (program not in the key)
   or        --group-by filter                   (mixes programs anyway)
                                   ▼
group ─► out dir <root>/<program with most exposures>/mosaics/<label>_nNN
      ─► FITS PROGRAM = '1035,1036,1084', title lists all programs
      ─► --groups-json: program = majority (roman-group-batch writes there), programs = all
```

Code: `roman_mast.py` (`_parse_programs`, `_merge_results`, `read_exposure_list`,
`_keep_exposures`, the two new flags), `roman_fits.py` (`_group_exposures(mix_programs=)`,
`_majority_program`), `roman_mosaic.py` (`--mix-programs`, output folder, header, title).
Tests: `tests/test_roman_mast_multiprogram.py` (4 pass; the 23 existing mast/mosaic tests pass).

## Checks (login node, `--list` only: reads one header per exposure)

```
source ~/env.sh; export MAST_API_TOKEN="$(cat mast_api_token.txt)"
L2=s3-nexus/01084/l2; C=notes/candidates_p1084_supermosaic_2026-12-22.csv
# (a) candidates only, dither groups across programs (1 m 37 s)
roman-mosaic --l2-dir $L2 --program 1035,1036,1084 --optical-element F158 \
    --exposure-list $C --mix-programs --dither-radius 2400 --list
#  → 116 exposures → 3 groups (41 / 10 / 65 exposures)
# (b) all 1084 F158 + vetted extras, one group
roman-mosaic --l2-dir $L2 --program 1035,1036,1084 --optical-element F158 \
    --exposure-list $C --exposure-list-keep-other-programs --group-by filter \
    --list --groups-json /tmp/g.json
#  → 213 (1084) + 116 = 329 exposures, 65 pointings, 5917 SCA files;
#    groups JSON: program 1084, programs [1035, 1036, 1084]
# (c) MAST, two programs
roman-mosaic --program 1036,1044 --optical-element F158 --mix-programs --list
#  → 1080 + 3816 rows merged, 272 exposures → 2 groups
```

(a) was run while the download was still going (2083 of 2088 SCA files there).

## Making the super-mosaic (not run yet: download unfinished)

Same recipe as the 1084 full mosaics (notes/mosaic_1084_full_satjump_2026-12-12.md),
with the selection flags added, e.g. per filter on the 12-10 grid:

```
roman-mosaic --l2-dir $L2 --program 1028,1031,1033,1035,1036,1037,1044,1084,1088 \
    --optical-element F158 --exposure-list $C --exposure-list-keep-other-programs \
    --group-by filter --grid roman-grids/p01084_20261210.json <usual 1084 flags>
```

## Things to know

- `--exposure-list` is exposure-level: one SCA name selects all 18 SCAs of that exposure.
- Without `--exposure-list-keep-other-programs` the list removes every exposure
  it doesn't name, including all of 1084.
- Most extras are 135 s WFSC exposures from older focus/ice epochs: ice and
  epoch flux scale still need per-epoch handling (notes/ice_v5_1043_flatfix_2026-12-21.md).
- Tools that use `args.program` as one number (output folders in roman-phot etc.)
  are only safe with one program; roman-mosaic handles the list.
