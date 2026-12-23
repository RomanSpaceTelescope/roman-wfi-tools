# Candidate non-1084 exposures for the p1084 super-mosaic (2026-12-22)

Input: `exposures_p1084.csv` (1659 rows, one per exposure, WFI01 aperture; columns include `use`, `exclude_reason`, `image_check` = r50 vs reference).
Done on the login node (pandas only, a few seconds). No SLURM.

```
exposures_p1084.csv ──► drop program 1084 (already in mosaic)
                    ──► keep use == True   (drops defocused 729, dark 127, <55 s 53)
                    ──► drop GRISM / PRISM / DARK
                    ──► notes/candidates_p1084_supermosaic_2026-12-22.csv  (216 exposures)
```

![time and pointings](figures/supermosaic1084/candidates_time_pointings.png)

| filter | n | added time [s] | 1084 time [s] | gain |
|---|---|---|---|---|
| F062 | 5 | 675 | 0 | new filter |
| F087 | 5 | 675 | 5881 | +11 % |
| F106 | 9 | 1851 | 7057 | +26 % |
| F129 | 19 | 9075 | 14113 | +64 % |
| F146 | 9 | 1003 | 0 | new filter |
| F158 | 159 | 21488 | 74675 | +29 % |
| F184 | 5 | 675 | 31755 | +2 % |
| F213 | 5 | 675 | 0 | new filter |

Per program: 1035 (96 F158, focus sweeps / confirmation, all "in focus" r50 0.97–1.02), 1037 (29 F158, PFAC maintenance), 1036 (FDPR, 5 per filter in all 8 filters + 20 F158), 1028 (14 F129 × 600 s, DR-195 checkout; 6 are the "0.1 Hz oscillations" set, one pointing 0.36° off centre), 1044 (8 F158), 1031 (6 F158), 1088 (4 F106 × 294 s), 1033/1028 F146 (4).

Caveats: all candidates sit on the central ~0.4 deg² (deepens the deep zone, does not widen coverage); most are WFI_WFSC exposures (135 s, IM_135_8) from F1–F3 focus epochs (pre-ice-decon, older CRDS) — they need the same ice / flux-scale correction as the 1084 epochs and per-exposure PSF checks; 1028 "0.1 Hz oscillations" are a deliberate pointing-jitter test (check PSF before use); 1088 F106 and 1033/1028 F146 lack an `image_check` value.

## Calibration version per exposure (2026-12-22)

MAST search columns `calibration_software_version`, `crds_context`, `filedate` (`query_criteria(program=P, detector='WFI01', select_cols=...)`, one query per program, login node, ~3 min), merged on `fileSetName` → `notes/exposures_p1084_calver_2026-12-22.csv` (all 1659 rows matched).

Result: **every usable exposure is romancal 1.2.0 + roman_0104.pmap** (1599 rows), 1084 and all candidates alike; the only exceptions are 60 PID 1063 darks (romancal 1.0.2, CRDS roman_0076/0077 or blank), already excluded (file dates 2026-12-03 → 12-10). So the candidates are calibrated the same way as the 1084 data already in the mosaic. With romancal ≥ 1.2.0 + CRDS ≥ roman_0104, roman-mosaic skips the WFI zp table and the L-flat for each SCA (`needs_lflat`), so no mixed conventions. Ice/epoch flux scale is still per epoch (see notes/ice_v5_1043_flatfix_2026-12-21.md).

## L2 download (2026-12-22, job 105040)

```
candidates CSV (216 exp) ──► 18 SCA names per exp (fileSetName wfiNN → _cal.asdf) = 3888 files
   ──► roman_asdf.download_files (8 threads, .part then rename, skip existing)
   ──► s3-nexus/01084/l2/   (same folder as the 1084 L2; other-program files keep their MAST names)
   ──► CSV gets l2_dir, l2_pattern (wfi??), l2_files (18 paths, ';'), l2_n_on_disk
```

Commands (login node):
```
source ~/env.sh; export MAST_API_TOKEN="$(cat mast_api_token.txt)"
sbatch scripts/supermosaic1084/download_l2.sbatch   # cpu-lg, 1 task, 8 CPUs, 16G, 24 h
```
Script: `scripts/supermosaic1084/download_l2.py CSV DEST [--workers N] [--map-only]`; per-file log → `notes/candidates_p1084_supermosaic_2026-12-22_download_log.csv`. Files are ~208 MB each (≈ 0.8 TB total), ~1.5 files/s → ~45 min. Re-run with `--map-only` to refresh the mapping columns.

Result: 3871 downloaded, 17 not on MAST (404: single SCAs the pipeline did not produce; list in the download log, `state == missing`). Per exposure `l2_n_on_disk`: 18 → 200 exposures, 17 → 15, 16 → 1 (1036 visit 038 exp 5 F062). No failures. Wall time ≈ 45 min.
