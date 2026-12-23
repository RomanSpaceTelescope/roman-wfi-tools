# PID 1084 super-mosaic: all programs, 8 filters, CRDS ice_norm stripped + v5.1-rcs gray ice to 10-29 (2026-12-23)

Goal: repeat the full-coverage satjump mosaics (`01084/mosaics_full_satjump_20261212`, array 90866,
notes/mosaic_1084_full_satjump_2026-12-12.md) with
1. every vetted exposure of the other programs in `01084/l2` (`notes/candidates_p1084_supermosaic_2026-12-22.csv`,
   216 exposures, all `use=True`), using the multi-program selection (notes/mosaic_multiprogram_local_l2_2026-12-22.md),
   and all filters, including F062, F146 and F213 (only the other programs have these);
2. each input SCA's CRDS flat `ice_norm` removed, and a **gray** ice correction from car-190 **v5.1-rcs** applied,
   pivoted on **2026-10-29T12:00** (the 1009 CALSPEC standards; same t_ref as scripts/absflux0104/delta_ice.py);
3. the WFI10 F106 edge hot-pixel band (notes/f106_wfi10_edge_artifact_1084_2026-12-22.md) cut away.

**Status: submitted 2026-12-23**: array **105095** (8 tasks), report **105096** (§4c).

## 1. What each input SCA goes through

```mermaid
flowchart TD
  L2[L2 cal.asdf, DN/s after romancal 1.2.0 / roman_0104] --> SC[--selfcal pattern subtracted, --destripe]
  SC --> T["edge trim: 7 px everywhere,<br/>150 px on all 4 sides of WFI10, F106 plan 13 only (new --edge-trim-sca 10:150:F106:0108413001001001)"]
  T --> U[x PHOTMJSR -> MJy/sr<br/>zp table and L-flat skipped: romancal >= 1.2.0 + roman_0104]
  U --> I["x g = ice_norm x P(2026-10-29T12) / P(t_mid)   (new --ice-correction v5.1-rcs)<br/>32x32 cells per SCA, bilinear"]
  I --> S[--sky overlap, anchor plane] --> M[resample onto the 12-10 grid, one mosaic per filter]
```

Why this factor. The CRDS flat is `flat = P_ice × L × ice_norm`, so L2 flux ∝ S · P(t) / ice_norm
(notes/ice_v5_1043_flatfix_2026-12-21.md §5). Then:

  L2 × ice_norm × P(t_ref)/P(t) = S · P(t_ref)

Every input is brought to the ice state of 10-29T12, the t_ref of the 1009 CALSPEC absolute-flux check
(notes/absflux_1009_roman0104_2026-12-22.md, scripts/absflux0104/delta_ice.py), which also stripped ice_norm.
So the mosaic's flux scale is the one the standards were checked on (Roman/CALSPEC 0.977–1.004).
(First draft said 10-27; corrected by the user.) Note: that note gives ice_norm = 1 for the 10-27/28 flats and
one value per filter ≠ 1 on 10-29/31 (e.g. F062 0.919). Either way it is stripped, so the pivot is a pure ice-model time.

- **P**: v5.1-rcs, constrained nuisance, `gray=True` (the model's gray term included), averaged over the band
  with flat-F_ν weights A(λ)/λ (photon counting). "Gray" = one factor per pixel for all SEDs. The SED-dependent
  part is left for the catalogue (scripts/ice1084/factors1084.py). Cells the model marks unreportable get the
  SCA median.
- **ice_norm**: from the flat named in each L2 header (`meta.ref_file.flat`, stored as the new `FLATREF` card),
  looked up in the 1296-flat table `s3-nexus/01043/reproc_nozp_noflat_20261207/01043/analysis/flat_medians/flat_medians.csv`
  (roman_0104, all 8 filters, since 2026-09). If the header flat isn't in the table, the flat in force at the
  exposure start is used instead, and the log says so.
- v5.1-rcs, not v5, because 1084 plan 13 (12-01) and some extras are in the 11-18 → 11-28 dryout, which only
  v5.1-rcs models.

## 2. Code changes (this note)

| where | what |
|---|---|
| `roman_mosaic.py` `IceV5Gray` | `--ice-correction v5*` → the factor above. v3/v4 still go to the old car-190 `IceCorrection`. |
| `roman_mosaic.py` | `--ice-flats CSV` (ice_norm table, default above), `--no-ice-strip-norm` (keep ice_norm). |
| `roman_mosaic.py` | `--edge-trim-sca SCA:PX[:FILTER[:VISIT]]`, repeatable: a wider trim on all 4 sides of one SCA (in one filter, in visits whose 19-digit id starts with VISIT). |
| `roman_stack.py` | input header gets `FLATREF` = L2 `meta.ref_file.flat`. |

Test on one L2 (login node): `r0108413001001001001_0001_wfi10_f106` (12-01) → header flat `roman_wfi_flat_1133`,
`ice_norm` 0.9686 (the time lookup gives the same flat), P(10-27)/P(12-01) median 0.998 (test run with the first-draft t_ref), total factor 0.951–0.975
over the SCA. The edge trim gives 150 for WFI10 F106 and 7 for WFI10 F158. Existing mosaic/multiprogram tests: 9 pass.

## 3. Choices to confirm

- **F106 edge, plan 13 only** (update, same day). WFI10 sees F106 in two observations
  (`$B/band_per_visit.txt`, B = 01084/badmap_wfi10_20261222; band pixel fraction ÷ interior):
  plan 06 `0108406001001001` top 1.2 / left 0.8 (clean); plan 13 `0108413001001001` top 4.5 / left 2.1
  (visits 001→004: 7–10× → 1.5–2.6×, so all four). Trim 150 px on all four sides of WFI10 for plan 13 only
  (12 of the 24 F106 exposures): `--edge-trim-sca 10:150:F106:0108413001001001`. Plan 06 covers that sky at the
  normal 7 px trim. The extra F106 exposures from other programs are not trimmed.
  Same table, not in F106: F158 plan 09 visit 003 (`0108409003001001`) top 3.7 / left 2.0, also high;
  `10:150:F158:0108409003001001` would cut it in the same way (not added yet).
- **F146** is in the candidates (9 exposures) and is included (all filters = 8 groups). Drop it with `--optical-element`.
- t_ref = **2026-10-29T12:00:00**, the same as the 1009 delta-ice.

## 4. Commands (not run yet)

```bash
cd /home/mrizzo/roman-mast-tools
source ~/env.sh; export ROMAN_PHOT_ENV=$HOME/env.sh MAST_API_TOKEN="$(cat mast_api_token.txt)"
R=/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01084; O=$R/mosaics_super_satjump_v5ice_20261223
C=notes/candidates_p1084_supermosaic_2026-12-22.csv
PROGS=1028,1031,1033,1035,1036,1037,1044,1084,1088
FLAGS="--l2-dir $R/l2 --program $PROGS --exposure-list $C --exposure-list-keep-other-programs --mix-programs \
  --group-by filter --destripe --selfcal --selfcal-mask strong --selfcal-save $O/patterns \
  --sky overlap --sky-anchor plane --saturated-as-jump --no-clean --bin 1 --no-png --max-mpix 7000 \
  --ice-correction v5.1-rcs --ice-ref-time 2026-10-29T12:00:00 --edge-trim-sca 10:150:F106:0108413001001001 \
  --scratch-dir /scratch --workers 8 --grid-from roman-grids/p01084_20261210.json --out-dir $O"

# (0) dry run on the login node (reads one header per exposure, ~2 min): expect 8 filter groups,
#     F158 213+159 = 372, F184 108+5, F129 48+19, F106 24+9, F087 12+5, F062 5, F146 9, F213 5
roman-mosaic $FLAGS --list --groups-json /tmp/super1084_groups.json

# (1) plan the SLURM run (writes _runs/groups-<stamp>/manifest.jsonl, one task per filter)
PARTITION=mem-big-st CPUS=16 MEM=600G TIME=120:00:00 slurm/submit_groups.sh roman-mosaic $FLAGS

# (2) if its own sbatch fails again with "Memory specification can not be satisfied" (12-11, 12-12),
#     submit by hand on that manifest (N = number of groups - 1, normally 7):
RD=/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/_runs/groups-<stamp>
sbatch --partition=mem-big-st --cpus-per-task=16 --mem=600G --time=120:00:00 --job-name=roman-groups \
  --array=0-7%8 --output="$RD/logs/%x-%A_%a.out" \
  --export=ALL,MANIFEST=$RD/manifest.jsonl,ROMAN_PHOT_ENV=$ROMAN_PHOT_ENV,STAGE= slurm/group_array.sbatch
sbatch --partition=mem-big-st --dependency=afterany:<array> --output="$RD/logs/%x-%j.out" \
  --export=ALL,MANIFEST=$RD/manifest.jsonl,ROMAN_PHOT_ENV=$ROMAN_PHOT_ENV slurm/group_report.sbatch
```

SLURM: mem-big-st (768 GB RAM nodes, ~5.7 TB NVMe `/scratch`), 16 CPUs, 600 GB, 120 h, one task per filter,
all 8 at once.

## 4b. Dry run (2026-12-23 02:45 UTC, login node, 5 m 33 s, exit 0)

Command (0) above. Log and groups JSON copied to `01084/super1084_list.log`, `01084/super1084_groups.json`.
`--exposure-list`: 655 exposures kept, 0 listed but not found; all 216 candidates are in.

| group | exposures | pointings | SCA files | per program |
|---|---|---|---|---|
| F158 | 382 | 82 | 6865 | 1084 223, 1035 96, 1037 29, 1036 20, 1044 8, 1031 6 |
| F184 | 113 | 37 | 2034 | 1084 108, 1036 5 |
| F129 | 67 | 27 | 1204 | 1084 48, 1028 14, 1036 5 |
| F106 | 33 | 21 | 592 | 1084 24, 1036 5, 1088 4 |
| F087 | 27 | 15 | 486 | 1084 22, 1036 5 |
| F062 | 15 | 15 | 268 | 1084 10, 1036 5 |
| F146 | 9 | 7 | 162 | 1036 5, 1028 2, 1033 2 |
| F213 | 5 | 5 | 90 | 1036 5 |
| GRISM | 4 | 4 | 72 | 1084 4 — **to drop** |

**Surprise: 1084 plan 15 (2026-12-22) arrived in `01084/l2` on 12-23 01:31–01:40** (not in the 12-12 run): F062 2×5,
F087 2×5, F158 2×5, GRISM 4. It is complete (18 SCAs per exposure), romancal 1.2.0 on **CRDS roman_0105** (new),
its flats are in the ice_norm table. The v5.1-rcs RCS fit ends 12-11, so plan 15 uses ice **extrapolated** by 11 days.
A few SCA files are missing among the candidates (F158 6865 of 6876, F062 268 of 270, F106 592 of 594); these were
already short in the candidate CSV (`l2_n_on_disk`).
Plan 15 is at another roll (dPA −58° to −87°) but **lies inside the 12-10 grid**: for one exposure per visit, all
18 SCAs' corners and centres (0/90 points per visit) map inside the 89300 × 80276 px grid. No new grid needed.
Logged by the run: per-SCA edge trim `[(10, 'F106', '0108413001001001', 150)]`, the ice description, t_ref 10-29T12.

## 5. Expected cost

The 12-12 run took 4.6 min per exposure (F158 213 exp: 16.4 h; F087 12 exp: 51 min). For F158 with 372 exposures
that's ≈ 29 h. `--sky overlap` scratch grows with the number of inputs (≈ 504 GB for 213), so ≈ 880 GB for F158,
within `/scratch`. Others ≤ 9 h.

## 6. Results
(to fill: jobs, run times, per-filter median ice factor from the logs, NEXP vs the 12-12 mosaics, F106 WFI10 edge
check at 17:39:30.5 +73:20:46, colour preview)

## 4c. Decisions after the dry run (user, 2026-12-23) and the submission

1. GRISM dropped (its line removed from the manifest before submitting).
2. 1084 plan 15 (12-22, roman_0105, ice extrapolated 11 days past the v5.1-rcs fit) kept.
3. F146 kept.
4. F158 plan 09 visit 003 WFI10: the edge band is there (per exposure, `band_per_exp.txt`: top 8–15 % / left 5–9 %
   of pixels > sky+5σ, interior ~3 %; visit 001 strongest, 002 weaker), so it gets the same trim:
   `--edge-trim-sca 10:150:F158:0108409003001001` (both visits).

Submission: plan with `roman-group-batch plan` directly (so the manifest can be edited before anything is submitted),
then the array and report by hand, as on 12-12:

```bash
RD=/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/_runs/groups-super1084-20261223
roman-group-batch plan --manifest $RD/manifest.jsonl roman-mosaic <FLAGS of §4, + --edge-trim-sca 10:150:F158:0108409003001001>
grep -v '"filter_GRISM' $RD/manifest.jsonl > $RD/m && mv $RD/m $RD/manifest.jsonl     # 8 tasks
sbatch --partition=mem-big-st --cpus-per-task=16 --mem=600G --time=120:00:00 --job-name=roman-groups \
  --array=0-7%8 --output="$RD/logs/%x-%A_%a.out" \
  --export=ALL,MANIFEST=$RD/manifest.jsonl,ROMAN_PHOT_ENV=$ROMAN_PHOT_ENV,STAGE= slurm/group_array.sbatch
sbatch --partition=mem-big-st --dependency=afterany:<array> --output="$RD/logs/%x-%j.out" \
  --export=ALL,MANIFEST=$RD/manifest.jsonl,ROMAN_PHOT_ENV=$ROMAN_PHOT_ENV slurm/group_report.sbatch
```

Submitted 2026-12-23: plan → 9 groups (`$RD/plan.log`; original manifest kept as `manifest_with_grism.jsonl`),
GRISM removed → array **105095** `[0-7%8]` (0 F146, 1 F129, 2 F158, 3 F184, 4 F087, 5 F213, 6 F062, 7 F106),
report **105096** (afterany). Logs: `$RD/logs/`. If a task fails: `slurm/submit_groups.sh --retry $RD`.
