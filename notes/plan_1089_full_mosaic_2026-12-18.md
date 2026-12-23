# Plan: full-footprint PID 1089 EP9 pass 2 mosaic (overlap-gain, no bin)

Status: PLAN ONLY. Nothing for PID 1089 has been submitted for this plan.
Written for: a second AI (or engineer) who will check the plan before anything runs.

## 1. Goal

Make one gap-filled sky mosaic per filter (F062, F106, F184, F213) covering the
whole PID 1089 pass 2, execution plan 9 footprint, with:

- `--sky overlap-gain` (sky matching with per-SCA gains, from the pilots)
- `--destripe`
- NO `--bin` (user instruction: do not impose a bin size; roman-mosaic default)
- NO `--sky-anchor` (user instruction: the no-anchor pilot was requested for comparison; full run is overlap-gain only)
- NO `--near` / `--box` (full extent)
- all four filters on one shared pixel grid (so the four outputs can be combined in colour)

Output must go under `s3-nexus/01089/mosaics/` (East1; `s3-nexus` is a symlink to
`/mnt/smdc-rom-com-ops/rrn-ops/mrizzo`). The user has said "always save to East1".

## 2. Facts established so far (with sources)

| Fact | Value | Source |
|---|---|---|
| Exposures | 84 per filter, 4 filters, 336 total | `_runs/p1089ep9p2/list.log` (roman-mosaic --list) |
| SCA files | F062 1512, F106 1512, F184 1503, F213 1506 | same |
| Footprint (exposure centres) | RA 312.50–317.02, Dec +42.61 to +45.92 | `_runs/p1089ep9p2/groups.json`, list |
| Footprint size | ~4.5 deg x 3.3 deg | derived from the above |
| Native pixel scale | 0.11 arcsec | roman-mosaic default |
| Full grid size at 0.11"/px | roughly 147k x 108k px ≈ 16 Gpx | estimate, NOT yet computed by the tool |
| Pilot grid (20' box) | 10911 x 10911 px = 119 Mpx | pilot logs, `_runs/groups-20261218T173907Z/logs` |
| Pilot runtime | 11–12 min per filter (overlap-gain), ~20 min (overlap) | pilot logs |
| Pilot peak RSS | ~12 GB per task | `_runs/groups-.../status/*.json` (max_rss_gb) |
| Memmap scratch rule | 18 bytes per grid pixel (accumulators) | docs/reference/stacks-and-mosaics.md:372 |
| `--sky overlap` scratch rule | 8 bytes per input pixel (from 1084 note; the 20' crop with 213 inputs was 342 GB) | notes/mosaic_1084_remake_plan_2026-12-07.md:371 |
| Full-grid memmap scratch estimate | ≈ 18 B × 16 Gpx ≈ 290 GB per filter; ≈ 1.2 TB for 4 filters at once | estimate; NOT verified at this size |
| `/scratch` free, mem-big-st | 4.9 TB of 5.2 TB (node r6id-24xlarge-1) | probe job 98882 |
| `/scratch` free, mem-bigger-st | 6.6 TB of 6.9 TB (node r6id-32xlarge-1) | probe job 98883 |
| `/scratch` on cpun-2xlg | does not exist (only 93 GB /dev/shm) | probe job 98884 |
| `/dev/shm` mem-big-st / mem-bigger-st | 372 GB / 496 GB | probe jobs |
| Default `--max-mpix` | 1500 Mpx (1084 note) | notes/handoff/notes with `--max-mpix`; grep roman_mosaic.py to confirm |
| 1084 full deep run | used `--max-mpix 7000`, `--scratch-dir /scratch` | notes/mosaic_1084_full_satjump_2026-12-12.md |
| Partition default env | `~/env.sh` exports PARTITION=cpun-2xlg; override needed | CLAUDE.md, notes |

Things NOT verified (the checker should treat these as open):
- the exact full-grid pixel count (ask the tool with `--write-grid`, see step A)
- the `--sky overlap-gain` scratch and runtime at 16 Gpx
- how many of the 84 exposures per filter actually fall inside the full grid
- whether `--max-mpix 20000` is enough (the grid may need more; see step A)
- the walltime needed (pilots were 20 min for 119 Mpx; a 135× larger grid is not linear in practice)

## 3. Known mistakes in this session (do not repeat)

1. The first pilot wrote to `/mnt/roman-science-east-2/...` (not East1). It was copied afterward to `s3-nexus/01089/mosaics/ep9_pass2_pilot`, and the east-2 copy was left in place. Pilot 2 (gain) and pilot 3 (noplane) wrote to `s3-nexus` directly.
2. `~/env.sh` forces `PARTITION=cpun-2xlg` (186 GB, no `/scratch`). Any sbatch needs an override such as `_runs/env_membigger.sh`, which sources `~/env.sh` then sets `PARTITION=mem-bigger-st`. This file was written on 2026-12-18 21:13 UTC.
3. An attempted full-run submission was interrupted by the user before it ran. It may have left only the env file and an empty `ep9_pass2_full_gain/tmp/` folder. The squeue check afterward showed no 1089 jobs. Re-check before any new submission.
4. `--bin 1` appeared in the pilots. The user asked that the full run use no `--bin`.
5. The sinfo listing does not show scratch disk; use probe jobs (done, see table).

## 4. Proposed steps (each has a check that must pass before the next)

### Step A — plan the shared grid (no mosaic data written)

Purpose: learn the exact grid size and scratch estimate, and write the grid JSON that all four filters will reuse.

Proposed command (to be verified against `roman-mosaic --help`; `--write-grid PATH` exists per roman_mosaic.py:3957):

```
cd /home/mrizzo/roman-mast-tools
source ~/env.sh
export MAST_API_TOKEN="$(cat mast_api_token.txt)"
ROMAN_PHOT_ENV=_runs/env_membigger.sh MEM=64G CPUS=8 TIME=02:00:00 \
  slurm/submit_groups.sh roman-mosaic \
  --program 1089 --execution-plan 9 --pass 2 --group-by filter \
  --write-grid roman-grids/p01089_ep9p2_full.json
```

Hmm, the exact way to run a plan-only grid through submit_groups.sh is NOT confirmed. The checker must confirm one of:
- (i) run `roman-mosaic ... --write-grid PATH` directly as an sbatch job (`sbatch -p mem-bigger-st --wrap ...` with `source ~/env.sh`), which writes the grid JSON and stops; or
- (ii) use submit_groups.sh if it supports a plan-only mode.

Expected outputs of step A (the checker should require ALL of these):
- `roman-grids/p01089_ep9p2_full.json` exists
- the log reports grid size in px and Mpx (must be in the log; if it is not, compute from the JSON)
- the log reports the number of input SCAs that overlap the grid, per filter
- the estimated memmap scratch is printed or derivable

Pass criteria for step A:
- grid Mpx is known and ≤ the `--max-mpix` that will be used in step B (set B's cap above this)
- every filter has ≥ 80 % of its SCA files inside the grid (otherwise the footprint is wrong or the grid is too small)
- no error about the MAST search (if the search is empty, stop; this is not expected: list.log shows 336 exposures)

Fail criteria: grid far larger than ~20 Gpx, or fewer than 80 % of SCAs inside the grid, or any Traceback.

### Step B — full run, four filters on the shared grid

Only after step A passes and the user confirms.

Proposed command (not yet approved):

```
cd /home/mrizzo/roman-mast-tools
source ~/env.sh
export MAST_API_TOKEN="$(cat mast_api_token.txt)"
OUT=$(readlink -f s3-nexus)/01089/mosaics/ep9_pass2_full_gain
mkdir -p "$OUT/tmp"
ROMAN_PHOT_ENV=_runs/env_membigger.sh MEM=300G CPUS=16 TIME=48:00:00 \
  ROMAN_SCRATCH=/scratch/mrizzo/1089_full \
  slurm/submit_groups.sh roman-mosaic \
  --program 1089 --execution-plan 9 --pass 2 --group-by filter --destripe \
  --sky overlap-gain --grid-from roman-grids/p01089_ep9p2_full.json \
  --max-mpix <from step A, with headroom> --scratch-dir /scratch/mrizzo/1089_full \
  --out-dir "$OUT"
```

Items that must be checked by the reviewer, not assumed:
- `--grid-from` with `submit_groups.sh`: does submit_groups pass the flag through to every array task? (grep slurm/submit_groups.sh and roman_group_batch.py)
- `--max-mpix`: whether a grid bigger than the default 1500 is refused, or tiled, when `--grid-from` is used
- `--scratch-dir` vs `ROMAN_SCRATCH`: the pilots set TMPDIR via ROMAN_SCRATCH; check which one controls memmaps
- `MEM`, `CPUS`, `TIME`: MEM=300G and TIME=48:00:00 are guesses. Pilot tasks used 12 GB RSS and 20 min for 119 Mpx; the full run should be confirmed by the step-A scratch and by a shorter pilot if the reviewer prefers

Expected outputs:
- `$OUT/filter_F062_n84/filter_F062_n84_bin1.fits`? NOTE: with no `--bin`, the default output name may differ (no `_bin1` suffix). Confirm the actual name from the first task log before assuming.
- same for F106, F184, F213 (each with a `_nexp` PNG and HiPS folder, as in pilots)
- `$OUT/filter_*/mosaic_inputs.csv`, `mosaic_members.csv`, `roman_commands.log`

Pass criteria for step B:
- all four group tasks exit `ok` (status JSONs in the run dir: `status/group_0000x.json`, `returncode 0`)
- each output reports the same grid shape (same pixel count), since they share one grid
- coverage: "≥2 exposures" fraction ≥ 90 % (pilots had 94.5–95.1 %), and the number of SCAs left out is small (pilots: 0–1)
- sky statistics in logs: pair differences after overlap-gain should be at or below the pilot values (pilot 2: 0.0034, 0.0015, 0.0024, 0.0067 MJy/sr MAD) scaled for the larger area; flag if clearly worse
- no `tiles/` missing; PNG and HiPS written

## 5. What the reviewer should check in this plan

1. Does step A actually write the grid without writing mosaic data? Confirm from roman_mosaic.py before running.
2. Is 16 Gpx right? Compute it from the footprint in `groups.json` (with a 0.11"/px pixel scale) and compare with the grid the tool prints.
3. Scratch: 290 GB per filter x 4 = 1.2 TB is an estimate from 18 B/px. The `/scratch` free space is 6.6 TB (mem-bigger-st, one node sampled). Four tasks may land on the same node; check that the sum of the four tasks' scratch is below free space on that node, or use `--exclusive`/one task per node.
4. `--sky overlap-gain` at 16 Gpx: the scratch term is 8 B per input pixel (1084 note). Sum: input pixels ≈ 336 exposures x ~18 SCAs x 4k x 4k... the checker should compute this, not trust the 290 GB number alone.
5. Walltime: 48 h is a guess. If the tasks are killed, the output is partial and the stage must be re-run; check whether roman-mosaic resumes.
6. Output naming without `--bin`: confirm the file names before any downstream script (roman-zoom, HiPS, colour) is pointed at them.
7. The no-anchor pilot (98649) has not been compared yet; the overlap-gain-vs-overlap comparison (job 98581) output is at `notes/figures/mosaic1089/pilot_overlap_vs_gain.png` once that job finishes. Check whether the full run's sky choice is still right before submitting step B.
8. Scratch on the head node is not used. All large writes should go to `/scratch` (node-local) and only the final products to East1.

## 6. Documentation requirements (CLAUDE.md)

- Log every command actually sent (with SLURM parameters) in `notes/mosaic_1089_ep9_pass2_2026-12-18.md`.
- Add money plots: at minimum the grid coverage map and the four filter mosaics with a hard stretch, after step B.
- Do not write logs onto the S3 mount (earlier note: "Operation not permitted").

## 7. Open decisions for the user

- Confirm step A before running it (it uses a node).
- Confirm `MEM`, `CPUS`, `TIME`, and whether to use `mem-bigger-st` or `mem-big-st` for step B.
- Confirm that the full run should not include `--sky-anchor` (current instruction says no).
