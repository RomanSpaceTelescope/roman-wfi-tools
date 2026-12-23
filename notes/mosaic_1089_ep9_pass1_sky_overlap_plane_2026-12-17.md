# 1089 EP9 pass 1 mosaics, `--sky overlap --sky-anchor plane` (2026-12-17)

```mermaid
flowchart LR
 A[roman-mosaic --list: 5 filter groups x 4 exposures] --> B[submit_groups.sh plan]
 B --> C[array 96812, mem-big-st, 5 tasks]
 C --> D[report 96813]
```

Groups: F062, F106, F158, F184, F087 (4 dithers each, ~72 SCA files).

Command (after `source ~/env.sh`, token exported):
```
OUT=/mnt/roman-science-east-2/mrizzo/01089/mosaics/ep9_pass1_sky_overlap_plane
ROMAN_PHOT_ENV=_runs/env_membig.sh MEM=200G CPUS=8 ROMAN_SCRATCH=$OUT/tmp slurm/submit_groups.sh roman-mosaic \
  --program 1089 --execution-plan 9 --pass 1 --group-by filter --destripe --bin 1 \
  --sky overlap --sky-anchor plane --out-dir $OUT
```
SLURM: partition mem-big-st, 8 CPUs, 200G, default 08:00:00, throttle 6.
Run dir: `/mnt/smdc-rom-com-ops/rrn-ops/mrizzo/_runs/groups-20261217T202110Z`.

Traps hit: `~/env.sh` forces PARTITION=cpun-2xlg (186 GB nodes), so 200G was
refused; `_runs/env_membig.sh` (sources env.sh, then sets PARTITION) fixes it.
Do not write logs onto the S3 mount (Operation not permitted).
