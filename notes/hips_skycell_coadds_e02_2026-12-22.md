# roman-hips on romancal skycell coadds (1084 e02), 2026-12-22

`roman-hips` used to take only roman-mosaic folders. `s3-eschlafly/01084/e02/{f158,f184}` hold
222 romancal `*_coadd.asdf` skycells each (5000 x 5000 px, 0.055"/px, 2 projection cells: 261p72, 270p72).
`roman_hips.SkycellProducts` now reads such a folder as a mosaic.

```mermaid
flowchart LR
  A[*_coadd.asdf headers] -->|raw ASDF tree: crpix, crval, pc| B[TAN WCS per skycell]
  B --> C[HEALPix order 13 candidate tiles]
  C --> D[per tile: nearest-centre skycells, bilinear resample]
  D --> E[FITS + PNG tiles, orders 13..0, MOC, properties]
```

- Why the WCS is read raw: `rdm.open(...).meta.wcs` fails in this env (gwcs: celestial frame `name` missing in files
  from the newer romancal). The grid (crpix = -origin-0.5) is read from the raw tree instead.
- Overlap between skycells: a tile pixel comes from the skycell whose centre is nearest; gaps are filled from the next.
- Never writes into the input folder: `--out-dir` is required for skycell input.
- Test: 2 skycells, 119 order-13 tiles in 54 s (4 workers). Order 13 = 0.0503"/px (0.055"/px data).

Commands (login node, then SLURM; token exported as in CLAUDE.md):
```
sbatch --partition=cpun-2xlg --cpus-per-task=36 --mem=150G --time=12:00:00 --job-name=hips_e02_f158 \
  slurm/run_tool.sbatch roman-hips $PWD/s3-eschlafly/01084/e02/f158 --out-dir /mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01084/hips_e02/f158 --workers 32   # job 104056
(same for f184: job 104057)
```
