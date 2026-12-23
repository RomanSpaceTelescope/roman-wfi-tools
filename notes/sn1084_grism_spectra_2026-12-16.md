# Grism spectra of the 1084 SN candidates and their hosts (2026-12-16)

**Goal.** `alerts.csv` lists 15 supernova candidates found in program 1084 (RT26 alerts, F129/F158/F184 difference images, peak 24.8–26.3 AB). Extract grism spectra of each candidate and its host.

## Which programs have grism on the 1084 field

1084 itself has only imaging and prism. The grism data come from two other programs (notes/depth_contours_1084_full_f158_2026-12-13.md):

| program | grism data | date | exposure | guiding (read from L2) |
|---|---|---|---|---|
| 1088 | 1 visit, 45 exposures | 2026-10-17 15:21–17:59 UT | 190 s | `guide_mode NONE`, tweakreg SKIPPED |
| 1033 | visit 0103306005 (4 exposures) | 2026-11-07 14:07–14:29 UT | 98 s | `guide_mode WSM`, tweakreg SKIPPED |

**Both are unguided.** The pointing in the L2 header is off by about 1–1.7″ and changes with each dither (notes/gdps_optical_model_setup_2026-12-16.md, Updates 3 and 5). So every exposure needs its own (dx, dy) shift measured before any trace is placed on a faint source. A trace that is 10 px off puts the extraction box on empty sky.

## Step 1: coverage (done)

```bash
python -I scripts/sn1084_grism/coverage.py alerts.csv \
  /mnt/smdc-rom-com-ops/rrn-ops/mrizzo/01084/spec_overlap/grism_sca_footprints.csv _scratch/spec1084 \
  notes/figures/sn1084_grism/coverage       # login node, seconds
```

It tests each candidate against the SCA corner polygons (`s_region`) of every grism exposure, then compares exposure time with the alert dates.

```mermaid
flowchart LR
  A[alerts.csv<br/>15 candidates] --> C[coverage.py]
  F[grism SCA footprints<br/>1033 + 1088] --> C
  M[exposure times<br/>_scratch/spec1084] --> C
  C --> T[coverage_summary.csv<br/>exposures, SCA, time vs first_seen]
  C --> P[coverage_timeline.png]
```

Money plot: `figures/sn1084_grism/coverage_timeline.png` (red = alert detections, ticks = grism exposures).

**Result: every candidate is on a grism SCA, but almost none were on the sky as SNe when 1088 observed.**

| group | candidates | what a grism spectrum can show |
|---|---|---|
| SN alive during 1088 (17 Oct) | **RT26kxl** (first seen 5 Oct; 25 exposures, 4756 s, SCA 12; also 1033) | SN + host |
| SN possibly alive during 1033 (7 Nov, 391 s total) | RT26hmb, RT26lzv, RT26kxa (still detected 7 Nov) | SN (very faint) + host |
| first seen after 17 Oct, gone before 7 Nov | the other 11 | **host only** (1088 pre-explosion; 1033 where covered) |

At 25–26 AB a transient is far below what 391 s of grism reaches, so only RT26kxl has a realistic chance of a SN spectrum.

## Step 2: extraction (in progress)

Plan, for the pilot RT26kxl (SCA 12):

```mermaid
flowchart LR
  D[roman-asdf 1088 + 1033<br/>SCA 12 L2<br/>SLURM job 96102] --> S[per-exposure shift<br/>order-0 / order-1 of Gaia stars]
  S --> E[trace of the target position<br/>roman-gdps trace --shift]
  E --> X[extract order 1<br/>+ sky side bands]
  X --> K[stack exposures<br/>host, and SN epochs]
```

Commands sent so far:

```bash
source ~/env.sh; export MAST_API_TOKEN="$(cat mast_api_token.txt)"
# SLURM job 96102: cpun-2xlg, 1 task, 4 CPUs, 8 GB, 40 min
roman-asdf --program 1088 --visit-id 0108801001001011001 --exposures 1-45 --scas 12 --output-root $R --workers 4
roman-asdf --program 1033 --visit-id 0103306005001002001 --exposures 1 --scas 12 --output-root $R   # and ...003, 007, 008
```
(`--exposures 1-45`: the range syntax was a guess; check the job log. Only 1–25 are needed for kxl, the rest are on other SCAs for other candidates anyway.)

## Lessons
- 1033 grism on the 1084 field is also unguided (WSM, tweakreg skipped), not only 1088.
- Check dates before extracting: a grism visit that predates an alert cannot hold the SN.
