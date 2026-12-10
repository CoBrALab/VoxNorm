# Overview

nm_pipeline brings a new cohort into exactly the space and preprocessing that a set
of voxel-wise normative models were trained under. Those models were fit on UK
Biobank data; the point of every stage here is to make your subjects comparable
to that reference, then score them against it.

## The step chain

| step | entry point | unit of work | consumes | produces |
|---|---|---|---|---|
| 0 | `nm_0_dwi.sh` | one subject + timepoint | a BIDS session, or raw DWI (`.nii.gz` + `.bval` + `.bvec`), optional reverse-encoded DWI, optional T1 | `dti_FA`, `dti_MD`, `noddi_ICVF`, `noddi_ISOVF`, `noddi_OD` volumes |
| 1 | `nm_1_anat.sh` | one subject + timepoint | a BIDS session plus step 0's maps, or T1, FA, and optionally MD, ICVF, ISOVF, OD | `maps_UKB_*.nii.gz` in template space, SynthSeg segmentation, DBM maps, QC images |
| 2 | `nm_2_matrices.sh` | whole cohort | a results tree, or a manifest | subject × voxel matrices |
| 3 | `nm_3_combat.sh` | whole cohort | matrices + a demographics table + UKB ComBat priors | harmonized `*_combat.parquet` matrices |
| 4 | `nm_4_normative.sh` | whole cohort | matrices + a demographics table + pretrained normative models | z-score matrices, per-subject z-score volumes |

Steps 0 and 1 read a [BIDS dataset](reference/bids.md) with `--bids`, or take
each file as a flag. Step 0 is optional: if you already have FA/MD/ICVF/ISOVF/OD
maps from your own diffusion pipeline, pass them to step 1 directly. Steps 3 and 4 are optional
and require external assets that are not bundled with the code (see
[Installation](installation.md#external-assets)).

Each step has a short name (`dwi`, `anat`, `matrices`, `combat`,
`normative`) that names its scripts, its output folders and its logs. Its
stages are numbered with the name's first letter: `d01`, `a04`, `m03`. See
[Naming](reference/naming.md).

Two helper commands sit alongside the chain:

- `nm_preflight.sh` checks that every tool and data file a set of stages
  needs is present, before any work starts.
- `nm_list_inputs.sh` scans a BIDS dataset (or a cohort directory) and
  reports which sessions have everything steps 0 and 1 need. For a BIDS
  dataset, it also writes the joblists for both steps.

## Design principles

BIDS input by default with flags underneath; one subject per call with no
job submission; inputs read in place, never copied; resumable by done-markers
with every intermediate kept; blocking
output gates and never-blocking quality checks; one dependency manifest read by
everything. Each rule and its trade-off:
[Design principles](explanation/design-principles.md).

## Environments

nm_pipeline runs inside an Apptainer container, or anywhere you put the tools
on `PATH`; each entry point detects which one it is in. The modes and their variables are in
[Configuration](reference/configuration.md#environment) and the setup steps in
[Installation](installation.md).
