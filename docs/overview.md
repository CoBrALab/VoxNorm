# Overview

VoxNorm brings a new cohort into exactly the space and preprocessing that a set
of voxel-wise normative models were trained under. Those models were fit on UK
Biobank data; the point of every stage here is to make your subjects comparable
to that reference, then score them against it.

## The step chain

| step | entry point | unit of work | consumes | produces |
|---|---|---|---|---|
| 0 | `voxnorm dwi` | one subject + timepoint | a BIDS session, or raw DWI (`.nii.gz` + `.bval` + `.bvec`), optional reverse-encoded DWI, optional T1 | `dti_FA`, `dti_MD`, `noddi_ICVF`, `noddi_ISOVF`, `noddi_OD` volumes |
| 1 | `voxnorm anat` | one subject + timepoint | a BIDS session plus step 0's maps, or T1, FA, and optionally MD, ICVF, ISOVF, OD | `maps_UKB_*.nii.gz` in template space, SynthSeg segmentation, DBM maps, QC images |
| 2 | `voxnorm build-matrices` | whole cohort | a results tree, or a manifest | subject × voxel matrices |
| 3 | `voxnorm combat` | whole cohort | matrices + a demographics table + UKB ComBat priors | harmonized `*_combat.parquet` matrices |
| 4 | `voxnorm normative` | whole cohort | matrices + a demographics table + pretrained normative models | z-score matrices, per-subject z-score volumes |

Steps 0 and 1 read a [BIDS dataset](reference/bids.md) with `--bids`, or take
each file as a flag. Step 0 is optional: if you already have FA/MD/ICVF/ISOVF/OD
maps from your own diffusion pipeline, pass them to step 1 directly. Steps 3 and 4 are optional
and require external assets that are not bundled with the code (see
[Installation](installation.md#external-assets)).

Each step has a short name (`dwi`, `anat`, `matrices`, `combat`,
`normative`) that names its scripts, its output folders and its logs. The
subcommand is the same name, except for step 2, `build-matrices`. Its
stages are numbered with the name's first letter: `d01`, `a04`, `m03`. See
[Naming](reference/naming.md).

Two helper commands sit alongside the chain:

- `voxnorm preflight` checks that every tool and data file a set of stages
  needs is present, before any work starts.
- `voxnorm list-inputs` scans a BIDS dataset (or a cohort directory) and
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

VoxNorm runs in an Apptainer container that holds every tool it calls. Each
step is a subcommand of the image; this documentation writes them as
`voxnorm <subcommand>`, a shell function that
[Installation](installation.md#define-the-voxnorm-command) defines. The same
scripts also run on a host with the tools on `PATH`, and each entry point
detects which one it is in. The modes and their variables are in
[Configuration](reference/configuration.md#environment).
