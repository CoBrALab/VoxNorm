# VoxNorm

*Voxel-wise normative modelling of brain MRI.*

**VoxNorm** is a self-contained MRI processing pipeline that takes raw T1-weighted
and diffusion-weighted images and turns them into voxel-wise deviation
scores against normative models pretrained on the UK Biobank.

The pipeline runs in an Apptainer container. It has five steps, and each is
one subcommand of the container, run in order:

| step | command | what it does |
|---|---|---|
| 0 (optional) | `voxnorm dwi` | raw DWI → DTI (FA, MD) and NODDI (ICVF, ISOVF, OD) maps |
| 1 | `voxnorm anat` | T1/DTI/NODDI → maps in UK Biobank template space, one subject at a time |
| 2 | `voxnorm build-matrices` | every subject's maps → subject × voxel matrices |
| 3 (optional) | `voxnorm combat` | ComBat harmonization onto the UK Biobank scale |
| 4 (optional) | `voxnorm normative` | extend the pretrained normative models with your controls and predict a z-score for every subject at every voxel |

Steps 0 and 1 process **one subject and timepoint per invocation** and are
resumable. Point them at a [BIDS dataset](howto/bids.md) with `--bids` and
they find their inputs; data not in BIDS is passed file by file instead. Steps 2 to 4 run over the whole cohort. No step submits jobs to a
scheduler. Parallelising across a cohort is left to you.

## Markers

VoxNorm produces exactly these voxel-wise markers, all in UK Biobank template
space at 2 mm isotropic resolution:

| marker | source | notes |
|---|---|---|
| `FA`, `MD` | diffusion tensor | from step 0, or supplied by you |
| `ICVF`, `ISOVF`, `OD` | NODDI | from step 0, or supplied by you; optional |
| `jacobians_abs`, `jacobians_rel` | deformation-based morphometry | log-Jacobians of the nonlinear registration to the template |
| `probCSF`, `probWM` | SynthSeg tissue segmentation | CSF (ventricles included) and WM probability; the normative models' covariates, not markers modelled themselves |

## Where to start

- New here: read the [overview](overview.md), then [install](installation.md) and
  follow the [quickstart](quickstart.md).
- Looking for a flag or a variable: the [API reference](reference/index.md).
- How each step works: the Explanation pages, starting with
  [Design principles](explanation/design-principles.md).

```{toctree}
:maxdepth: 2
:caption: Getting started

overview
installation
```

```{toctree}
:maxdepth: 2
:caption: Tutorial

quickstart
```

```{toctree}
:maxdepth: 2
:caption: How-to guides

howto/bids
howto/dwi-reconstruction
howto/anat
howto/build-matrices
howto/harmonize-combat
howto/normative-transfer
howto/qc-review
```

```{toctree}
:maxdepth: 2
:caption: Reference

reference/index
```

```{toctree}
:maxdepth: 2
:caption: Explanation

explanation/design-principles
explanation/dwi-distortion-correction
explanation/preprocessing-choices
explanation/matrix-conventions
explanation/combat-method
explanation/normative-transfer-method
explanation/quality-and-thresholds
explanation/environment-and-venvs
explanation/registration-method
explanation/known-deltas-from-ukb
explanation/status-and-limitations
```

```{toctree}
:maxdepth: 2
:caption: Model store (nmzarr)

nmzarr/index
nmzarr/howto/convert
nmzarr/reference/format
nmzarr/explanation/design
```
