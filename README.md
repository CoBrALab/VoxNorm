# VoxNorm

**Voxel-wise normative modelling of brain MRI.**

VoxNorm scores a new cohort's brain MRI against voxel-wise normative
models trained on UK Biobank. It takes T1 and diffusion scans, processes them
the way the UK Biobank training data was processed, maps them into the UK
Biobank template space, and gives each voxel of each scan a z-score: how far
the scan is from what the models expect for that person's age and covariates.

## The steps

Each step is one subcommand of the container (one script in `bin/`). Steps 0
and 1 run once per scan session; steps 2 to 4 run once per cohort.

| step | subcommand | what it does |
|---|---|---|
| 0 | `dwi` | Corrects the DWI for distortion (`topup` or SynB0-DISCO), motion and eddy currents, then fits DTI (FA, MD) and NODDI (ICVF, ISOVF, OD). Optional: skip it if you already have these maps. |
| 1 | `anat` | Preprocesses the T1 (SynthStrip, N4, denoising, SynthSeg tissue probabilities), registers T1 and FA to the UK Biobank template with Greedy, computes deformation-based morphometry (log-Jacobians), and resamples every map to the template's 2 mm grid. |
| 2 | `build-matrices` | Stacks the template-space maps of all sessions into one subject × voxel matrix per marker. |
| 3 | `combat` | Removes scanner and site effects with ComBat, using UK Biobank priors. Optional. |
| 4 | `normative` | Adapts the pretrained UK Biobank normative models to the cohort's controls, then computes a z-score for every scan and voxel, as matrices and as volumes. |

Every step checks its inputs and tools before it starts, writes quality
checks for each session, and can resume an interrupted run.

## Inputs

- A BIDS dataset (`--bids`), or each file given as a flag.
- A demographics table for steps 3 and 4 (age, sex, batch, which scans are controls, QC status).
- The UK Biobank ComBat priors and pretrained normative models, distributed
  separately. They are not publicly available yet; see
  [Installation](docs/installation.md#external-assets).

## Install and run

VoxNorm runs in an Apptainer container. The container is two image files, and
you install no other software:

- `VoxNorm.sif` holds VoxNorm's code, every tool it calls (ANTs, FSL, Greedy,
  SynthStrip, SynthSeg) and its Python environments.
- `nm_priors.sqfs` holds the UK Biobank ComBat priors and normative models.
  Only steps 3 and 4 need it.

Build the images from the repository, on a machine with internet access:

```bash
git clone https://github.com/CoBrALab/VoxNorm.git
cd VoxNorm
container/build.sh base     # tools and Python environments
container/build.sh thin     # VoxNorm's code
container/build.sh priors   # the priors image
```

The base build copies SynthSeg, SynthStrip and Greedy out of their own
images, and the priors build reads the priors. Get these first; see
[External assets](docs/installation.md#external-assets).

Run each step as a subcommand of `VoxNorm.sif`. Bind your data folder with
`-B`, and bind the priors image for steps 3 and 4:

```bash
apptainer run --cleanenv container/VoxNorm.sif preflight --all   # check the image
apptainer run --cleanenv container/VoxNorm.sif help              # list the subcommands

apptainer run --cleanenv -B /data:/data container/VoxNorm.sif anat \
    --bids /data/bids --id 01 --timepoint 1 --out /data/results

apptainer run --cleanenv -B /data:/data \
    -B container/nm_priors.sqfs:/opt/nm_priors:image-src=/,ro \
    container/VoxNorm.sif normative --mode extend ...
```

Always pass `--cleanenv`. Without it, Apptainer passes your shell's
environment into the container, and a host `PYTHONPATH` can hide the image's
Python. Every subcommand takes `--help`.

The SynB0-DISCO route of step 0, for sessions with no reverse phase-encoded
DWI, runs only on the host. [Installation](docs/installation.md) covers it,
and a native install without the container.

## Documentation

The full documentation is in [`docs/`](docs/index.md):

- [Overview](docs/overview.md) of the steps and their inputs and outputs
- How-to guides for each step ([`docs/howto/`](docs/howto/))
- Reference for every script, option and file format ([`docs/reference/`](docs/reference/))
- Explanation of the methods ([`docs/explanation/`](docs/explanation/))

Build the site with:

```bash
pip install -r docs/requirements.txt
sphinx-build -b html docs docs/_build/html
```

## License

Copyright (C) 2026 Olivier Parent, McGill University, Montreal, Canada.

VoxNorm is free software, released under the GNU General Public License,
version 3 only (GPL-3.0-only). See [`LICENSE`](LICENSE).

The external tools and assets it uses (ANTs, FSL, SynthSeg, SynthStrip,
Greedy, AMICO, PCNtoolkit, the UK Biobank priors) have their own licenses and
terms.
