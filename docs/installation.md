# Installation

nm_pipeline is a set of bash and Python scripts that use established
neuroimaging tools (ANTs, FSL, SynthStrip, SynthSeg, Greedy, PCNtoolkit).
Getting those tools in place is most of the installation. There are two
routes: an Apptainer container, or a native install.

```bash
git clone https://github.com/CoBrALab/nm_pipeline.git
cd nm_pipeline
```

The clone includes the template files (`templates/`: NIfTI templates and the
voxel-index table). It does not include the assets listed under
[External assets](#external-assets).

All paths in this guide are relative to the repository root.

Step 1 needs a CPU with AVX, on both routes. SynthSeg (stage a01) uses
TensorFlow, which stops with `Illegal instruction` on a CPU without AVX.
Preflight checks for AVX and stops step 1 before it starts. To check a
machine, run `grep -cw avx /proc/cpuinfo`: `0` means no AVX.

## Route 1: Apptainer container

:::{warning}
**The SynB0-DISCO route of step 0 runs only on the host.** The `topup` route
and steps 1 to 4 run in the container.
:::

The container is two files:

- `nm_pipeline.sif`, the code image. It holds every tool the pipeline calls
  (ANTs, the FSL tools, Greedy, SynthStrip, SynthSeg) and its Python
  environments.
- `nm_priors.sqfs`, the priors image. It holds the ComBat priors and the
  normative models. Steps 0 to 2 do not need it.

The two are separate, so a code update does not mean a new download of the
priors.

### Build the images

The base build downloads ANTs, FSL packages and Python wheels, so run it on
a machine with internet access. It also copies SynthSeg, SynthStrip and Greedy
out of their images (see [External assets](#external-assets)).

```bash
container/build.sh base     # tools and Python environments
container/build.sh thin     # nm_pipeline's code; about 10 minutes
container/build.sh priors   # the priors image
```

Each layer tests itself at build time: every tool in the dependency manifest
must run, and every Python package must import. A build that fails a test
does not produce an image.

### Run a step

Run any entry point through the image's subcommand dispatcher. Bind your data
folder, and the priors image for steps 3 and 4:

```bash
apptainer run --cleanenv -B /data:/data container/nm_pipeline.sif anat \
    --id S01 --timepoint tp1 --out /data/out \
    --t1 /data/S01/t1.nii.gz --fa /data/S01/dti_FA.nii.gz

apptainer run --cleanenv -B /data:/data \
    -B container/nm_priors.sqfs:/opt/nm_priors:image-src=/,ro \
    container/nm_pipeline.sif normative --mode extend ...

apptainer run --cleanenv container/nm_pipeline.sif preflight --all --versions
apptainer run --cleanenv container/nm_pipeline.sif help
```

Always pass `--cleanenv`. Apptainer forwards your shell environment into the
container by default, and a host `PYTHONPATH` can shadow the image's Python.

The SynB0-DISCO route of step 0 (subjects with no reverse phase-encoded DWI)
is not in the container. It needs its own ~11 GB image and a per-user
FreeSurfer license, and one container cannot run another without privileges.
Run step 0 on the host for those subjects, or supply a reverse-encoded scan,
which uses the containerized `topup` route.

SynthStrip and SynthSeg run from the same scripts, models and package versions
as their images. Host and container output is not bit-identical (see
[Environments, venvs and versions](explanation/environment-and-venvs.md)).

## Route 2: native install

### Command-line tools

Put the tools on `PATH`: ANTs, FSL, SynthStrip, `bc`, `flock` and
`apptainer` (stage a01 runs SynthSeg, and stages a01 to a03 run Greedy, from
their images). [Dependencies](reference/dependencies.md) lists everything
nm_pipeline calls, with the reference versions.

### Python environment

nm_pipeline uses one Python 3.12 virtual environment for every step. It pins
the PCNtoolkit fork the normative models were fitted with. Build it with
[uv](https://docs.astral.sh/uv/):

```bash
uv venv env/.venv --python 3.12 --managed-python
uv pip install --python env/.venv/bin/python --no-deps -r env/requirements_pipeline.txt
```

`--managed-python` makes uv download a standalone interpreter instead of
binding the venv to a system Python, so the venv works anywhere. The
requirements file is a complete lock, so `--no-deps` installs exactly what it
lists. The reasons for the pins are in the file's comments.

`env/.venv` is the default location. To use another environment for a step,
set {envvar}`NM_DWI_VENV`, {envvar}`NM_COMBAT_VENV` or {envvar}`NM_NM_VENV`.

### Environment setup

Every entry point detects whether it runs in the container or on the host.
On the host it uses the tools on your `PATH` (`manual` mode). If your cluster
provides the tools as environment modules, the pipeline can load them for
you:

```bash
export NM_ENV_MODE=modules
export NM_MODULE_LIST_STR="mysite/ants mysite/fsl"   # your site's module names
```

The variables are in [Configuration](reference/configuration.md#environment).

Setup also pins thread counts (`OMP_NUM_THREADS`, `NUMEXPR_MAX_THREADS`,
`ITK_GLOBAL_DEFAULT_NUMBER_OF_THREADS`) from {envvar}`NM_NTHREADS` and
redirects the small cache directories some Python packages write into `$HOME`
to {envvar}`NM_CACHE_DIR`, which matters on clusters whose home directories
are read-only on compute nodes.

## External assets

Some inputs are not distributed with the code. Each has a configuration
variable, and the pipeline checks for the asset before it starts any work
that needs it. Default locations are relative to the repository root.

| asset | needed by | variable | default location |
|---|---|---|---|
| SynthSeg image (FreeSurfer 8.2.0, neurodesk `synthseg_8.2.0_20261016`, ~4 GB) | step 1 on the host; building the container | {envvar}`NM_SYNTHSEG_SIMG` | `external/synthseg_8.2.0_20261016.simg` |
| SynthStrip 1.8 image | building the container (on the host, `synthstrip` must be on `PATH`) | `NM_SYNTHSTRIP_SIMG` | `external/synthstrip_1.8.sif` |
| ITK-SNAP 4.4.0 image with Greedy (370 MB) | step 1 on the host (a01 to a03), the intermediate-template build; building the container | {envvar}`NM_GREEDY_SIMG` | `external/itksnap_4.4.0_20260117.simg` |
| UK Biobank ComBat priors, `prior_<marker>_c<N>.json` | step 3 | {envvar}`NM_COMBAT_PRIORS_DIR` | `data/priors/synthseg_mincprep/combat_priors/` |
| pretrained normative models, one nmzarr store (format 0.3, ~0.75 GB per marker) | step 4 | {envvar}`NM_NM_PRIORS_DIR` | `data/priors/synthseg_mincprep/models_v03.zarr/` |
| SynB0-DISCO image v3.1 (~11 GB) | step 0, subjects without a reverse-encoded DWI | {envvar}`NM_SYNB0_SIF` | `external/synb0-disco_v3.1.sif` |
| FreeSurfer license (free registration) | step 0, same subjects | {envvar}`NM_FS_LICENSE` | `external/freesurfer_license.txt` |

```bash
apptainer pull external/synb0-disco_v3.1.sif docker://leonyichencai/synb0-disco:v3.1
```

Register for a FreeSurfer license at
<https://surfer.nmr.mgh.harvard.edu/registration.html> and save the text to
the path above, or point `NM_FS_LICENSE` at an existing copy.

The ComBat priors and normative models were fit on UK Biobank and are
distributed separately from this repository. In the container they come from
the priors image, mounted at `/opt/nm_priors`; the variables above override
that.

:::{note}
**The priors are not publicly available yet.** Without them, these parts of
the pipeline run:

- steps 0 to 2;
- step 4 with `--mode fit`, which fits new models on your cohort's controls
  alone.

These parts need the priors: step 3 (ComBat fits its models with the UK
Biobank priors), and step 4 with `--mode extend` or with `--mode apply`
against the UK Biobank models.
:::

## Check the install

```bash
bin/nm_preflight.sh --all --versions
```

This resolves every tool and data file in the dependency manifest and reports
every problem at once. It takes well under a second. Exit status 0 means
everything required is present.

To check only what particular stages need:

```bash
bin/nm_preflight.sh --stages a01,a02,a03,a04,a05,a06
bin/nm_preflight.sh --stages d01,d02,d03,d04,d05
```

Every entry point also runs its own stage-scoped preflight right after it
sets up its environment, so a missing tool fails in the first second rather
than an hour into registration.
