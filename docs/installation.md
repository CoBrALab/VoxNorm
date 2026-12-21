# Installation

VoxNorm is a set of bash and Python scripts that use established
neuroimaging tools (ANTs, FSL, SynthStrip, SynthSeg, Greedy, PCNtoolkit).
The Apptainer container holds all of these tools, and the rest of this
documentation uses it. A native install, with the tools on your host, is
also possible.

```bash
git clone https://github.com/CoBrALab/VoxNorm.git
cd VoxNorm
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

The container is two files:

- `VoxNorm.sif`, the code image. It holds every tool the pipeline calls
  (ANTs, the FSL tools, Greedy, SynthStrip, SynthSeg) and its Python
  environments.
- `nm_priors.sqfs`, the priors image. It holds the ComBat priors and the
  normative models. Steps 0 to 2 do not need it.

The two are separate, so a code update does not mean a new download of the
priors.

### Build the images

The base build downloads ANTs, FSL packages, Node.js and Python wheels, so
run it on a machine with internet access. It also copies SynthSeg, SynthStrip
and Greedy out of their images (see [External assets](#external-assets)), and
assembles Neurodesk's port of Synb0-DisCo with its model files (see
[The Synb0-DisCo port](#the-synb0-disco-port)).

```bash
container/build.sh base     # tools, Python environments and the Synb0-DisCo port
container/build.sh thin     # VoxNorm's code; about 10 minutes
container/build.sh priors   # the priors image
```

Each layer tests itself at build time: every tool in the dependency manifest
must run, and every Python package must import. A build that fails a test
does not produce an image.

SynthStrip and SynthSeg run from the same scripts, models and package versions
as their images. Host and container output is not bit-identical (see
[Environments, venvs and versions](explanation/environment-and-venvs.md)).

### Define the `voxnorm` command

Each step is a subcommand of `VoxNorm.sif`. Define a shell function that
runs the image, in `~/.bashrc` or in your job scripts. Replace
`/path/to/VoxNorm` with the folder of your clone:

```bash
voxnorm() {
  apptainer run --cleanenv -B "$PWD" \
    -B /path/to/VoxNorm/container/nm_priors.sqfs:/opt/nm_priors:image-src=/,ro \
    /path/to/VoxNorm/container/VoxNorm.sif "$@"
}
```

If you do not have the priors image, remove the second `-B` line. Steps 0 to
2, and step 4 with `--mode fit`, run without it.

Scripts and scheduler jobs do not read `~/.bashrc`. Define the function in
the job script itself. Before you give `voxnorm` commands to GNU parallel,
run `export -f voxnorm`.

The rest of this documentation writes every command as
`voxnorm <subcommand>`. To list the subcommands:

```bash
voxnorm help
```

| subcommand | step | script |
|---|---|---|
| `dwi` | 0 | `bin/nm_0_dwi.sh` |
| `anat` | 1 | `bin/nm_1_anat.sh` |
| `build-matrices` | 2 | `bin/nm_2_matrices.sh` |
| `combat` | 3 | `bin/nm_3_combat.sh` |
| `normative` | 4 | `bin/nm_4_normative.sh` |
| `list-inputs` | helper | `bin/nm_list_inputs.sh` |
| `prep-intermediate-template` | helper | `bin/nm_prep_intermediate_template.sh` |
| `preflight` | helper | `bin/nm_preflight.sh` |
| `versions` | helper | prints `VERSIONS.md` |

Always pass `--cleanenv`. Without it, Apptainer passes your shell's
environment into the container, and a host `PYTHONPATH` can hide the image's
Python.

### Bind your data

The container sees only the folders that are bound into it. The function
binds the current folder, and Apptainer binds your home folder and `/tmp`.
Run `voxnorm` from the folder that holds your data, and give paths inside it.

To bind more folders, for example a dataset whose files are links to
another disk, list them in Apptainer's `APPTAINER_BIND` variable:

```bash
export APPTAINER_BIND=/data/raw,/project/templates
```

Give every input and output folder on the command line. The default folders
({envvar}`NM_DATA_DIR` and the folders under it) are inside the image, which
is read-only.

### Set a variable

`--cleanenv` also removes the `NM_*` variables you export. To give a
variable to the container, add the prefix `APPTAINERENV_`. Apptainer passes
it in without the prefix:

```bash
export APPTAINERENV_NM_NTHREADS=8    # the container sees NM_NTHREADS=8
voxnorm anat ...
```

[Configuration](reference/configuration.md) lists the variables.

`TMPDIR` is removed too, so temporary files go to `/tmp`, which Apptainer
binds from the host. To use another folder, bind it and set it:

```bash
export APPTAINER_BIND=/local/scratch APPTAINERENV_TMPDIR=/local/scratch
```

### Run a stage script or selftest

The stage scripts and selftests are in the image under `/opt/VoxNorm/src/`.
Run one with `apptainer exec`:

```bash
apptainer exec --cleanenv -B "$PWD" container/VoxNorm.sif \
    /opt/VoxNorm/src/normative/n03_qc_figures.sh --marker FA ...
apptainer exec --cleanenv container/VoxNorm.sif \
    /opt/venvs/pipeline/bin/python /opt/VoxNorm/src/normative/n03_qc_figures_selftest.py
```

## Route 2: native install

A native install runs the same scripts, from `bin/`, with the tools on your
host. Each container subcommand runs one script; see the table in
[Define the `voxnorm` command](#define-the-voxnorm-command).

### Command-line tools

Put the tools on `PATH`: ANTs, FSL, SynthStrip, `bc`, `flock` and
`apptainer` (stage a01 runs SynthSeg, and stages a01 to a03 run Greedy, from
their images). The `synb0` route of step 0 also needs Node.js 24 (`node`) and
[the Synb0-DisCo port](#the-synb0-disco-port). [Dependencies](reference/dependencies.md) lists everything
VoxNorm calls, with the reference versions.

### Python environment

VoxNorm uses one Python 3.12 virtual environment for every step. It pins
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
| Synb0-DisCo port and model files (~510 MB) | step 0 on the host, subjects without a reverse-encoded DWI; building the container | {envvar}`NM_SYNB0_DIR` | `container/_synb0/` |

### The Synb0-DisCo port

Without a reverse phase-encoded scan, step 0 runs Neurodesk's port of
Synb0-DisCo (`@neurodesk/sdc`, from
[neurodesk/webapps](https://github.com/neurodesk/webapps)) under Node.js. The
container includes it at `/opt/synb0`. For a native install or a container
build, `container/build.sh synb0` assembles it in `container/_synb0/`:

- `sdc/`: the port, deployed from a neurodesk/webapps checkout at the commit
  `container/build.sh` pins;
- `models/`: the five ONNX folds of Synb0-DisCo v3.1 and three MNI ICBM 2009c
  images, downloaded from Neurodesk's Hugging Face dataset and checked against
  their SHA-256, with their licence notices.

```bash
git clone https://github.com/neurodesk/webapps.git ../webapps
git -C ../webapps checkout 53068cbfe84f872f0618792602afd52c76cdf688
(cd ../webapps && pnpm install && pnpm --filter @neurodesk/pepolar build:wasm)
NM_WEBAPPS_DIR=../webapps container/build.sh synb0
```

The build needs `node` and `pnpm` on `PATH`, and the Rust toolchain that
pepolar's `build:wasm` uses. Step 0 never downloads anything: it reads the
model files from {envvar}`NM_SYNB0_DIR` and stops if one does not match its
pinned SHA-256.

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
voxnorm preflight --all --versions
```

This resolves every tool and data file in the dependency manifest and reports
every problem at once. It takes well under a second. Exit status 0 means
everything required is present.

To check only what particular stages need:

```bash
voxnorm preflight --stages a01,a02,a03,a04,a05,a06
voxnorm preflight --stages d01,d02,d03,d04,d05
```

On a native install, run `bin/nm_preflight.sh` with the same options.

Every entry point also runs its own stage-scoped preflight right after it
sets up its environment, so a missing tool fails in the first second rather
than an hour into registration.
