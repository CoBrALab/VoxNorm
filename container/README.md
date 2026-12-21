# VoxNorm container

Two Apptainer files that run VoxNorm with no other software installed:

| file | contains | made by |
|---|---|---|
| `VoxNorm.sif` | every tool the pipeline calls, its Python environments and its code | `build.sh base`, then `build.sh thin` |
| `nm_priors.sqfs` | the ComBat priors and the pretrained normative models | `build.sh priors` |

> **Step 0 has not been run in the container yet.** Steps 1 to 4 match a
> host install (see "Differences from a host install").

## Layers

| layer | file | contains | rebuild when |
|---|---|---|---|
| base | `nm_base.def` | ANTs, the FSL tools, Greedy, SynthStrip, SynthSeg, Node.js with Neurodesk's Synb0-DisCo port and its models, and two Python environments | a tool version or an `env/requirements_*.txt` file changes |
| thin | `VoxNorm.def` | `bin/`, `src/`, `templates/` | the code changes |

The base is built in two stages. The first stage downloads and installs. The
final image copies only `/opt` out of it, so download tools and package
caches are not in the image.

## Build

Run from the repository root. The base build downloads ANTs, the FSL
packages, Node.js and Python wheels, so it needs internet access.

```bash
container/build.sh base     # tools, Python environments and the Synb0-DisCo port
container/build.sh thin     # the code; no network, about 10 minutes
container/build.sh priors   # the priors image
```

Before it builds the base, `build.sh` copies three things out of the images
the host runs them from, and assembles a fourth, into gitignored folders:

| folder | from | contents |
|---|---|---|
| `_synthseg/` | `NM_SYNTHSEG_SIMG` | `mri_synthseg`, its label table, and the two models stage a01 uses (`synthseg_2.0.h5`, `synthseg_qc_2.0.h5`) |
| `_synthstrip/` | `NM_SYNTHSTRIP_SIMG` (default `external/synthstrip_1.8.sif`) | `mri_synthstrip` and its `--no-csf` model |
| `_greedy/` | `NM_GREEDY_SIMG` | the `greedy` binary |
| `_synb0/` | `NM_WEBAPPS_DIR`, a neurodesk/webapps checkout at the pinned commit; the model files from Neurodesk's Hugging Face dataset (or `NM_SYNB0_MODELS_SRC`) | `sdc/`, a `pnpm deploy` of `@neurodesk/sdc` without the parts Node never loads (136 MB); `models/`, the five ONNX folds and three MNI images with their notices, checked against `SHA256SUMS` (396 MB) |

`build.sh synb0` assembles `_synb0/` alone; [Installation](../docs/installation.md#the-synb0-disco-port)
gives the commands. A native install uses the same folder.

`build.sh priors` reads `NM_COMBAT_PRIORS_DIR` and `NM_NM_PRIORS_DIR`
(defaults under `data/priors/`).

`build.sh` runs `module purge` if a module system is present, because a
module can put a different `apptainer` first on `PATH`. It tries a plain
build, then `--fakeroot`, then `--sandbox`. A sandbox build gives a writable
directory: to fix a failing `%post`, run `apptainer shell --writable` on it.
Set `NM_SIF_COMP=zstd` for a smaller image; every `apptainer` that runs it
must then read zstd-compressed squashfs.

Temporary and cache files go to `data/scratch/` unless `APPTAINER_TMPDIR`
and `APPTAINER_CACHEDIR` are set.

## Run

```bash
apptainer run --cleanenv -B /data:/data container/VoxNorm.sif anat \
    --id S01 --timepoint tp1 --out /data/out \
    --t1 /data/S01/t1.nii.gz --fa /data/S01/dti_FA.nii.gz

apptainer run --cleanenv -B /data:/data \
    -B container/nm_priors.sqfs:/opt/nm_priors:image-src=/,ro \
    container/VoxNorm.sif normative --mode extend ...

apptainer run --cleanenv container/VoxNorm.sif preflight --all --versions
apptainer run --cleanenv container/VoxNorm.sif help
```

Always pass `--cleanenv`. Apptainer passes the host environment into the
container by default, and a host `PYTHONPATH` can shadow the image's Python.

Steps 3 and 4 read their priors from `/opt/nm_priors`. To use other priors,
bind them and set `NM_COMBAT_PRIORS_DIR` and `NM_NM_PRIORS_DIR` with `--env`.

The image is read-only. Python packages write their caches to
`$TMPDIR/nm_cache` (`NM_CACHE_DIR`).

## Contents

| path | what |
|---|---|
| `/opt/ants/bin` | ANTs 2.6.2: only the binaries the dependency manifest lists |
| `/opt/fsl` | FSL 6.0.7.7: only the packages behind the tools VoxNorm calls (bet, dtifit, eddy, eddy_quad, topup, the `fsl*` image tools) |
| `/opt/greedy/bin` | Greedy 1.3.0-alpha |
| `/opt/synthseg`, `/opt/synthstrip` | the scripts and models copied out by `build.sh` |
| `/opt/venvs/pipeline` | Python 3.12, `env/requirements_pipeline.txt`: every pipeline step |
| `/opt/venvs/seg` | Python 3.10, `env/requirements_seg.txt`: SynthSeg and SynthStrip |
| `/opt/VoxNorm` | `bin/`, `src/`, `templates/` |

SynthSeg, SynthStrip and Greedy run natively, because one container cannot
run another without privileges. They use the same scripts, models and
binaries as their images, and the same Python package versions.

## Build-time checks

Both layers have a `%test` section, and a failed test fails the build:

- base: every tool in the dependency manifest's container rows is on `PATH`;
  every ANTs, FSL and Greedy binary finds its shared libraries; both Python
  environments import their packages; `node` imports the Synb0-DisCo port and
  ONNX Runtime.
- thin: `nm_preflight.sh --all`, which also checks every template file, and
  `d02_estimate_fieldmap.mjs --check`: every model file matches its pinned SHA-256 and
  ONNX Runtime opens one fold.

## Differences from a host install

Step 1 output is not bit-identical between two runs, in the container or
on a host. Greedy's affine step adds random jitter, ANTs threading is not
deterministic, and SynthSeg's TensorFlow results depend on the thread
count.

Compared with a host install on the same sessions:

- step 1: brain masks identical; SynthSeg labels identical at the same
  thread count; every UKB-space marker agrees as closely as two host runs
  agree with each other;
- steps 2 to 4: identical output.

