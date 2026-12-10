# Environments, venvs and versions

How VoxNorm is installed: one setup step behind every entry point, one
Python environment for the pipeline (plus one for segmentation in the
container), and a set of version pins. The
commands are in [Installation](../installation.md). The pins are in
[Dependencies](../reference/dependencies.md).

## One setup step behind every entry point

Every entry point calls one setup function. It detects whether it runs inside
the Apptainer image or on a host with the tools on `PATH`, and configures
itself to match. The same script runs unchanged in both places. A
stage-scoped preflight then checks every tool and file the stages need, so a
partly configured environment fails at once, with a list, rather than 20
minutes into stage a03.

## One pipeline venv, one segmentation venv

| environment | used by | pinned to |
|---|---|---|
| pipeline (`/opt/venvs/pipeline` in the container, `env/.venv` on a host; Python 3.12) | every step: the NODDI fit, step 1's helpers and QC images, the matrices, ComBat, normative transfer | the environment the UK Biobank normative models were fitted in, with the PCNtoolkit fork |
| segmentation (container only, Python 3.10) | stage a01: SynthSeg and SynthStrip | the SynthSeg image's packages, plus the torch version of the SynthStrip image |

The normative models set the pipeline venv's pins: they must be read and
extended with the package versions they were fitted with. The NODDI fit and
ComBat run on the same versions. Their output does not depend on that choice:
NODDI maps fitted in an older Python 3.11 environment and in this one are
identical, and ComBat output differs by less than 1e-14.

SynthSeg needs its own environment. Its TensorFlow 2.13 needs numpy 1.24,
which the PCNtoolkit fork cannot use. SynthStrip shares that environment: its
masks are identical, voxel for voxel, to those of its own image.

The pipeline venv leaves out some packages that its packages declare as
dependencies but that the pipeline never imports, such as numba, polars and
the Jupyter kernel. This saves about 0.6 GB.

Every environment is built with `--managed-python`, so uv downloads a
standalone interpreter instead of binding the venv to a system Python, and the
same command builds it on the host and in the container.

## Host and container output is not bit-identical

The container installs ANTs and FSL from prebuilt packages on Ubuntu, and runs
SynthSeg and SynthStrip natively rather than in their own images. ANTs threading is
not deterministic, `DenoiseImage` output changes slightly between ANTs
versions, and SynthSeg's TensorFlow reductions depend on the thread count.
Exact byte-for-byte agreement between environments is therefore not expected.
A container run and a host run of the same subject should agree closely: the
brain mask, the SynthSeg labels and every UKB-space marker.

## Version sensitivities

| what | symptom | do not |
|---|---|---|
| PCNtoolkit fork vs PyPI release | models load, but code paths differ | install `pcntoolkit` from PyPI |
| unseeded numpy RNG in `extend` | z-scores differ between runs | remove the `np.random.seed` next to `random.seed` in n01 |
| SynthSeg package pins | segmentations drift from the UK Biobank priors' | upgrade TensorFlow or numpy in `env/requirements_seg.txt` without comparing |
| AMICO output renaming | `AttributeError` on a newer AMICO | remove the dual-name handling in `d05_fit_noddi.py` |
| `DenoiseImage` across ANTs versions | slightly different denoised maps | change the ANTs version without comparing the output |
| `numexpr` on ≥ 64 cores | hard error | leave `NUMEXPR_MAX_THREADS` unset; setup sets it |
| ANTs thread non-determinism | host and container results differ slightly | expect bit-identity across environments |
