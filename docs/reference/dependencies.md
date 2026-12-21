# Dependencies

Everything below is declared in `bin/nm_dependencies.sh`, the one
manifest the preflight check, the container build and each subject's
provenance record all read. Versions are those of the reference environment.
The container holds every tool listed here. `voxnorm preflight --all
--versions` prints what the image (or, with `bin/nm_preflight.sh`, a native
install) actually resolves.

`--bids` mode and the input lister's `--bids` mode also call `python3` from
`PATH` before any environment is set up. They use the standard library
only, so any Python 3.8 or later works.

Stage tokens: `a01`–`a06` step 1, `d01`–`d05` step 0, `m01`–`m03` step 2,
`c01` step 3, `n01`/`n02` step 4, `prep_it` the intermediate-template prep,
`all` every stage.

Some entries are required in one environment only. **Host only** means they
are not needed inside the container; **container only** means the reverse.
SynthSeg is the case: on the host it runs from its apptainer image, in the
container natively, because one container cannot run another.

## Command-line tools

### ANTs 2.6.2

| tool | stages | notes |
|---|---|---|
| `antsApplyTransforms` | d01, a01–a06, prep_it, n02 | d01: the reverse b0 onto the main series' grid, when their affines differ |
| `ANTSUseDeformationFieldToGetAffineTransform` | a04 | |
| `ConvertTransformFile` | a01, a02, a03, prep_it | Greedy affines to ITK `.mat`; identity affine (intermediate-template mode) |
| `CreateJacobianDeterminantImage` | a04 | its log is a natural log |
| `DenoiseImage` | a01, a02, a04, a05; d02 on the `synb0` route | output differs slightly between ANTs versions (2.6.2 against 2.6.5: r = 0.999996) |
| `ImageMath` | a01, a02, a04, a05; d02 on the `synb0` route | |
| `N4BiasFieldCorrection` | a01; d02 on the `synb0` route | |
| `ResampleImage` | a02, n02 | |
| `ThresholdImage` | a02, a05 | |

### FSL 6.0.7.7

| tool | stages | notes |
|---|---|---|
| `fslreorient2std` | a01; d02 on the `synb0` route | axis permutation only, no resampling |
| `topup` | d02 | |
| `bet` | d02, d03 | two deliberately different `-f` values |
| `fslmaths` | d01, d02 | |
| `eddy_cpu` | d03 | |
| `eddy_quad` | d03 | optional; its failure is tolerated |
| `dtifit` | d04 | |
| `fslmerge`, `fslval` | d01 | |
| `fslroi` | d01, d03 | |
| `fslselectvols` | d04, d05 | |
| `$FSLDIR/etc/flirtsch/b02b0.cnf` | d02 | `topup` configuration |

### Greedy 1.3.0-alpha

Stages a01, a02, a03 and the intermediate-template build (prep_it).

| where | what | requirement |
|---|---|---|
| host | the apptainer image {envvar}`NM_GREEDY_SIMG` (ITK-SNAP 4.4.0, `itksnap_4.4.0_20260117`), run with `apptainer` | host only |
| container | `greedy` on `PATH`: the binary from the same image | container only |

### SynthStrip 1.8

`synthstrip`, stage a01, and d02 on the `synb0` route. Has no version flag. In the container: the 1.8
image's script and `--no-csf` model, in the segmentation venv.

### SynthSeg (FreeSurfer 8.2.0)

Stage a01.

| where | what | requirement |
|---|---|---|
| host | the apptainer image {envvar}`NM_SYNTHSEG_SIMG` (neurodesk `synthseg_8.2.0_20261016`), run with `apptainer` | host only |
| container | `mri_synthseg`: the image's own script and the two models a01 uses, in the segmentation venv (Python 3.10, the image's package versions) | container only |

### Synb0-DisCo (Neurodesk port)

Stage d02, on the `synb0` route only. Both are optional for preflight;
`voxnorm dwi` checks them before it starts a session on that route.

| what | version | variable | notes |
|---|---|---|---|
| `node` | 24.15.0 | | runs `src/dwi/d02_estimate_fieldmap.mjs` |
| the port and its model files | `@neurodesk/sdc` 0.8.20261220 (neurodesk/webapps `53068cbfe`) | {envvar}`NM_SYNB0_DIR` | `sdc/` and `models/`, assembled by `container/build.sh synb0`; `/opt/synb0` in the container |

### System

| tool | version | stages | notes |
|---|---|---|---|
| `bc` | 1.07.1 | a04, a05 | `nm_denoise`'s scale factor |
| `flock` | util-linux | prep_it | stops two template builds into one directory from racing |
| `uv` | 0.8+ | build time | creates the Python environments |
| `apptainer` | 1.5.3 | a01, a02, a03, prep_it | host only: SynthSeg and Greedy |

## Python environments

One environment for the pipeline, plus a segmentation environment in the
container. Each `env/requirements_*.txt` pins the whole environment; the
table lists the packages VoxNorm imports. Build them as described in
[Installation](../installation.md#python-environment).

| environment | Python | package | pinned |
|---|---|---|---|
| pipeline ({envvar}`NM_DWI_VENV`, {envvar}`NM_COMBAT_VENV`, {envvar}`NM_NM_VENV`; `env/requirements_pipeline.txt`) | 3.12 | `pcntoolkit` | **the fork `gdevenyi/PCNToolkit@4219457`** (reports 1.4.0). The SynthSeg-family models were fitted with it. Not the PyPI 1.4.0 release, which differs in real code. |
| | | `dmri-amico` | 2.1.1 (both of AMICO's output naming schemes are handled) |
| | | `dipy` | 1.12.1 |
| | | `numpy` | 2.5.3 |
| | | `scipy` | 1.18.1 |
| | | `pandas` | 3.0.6 |
| | | `nibabel` | 5.4.2 |
| | | `pyarrow` | 25.0.1 (the parquet matrices) |
| | | `matplotlib` | 3.11.2 (the QC images) |
| | | `joblib` | 1.6.0 |
| segmentation (container only; `env/requirements_seg.txt`) | 3.10 | `tensorflow` | 2.13.1 |
| | | `torch` | 2.1.2+cpu (SynthStrip) |
| | | `numpy` | 1.24.3 |
| | | `nibabel` | 5.2.1 |
| | | `scipy` | 1.10.1 |
| | | `surfa` | 0.6.3 |

## Data files

| file | stages | ships with the repository |
|---|---|---|
| `templates/UKB/UKB_template_{T1,T1_2mm,FA,mask,mask_no_csf_vent}.nii.gz` | a03–a06, prep_it | yes |
| `templates/UKB/UKB_template_synthseg_labels.nii.gz` | a06 | yes |
| `templates/UKB/mask_2mm_voxel_index.parquet` | m03, n02 | yes |
| `templates/MNI_ICBM152/mni_icbm152_t1_tal_nlin_sym_09c{,_mask}.nii.gz` | a01, a06 | yes |
| `templates/tissue/Mask_2mm.nii.gz`, `Mask_2mm_dil2.nii.gz` | a04, a05, a06, m03, n02 | yes |
| SynthSeg image | a01 (host) | no |
| Greedy image (ITK-SNAP 4.4.0) | a01, a02, a03, prep_it (host) | no |
| ComBat priors | c01 | no |
| pretrained normative models | n01 | no |
| Synb0-DisCo port and model files | d02 | no (`container/build.sh synb0`) |

## Deliberately not used

| not used | why |
|---|---|
| MRtrix3 | an odd slice count is padded with `fslroi` |
| c3d | nothing needs it |
| FreeSurfer (the suite) | only SynthStrip and SynthSeg, which need no license |
| `dcm2niix` | inputs are NIfTI, never DICOM |
| `applytopup` | `eddy` applies the field itself |

Which of these pins break what, if relaxed, is in [Environments, venvs and
versions](../explanation/environment-and-venvs.md#version-sensitivities).

## Third-party notices

- **SynthStrip** and **SynthSeg** are part of FreeSurfer. The container
  fetches SynthStrip's weights at build time, and copies SynthSeg's script
  and models from the SynthSeg image at build time; neither is in the
  repository.
- **Synb0-DisCo** (MIT; Schilling et al., *Magn Reson Imaging* 2019;
  *PLoS ONE* 2020) runs through Neurodesk's port, `@neurodesk/sdc`
  (GPL-3.0-or-later, Apache-2.0 and BSD-3-Clause parts). The network's five
  folds, converted to ONNX, are MIT. The three MNI ICBM 2009c images carry the
  McConnell Brain Imaging Centre notice. Both notices are in the model folder
  (`models/README.md`, `LICENSE-Synb0-DISCO`, `LICENSE-MNI-ICBM152`).
- **FSL** carries a non-commercial clause that propagates to any image
  shipping it.
