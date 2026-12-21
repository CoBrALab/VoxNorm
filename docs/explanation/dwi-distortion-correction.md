# DWI distortion correction: the two decisions behind step 0

Susceptibility-induced distortion has to be removed before `eddy` and the
model fits, and the removal depends on two acquisition parameters: the
phase-encoding direction (mandatory) and the readout time (optional). The
commands are in [how to reconstruct DWI](../howto/dwi-reconstruction.md) and
the [step 0 reference](../reference/cli/nm_0_dwi.md).

## The distortion-correction route is chosen for you

Real FSL `topup` is strictly preferred when a reverse phase-encoded scan is supplied. It measures
the field rather than inferring it from anatomy.

Synb0-DisCo (Schilling et al., 2019, 2020) is the fallback for data without a
reverse scan. Its network takes the first b0 and the T1 and synthesizes what an
undistorted b0 would look like. That synthetic image then plays the role the
reverse scan plays on the `topup` route: the field is the one that maps the
distorted b0 onto it.

VoxNorm runs Neurodesk's port of Synb0-DisCo (`@neurodesk/sdc`), not the
original container. The port runs the same network, the five folds of
Synb0-DisCo v3.1 converted to ONNX, and replaces the tools around it:

| step | Synb0-DisCo v3.1 | the port, as VoxNorm runs it |
|---|---|---|
| T1 bias correction | FreeSurfer `mri_nu_correct` | none: the T1 is already N4-corrected and denoised |
| T1 brain mask | `bet` | MindGrab |
| b0 to T1 | `epi_reg` (boundary-based) | Greedy rigid, normalized mutual information |
| T1 to MNI 2009c | ANTs affine | Greedy affine, normalized mutual information |
| network | 5 folds in PyTorch, mean | the same 5 folds in ONNX Runtime, mean |
| field | `topup` against the synthetic b0 | B-spline PE-polar, `topup`'s model, against the synthetic b0 |

The T1 the port gets is the one step 1 segments: `anat_prepare_t1.sh` reorients it,
masks it with SynthStrip (no CSF), corrects it with N4 inside that mask and
denoises it. Step 0 and step 1 share these files, so the work is done once.
The port's own brain mask comes from MindGrab, not from SynthStrip: the
SynthStrip mask leaves out the CSF, and the template brain the T1 is
registered to includes it.

The two routes leave different files for `eddy`. The `topup` route leaves
`topup`'s spline coefficients (`eddy --topup`). The `synb0` route leaves the
field in Hz on the b0's grid (`eddy --field`). Both fields use `topup`'s model
and the readout time of `acqparams.txt`, so every stage after `d02` runs the
same way on both routes.

A synthetic field is an estimate, and it is weaker than a measured one. To
measure the gap, 12 sessions that have a reverse scan were also run without
it, with the port and with the original Synb0-DisCo v3.1 container. Against
the `topup` field of the same session, inside the brain:

| | the port | Synb0-DisCo v3.1 |
|---|---|---|
| correlation, median (range) | 0.93 (0.91–0.96) | 0.91 (0.78–0.94) |
| slope, median | 0.72 | 0.77 |
| median absolute difference | 4.5 Hz | 5.3 Hz |

Both fields have the right shape but about a quarter less amplitude than the
measured field, so some distortion remains. The port's field correlates
better with `topup` in 9 of the 12 sessions. After registration to the UK
Biobank template, the maps of both versions agree with those of the `topup`
route to about the same degree (median of 12):

| r with the `topup` route's map | FA | MD | ICVF | ISOVF | OD |
|---|---|---|---|---|---|
| the port | 0.98 | 0.94 | 0.85 | 0.95 | 0.93 |
| Synb0-DisCo v3.1 | 0.98 | 0.93 | 0.84 | 0.95 | 0.92 |

The port is closer for MD in 11 of the 12 sessions. The z-maps of steps 2 to 4
have not been compared. The port's registration check (Dice
of the T1 brain and the template brain after the MNI registration) was 0.89
to 0.90 on all 12 sessions.

Without FreeSurfer, the route needs no license. The port and its model files
are inside the VoxNorm container, so the route needs no download either.

## Phase-encoding direction is mandatory

The direction must come from an explicit source, and is never inferred. A
wrong direction does not cancel out anywhere: on the `synb0` route the sign of the first `acqparams.txt` row
decides which way the data is unwarped, and on the `topup` route the relative
polarity of the two rows is the entire basis on which distortion is separated
from anatomy. Get it wrong and the output is confidently, silently wrong.
That is why `--pe-dir-rev` is likewise never defaulted to the flip of
`--pe-dir`.

The explicit source depends on the input mode:

- **BIDS mode** reads `PhaseEncodingDirection` from each series' sidecar. In
  a BIDS dataset, this field is the explicit statement. The specification
  defines it on the image's voxel axes: `j-` means "along the second voxel
  axis, negative". That is the vector FSL's `acqparams.txt` needs, so a fixed
  table translates it, with no guess about orientation. VoxNorm refuses a
  series whose sidecar lacks the field, or gives only a `PhaseEncodingAxis`
  without a sign (some Siemens exports do this). It also refuses two series
  that share a direction. An explicit `--pe-dir` overrides the sidecar.
- **Flag mode** reads only `--pe-dir` and `--pe-dir-rev`. A sidecar next to
  an arbitrary file gives no such guarantee: on the development data, the
  `BidsGuess` field from dcm2niix gave the forward and reverse series the
  same label. VoxNorm reads a sidecar passed with `--json` only to warn you
  when it disagrees with the flag.

BIDS mode reads `PhaseEncodingDirection` and never `BidsGuess`. They are
different fields.

The labels themselves (`PA`, `AP`, `LR`, `RL`, `SI`, `IS`) are scanner-console
vocabulary read `<from><to>`, mapped to FSL's `acqparams` vectors by a fixed
table rather than derived from each image's own orientation. The table is in
the [`--pe-dir` option of the step 0 reference](../reference/cli/nm_0_dwi.md).
In flag mode, the table assumes a standard axial acquisition in the
scanner's native RAS-like convention. If an image was reoriented or
resampled before step 0, a label can mean something else for that file.
BIDS mode does not need this assumption: the table maps a
`PhaseEncodingDirection` code to the vector of the voxel axis it names
(`j-` → `0 -1 0`). BIDS and FSL both mean that vector, whatever the image's
orientation. For reoriented data, use BIDS mode, or check the label against
the sidecar.

On the `synb0` route, the port and `eddy` read the direction on different
axes. `eddy` reads the `acqparams.txt` vector along FSL's axes, which count x
from the other end when the image's affine has a positive determinant. The
port reads its direction along the voxel axes. `d02_estimate_fieldmap.mjs` converts the
vector to the voxel axes before it calls the port, so `eddy` applies the field
the way the port estimated it.

## Readout time has a safe default

The readout time exists only to rescale `topup`'s displacement field into Hz,
and `topup`, `applytopup` and `eddy` all scale back and forth identically, so a
wrong value cancels and the correction stays correct. FSL's own
[topup FAQ](https://fsl.fmrib.ox.ac.uk/fsl/docs/diffusion/topup/FAQ/index.html)
recommends "some arbitrary but reasonable value" when the true one is
unavailable and the output only feeds `eddy`. MRtrix3's `dwifslpreproc` takes
the same position with a default of 0.1 s. VoxNorm defaults to 0.06325 s, the
UK Biobank value.

What matters is the **ratio** between the two `acqparams.txt` rows. That is
why a separate reverse-series readout time exists: a reverse scan is the same
protocol at opposite polarity, so a ratio of 1 is expected and safe, and the
flag only earns an override on a genuinely asymmetric acquisition.

:::{note}
The one case where the true value matters is exporting the field
(`topup_fieldcoef.nii.gz`, or `field_hz.nii.gz` on the `synb0` route) to other
software as an Hz fieldmap. VoxNorm only ever feeds it to `eddy`. If you care about the fieldmap, pass the real numbers. The
sidecar field is `TotalReadoutTime` in seconds. Where absent, it is
`EffectiveEchoSpacing × (ReconMatrixPE − 1)`.
:::

Other pipelines make the same fork differently:

| pipeline | readout time |
|---|---|
| PreQual | mandatory per-image input in a config file; no default |
| MRtrix3 `dwifslpreproc` | optional, defaults to 0.1 s |
| QSIPrep / fMRIPrep | metadata cascade, then an optional fallback, else a hard error |
| VoxNorm | BIDS mode: `TotalReadoutTime`, else 0.06325 s with a warning. Flag mode: optional, defaults to 0.06325 s |
