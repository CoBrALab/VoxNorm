# DWI distortion correction: the two decisions behind step 0

Susceptibility-induced distortion has to be removed before `eddy` and the
model fits, and the removal depends on two acquisition parameters: the
phase-encoding direction (mandatory) and the readout time (optional). The
commands are in [how to reconstruct DWI](../howto/dwi-reconstruction.md) and
the [step 0 reference](../reference/cli/nm_0_dwi.md).

## The distortion-correction route is chosen for you

Real FSL `topup` is strictly preferred when a reverse phase-encoded scan is supplied. It measures
the field rather than inferring it from anatomy.

SynB0-DISCO (Schilling et al., 2019, MRM) is the fallback for data without a reverse scan. It takes the
first b0 and the T1 and synthesizes what an undistorted b0 would look like. 
That synthetic image then plays the role the reverse scan plays on the `topup`
route. Both routes write the same `topup_fieldcoef` and `topup_movpar`
outputs, so every later stage is identical between them.

## Phase-encoding direction is mandatory

The direction must come from an explicit source, and is never inferred. A
wrong direction does not cancel out anywhere: on the SynB0 route the sign of the first `acqparams.txt` row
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
  table translates it, with no guess about orientation. nm_pipeline refuses a
  series whose sidecar lacks the field, or gives only a `PhaseEncodingAxis`
  without a sign (some Siemens exports do this). It also refuses two series
  that share a direction. An explicit `--pe-dir` overrides the sidecar.
- **Flag mode** reads only `--pe-dir` and `--pe-dir-rev`. A sidecar next to
  an arbitrary file gives no such guarantee: on the development data, the
  `BidsGuess` field from dcm2niix gave the forward and reverse series the
  same label. nm_pipeline reads a sidecar passed with `--json` only to warn you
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

## Readout time has a safe default

The readout time exists only to rescale `topup`'s displacement field into Hz,
and `topup`, `applytopup` and `eddy` all scale back and forth identically, so a
wrong value cancels and the correction stays correct. FSL's own
[topup FAQ](https://fsl.fmrib.ox.ac.uk/fsl/docs/diffusion/topup/FAQ/index.html)
recommends "some arbitrary but reasonable value" when the true one is
unavailable and the output only feeds `eddy`. MRtrix3's `dwifslpreproc` takes
the same position with a default of 0.1 s. nm_pipeline defaults to 0.06325 s, the
UK Biobank value.

What matters is the **ratio** between the two `acqparams.txt` rows. That is
why a separate reverse-series readout time exists: a reverse scan is the same
protocol at opposite polarity, so a ratio of 1 is expected and safe, and the
flag only earns an override on a genuinely asymmetric acquisition.

:::{note}
The one case where the true value matters is exporting
`topup_fieldcoef.nii.gz` to other software as an Hz fieldmap. nm_pipeline only
ever feeds it to `eddy`. If you care about the fieldmap, pass the real numbers. The
sidecar field is `TotalReadoutTime` in seconds. Where absent, it is
`EffectiveEchoSpacing × (ReconMatrixPE − 1)`.
:::

Other pipelines make the same fork differently:

| pipeline | readout time |
|---|---|
| PreQual | mandatory per-image input in a config file; no default |
| MRtrix3 `dwifslpreproc` | optional, defaults to 0.1 s |
| QSIPrep / fMRIPrep | metadata cascade, then an optional fallback, else a hard error |
| nm_pipeline | BIDS mode: `TotalReadoutTime`, else 0.06325 s with a warning. Flag mode: optional, defaults to 0.06325 s |
