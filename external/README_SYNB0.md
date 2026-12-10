# SynB0-DISCO (not bundled)

`nm_0_dwi.sh` needs SynB0-DISCO **only** for subjects with no
reverse phase-encoded acquisition. When a reverse scan is available the script
routes to real FSL `topup` instead and none of this applies.

Two assets are required, neither of which can live in this repo:

| Asset | Config variable | Why not bundled |
|---|---|---|
| `synb0-disco_v3.1.sif` | `NM_SYNB0_SIF` | ~11 GB container image |
| FreeSurfer license | `NM_FS_LICENSE` | Per-user, not redistributable |

Both default to paths inside this directory. The pipeline checks for them
*before* doing any work and exits with these instructions if either is missing,
so a misconfigured SynB0 route fails in seconds rather than after eddy.

## Container image

```bash
apptainer pull nm_pipeline/external/synb0-disco_v3.1.sif \
    docker://leonyichencai/synb0-disco:v3.1
```

Pinned at v3.1. If disk is tight, point the config variable at an existing copy instead
of pulling a second one:

```bash
export NM_SYNB0_SIF=/path/to/synb0-disco_v3.1.sif
```

## FreeSurfer license

SynB0-DISCO uses FreeSurfer internally and expects a license mounted at
`/extra/freesurfer/license.txt`. Register (free) at
<https://surfer.nmr.mgh.harvard.edu/registration.html> and save the license text
to `nm_pipeline/external/freesurfer_license.txt`, or:

```bash
export NM_FS_LICENSE=/path/to/your/license.txt
```

## What it is used for

SynB0-DISCO takes the first b0 and a T1, and synthesizes what an undistorted b0
*would* look like. That synthetic image plays the role the reverse-encoded scan
plays on the topup route: the container runs `topup` internally on the real/
synthetic pair and writes the same `topup_fieldcoef.nii.gz` + `topup_movpar.txt`
that `topup` itself would, which is why every downstream stage is identical
between the two routes.

The corresponding `acqparams.txt` second row is the synthetic image: the same
phase-encoding direction as the real b0, with readout time `0` (infinite
bandwidth, and therefore no distortion).

Real topup is strictly preferred where the data allows it — it *measures* the
field rather than inferring it from anatomy — which is why the route is chosen
automatically rather than configured.

## Provenance

- Upstream: <https://github.com/MASILab/Synb0-DISCO> (MIT licensed)
- Schilling et al., *Magn Reson Imaging* 2019/2020 — synthesized b0 for
  susceptibility distortion correction without a reverse acquisition.
