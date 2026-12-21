# Resources per step

Wall time, peak memory and mean cores used by each step and stage, measured
with 8 threads.

## Conditions

| | |
|---|---|
| CPU | 2 × AMD EPYC 9655 (Zen 5, 96 cores each); SMT off |
| memory | 755 GiB |
| GPU | none (eddy and SynthSeg run on the CPU) |
| runtime | the VoxNorm container |
| storage | shared network filesystem for inputs, outputs and temporary files |
| cores | each step pinned to 8 cores of one socket, alone on the node |
| threads | `NM_NTHREADS=8`; `--nthreads 8` (step 0), `--cores 8` (step 2), `--n-jobs 8` (step 4); ComBat at its default `--jobs 1` |
| subjects | steps 0 and 1: one session; steps 2 to 4: 200 scans, all controls, from 4 batches; step 4 `--mode apply` also on one scan |

**Peak memory** is the most process memory the step held at one time (page
cache not counted). **Mean cores** is CPU time divided by wall time; 8 is
the most possible.

## Step 0: DWI

One session, 121 volumes, two shells.

| stage | `topup` route | | | `synb0` route | | |
|---|---|---|---|---|---|---|
| | wall | peak memory | mean cores | wall | peak memory | mean cores |
| d01 prepare | 21 s | 0.6 GB | 1.2 | 18 s | 0.6 GB | 1.0 |
| d02 fieldmap | 41 s | 0.3 GB | 3.3 | 4.0 min | 7.6 GB | 2.1 |
| d03 eddy | 34.5 min | 3.9 GB | 5.8 | 34.8 min | 3.9 GB | 5.8 |
| d04 DTI | 13 s | 0.9 GB | 1.1 | 13 s | 0.9 GB | 1.1 |
| d05 NODDI | 39 s | 2.7 GB | 2.4 | 37 s | 2.7 GB | 2.3 |
| **total** | **36 min** | **3.9 GB** | | **40 min** | **7.6 GB** | |

In d05, only AMICO's voxel fit uses the threads: it takes 9 s of the 39 s
(62 s at one thread). The rest of the stage runs on one core. On the `synb0`
route, d02 also prepares the T1 (SynthStrip, N4, denoising) that step 1
reuses, so step 1's a01 is shorter after it.

## Step 1: anatomy

One session, T1 and DWI maps.

| stage | wall | peak memory | mean cores |
|---|---|---|---|
| a01 T1: SynthStrip, N4, denoise, SynthSeg | 88 s | 22.6–28.5 GB | 4.6 |
| a02 FA | 4 s | 0.7 GB | 2.9 |
| a03 registration to the UKB template | 50 s | 2.7 GB | 5.3 |
| a04 DBM | 13 s | 0.6 GB | 3.3 |
| a05 resample maps to UKB space | 27 s | 0.7 GB | 2.8 |
| a06 QC images | 9 s | 0.4 GB | 1.8 |
| **total** | **3.3 min** | **22.6–28.5 GB** | 4.2 |

SynthSeg sets the a01 peak. It differed between two runs of the same
session with the same settings; the range gives both runs.

## Steps 2 and 3: matrices and ComBat

200 scans, all seven markers.

| step | wall | peak memory | mean cores |
|---|---|---|---|
| 2 build matrices | 23 s | 10.6 GB | 3.3 |
| 3 ComBat `--mode fit` | 91 s | 1.8 GB | 1.9 |
| 3 ComBat `--mode apply` | 77 s | 1.8 GB | 1.8 |

ComBat runs one marker at a time (`--jobs 1`): about 12 s per marker.

## Step 4: normative models

200 scans, **one marker (FA)**. Each marker is a separate run of n01 over
304,327 voxels, so the time for all seven markers is about seven times
these values. FA had 243,075 voxels modelled; the Jacobian markers model
every voxel and take longer.

| mode | wall | peak memory | mean cores |
|---|---|---|---|
| `--mode extend` | 34 min | 10.4 GB | 7.6 |
| `--mode fit` | 29 min | 10.1 GB | 7.6 |
| `--mode apply` | 31 s | 4.4 GB | 3.9 |
| `--mode apply`, one scan | 21 s | 4.5 GB | 2.7 |

Under extend and fit, stage n01 (model fitting and scoring) takes 95% of
the time and uses 6.1–6.9 GB, and the QC figures (n03) set the peak.
`--mode apply` fits nothing: n01 scores every voxel in about 2 s for one
scan and 8 s for 200. Reading and writing the matrices takes most of the
rest, and does not depend on the number of scans. The z-score volumes
(n02) for 200 scans take 10 s.

### One scan, five markers

`--mode apply` on one scan with FA, MD, ICVF, ISOVF and OD, against the UK
Biobank priors: 98 s in all, 3.8 GB peak memory, 2.8 mean cores. Each
marker takes about 12 s in n01 and 7 s in n02. Each marker is a separate
n01 run, and each run reads its own matrix and the two tissue matrices.

| marker | n01 | n02 |
|---|---|---|
| FA | 14 s | 6 s |
| MD | 12 s | 8 s |
| ICVF | 12 s | 7 s |
| ISOVF | 12 s | 7 s |
| OD | 12 s | 7 s |

## Scaling

- Wall times are for one step alone on a node. When several steps share a
  node, each slows down, because they share memory bandwidth and cache.
- On slower CPUs, wall time grows roughly in proportion to per-core speed.
  Peak memory does not depend on the CPU.
- Only step 4 `--mode extend` and `--mode fit` keep all 8 cores busy. Most other stages use 1 to 6 cores
  on average, so more threads shorten them little.
