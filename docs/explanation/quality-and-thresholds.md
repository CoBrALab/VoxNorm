# Quality checks and thresholds

How nm_pipeline's QC system is split, what its thresholds mean, and what the
provenance record holds. The check inventory is in
[Quality checks](../reference/quality-checks.md); reviewing a specific run is
in [How to review a run's QC](../howto/qc-review.md).

## Two mechanisms, deliberately separate

|  | output gate | quality check |
|---|---|---|
| asks | did the stage produce its files? | do the values look sane? |
| blocks the run? | **yes** | **never** |
| lives in | `nm_require_outputs` | `src/lib/lib_qc.sh` |

A stage that silently produced nothing is a bug. Marking it done would poison
every later resume, so that is fatal. A brain volume of 900 cc is a quality
concern; maybe the subject really is atrophic, and a pipeline that does not
know the cohort has no business deciding. The second mechanism therefore must
never do more than write a line in the report. The two are implemented
separately and tested separately so a change to one cannot silently acquire
the other's power.

The report is written **on failure as well as success**, via an exit trap, and
names the stage that was running when things went wrong — the record you most
need is the one a crash leaves behind.

## Thresholds are calibrated on a small sample

:::{warning}
Every threshold in `bin/nm_config.sh` was calibrated on a small
sample: the anatomical checks on 187 step-1 sessions, the DWI marker means
on the 11 of them with DWI, and step 0's eddy checks on two subjects. They
are **catastrophe detectors, not normative ranges**.

`PASS` means "this does not look like a failed registration". `PASS` does
**not** mean "this brain is normal". Interpreting these numbers as clinical
or statistical normality is a misuse of them.
:::

The registration check's 0.90 Dice threshold trips at roughly 8 mm of gross
misregistration.

The DWI markers are checked by their mean inside the brain mask, never by
their extremes. Stage a05 resamples with a fourth-order B-spline, which
overshoots at tissue edges, so even a validated subject's FA falls outside
[0, 1]. A wrong unit, a failed fit or a misregistered map moves the mean;
an edge artefact does not.

Because `checks.tsv` is one row per metric per subject, pooling it across a
cohort is the natural way to calibrate the thresholds for your data. Treat
each threshold as a starting point from a small sample. The knobs are the `NM_QC_*`
variables in
[Configuration](../reference/configuration.md#quality-check-thresholds);
`NM_QC=off` disables quality checks entirely while the blocking gates
keep running.

## Provenance

`provenance.txt` records the nm_pipeline version (from `git describe`), commit,
whether the working tree was dirty, host, thread count, environment mode, the
full invocation, every `NM_*` variable that differs from its default,
and one line per tool with its version. The point is that any result can be
tied back to the exact software that produced it, years later.

{envvar}`NM_PROVENANCE` controls the depth: `off` writes nothing,
`light` (default, about a second) probes the tools that can report a
version, and `full` additionally lists every installed package in the Python
environments, taking several seconds more.

A version the tool cannot report itself is recorded as `declared` rather than
`probed`, so the record always distinguishes what was verified from what was
assumed. SynthStrip and SynthSeg cannot report their versions, so their rows
are necessarily `declared`.
