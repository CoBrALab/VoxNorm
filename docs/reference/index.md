# Reference

VoxNorm's interface is a set of command-line scripts and environment
variables. This reference describes every one of them: neutral facts, with
the task-oriented guidance in the how-to guides.

Each entry point is a subcommand of the container image, `VoxNorm.sif`.
Commands are written as `voxnorm <subcommand>`, the shell function from
[Installation](../installation.md#define-the-voxnorm-command). Each
subcommand runs one script in `bin/`, the command on a native install.

- **Entry points** are the commands you run. Each processes one subject
  (steps 0 and 1) or the whole cohort (steps 2 to 4), or is a helper.
- **Stage scripts** are what the entry points call, in order. Each is
  runnable on its own with positional arguments, which is how you parallelise
  or re-run one piece. In the container they are under `/opt/VoxNorm/src/`;
  run one with `apptainer exec` (see
  [Run a stage script](../installation.md#run-a-stage-script-or-selftest)).
- **Naming** gives the rule behind every script, stage, folder and log
  name.
- **BIDS input rules** describe how `--bids` finds each input in a dataset.
- **Configuration** lists every `NM_*` variable, its default and what
  it controls.
- **File formats** specifies every table and matrix the pipeline reads or
  writes.
- **Quality checks** lists every automatic check, its status vocabulary and
  the `checks.tsv` layout.
- **Dependencies** lists every external tool and package, by stage.
- **Resources** gives the wall time, peak memory and cores each step uses
  at 8 threads.

```{toctree}
:maxdepth: 1
:caption: Entry points

cli/nm_0_dwi
cli/nm_1_anat
cli/nm_2_matrices
cli/nm_3_combat
cli/nm_4_normative
cli/nm_preflight
cli/nm_list_inputs
cli/nm_prep_intermediate_template
```

```{toctree}
:maxdepth: 1
:caption: Stage scripts

stages/dwi
stages/anat
stages/matrices
stages/combat
stages/normative
```

```{toctree}
:maxdepth: 1
:caption: Contracts

naming
bids
configuration
file_formats
quality-checks
dependencies
resources
```

## Conventions shared by every entry point

- `-h` / `--help` prints a short usage text (inputs, outputs, options) and
  exits 0. It needs no environment and returns at once. An unrecognized flag
  prints the usage text and exits 1. A missing mandatory flag is reported by
  name.
- Every entry point sets up its environment and runs a stage-scoped
  preflight check before doing any work; a missing tool fails within a
  second.
- Steps 0 and 1 take their inputs from a BIDS dataset (`--bids`) or from
  explicit flags. An explicit flag overrides the dataset.
- Inputs are read where they are. No entry point copies them into its
  output folder.
- Nothing submits jobs to a scheduler.
- Exit status is 0 on success and non-zero on any failure, with the failing
  command and line reported on stderr. Each entry point's page carries the
  exact codes under *Exit status* and its marker scheme under *Resumability*.
