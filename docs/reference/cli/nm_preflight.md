# voxnorm preflight

The `preflight` subcommand of `VoxNorm.sif`. It runs `bin/nm_preflight.sh`.

Check that every tool and data file the requested stages need is present,
and report every problem at once with a next step keyed to the detected
environment.

```text
voxnorm preflight [--stages a01,a02,d03 | --all] [--versions] [--tsv] [--quiet]
```

```{program} nm_preflight.sh
```

```{option} --stages LIST
Comma-separated stage tokens to check. Tokens: `a01`–`a06` (step 1), `d01`–`d05`
(step 0), `m01`–`m03` (step 2), `list_inputs`, `c01` (step 3), `n01`, `n02` (step 4), `prep_it`
(the intermediate-template prep). Default: `--all`.
```

```{option} --all
Check everything in the dependency manifest.
```

```{option} --versions
Also print the resolved version of each tool, marking each as `probed` (the
tool reported it) or `declared` (the manifest's pinned value, for tools that
cannot report one).
```

```{option} --tsv
Machine-readable output; implies `--versions`.
```

```{option} --quiet
Print nothing on success.
```

## Worker flags

This script has no worker scripts; it is the implementation the entry points
call internally.

## Exit status

`0` when everything required is present, `1` when something required is
missing. Optional entries (for example `eddy_quad`, or the external assets
that are bind-mounted rather than bundled) never cause a non-zero exit;
the entry points that need those check for them explicitly at run time.
`-h`/`--help` exits 0.

## Resumability

Not applicable: a stateless check.

## Behaviour

Reads `bin/nm_dependencies.sh` (in the container,
`/opt/VoxNorm/bin/nm_dependencies.sh`), the single manifest that also
generates the dependency table, is asserted when the container is built, and
feeds each subject's provenance record. Takes about 100 ms. Every entry point
runs the same check internally, scoped to its own stages, so this command is
for checking a broader set up front.

## Examples

```bash
voxnorm preflight --all --versions
voxnorm preflight --stages a01,a02,a03,a04,a05,a06 --quiet && echo ready
voxnorm preflight --tsv > tools.tsv
```
