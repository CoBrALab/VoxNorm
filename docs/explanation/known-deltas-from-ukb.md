# Known deltas from the UK Biobank diffusion pipeline

The point of step 0 is to reproduce the UK Biobank diffusion processing the
normative models were trained on. Four deliberate deltas remain. Each one is
inherited on purpose and stated plainly here; this page is their only home.

- **No gradient-nonlinearity correction.** UKB applies it; this does not,
  because it needs a scanner coefficient file that is not distributed.
- **`eddy_cpu`, not `eddy_cuda`.** Same model, no GPU required, slower.
- **No `--ref_scan_no`.** UKB picks a "best" b0; this uses the first b0 in the
  series.
- **`--niter=5` and `--data_is_shelled` added**, needed for schemes carrying a
  sparse extra shell that fails `eddy`'s built-in shelledness test.
