"""n01_design.py -- the model design of --mode fit, with no priors.

--mode fit builds every voxel's model from scratch on the cohort's controls.
This module says what that model is. It is the SynthSeg design the UKB
priors were trained with (BLRConfig(warp_reparam=True, n_iter=1000, tol=1e-09, tissue_model="synthseg",
nonlinear_prob=True, clip_prob=True)), so a model fitted here on UK Biobank
is the same model as the priors:

  * covariates Age, log(probCSF + 1e-6) and log(probWM + 1e-6), each tissue
    probability only where tissue_covariates() keeps it;
  * the mean: a cubic B-spline per covariate (4 knots, uniform, the range
    expanded by 20% on each side), summed (CompositeBasis) when there is
    more than one covariate;
  * the variance: heteroskedastic, linear in Age;
  * a fixed effect per batch level (Sex, Scanner, Sequence), SinhArcsinh
    warp (reparametrised), standardized covariates and response;
  * L-BFGS-B, 1000 iterations, tol 1e-9.

The selftest checks that build_template() gives the stored priors'
templates, for every covariate combination.
"""

import numpy as np

# The BLR settings, as BLRConfig had them for the SynthSeg run.
BLR_SETTINGS = dict(
    fixed_effect=True,
    heteroskedastic=True,
    fixed_effect_var=False,
    warp_name="warpsinharcsinh",
    warp_reparam=True,
    n_iter=1000,
    tol=1e-09,
    ard=False,
    optimizer="l-bfgs-b",
    l_bfgs_b_l=0.1,
    l_bfgs_b_epsilon=0.1,
    l_bfgs_b_norm="l2",
)
BSPLINE = dict(degree=3, nknots=4, left_expand=0.2, right_expand=0.2)
INSCALER = "standardize"
OUTSCALER = "standardize"
Y_TRANSFORM = None

# A tissue probability enters a voxel's model only if, over the training
# subjects at that voxel, its mean and its SD are both above this ...
MIN_TISSUE_MEAN_SD = 0.01
# ... and its log, after the 4-MAD clip, is not constant (SD above this).
MIN_CLIPPED_SD = 1e-6


def tissue_covariates(raw, clipped):
    """Which tissue probabilities a voxel's model uses, in the design's order.

    raw: {"probCSF": p, "probWM": p}, the probabilities of every training
    subject at the voxel (NaN allowed, skipped). clipped: {"probCSF": x,
    "probWM": x}, log(p + 1e-6) after the MAD clip, over the rows the model
    is fitted on. The rule of the UKB training: mean and SD (ddof 0) of p above 0.01, and
    the clipped log not constant (SD, ddof 1, above 1e-6). Where p is near 0
    everywhere, or nearly the same in everyone, it carries no information and
    its basis cannot be fitted.
    """
    keep = []
    for c in ("probCSF", "probWM"):
        p = np.asarray(raw[c], dtype=np.float64)
        p = p[~np.isnan(p)]
        x = np.asarray(clipped[c], dtype=np.float64)
        if (len(p) and np.mean(p) > MIN_TISSUE_MEAN_SD and np.std(p) > MIN_TISSUE_MEAN_SD
                and len(x) > 1 and np.std(x, ddof=1) > MIN_CLIPPED_SD):
            keep.append(c)
    return keep


def build_template(cov_list):
    """The unfitted BLR for a voxel whose covariates are cov_list (Age first)."""
    from pcntoolkit import BLR, BsplineBasisFunction
    from pcntoolkit.math_functions.basis_function import CompositeBasisFunction

    parts = [BsplineBasisFunction(basis_column=j, **BSPLINE) for j in range(len(cov_list))]
    mean = CompositeBasisFunction(parts) if len(parts) > 1 else parts[0]
    return BLR(name="blr", basis_function_mean=mean, basis_function_var=None,
               hyp0=None, is_fitted=False, is_from_dict=False, **BLR_SETTINGS)
