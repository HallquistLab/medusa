# Estimate HRF shapes from other runs, with optional spatial regularization

Estimate HRF shapes from other runs, with optional spatial
regularization

## Usage

``` r
estimate_crossrun_hrf(
  bold,
  events = NULL,
  tr = NULL,
  kernel_grid = NULL,
  nuisance = NULL,
  valid_rows = NULL,
  time_offset = 0,
  spatial_groups = NULL,
  pooling = c("voxel", "parcel", "graph"),
  spatial_strength = 0,
  fallback_kernel = 1L,
  min_r2 = 0.01,
  min_training_runs = 1L,
  min_parcel_voxels = 5L,
  batch_size = 2048L,
  return_scores = FALSE,
  amplitude_model = c("condition", "trial", "trial_ridge", "auto"),
  noise_model = c("ar1", "ols"),
  noise_rho = NULL,
  noise_grid = seq(-0.8, 0.9, by = 0.1),
  evidence = c("calibrated", "legacy"),
  evidence_alpha = 0.05,
  canonical_strength = 0.01,
  spatial_coords = NULL,
  spatial_fwhm = NULL,
  selection_mode = c("hard", "soft_average"),
  noise_groups = NULL,
  run_col = "run",
  spatial_graph = NULL,
  parcel_boundary = c("soft", "hard", "ignore"),
  parcel_cross_weight = 0.35,
  max_neighbors = 32L,
  max_hrf_strata = 48L,
  max_noise_strata = 10L,
  highpass = NULL,
  hrf_modulators = NULL,
  fracridge = 0.25,
  noise_pcs = "auto",
  max_noise_pcs = 10L,
  noise_pool = NULL
)
```

## Arguments

- bold:

  Either a `"medusa_nifti_ts"` object from
  [`read_nifti_ts`](https://hallquistlab.github.io/medusa/reference/read_nifti_ts.md)
  or
  [`read_fmriprep_subject`](https://hallquistlab.github.io/medusa/reference/read_fmriprep_subject.md)
  (automatically supplying `$bold`, `$tr`, `$parcel_ids`, spatial
  `$geometry`/`$voxel_map`, and any attached `$events`, `$nuisance`, and
  `$valid_rows`) or a named list of time-by-voxel numeric matrices for
  one participant (with identical unique voxel column IDs across runs).

- events:

  Either a combined multi-run `data.frame` containing `onset`,
  `condition`, optional `duration`, and a run column (`run_col`, omitted
  only for single-run inputs), or a run-named list of per-run
  `data.frame`s in `bold` order (e.g., from
  [`read_bids_events`](https://hallquistlab.github.io/medusa/reference/read_bids_events.md)).
  Optional when `bold` is a `"medusa_nifti_ts"` object with `$events`
  populated by
  [`read_fmriprep_subject`](https://hallquistlab.github.io/medusa/reference/read_fmriprep_subject.md).

- tr:

  Common acquisition interval in seconds. Optional when `bold` is a
  `"medusa_nifti_ts"` object (or carries `tr` attributes) with a
  positive finite repetition time.

- kernel_grid:

  Matrix or list of equal-length candidate causal HRFs, sampled at `tr`
  starting at lag zero. Defaults to `hrf_library(tr, preset = "medusa")`
  when `NULL`. Honors `attr(kernel_grid, "normalize")` (`"signed_sum"`,
  `"positive_lobe"`, or `"peak"`), automatically switching to
  `"positive_lobe"` when unattributed candidates span heterogeneous
  undershoot ratios (and defaulting to `"signed_sum"` otherwise).

- nuisance:

  Optional matching list of time-by-regressor matrices (or numeric
  `data.frame`s; a single matrix/`data.frame` is also accepted for
  single-run inputs), or a `"medusa_confounds"` object from
  [`read_fmriprep_confounds`](https://hallquistlab.github.io/medusa/reference/read_fmriprep_confounds.md)
  (which also supplies `valid_rows` unless overridden). An intercept and
  linear trend are always included separately for each run.

- valid_rows:

  Optional matching list of logical observation masks (or a single
  logical vector for single-run inputs, or a `"medusa_confounds"`
  object); FALSE and NA omit rows from training fits without deleting
  their acquisition times.

- time_offset:

  First acquisition time, scalar or named numeric run vector.

- spatial_groups:

  Optional voxel parcel labels in voxel column order (named by voxel IDs
  or unnamed of length equal to voxel count). Defaults to
  `bold$parcel_ids` when `bold` is a `"medusa_nifti_ts"` object read
  with an `atlas`. Labels must be nonmissing and nonempty. Parcels must
  be defined independently of target-run responses; no implicit
  whole-brain parcel is constructed.

- pooling:

  HRF spatial pooling strategy: `"voxel"` (default, even for atlas-free
  NIfTI inputs; selects HRFs per voxel with optional parcel anchor
  regularization), `"parcel"` (shares one HRF per supplied parcel), or
  `"graph"` (sparse bilateral spatial-graph pooling across local in-mask
  geodesic or coordinate neighborhoods, respecting noise borders and
  optional soft/hard parcel priors without \\O(V^2)\\ dense matrices).

- spatial_strength:

  Nonnegative fixed penalty on voxel candidate distance from the
  training-derived parcel HRF; requires spatial_groups. Zero disables
  the soft penalty. Only used with voxel pooling; not automatically
  tuned.

- fallback_kernel:

  Index of the prespecified fallback candidate, default 1.

- min_r2:

  Minimum mean adjusted partial R-squared for a supported selection,
  default 0.01. This is a configurable heuristic, not a significance
  threshold.

- min_training_runs:

  Minimum usable other runs per voxel, default 1.

- min_parcel_voxels:

  Minimum eligible training voxels per parcel, default 5.

- batch_size:

  Maximum voxel columns per native scoring block.

- return_scores:

  Retain candidate-by-voxel training score matrices per fold.

- amplitude_model:

  Training amplitude parameterization: `"condition"` (fast default;
  shared amplitude per condition, plus any `hrf_modulators`), `"trial"`
  (unregularized free amplitude per event), `"trial_ridge"` (SVD
  fractional-ridge trial deviations with matched effective degrees of
  freedom `fracridge` across candidates, robust to rapid ITIs and
  zero-mean modulation), or `"auto"` (scores with `"condition"` first
  and automatically rescues both zero-mean and mixed mean-plus-modulated
  trial-varying parcels/voxels via `"trial_ridge"` when calibrated
  training-run task evidence supports it).

- noise_model:

  Default ar1 uses pooled, grid-REML covariance estimates; ols disables
  whitening. Pooling uses supplied spatial_groups or the run.

- noise_rho:

  Optional fixed AR(1) coefficient, scalar or named in run order.
  Bypasses noise estimation. Requires noise_model = "ar1".

- noise_grid:

  Ordered AR(1) grid within \[-0.95, 0.95\], default -0.8 to 0.9 in
  steps of 0.1. Boundary estimates are explicitly labeled.

- evidence:

  Default calibrated uses conditional GLS F tests with library
  corrections, prespecified-shape comparison, and training-run
  compatibility. Legacy retains the adjusted-R-squared heuristic.
  Conditional tests are exact for known Gaussian AR covariance and a
  correct mean model; estimated noise, non-Gaussian errors, and model
  misspecification require empirical validation.

- evidence_alpha:

  Per-voxel evidence threshold, default 0.05. Corrects the candidate
  search and compatibility comparisons across training runs, not
  multiple testing across the brain. Not a posterior probability.

- canonical_strength:

  Fixed shape-distance penalty toward fallback_kernel in calibrated
  mode, default 0.01. Zero removes this additional shrinkage.

- spatial_coords:

  Optional numeric matrix of 3D voxel coordinates (N x 3) used for local
  Gaussian-weighted anchor or graph pooling. Automatically populated
  from `bold$voxel_map[, c("x", "y", "z")]` when `bold` is a
  `"medusa_nifti_ts"` object and `spatial_fwhm` is specified or
  `pooling = "graph"`.

- spatial_fwhm:

  Optional numeric spatial Gaussian FWHM (in coordinate units) for local
  anchor or graph pooling. When `NULL` under `pooling = "graph"`,
  defaults to `2.5 * median(spacing)` on volumetric lattices or `2.5`
  times the median nearest-neighbor distance.

- selection_mode:

  Candidate selection rule: \`"hard"\` (default) selects a single
  discrete winning HRF column index per voxel/parcel; \`"soft_average"\`
  constructs a continuous Empirical-Bayes / Boltzmann evidence-weighted
  composite HRF kernel across compatible neighborhood candidates blended
  with the prespecified fallback kernel.

- noise_groups:

  Optional voxel labels defining noise covariance pooling neighborhoods,
  in voxel column order. Defaults to `spatial_groups` when omitted
  (except under `pooling = "graph"` with `parcel_boundary` set to
  `"soft"` or `"ignore"`, where noise covariance is pooled bilaterally
  over the sparse graph).

- run_col:

  Column name in `events` identifying runs when `events` is supplied as
  a combined multi-run `data.frame`. Default `"run"`.

- spatial_graph:

  Optional prebuilt `"medusa_spatial_graph"` (from
  [`build_spatial_graph`](https://hallquistlab.github.io/medusa/reference/build_spatial_graph.md)),
  sparse adjacency matrix, or edge `data.frame` (e.g., cortical surface
  mesh) used when `pooling = "graph"`.

- parcel_boundary:

  Boundary handling when `spatial_groups` is present with
  `pooling = "graph"`: `"soft"` (default; applies prior factor
  `parcel_cross_weight` across borders, modulated upward when cross-run
  HRF concordance agrees and suppressed to zero when active profiles
  disagree), `"hard"` (strictly blocks cross-parcel edges), or
  `"ignore"`.

- parcel_cross_weight:

  Baseline cross-parcel prior factor in `[0, 1]` when
  `pooling = "graph"` and `parcel_boundary = "soft"` (default `0.35`).

- max_neighbors:

  Maximum non-self spatial neighbors per voxel in `pooling = "graph"`
  (default `32L`).

- max_hrf_strata:

  Maximum quantized composite HRF waveform prototypes per run in
  `pooling = "graph"` with `selection_mode = "soft_average"` so Step-2
  inverse operator caching remains compact at whole-brain scale (default
  `48L`). Continuous weights are preserved in `kernel_weights`.

- max_noise_strata:

  Maximum bilateral REML noise strata per run when `pooling = "graph"`
  (default `10L`).

- highpass:

  Optional discrete cosine transform (DCT) highpass cutoff period in
  seconds for run-level scanner drift removal. Defaults to `128` in
  modern AR/calibrated mode (`Inf` / disabled in legacy OLS/legacy
  mode).

- hrf_modulators:

  Optional trial-level parametric modulator(s) included in Step-1 HRF
  scoring: `"auto"` to automatically include numeric within-condition
  modulator columns present in `events`, a one-sided formula (e.g.,
  `~ load_c + rpe`), a character vector of column names in `events`, or
  a per-run list of numeric vectors/matrices/data.frames aligned with
  `events`. Default `NULL`.

- fracridge:

  Target fractional effective degrees of freedom (in `[0.05, 0.85]`) for
  within-condition trial deviations when `amplitude_model` is
  `"trial_ridge"` or `"auto"` (default `0.25`).

- noise_pcs:

  Cross-validated GLMdenoise-style background noise-pool temporal PCs:
  `"auto"` (default; selects \\0 \dots \code{max_noise_pcs}\\ PCs on
  modern AR/calibrated fits via AR-prewhitened Gavish-Donoho gating and
  disjoint spatial bi-cross-validation), `0L`/`FALSE`/`"none"`
  (disabled), or a fixed positive integer count.

- max_noise_pcs:

  Maximum candidate noise-pool PCs evaluated when `noise_pcs = "auto"`
  (default `10L`).

- noise_pool:

  Optional explicit background noise-pool specification (logical mask of
  length `ncol(bold[[1]])`, integer column indices, or character voxel
  IDs, e.g., WM/CSF/background sensors). When `NULL`, identified
  automatically from task-unrelated background cortex.

## Value

An object of class crossrun_hrf with normalized kernels, per-target-run
selections and training manifests, parcel anchors, run status/design
summaries, optional candidate scores, voxel/run IDs, and frozen settings
(including `settings$kernel_normalize`). When
`selection_mode = "soft_average"`, also includes per-target-run
candidate weight matrices (`kernel_weights`) and normalized composite
HRF kernel matrices (`selected_kernels`).

## Details

When multiple runs are supplied, each target run is excluded from its
own HRF selection, including parcel anchors and fallback decisions. When
only a single run is supplied (\`length(bold) == 1L\`), usable
observations are partitioned into contiguous temporal sub-blocks (3
blocks for longer runs, 2 halves for shorter runs) that are scored
against the full causal event design using full-run AR(1) covariance
estimates and pooled across sub-blocks with cross-block compatibility
testing, while returning a single-run \`crossrun_hrf\` object for
full-run deconvolution. Training fits have run-specific condition or
event amplitudes and nuisance coefficients, with one shared candidate
HRF across conditions. They do not fit unrestricted trial timecourses or
use RPE. Native SVD projections are shared across voxel blocks. Scores
are adjusted partial R-squared after removing nuisance, averaged equally
across usable training runs. Parcel scores average these voxel scores
equally, retaining voxel-specific amplitudes rather than averaging BOLD
first. In voxel mode, selection maximizes score minus spatial_strength
times normalized squared distance to the reliable parcel anchor.
Weak/insufficient voxel fits fall back to a reliable parcel anchor, then
the prespecified fallback kernel. This is a discrete shape penalty, not
Bayesian posterior inference, a local adjacency prior, or spatial
smoothing of neural activity. Library, thresholds, parcels, and penalty
must be fixed externally or tuned within training data. Calibrated mode
additionally penalizes distance from the prespecified shape. The legacy
gate accepted null free-event fits in colored-noise simulations.
Calibrated mode tests task support, departures from the prespecified
shape using pairwise encompassing models, and compatibility with every
usable training run. Fisher combination uses independent runs;
Bonferroni corrections account for candidate comparisons. Unsupported or
inconsistent shapes fall back. Parcel anchors are admitted either when
at least min_parcel_voxels voxels are individually supported or when the
parcel-level Cauchy-combined p-value (hrf_cauchy_p(), valid under
arbitrary spatial correlation within a parcel) passes the
candidate-corrected evidence threshold. Run compatibility cannot be
assessed with a single training run. There is no access to target-run
vascular shape or guarantee of transfer to that run. AR covariance is
estimated per run using a fixed event-amplitude mean model and, when
residual degrees of freedom allow, its first two temporal derivatives.
Noise likelihood profiles are pooled, not the BOLD signals. All
whitening uses the original acquisition clock, including gaps. No
automatic nested tuning or physiological amplitude calibration is
included. Nonfinite/constant/nuisance-only voxel runs are omitted;
observation masks are common across voxels. Candidate task ranks must
match within a run and leave residual degrees of freedom, otherwise that
run cannot inform HRF selection.
