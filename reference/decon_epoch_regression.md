# Operator-based epoch de-mixing and gain-corrected trial regression across lags

Estimate trial-by-trial correlations and regression slopes across epoch
lags relative to a target event while removing preceding/neighboring
event leakage, correcting regularization-induced amplitude attenuation,
and propagating per-trial operator precision weights and within-run
error covariance.

## Usage

``` r
decon_epoch_regression(
  deconvolution,
  covariates = NULL,
  events = NULL,
  target_condition = NULL,
  lags = seq(-2, 4, by = 1),
  readout_kernel = c("triangle", "linear", "boxcar", "gaussian"),
  readout_width = NULL,
  demix_other_events = TRUE,
  demix_target_trials = TRUE,
  demix_within_trial = FALSE,
  demix_ridge = 0.05,
  within_trial_ridge = 0.06,
  gain_floor = 0.05,
  restore_scale = FALSE,
  source_model = c("impulse", "window", "duration"),
  trial_durations = NULL,
  duration_scale = c("rate", "integral"),
  weighting = c("precision", "gls", "none"),
  tau2_mode = c("auto", "residual", "marginal"),
  tau2_shrinkage = c("auto", "graph_eb", "eb", "none"),
  spatial_graph = NULL,
  aggregate_by_parcel = FALSE,
  parcel_groups = NULL,
  whiten_panel = FALSE,
  return_epochs = FALSE,
  return_panel = FALSE,
  run_col = "run",
  variance_confounds = NULL,
  shared_error_method = c("poet_covreg", "legacy", "none"),
  bold = NULL,
  other_event_model = c("auto", "trial", "condition"),
  estimation = c("auto", "deconvolved", "forward"),
  keep_sem_operators = TRUE,
  map_dir = NULL,
  block_size = 1024L,
  keep_trial_operators = TRUE
)
```

## Arguments

- deconvolution:

  Result of
  [`deconvolve_crossrun_hrf()`](https://hallquistlab.github.io/medusa/reference/deconvolve_crossrun_hrf.md),
  or (for single-epoch forward BOLD-space modeling at `lags = 0` with
  `bold` supplied) a `"crossrun_hrf"` result from
  [`estimate_crossrun_hrf`](https://hallquistlab.github.io/medusa/reference/estimate_crossrun_hrf.md).

- covariates:

  Optional trial-level predictors for target trials, supplied as: (a) a
  character vector of numeric/logical column names present in `events`
  (e.g., `c("rpe", "abs_rpe")`), extracted automatically at the target
  event rows in guaranteed lockstep with `event_index`; (b) a one-sided
  formula evaluated on target event rows (e.g., `~ rpe + abs_rpe`); (c)
  a numeric vector, matrix, or `data.frame` concatenated across target
  trials in fitted run order; or (d) a run-named list matching
  `deconvolution$hrf_fit$run_ids`. When `NULL` (default), performs
  covariate-agnostic epoch readout, de-mixing, biological variance
  estimation (`tau2_mode = "marginal"`), Empirical-Bayes precision
  weighting, and optional within-run ZCA whitening
  (`whiten_panel = TRUE`), returning the trial panel (`return_panel`
  defaults to `TRUE` when `covariates = NULL`) for downstream two-stage
  [`mixed_by`](https://hallquistlab.github.io/medusa/reference/mixed_by.md)
  behavioral modeling or inter-region connectivity (`R2 ~ R1_seed * x`).

- events:

  Optional combined multi-run `data.frame` (split by `run_col`) or
  run-named list of event `data.frame`s with `onset` and optional
  `condition`, `duration`, and behavioral covariate columns. Defaults to
  the HRF fit's event tables.

- target_condition:

  Optional character scalar naming the target event condition in
  `events[[r]]$condition` (e.g., `"feedback"`). When supplied,
  non-target events in `events[[r]]` are treated as interfering events
  whose leakage into the target epoch is removed when
  `demix_other_events = TRUE`.

- lags:

  Numeric vector of epoch readout lags (in seconds) relative to each
  target event onset.

- readout_kernel:

  Epoch readout kernel: `"linear"`, `"boxcar"`, `"triangle"`, or
  `"gaussian"`. Default: `"triangle"`.

- readout_width:

  Optional kernel full width in seconds for non-linear readouts
  (defaults to `1.5 * tr`).

- demix_other_events:

  Logical; whether to estimate non-target event contributions at their
  own onsets and subtract their operator-predicted leakage into each
  target epoch lag. When `demix_ridge >= 0.03` (default `0.05`), uses a
  condition-mean non-target de-mixing operator that removes preceding
  cue/event bleed without inflating target-trial variance; when
  `demix_ridge < 0.03` (e.g. `0.02`), activates a 2nd-order iterated
  Tikhonov joint \\(T, O)\\ operator to de-mix strongly trial-varying
  non-target confounds. Default: `TRUE`.

- demix_target_trials:

  Logical; whether to use the stratum resolution matrix at each lag to
  de-mix adjacent target-trial overlap and restore
  regularization-attenuated amplitude gain via 2nd-order iterated
  Tikhonov inversion (`solve_duration_demix_operator()`). Default:
  `TRUE`.

- demix_within_trial:

  Logical; whether to apply an additional multi-lag point-spread
  de-mixing step across the requested `lags` (when at least 3 lags are
  evaluated) to sharpen temporal localization across lags within each
  target trial. Recommended (`TRUE`) when estimating within-trial
  temporal waveforms \\\beta(\tau)\\ across a multi-lag grid. Default:
  `FALSE`.

- demix_ridge:

  Ridge stabilization parameter for target and non-target cross-talk
  inversion: `0.05` (default) or `"auto"` (selects per-stratum/run
  target-trial ridge in \\\[0.006, 0.10\]\\ via Empirical-Bayes / SURE
  MSE minimization using propagated Stage-2 readout error covariance
  without peeking at covariates; numeric values `< 0.03` also activate
  joint trial-varying non-target de-mixing when `other_event_model` is
  omitted). Default: `0.05`.

- within_trial_ridge:

  Positive ridge stabilization parameter for multi-lag within-trial
  point-spread inversion when `demix_within_trial = TRUE`. Default:
  `0.06`.

- gain_floor:

  Minimum absolute operator gain used when correcting amplitude slopes.
  Default: `0.05`.

- restore_scale:

  Logical; if `TRUE`, multiplies each run and voxel by its recorded
  `deconvolution$scaling[[r]]$scale` divisor so that `beta_raw` and
  `beta_corrected` (and panel readouts) are reported in unscaled
  physical input units rather than standardized (`zscore`/`noise_sd`)
  units. Strongly recommended (`TRUE`) when pooling across multiple runs
  in
  [`mixed_by`](https://hallquistlab.github.io/medusa/reference/mixed_by.md).
  Default: `FALSE`.

- source_model:

  Forward neural source model at each target lag: `"impulse"` (default
  unit impulse at `onset + lag`), `"window"` (local sustained boxcar of
  width `readout_width` centered at `onset + lag`), or `"duration"`
  (trial-varying sustained boxcar over
  `[onset + lag, onset + lag + d_i]` using each target trial's duration
  `d_i` from `trial_durations` or `events[[r]]$duration`, with
  duration-matched readout and unpenalized baseline-rate
  de-confounding).

- trial_durations:

  Optional single column name in `events` (e.g., `"rt"`), numeric vector
  (concatenated across runs), or run-named list of non-negative target
  trial durations (in seconds), such as per-trial reaction times.
  Overrides `events[[r]]$duration` for target trials and defaults
  `source_model` to `"duration"` when `source_model` is not explicitly
  specified.

- duration_scale:

  Scaling convention for positive-duration target trials when
  `source_model = "duration"`: `"rate"` (default; trial amplitude
  represents neural firing rate / boxcar height per TR bin, so
  integrated neural activity scales with duration and constant baseline
  firing rates are de-confounded from duration variability) or
  `"integral"` (each trial boxcar is normalized to unit time-integrated
  neural mass across its duration).

- weighting:

  Trial regression weighting scheme across target trials and runs:
  `"precision"` (default; Empirical-Bayes / floor-stabilized inverse
  error-variance weights propagating per-trial operator standard errors
  and run noise scale), `"gls"` (null-mode-damped, Bartlett-adaptive
  within-run ZCA correlation whitening plus precision weighting
  accounting for off-diagonal trial-to-trial error correlations), or
  `"none"` (unweighted OLS). All three slope estimates
  (`beta_unweighted`, `beta_weighted`, `beta_gls`) and their standard
  errors are always included in `coefficients`.

- tau2_mode:

  Estimator for biological trial-to-trial variance
  \\\hat{\tau}^2\_{\mathrm{bio}}\\ used in Empirical-Bayes trial
  precision weights and within-run ZCA whitening: `"auto"` (default;
  uses `"marginal"` when `covariates = NULL` and an Empirical-Bayes
  blend of residual and marginal estimators when covariates are
  supplied), `"residual"` (method-of-moments estimator from OLS
  covariate regression residuals minus projected operator variance
  \\\mathrm{tr}((\mathbf{I}-\mathbf{P}\_X)\boldsymbol{\Omega})\\), or
  `"marginal"` (covariate-agnostic estimator combining run-centered
  marginal variance, lag-1 trial difference variance, and robust MAD
  scale minus analytical operator variance expectations).

- tau2_shrinkage:

  Empirical-Bayes shrinkage across analysis units for biological trial
  variance \\\hat{\tau}^2\_{\mathrm{bio},v}\\ and sandwich residual
  scale factors: `"auto"` (default; enables bilateral `"graph_eb"`
  automatically for voxelwise/vertexwise map workflows with \\\ge 6\\
  units whenever spatial coordinates, `voxel_map`, or `spatial_graph`
  are available, and uses `"none"` for parcel-level runs unless
  `spatial_graph` is supplied explicitly), `"graph_eb"` (2-pass
  bilateral Empirical Bayes over a sparse spatial neighborhood graph
  with Isserlis spatial-correlation accounting and Efron-Morris limited
  translation; for `aggregate_by_parcel = TRUE`, automatically
  constructs a precision-weighted 3D parcel-centroid Euclidean graph
  when `spatial_graph` is `NULL`), `"eb"` (non-spatial global Empirical
  Bayes across units with residual-correlation accounting), or `"none"`
  (independent single-unit method-of-moments estimates).

- spatial_graph:

  Optional `"medusa_spatial_graph"` object (from
  [`build_spatial_graph`](https://hallquistlab.github.io/medusa/reference/build_spatial_graph.md))
  or spatial input accepted by
  [`build_spatial_graph`](https://hallquistlab.github.io/medusa/reference/build_spatial_graph.md)
  used when `tau2_shrinkage` resolves to `"graph_eb"`. When `NULL`,
  inferred automatically from
  `deconvolution$hrf_fit$specification$spatial_graph`,
  `deconvolution$voxel_map`, or `spatial_coords` when present (using
  precision-weighted 3D parcel centroids when
  `aggregate_by_parcel = TRUE`).

- aggregate_by_parcel:

  Logical; if `TRUE`, aggregates deconvolved signals across voxels
  within each spatial parcel (using inverse-variance voxel precision
  weights and empirical spatial noise correlation propagation) prior to
  Stage-2 epoch de-mixing and Stage-3 regression/ZCA whitening. Replaces
  voxel-by-voxel Stage-3/4 fitting with parcel-level inference while
  calibrating `se_demixed`, `tau2_bio`, `precision_weight`, and ZCA
  whitening directly on the high-SNR parcel series. Default: `FALSE`.

- parcel_groups:

  Optional character or factor vector of parcel/region labels for each
  voxel (either unnamed of length `n_voxels` or named by `voxel_ids`).
  Defaults to `deconvolution$hrf_fit$specification$spatial_groups` when
  `aggregate_by_parcel = TRUE`. Supplying a non-`NULL` `parcel_groups`
  automatically enables `aggregate_by_parcel = TRUE`.

- whiten_panel:

  Logical; if `TRUE` and `return_panel = TRUE`, adds within-run
  null-mode-damped, Bartlett-adaptive ZCA-whitened outcome
  (`decon_demixed_whitened`) and covariate (`<var>_whitened`) columns to
  `panel` so downstream `mixed_by(..., weights = "precision_weight")`
  models account for both heteroscedastic trial precision and
  off-diagonal within-run trial error correlations. Recommended (`TRUE`)
  for group mixed-effects inference. Default: `FALSE`.

- return_epochs:

  Logical; whether to include raw and de-mixed trial-by-voxel (or
  trial-by-parcel) epoch matrices per lag. Default: `FALSE`.

- return_panel:

  Logical; whether to return a tidy MEDUSA-compatible `data.table`
  (`panel`) with columns `run`, `trial`, `event_index`, `onset`,
  `evt_time`, `voxel` (plus `id`/`session` when present on `events`, and
  `parcel` when `aggregate_by_parcel = TRUE`), `decon_raw`,
  `decon_demixed`, `decon_eb`, `se_raw`, `se_demixed`,
  `precision_weight`, `precision_weight_cohort`, `precision_weight_op`,
  `precision_weight_raw`, `error_ac1`, `tau2_bio`, the covariate
  columns, and (under `shared_error_method = "poet_covreg"`) Block-PAF
  list-columns `shared_noise_vec`, `lag_noise_vec` (multi-lag fits), and
  `trial_cor_vec` (plus legacy `shared_noise_loading`) for downstream
  [`mixed_by`](https://hallquistlab.github.io/medusa/reference/mixed_by.md),
  [`medusa_multilag_infer`](https://hallquistlab.github.io/medusa/reference/medusa_multilag_infer.md),
  [`aggregate_decon_panel`](https://hallquistlab.github.io/medusa/reference/aggregate_decon_panel.md),
  or
  [`decon_connectivity_repair`](https://hallquistlab.github.io/medusa/reference/decon_connectivity_repair.md)
  modeling. Defaults to `TRUE` when `covariates = NULL` and
  `return_epochs = FALSE`.

- run_col:

  Column name in `events` identifying runs when `events` is supplied as
  a combined multi-run `data.frame`. Default `"run"`.

- variance_confounds:

  Optional frame-level variance confound envelopes (e.g., framewise
  displacement, `std_dvars`/`dvars`, RVT) for LTZ-gated heteroskedastic
  covariance regression with exact Schur-complement restoration when
  confound columns are gated out. Accepts a `"medusa_confounds"` object
  from
  [`read_fmriprep_confounds`](https://hallquistlab.github.io/medusa/reference/read_fmriprep_confounds.md),
  a `"medusa_nifti_ts"` object with `$confounds` from
  [`read_fmriprep_subject`](https://hallquistlab.github.io/medusa/reference/read_fmriprep_subject.md),
  a per-run list of numeric matrices/`data.frame`s/vectors, a multi-run
  `data.frame` containing `run_col`, or (for single-run fits) a numeric
  matrix/`data.frame`/vector.

- shared_error_method:

  Shared cross-unit and dynamic error covariance estimator:
  `"poet_covreg"` (default; v3 Subspace-Debiased Adaptive-POET +
  Multi-Lag Toeplitz & General-\\W_s\\ Covariance Regression),
  `"legacy"` (stationary innovation shrinkage), or `"none"`.

- bold:

  Optional list of per-run BOLD matrices (not required when
  `deconvolution` comes from current
  [`deconvolve_crossrun_hrf`](https://hallquistlab.github.io/medusa/reference/deconvolve_crossrun_hrf.md),
  which caches observed/sketched prewhitened series automatically).

- other_event_model:

  Parameterization of non-target events during
  `demix_other_events = TRUE`: `"auto"` (default; tests for trial-level
  amplitude modulation on adjacent non-target events via a spatially
  correlated Satterthwaite \\F\\-screen and switches from condition-mean
  to per-trial projection only when supported), `"trial"` (one nuisance
  column per non-target trial), or `"condition"` (one nuisance column
  per non-target condition).

- estimation:

  Estimation space for single-epoch readouts and regression: `"auto"`
  (default; automatically selects direct `"forward"` multiphase
  BOLD-space estimation when `source_model = "duration"` at a single
  onset-locked lag `lags = 0` with observed BOLD series available, and
  uses `"deconvolved"` for multi-lag trajectories, off-onset lags,
  impulse/window readouts, or `map_dir`), `"deconvolved"` (continuous
  Stage-2 deconvolved activity readout with resolution de-mixing), or
  `"forward"` (alias `"bold"`; direct prewhitened BOLD-space multiphase
  forward operator and Woodbury random-effect GLS using Step-1 regional
  HRFs, scrubbing, and parcel precision weights).

- keep_sem_operators:

  Logical; if `TRUE` (default), retains per-run frame-by-trial readout
  operators (`U_strata` and compact `V_obs_spec`) inside
  `shared_error_model` for exact operator-mode downstream calls to
  [`decon_connectivity_repair`](https://hallquistlab.github.io/medusa/reference/decon_connectivity_repair.md)
  and
  [`aggregate_decon_panel`](https://hallquistlab.github.io/medusa/reference/aggregate_decon_panel.md).
  Set `FALSE` in batch jobs that only persist tabular
  `panel`/`coefficients` outputs to release operator matrices
  immediately after Stage-3 factor embedding.

- map_dir:

  Optional new output directory for voxelwise coefficient-only
  regression. Requires numeric predictors and NIfTI geometry. Writes one
  3D beta, standard error and coverage (number of usable target trials
  for a finite estimate, zero elsewhere) image per term and lag, plus
  manifest.csv. Uses the same weighting as the tabular coefficient path.
  Returns a list with map_dir and maps (manifest with filenames relative
  to map_dir). Trial readouts use temporary disk space of approximately
  24 bytes per voxel/trial/lag. Graph EB and scale moderation use the
  full voxel graph once per lag. Residual blocks include every graph
  neighbor and use an additional 8 bytes per voxel/trial on disk for the
  active lag. Demixing tuning uses all voxels in each operator stratum.
  Panel, epoch, parcel and connectivity outputs are incompatible with
  map mode.

- block_size:

  Maximum number of contiguous voxel columns per regression read block
  in map mode (default 1024).

- keep_trial_operators:

  Keep the full trial resolution and whitening matrices when returning a
  panel. Defaults to TRUE. FALSE retains the embedded trial-resolution
  band (eight neighboring trials on each side). Connectivity estimates
  can change, and exact transformation of newly supplied covariates
  requires the retained matrices.

## Value

With `map_dir`, a list containing the output directory and map manifest.
Otherwise a list with `coefficients` (per voxel/parcel, lag, and
predictor term), `summary` (averaged across usable units per lag and
term), optional `epochs`, optional `panel`, `lag_resolution`,
`lag_error_cor`, `unit_error_cor`, `shared_error_model` (when
`shared_error_method = "poet_covreg"`), optional `parcel_weights`, and
`settings`. The fit is an ordinary list. Its `unit_error_cor` field owns
the exact-mode POET correlation. Retained `run_trial_operators` contain
a named `matrices` list and `blocks` indexed by unit, lag and run. Each
block records its trial rows and the matrix keys for each operator role.
Pass the fit to downstream analyses, or use
[`epoch_regression_table`](https://hallquistlab.github.io/medusa/reference/epoch_regression_table.md)
for a standalone panel or coefficient table with the available
operators.

## Details

`decon_epoch_regression()` bridges continuous regularized deconvolution
and trial-level cognitive neuroscience models in five stages:

1.  **Kernel Quadrature Readout:** At each requested lag \\\tau\\,
    continuous deconvolved activity is integrated around each target
    event using `readout_kernel`. For `source_model = "duration"`, the
    readout window centers on the trial's midpoint \\t_i + \tau + 0.5
    d_i\\ and expands to \\\max(w\_{\mathrm{src}}, d_i)\\.

2.  **Non-Target Event De-Mixing (`demix_other_events`):** Using the
    frozen inverse operator \\\mathbf{D}\_r\\ and forward HRF design
    \\\mathbf{G}\_{r,0}\\, the function subtracts resolution-predicted
    leakage from non-target events (e.g., cues or motor responses) using
    a condition-mean operator (`demix_ridge >= 0.03`) or a 2nd-order
    Tikhonov joint \\(T, O)\\ operator (`demix_ridge < 0.03`).

3.  **Target Cross-Talk & Duration De-Mixing (`demix_target_trials`):**
    Inverts the lag-specific target resolution matrix via a 2nd-order
    iterated Tikhonov operator (`solve_duration_demix_operator()`) with
    per-trial effective gain restoration to remove trial-to-trial
    overlap and divide out regularization-induced amplitude shrinkage.
    In `source_model = "duration"`, a centered-subspace penalty and
    rank-1 baseline adjustment keep constant baseline firing rates
    invariant to trial duration (preventing reaction-time confounding).

4.  **Optional Multi-Lag Point-Spread De-Mixing
    (`demix_within_trial`):** When enabled across \\\ge 3\\ lags,
    sharpens temporal specificity across lags using a 2nd-order Tikhonov
    lag-by-lag resolution inverse while preserving cross-trial operator
    covariance structure.

5.  **Analytical Uncertainty, Adaptive-POET Covariance Regression & ZCA
    Whitening:** Propagates observation-level AR(1) noise covariance
    through the composite linear readout/de-mixing operator
    \\\mathbf{B}\_{r,\tau}\\ to obtain exact per-trial standard errors
    (`se_demixed`), adjacent-trial error autocorrelation (`error_ac1`),
    Empirical-Bayes precision weights (`precision_weight`,
    `precision_weight_cohort`), covariance-propagated sandwich SEs
    (`se_weighted`), and null-mode-damped, Bartlett-adaptive within-run
    ZCA-whitened variables for
    [`mixed_by`](https://hallquistlab.github.io/medusa/reference/mixed_by.md).
    Under `shared_error_method = "poet_covreg"`, executes a five-stage
    subspace-debiased Adaptive-POET + Tukey-Hanning multi-lag Toeplitz
    and LTZ-gated dynamic covariance-regression pipeline: exact
    off-diagonal pair designs are used unless hybrid tied-`X_diag` PAM
    medoid screening plus selective exact promotion (all \\\le 120\\ HAC
    pairs, top `|S_local|`, top `|Z|`, and outlier parcels) is estimated
    to save \\\> 30\\ s on the single-core reference calibration
    (`options(medusa.poet_rep_min_savings_seconds = 30)`, overridable
    via `medusa.poet_rep_trigger_pairs`, with `Inf` forcing exact mode;
    diagnostics recorded in `shared_error_model$rep_diagnostics`). Above
    512 units, automatically switches to a voxel-safe dual-space factor
    representation (`mode = "lowrank_voxel"`) that avoids \\V \times V\\
    allocations. Per-trial shared-error factors (`shared_noise_vec`,
    `lag_noise_vec`, `trial_cor_vec`) are propagated onto `panel` via
    \\10^{-14}\\ row-space-compressed trial covariance assembly and
    3-iteration Block-PAF with Kronecker-preserving within-parcel lag
    correlation caps and a certified 3-tier PSD solver (spike-deflated
    Block-Krylov, strictly-negative MRRR `dsyevr`, and `dsyev` fallback)
    for
    [`decon_connectivity_repair`](https://hallquistlab.github.io/medusa/reference/decon_connectivity_repair.md)
    and
    [`aggregate_decon_panel`](https://hallquistlab.github.io/medusa/reference/aggregate_decon_panel.md).

## Recommended Best-Practice Configuration

Across the MEDuSA Monte Carlo validation suite (amplitude recovery,
temporal alignment, inter-region connectivity, factorial power surfaces,
and biophysical Windkessel-Balloon + `fmrisim` scanner realism), the
recommended end-to-end configuration follows one shared Steps 0–3
backbone with estimand-specific downstream modes:

1.  **Stage 0–1 (Ingestion & HRF Estimation):** Ingest BIDS / `fMRIPrep`
    data via
    [`read_fmriprep_subject`](https://hallquistlab.github.io/medusa/reference/read_fmriprep_subject.md)
    (or
    [`read_fmriprep_confounds`](https://hallquistlab.github.io/medusa/reference/read_fmriprep_confounds.md),
    which extracts frame-level `$variance_confounds` automatically). Use
    `hrf_library(tr, preset = "medusa")` and
    [`estimate_crossrun_hrf`](https://hallquistlab.github.io/medusa/reference/estimate_crossrun_hrf.md)
    with `noise_model = "ar1"`, `evidence = "calibrated"`,
    `selection_mode = "soft_average"`, and parcel labels in
    `spatial_groups`.

2.  **Stage 2 (Deconvolution):** Use
    [`deconvolve_crossrun_hrf`](https://hallquistlab.github.io/medusa/reference/deconvolve_crossrun_hrf.md)
    with `lambda = NULL` (adaptive prewhitened GCV tuning),
    `scaling = "noise_sd"`, `penalty = "sobolev"`, and `rwls = "auto"`
    (automatically caching `bold_obs` up to 16,384 voxels or a compact
    `whitened_sketch` above 16,384 voxels so `bold` need not be passed
    again in Stage 3).

3.  **Stage 3 (Epoch De-Mixing, Parcel Aggregation & Shared-Error
    Engine):** Use
    `decon_epoch_regression(..., demix_other_events = TRUE, demix_target_trials = TRUE, restore_scale = TRUE, weighting = "gls", aggregate_by_parcel = TRUE, shared_error_method = "poet_covreg", variance_confounds = conf, whiten_panel = TRUE, return_panel = TRUE)`.
    If you first fit voxelwise panels (`aggregate_by_parcel = FALSE`),
    you can collapse them post-hoc to any parcellation with exact
    shared-error propagation via
    [`aggregate_decon_panel`](https://hallquistlab.github.io/medusa/reference/aggregate_decon_panel.md).
    Leave `demix_within_trial = FALSE` when feeding
    [`medusa_multilag_infer`](https://hallquistlab.github.io/medusa/reference/medusa_multilag_infer.md)
    (enable `TRUE` only for single-subject lag sharpening), and set
    `source_model = "duration"` (`duration_scale = "rate"`) when
    modeling variable-duration (RT) epochs.

4.  **Stage 4–6 (Group Mixed-Effects, Multi-Lag & Connectivity
    Inference):** For scalar behavioral models, pass
    `weights = "precision_weight_cohort"` (and matched `*_whitened`
    columns when desired) to
    [`mixed_by`](https://hallquistlab.github.io/medusa/reference/mixed_by.md).
    For peri-event trajectories, use
    [`medusa_multilag_infer`](https://hallquistlab.github.io/medusa/reference/medusa_multilag_infer.md)
    with `contrast_source = "unsmoothed"`. For seed-to-target
    connectivity and PPI, pass `subject_epochs` or a stacked/CSV/Parquet
    `panel` (serialized via `medusa_write_table()` to preserve
    pipe-delimited shared-error list-columns) to
    `decon_connectivity_repair(..., method = "mmoms", shared_error = "auto", use_whitened = FALSE, crosstrial_se = TRUE)`.

## See also

[`deconvolve_crossrun_hrf`](https://hallquistlab.github.io/medusa/reference/deconvolve_crossrun_hrf.md),
[`aggregate_decon_panel`](https://hallquistlab.github.io/medusa/reference/aggregate_decon_panel.md),
[`decon_connectivity_repair`](https://hallquistlab.github.io/medusa/reference/decon_connectivity_repair.md),
[`medusa_multilag_infer`](https://hallquistlab.github.io/medusa/reference/medusa_multilag_infer.md),
[`mixed_by`](https://hallquistlab.github.io/medusa/reference/mixed_by.md)
