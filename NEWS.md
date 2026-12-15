# fastsemR 0.5.13

* `fastsem_fit()` takes constraints on expressions: `b == 2*a`, `a*b == 0.5`,
  `a > b` on a line of their own (ML, FIML and ordinal FIML, one or several
  groups).  Standard errors and `df` account for them; the fits match lavaan.
  `==` lines of this kind used to be ignored and `a > b` crashed.
* `run_fastsem()` still translates only `label == label` and bounds; other
  constraints stop with an error that points to `fastsem_fit()`.

## Engine 0.5.13

* Constraints are fitted by SLSQP, translated from NLopt's C code (Dieter
  Kraft; BSD 3-clause, see `inst/LICENSE-SLSQP.txt`).  `optimiser: slsqp` uses it for any model;
  BFGS-TR stays the default, as it is faster and as robust to bad starts.
* State-space, algebra, count, DWLS and cluster-robust models stop with an error
  on such a constraint, and so does an unknown name in a constraint.
* In `:=` lines `-a^2` now means -(a^2), as in R; it used to be (-a)^2.
* Censoring indicators (ICU) with definition variables: fixed.
* Binaries for Linux x86_64 (glibc 2.28 and later), macOS x86_64 and arm64,
  and Windows x64.

# fastsemR 0.5.12

* `fastsem_ctssm()` fits continuous-time state-space models (Kalman filter,
  exact transition `expm(D·Δt)` over each person's real time gaps,
  stationary states from the Lyapunov equation, per-group cells, `chol:`
  blocks for PSD covariances, exact gradient).  See `?fastsem_ctssm`.
* Definition variables on means: an OpenMx `data.x` label in the M matrix
  (`umxPath(defn = "x")`) is accepted by `run_fastsem()`, and `v ~ data.x*1`
  works in lavaan syntax (`fastsem_fit()`), where it used to be read as a free
  intercept labelled `data.x`.  Matches OpenMx.
* Negative variance estimates (improper solutions) now give a warning from
  `run_fastsem()` (whatever `check` is) and `fastsem_fit()`, as lavaan does.
* `run_fastsem(check = "off")` on an OpenMx model skips OpenMx's own
  evaluation at the estimates, which can take longer than the fit for large
  RAM models with definition variables.

## Engine 0.5.12

* The optimiser no longer leaves the basin from lavaan's start values: a
  two-group `group.equal` CFA started at lavaan's starts used to end at an
  improper solution (logLik −2518 instead of −2484).  A step must now earn a
  tenth of the decrease its quadratic model predicts.  Your start values are
  always used as given.
* Multi-group fits read their fit statistics from the wrong columns when the
  model variables were not the first columns of the data (a crash in the
  CLI, or a wrong saturated −2lnL); fixed.
* The plan line of multi-group continuous fits says CPU, where they run.
* Definition variables that move only means take one Σ per evaluation.
* Binaries for Linux x86_64 (glibc 2.28 and later), macOS x86_64 and arm64,
  and Windows x64.

# fastsemR 0.5.11

* `run_fastsem()` honours row weights.  OpenMx `mxData(weight = )` and
  `mxData(frequency = )` (their product when both are set) and lavaan
  `sampling.weights` reach the engine; both used to be dropped silently, so
  the fit came back unweighted (the lavaan guard meant to refuse weighted
  models never fired).  lavaan objects keep lavaan's robust standard errors
  and scaled test, computed at the fastsem estimates.  Rows of weight 0 are
  left out.  Frequency weights are treated as duplicated rows; OpenMx's own
  `frequency` fit can differ from that, and the self-check then reports it.

## Engine 0.5.11

* Multi-group fits (continuous and ordinal) ignored `weight:`; they now use
  each group's weights, and the multi-group −2lnL counts its constant with
  them.
* Weighted complete-data fits used the Wishart likelihood, so variances came
  out N/(N−1) larger than in lavaan and OpenMx; they now use the normal
  likelihood with N = Σw.
* Binaries for Linux x86_64 (glibc 2.28 and later), macOS x86_64 and arm64,
  and Windows x64.

# fastsemR 0.5.10

## Engine 0.5.10

* Ordinal FIML with definition variables now has an exact analytical
  gradient, and standard errors from it.  Rows that share their
  definition-variable values are fitted as one block; with few distinct values
  (up to 32, such as sex or cohort) they become groups, so the GPU gradient
  applies too; with many (such as age) the blocks run in parallel on the CPU.
  A 3-wave ordinal IV-RI-CLPM with a sex covariate (N = 5,629, 57 parameters)
  went from 890 s to 11 s at the same optimum.
* One GPU/CPU choice for every path that can use the GPU (ordinal rows,
  definition-variable rows, count models and `expected:` algebras), made
  before the fit.  The CPU side is the fit's own first step, so it costs
  nothing when the CPU wins; fits whose CPU step takes under 0.05 s skip the
  GPU; the GPU is timed warm (an idle GPU runs at low clocks), and a clearly
  slower GPU is not timed twice.
* Count (negative-binomial) models run in double precision on the GPU when it
  supports it, gradient and standard errors included, with the data uploaded
  once; the GPU path now applies case weights.
* Declaring a variable both in `ordered:` and in a `y | t1 + ...` line no
  longer registers it twice (which doubled its thresholds); two `|` lines for
  one variable are an error.
* Binaries for Linux x86_64 (glibc 2.28 and later), macOS x86_64 and arm64,
  and Windows x64.

# fastsemR 0.5.9

## Engine 0.5.9

* A fit on the GPU now leaves two cores for the graphics driver and the
  display on every device; shared-memory GPUs (Apple silicon, AMD/Intel
  integrated graphics) used to get half the cores, which cost more than it
  saved.
* The cap lasts only while the GPU works.  Definition-variable fits get every
  core back for the standard errors after the GPU solve, and ordinal fits
  (single- and multi-group) do when they finished on the CPU (a float32 fit
  after its double-precision finish, or when the CPU won the timing).  On an
  Apple M4 the standard-error step of a GPU definition-variable fit at
  N = 1,000,000 took 722 s on half the cores against 577 s on all of them.
* Binaries for Linux x86_64 (glibc 2.28 and later), macOS x86_64 and arm64,
  and Windows x64.

# fastsemR 0.5.8

## Engine 0.5.8

* The automatic GPU/CPU choice compares like with like.  It timed the CPU
  with half its threads (the pool a GPU fit gets), so it could keep a GPU that
  was slower overall -- seen on an Apple GPU.  Ordinal fits now time the CPU
  objective and gradient on all cores and the device ones on the pool a GPU fit
  would use, before the fit starts; definition-variable fits time a whole step
  (objective and gradient) on each side.  The thread cap applies only when the
  GPU is kept.
* `--f32-speed` now runs ordinal FIML on the single-precision GPU kernels
  (they were skipped under the default variance parameterisation, so the fit
  ran on the CPU), and finishes on the double-precision CPU objective, so
  estimates and standard errors are double-precision ones.
* Binaries for Linux x86_64 (glibc 2.28 and later), macOS x86_64 and arm64,
  and Windows x64.

# fastsemR 0.5.7

## Engine 0.5.7

* Fits are now correct on badly scaled data.  The optimiser starts from the
  diagonal of the expected information instead of a scalar identity, and a
  factor's variance starts at half its marker indicator's variance.  On a
  one-factor FIML model whose data were multiplied by 1000, 0.5.6 stopped
  17,504 -2lnL units short of the optimum (2.1 units at x100) while reporting
  convergence; 0.5.7 reaches the optimum at every scale in about 20 steps.
* The convergence report no longer mistakes badly scaled directions for
  unidentified ones: a fit stopped far from the optimum now says so (28 SE
  from converged instead of 0.09), and any direction left out is logged.
* Definition-variable FIML runs on all CPU cores: objective and gradient are
  split over the definition-variable groups.  A bivariate dual change score
  model with N = 10,000 went from 143 s to 17 s; a two-group model with a
  definition variable from 283 s to 22 s.  Estimates and SEs are unchanged.
* Definition-variable fits choose between GPU and CPU by timing both on the
  data, as ordinal fits do; `FASTSEM_DEFVAR_GPU=on` keeps the GPU.  A fit on
  the GPU leaves CPU for the driver and the display: half the cores on an
  integrated GPU, all but two on a dedicated card.
* Multi-group fits no longer slow down single-threaded work by starting the
  thread pool where nothing uses it.
* The saturated model's EM stops on a scale-free criterion (about 40% fewer
  iterations, same chi-square); `saturated: off` skips it.
* A warm-start check that cost two full objective evaluations and never
  changed the start is gone.
* Binaries for Linux x86_64 (glibc 2.28 and later), macOS x86_64 and arm64,
  and Windows x64.

## R package

* `run_fastsem()` on a lavaan model takes fastsem's standard errors and
  parameter covariance when they are lavaan's own (ML, standard SEs, observed
  information -- lavaan's choice with `missing = "ml"`) instead of having
  lavaan recompute them: a k = 20, N = 10,000 missing-data CFA went from 215 s
  to 16 s (lavaan's own fit: 128 s).  Robust SEs, expected-information SEs
  (complete data) and models with `:=` parameters still come from lavaan.
* `run_fastsem()` skips the engine's saturated model (`saturated: off`):
  OpenMx and lavaan compute their own fit statistics.

# fastsemR 0.5.6

## Engine 0.5.6

* Every optimiser now gets at least OpenMx's iteration limit,
  max(1000, 3 * nParams + 10 * nConstraints).  The trust-region optimiser
  used to stop at 200 iterations: an age-based dual change score model fitted
  from zero start values ended 17 steps short, 3.3 -2lnL units above OpenMx,
  while the log said "Fitting done".  `control = list(maxIter = ...)` still
  sets the limit exactly.
* A fit that stops at its iteration limit before converging now says so: the
  engine prints a warning, `run_fastsem()` raises an R warning, and the
  returned model is marked as not converged (OpenMx status code 4, as
  `mxRun()` gives at its own limit; lavaan `converged = FALSE`).  The result
  list also carries the hits as `iterLimit`.
* This release ships Linux binaries only (glibc 2.28 and later).

## R package

* `run_fastsem()` reports an iteration-limit stop as above.

# fastsemR 0.5.5

## Engine 0.5.5

* GPU start-up is quicker.  The engine used to compile the whole set of
  single-precision kernels at start-up and then discard them; it now checks
  the device with one small kernel and builds each single-precision kernel
  only when a fit uses it.  Double-precision fits (the usual case on a GPU
  with float64) no longer build any of them.
* The start-up log says whether each GPU kernel was compiled (with the time)
  or loaded from the on-disk cache, e.g.
  `OpenCL float64 GPU ready (FIML kernel loaded from cache).`  Before,
  "compiling ..." was printed even when nothing was compiled.
* This release ships Linux binaries only (glibc 2.28 and later).

# fastsemR 0.5.4

## Engine 0.5.4

* Ordinal FIML in auto mode chooses between the GPU and the CPU more
  reliably.  The engine still times both early in the fit and keeps the
  faster, but the CPU is now warmed up before it is timed (its first call
  used to carry one-off setup the GPU had already paid), and each side keeps
  the better of two timings.  The same model now takes the same path from
  run to run.
* A fit that starts on a single-precision GPU and moves to the CPU now
  finishes at the CPU's stopping tolerance and computes its standard errors
  with the CPU's step size, so it reaches the same optimum as a CPU fit.
* This release ships Linux binaries only (glibc 2.28 and later).

# fastsemR 0.5.3

## Engine 0.5.3

* Ordinal FIML pools identical response rows (including identical
  definition-variable values) into frequency weights before fitting.  Fits
  with many repeated rows are much faster: k = 6, N = 50,000 went from
  50,000 to 10,857 distinct rows and from 29.6 s to 13.6 s, with identical
  results.
* Fix: the GPU ordinal objective ignored row weights, so weighted ordinal
  fits on the GPU were wrong.
* GPU ordinal kernels split each row's quadrature over up to 64 threads
  (`FASTSEM_CL_LANES` overrides), evaluate several parameter vectors in one
  pass and sum rows on the device.  Ordinal standard errors request all
  their gradients in one batch.
* Complete-data ML setup and post-fit are faster at large k (a 45-variable
  CFA went from 1.26 s to 0.68 s), with identical output.
* This release ships Linux binaries only (glibc 2.28 and later).

# fastsemR 0.5.2

## Engine 0.5.2

* Complete-data ML now uses the normal likelihood (divisor N) by default, as
  lavaan's default, OpenMx with raw data and fastsem's FIML do;
  `likelihood: wishart` keeps the N − 1 convention.  The chi-square follows
  the likelihood in every case: before, models with intercepts reported a
  normal-likelihood chi-square at Wishart estimates (Holzinger–Swineford
  85.32, against lavaan's 85.31).  fastsemR already sent `likelihood: normal`,
  so its estimates do not change.
* Ordinal FIML integrates each row over its observed variables only: missing
  variables are integrated out exactly instead of through the quadrature.
  Fits with missing ordinal data are faster (about 9× per gradient at k = 8
  with 30% MCAR) and move slightly towards OpenMx; on complete data the
  results are unchanged.
* Labelled, shared and anchored thresholds now have an exact gradient (they
  were finite-differenced), and a free threshold just above a fixed one gets
  the right derivative.
* Every fit uses BFGS-TR, on CPU or GPU; standard errors come from one exact
  Hessian at the optimum (analytical where available, else central
  differences of the exact gradient).  `--lbfgs` still forces L-BFGS.  The
  ordinal SE step that took minutes at k = 8 takes seconds.
* GPU ordinal dispatches on dedicated GPUs use row blocks that fill the
  device (compute units × 512 rows; `FASTSEM_CL_ROWS_PER_CU`); integrated
  GPUs keep 256-row blocks.  `FASTSEM_CL_TIMING=all` logs every ordinal
  dispatch and each kernel's private memory.
* This release ships Linux binaries only (glibc 2.28 and later).

# fastsemR 0.5.1

## Engine 0.5.1

* Compiled GPU programs are cached on disk (`~/.cache/fastsem/opencl`, or
  `FASTSEM_CL_CACHE`), so only the first fit on a machine pays the kernel
  compile.  `FASTSEM_NO_CL_CACHE=1` turns the cache off.
* `expected:` models on the GPU: work is split into short dispatches, as for
  ordinal models, so a large definition-variable model no longer runs as one
  long GPU job (which could hang an integrated GPU).
* `--lbfgs` forces L-BFGS on every fit, not only ordinal and state-space fits.
* The `SE Hessian:` log line always starts with the time.
* Docs: the ordinal GPU choice is the measured faster of GPU and CPU; the
  former 8-variable rule is gone.
* This release ships Linux binaries only (glibc 2.28 and later).

# fastsemR 0.5.0

## Engine 0.5.0

* Ordinal FIML has no limit on the number of variables.  The CPU objective and
  gradient now run on every core at any size (above 8 variables they used to
  run on one thread, GPU fits included), and the GPU computes the gradient as
  well as the objective.
* The engine times the GPU against the CPU once per fit and keeps the faster
  for the objective and the gradient; the log shows the result.
  `ordinalgpu: on` forces the GPU.
* GPU work is split into short dispatches at any model size, so a GPU that
  also drives the display stays responsive; the former 8-variable rule for
  such GPUs is gone.  A GPU error moves the rest of the fit to the CPU.
* GPU kernels are built for the model's size; the only limit left is the
  device's own memory per thread, beyond which the fit uses the CPU.
* Each fit logs one `Plan:` line with its devices and Hessian method.
* Multi-group fits: missingness patterns were read from the wrong columns
  when the group column was not the last data column; fixed.
* This release ships Linux binaries only (glibc 2.28 and later).

# fastsemR 0.4.0

## Engine 0.4.0: faster CPU fits

* Thread count follows the job: the engine sizes its pool from the CPU
  affinity mask and the scheduler allocation (`NCPUS`, `PBS_NCPUS`,
  `SLURM_CPUS_PER_TASK`, or `FASTSEM_THREADS`) instead of every CPU on the
  host.  More threads than allocated CPUs could stall a fit.
* Continuous FIML: the saturated model for the chi-square, previously
  single-threaded and untimed, is now parallel. Objective and gradient run
  in parallel over missingness patterns in single- and multi-group fits.
* Standard errors use an analytical Hessian for continuous FIML, ML,
  multi-group and `expected:` algebra models without definition variables.
  Newton steps use it too, so multi-group and algebra fits need far fewer
  iterations.  Set `FASTSEM_FD_HESSIAN=1` for the previous finite-difference
  Hessian.
* Multi-group continuous FIML no longer runs the DWLS warm start.
* On a 12-thread laptop: a k = 20, N = 100,000 FIML fit went from 86 s to
  7 s; a two-group k = 20, N = 10,000 joint fit from 305 s to 4 s.
* Continuous FIML and ML never used the GPU; the engine now skips GPU kernel
  compilation for them.
* This release ships Linux binaries only (glibc 2.28 and later).

# fastsemR 0.3.0

## One entry point for umx / OpenMx and lavaan

* `run_fastsem()` now takes an `MxModel` (umxRAM, `mxModel(type = "RAM")`,
  or a multi-group container of RAM models) **or** an unfitted lavaan object
  (`do.fit = FALSE`), and returns the same kind of object.  The model is read
  into an internal parameter table (one row per RAM cell and group, like
  lavaan's `parTable()`) and sent to the engine as typed columns; the engine
  lowers it with internal names and round-trip numbers and returns estimates
  and SEs per table row.  The column layout is checked against the engine's
  at fit time.
* OpenMx / lavaan then evaluate their own model at the fastsem estimates
  (`mxRun(useOptimizer = FALSE)`; lavaan with `optim.method = "none"`), so fit
  statistics, algebras (`mxSE()`, `umxSummary()` CIs), standardised solutions
  and lavaan's robust SEs/tests are computed natively — no more hand-filled
  `@output`.  For OpenMx, fastsem's SEs and parameter covariance are attached
  (`vcov()` works).  The fastsem result list is in `model@output$fastsem` /
  `fit@external$fastsem`.
* Self-check: the −2lnL that OpenMx/lavaan compute at the fastsem estimates
  must equal the engine's; `check = "warn" | "error" | "off"`
  (`options(fastsemR.check = )`).
* Bounds (OpenMx `lbound`/`ubound`, lavaan `lower`/`upper` and `a > 0`
  lines) are enforced by the engine as hard bounds: a Heywood case stops at
  `lbound = 0` exactly as in OpenMx.  Inequalities between two parameters
  cannot be sent and are only checked after the fit.
* Newly supported through the bridge: labelled and shared means; multi-group
  models with shared (same label) and group-specific (unlabelled) parameters,
  as OpenMx and lavaan define them; `group.equal`; lavaan `:=`, MLR and other
  ML-based estimators, `fixed.x` covariates; `mxConstraint` equalities between
  labels; plain threshold matrices and umx's deviation thresholds
  (`umxThresholdMatrix`, incl. Mehta's default for 3+ categories); ordinal
  models mixed with continuous indicators; means fixed at non-zero values.
  Ordinal variables must be identified (theta, Mehta, binary conventions);
  the delta parameterisation (a total-variance mxConstraint) is not
  translated.
  Unsupported constructs fail with a clear error instead of being dropped:
  umx twin supermodels built from algebras (`umxACE`, `umxCP`, ...), cells
  bound to algebras, definition variables on variances/means, lavaan ordered
  indicators, and umxRAM's deviation-based threshold algebras.
* `umx_to_lavaan()`, `umx_to_fastsem()` and `run_fastsem_ram()` are
  deprecated; `run_fastsem(engine = )` is ignored.

## Engine (release `0.3.0`)

The bridge requires these engine fixes; `run_fastsem()` refuses to run on an
older engine (`fastsem_update()`).

* Labelled, shared-label and start-valued intercepts (`x ~ m*1`) were
  silently dropped — the model became covariance-only with a meaningless
  −2lnL.  Fixed non-zero intercepts (`x ~ 5*1`, `c(NA, 5)*1`) were dropped
  too.  Both are now fitted (a fixed non-zero mean needs at least one free
  mean in the model).
* Fixed values are kept in double precision (they were stored as float32).
* Multi-group fits now follow lavaan/OpenMx semantics: a labelled parameter is
  shared across groups, an unlabelled one is group-specific, `c(NA, ...)` is a
  separate parameter per group, `c()` may carry different labels per group,
  and a parameter fixed by `c()` in some groups no longer receives gradient
  from them.  Previously `c(NA, NA)` equated across groups whenever any `c()`
  was present, and labels were ignored when none was.  The joint fit's SEs
  now come from the joint Hessian.  Verified against OpenMx (−2lnL, estimates
  and SEs).
* Parameter-table input (`fitSemTableR`, `tableSchemaR`, `tableSyntaxR`;
  `partable.nim`): the row type is the single definition of the columns
  (schema and decoder are derived from its fields).
* `:=` derived parameters are returned for multi-group models (they were
  dropped), with delta-method SEs from the joint covariance.
* Engine programs no longer read stdin at start-up: the CLI's pre-pass
  (skip the OpenCL compile for `expected:` models) moved into `main`; the
  test binaries hung when stdin was an open pipe.
* **Ordinal FIML**, the engine's focus:
  - Models with continuous *and* ordinal observed variables are fitted by the
    joint likelihood, as in OpenMx: per row the continuous values by their
    normal density and the ordinal ones by the rectangle probability of their
    latent responses conditional on the continuous values.  Previously the
    continuous variables were silently integrated out, so their data did not
    enter the fit.  Runs on the F64 GPU kernel (CPU otherwise); integrating
    only the ordinal dimensions also makes these rows cheaper.
  - Mehta's parameterisation (two thresholds fixed, latent-response means and
    residual variances free) is fitted by FIML; it was routed to DWLS.  An
    ordinal variable is FIML-identified when two of {mean, residual variance,
    thresholds} are fixed; an under-identified one is now an **error** instead
    of a silent switch to DWLS, which is available on request with
    `estimator: dwls`.
  - A free threshold above fixed ones is kept above them (and started one
    fixed-threshold spacing higher), so a category cannot collapse.
  - The covariance of (structural parameters, thresholds) is returned
    (`vcovAug`), e.g. for SEs of umx threshold deviations.
* `likelihood: normal` directive: complete-data ML on the N-denominator
  likelihood (OpenMx and lavaan's default); the default remains Wishart.
* Bounds (`a > lo`, `a < hi`) are hard bounds, enforced by an active-set loop
  around every optimiser; an estimate sits exactly on a bound when it binds.
  They were a log-barrier penalty (weight 1000) that also moved solutions
  whose bound did not bind, and under `vartype: direct` (the default) a
  variance bound was applied to exp(σ²), so `v > 0` never bound and pushed
  the variance up.
* **`expected:` (algebra / continuous-time) models fit on the GPU** by
  default: the engine compiles each model's algebra into its own OpenCL
  kernels (objective and analytical gradient), with a note that this can be
  slower on some hardware.  A bivariate CT-CLPM with per-person intervals:
  N = 10⁴ 7.6 s → 1.3 s, N = 10⁵ 87 s → 11 s, identical results.
  `algebragpu: off` or `Sys.setenv(FASTSEM_ALGEBRA_GPU = "off")` keeps the
  CPU.  The CPU algebra evaluator also gained `/`, `%x%`, `solve()`, `tr()`
  and `diag()` for models with definition variables or missing data.
* **Ordinal models above 8 observed variables follow the GPU type**: on a GPU
  that shares memory with the host (APUs, integrated graphics, Apple
  Silicon) they run on the CPU, because long GPU jobs there can freeze the
  display; on a dedicated GPU they run on the GPU, with a note.
  `options(fastsemR.ordinal_gpu = TRUE / FALSE)` overrides either way; the
  session question is gone.
* Complete-data ML without means follows lavaan's `meanstructure = FALSE`
  throughout: −2logL, AIC and BIC are evaluated at the sample means (they
  were evaluated at μ = 0, adding N·ȳᵀΣ⁻¹ȳ on uncentred data), and
  `expected:` models no longer fit the uncentred second moment.  Models from
  `run_fastsem()` always carry means and are unaffected.
* The CPU and GPU paths share one source for their numerics (Cholesky and
  solves, the Woodbury update for definition variables, the matrix
  exponential, the Genz rectangle probability); the GPU Woodbury kernels no
  longer add a 1e-8 diagonal jitter the CPU did not.

# fastsemR 0.2.1

## Engine update (2026-10, release `0.2.1`)

* Multi-group configural fits fixed: the per-group DWLS warm start omitted
  the variance parameterisation, so under the now-default `vartype: direct`
  it returned log-scale variances that the FIML stage read as direct values —
  group 2 of a configural fit diverged (negative variances, `-2lnL` ~1e10,
  start values reported as estimates).  Both groups now match OpenMx exactly.
* The R process is no longer pinned to a single CPU core after a fit.
  Weave's thread pool pins the calling (R main) thread to CPU 0 on init and
  never restores the mask; threads created afterwards (OpenBLAS's lazily-
  initialised pool) inherited the one-core mask and spin-waited, making
  lavaan's `chol2inv`-heavy fits up to ~1000× slower in-process.  The engine
  now saves and restores the affinity mask around the pool.
* The multi-group ordinal twin conventions — shared-label equality across
  twins, `c()` per-group fixed covariances, labelled (free, pooled)
  thresholds — are pinned by engine tests verified against OpenMx joint
  multigroup FIML.
* The free-tier license gate is disabled while the payment placeholders are
  unconfigured (models of any size fit without a key).

## R package fixes

* `run_fastsem()` / `umx_to_lavaan()` on umx twin supermodels (`umxACE`,
  `umxCP`, ...) now fail with a clear, actionable message that spells out
  the hand-written multi-group `fastsem_fit()` route (previously an opaque
  `no applicable method for '@'` error).
* Estimates are now injected back into the OpenMx matrices for *labelled*
  parameters — previously only unlabelled ones were written, so umx start
  values could survive as "estimates" in `omxGetParameters()`.
* Multi-group `engine = "auto"` routes through the lavaan engine (the native
  multi-group RAM API is not implemented engine-side; the dispatch picks it
  up automatically if a future engine ships it).
* New worked example: multi-group ordinal twin ACE verified against OpenMx
  (`tests/testthat/test-ordinal-twin-ace.R`).

*Note:* the 0.2.0 package pointed at an engine release that was never
published; 0.2.1 supersedes it.  Run `fastsem_update()` after upgrading to
pull the new binary.

# fastsemR 0.1.4

## Engine update (2026-10)

* Refreshed the downloaded engine binary (new release `0.1.4`). Adds lavaan's
  `y ~*~ y` (delta / unit-liability) operator for ordinal models: the
  model-implied covariance is diagonal-standardised on the marked variables so
  their thresholds become free — the smooth equivalent of OpenMx's
  `mxConstraint(diag2vec(Vb) == 1)`, compatible with the trust-region optimiser
  and both variance parameterisations. This makes the strictly-contingent
  multi-group ordinal cascade (e.g. a three-stage CCC twin model) identifiable
  where fixed thresholds left the liability scale free. Standardisation runs on
  the F64 GPU kernel (−2logL matches CPU exactly); the analytic gradient carries
  the exact VJP (verified against finite differences).
* Multi-group ordinal fits now report standardised-estimate SEs (`stdSE`,
  previously returned as zeros) via the delta method over the identified
  subspace, so scale-invariant standardised estimates get finite, meaningful SEs
  even when raw-scale parameters sit on an unidentified scale ray; and the
  scale-free Newton-decrement convergence value is now reported on this path
  (previously `NaN`).
* Standard errors under the direct-symmetric variance parameterisation are no
  longer `NaN` on ill-conditioned-but-positive-definite information matrices
  (nearest-SPD Cholesky inverse). Estimates and SEs continue to match OpenMx.
  Run `fastsem_update()` after upgrading to pull the new binary.

# fastsemR 0.1.3

## Engine update (2026-09)

* Refreshed the downloaded engine binary (new release `0.1.3`). Fixes an
  intermittent crash in the definition-variable algebra-FIML path (a
  thread-safety bug in the parallel gradient) and improves the optimiser's
  convergence test: it now stops on a scale-free Newton decrement (√λ² ≈
  remaining move in SE units, invariant to how variables are scaled) rather than
  a unit-dependent gradient norm, so well-conditioned models converge in fewer
  iterations while weakly-identified directions are reported honestly. Fit
  objects now carry `newtonDecrement`, a convergence-quality value. Estimates and
  standard errors continue to match OpenMx. Run `fastsem_update()` after
  upgrading to pull the new binary.

# fastsemR 0.1.2

## Engine update (2026-09)

* Refreshed the downloaded engine binary (new release `0.1.2`) with the latest
  fastsem engine. Ordinal FIML now runs through a single estimation path shared
  by single- and multi-group models, so features compose: `vartype: direct`,
  definition variables, and grouping now all run on the GPU for ordinal models
  (multi-group ordinal previously forced definition variables onto the CPU and
  rejected `vartype: direct`). Estimates and standard errors continue to match
  OpenMx. Run `fastsem_update()` after upgrading the package to pull the new
  binary.

# fastsemR 0.1.1

## Engine update (2026-09)

* Refreshed the downloaded engine binary (new release `0.1.1`) with the latest
  fastsem engine. High-dimensional FIML now parallelises to models with up to
  64 observed variables (previously 32) for both the fit and the standard-error
  Hessian; the per-pattern gradient's memory is bounded, so large models that
  previously exhausted memory now complete; and a latent crash in the
  standard-error step for models above 32 observed variables is fixed. The
  optimiser dispatches a second-order trust-region step scaled to the parameter
  count. Estimates and standard errors continue to match OpenMx.
  Run `fastsem_update()` after upgrading the package to pull the new binary.
* The downloaded engine is now cached under a release-versioned filename, so a
  future package upgrade fetches the matching binary automatically on first
  use — no manual `fastsem_update()` needed. Any legacy version-less cache file
  is superseded.

# fastsemR (development version)

## Engine update (2026-09)

* Refreshed the downloaded engine binary (release `0.1`) with the fixed fastsem
  engine: **multi-group ordinal FIML** now works (twin ACE / CCC models were
  previously fit as continuous-on-codes, collapsing the genetic contrast into
  C); **Newton-TR** is the primary optimiser for ordinal and SSM/Kalman fits;
  and the Linux R library is now **GPU-accelerated by default** (OpenCL, with
  graceful CPU fallback). Estimates and standard errors match OpenMx.
  Run `fastsem_update()` to pull the new binary.

## Initial development

* R bindings to the fastsem Nim SEM engine: `fastsem_fit()`,
  `fastsem_sem_vars()`, `print_fastsem()`.
* umx / OpenMx bridge: `run_fastsem()`, `run_fastsem_ram()`,
  `umx_to_lavaan()`, `umx_to_fastsem()`.
* Library management: `fastsem_install()`, `fastsem_update()`,
  `fastsem_load()` — the compiled shared library is downloaded
  automatically from GitHub Releases on first use.
* Vignettes: getting started, behaviour genetics (univariate ACE,
  bivariate Cholesky, RI-CLPM), state-space models.
* pkgdown site at <https://lf-araujo.github.io/fastsemR/>.
