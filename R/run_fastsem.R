## run_fastsem.R — fit an OpenMx/umx or lavaan model with fastsem and return the
## same kind of object, so the rest of either workflow runs unchanged.

#' Fit an OpenMx/umx or lavaan model with fastsem.
#'
#' Takes a model specified in OpenMx/umx or lavaan, fits it with the fastsem
#' engine, and returns the same kind of object with the fastsem estimates in
#' place, so downstream tools keep working:
#' * an `MxModel` (`umxRAM()`, `mxModel(type = "RAM")`, or a multi-group
#'   container of RAM models) comes back as an `MxModel` for `summary()`,
#'   `umxSummary()`, `umxCompare()`, `vcov()`, `mxStandardizeRAMpaths()`, plots;
#' * a `lavaan` object built with `do.fit = FALSE` comes back as a fitted
#'   `lavaan` object for `summary()`, `fitMeasures()`, `parameterEstimates()`,
#'   `standardizedSolution()`, `lavTestLRT()`.
#'
#' @section How it works:
#' The model is read into a parameter table (one row per RAM cell and group,
#' like lavaan's `parTable()`), written as fastsem syntax with safe internal
#' names and full-precision numbers, and fitted.  The estimates are then
#' written back and the original package evaluates its own model at them
#' (`mxRun(useOptimizer = FALSE)`; lavaan with `optim.method = "none"`), so
#' fit statistics, algebras and standardised solutions are computed natively.
#' For OpenMx, fastsem's standard errors and parameter covariance are attached
#' (`@output$standardErrors`, `$vcov`, `$hessian`); lavaan computes its own
#' (including robust ones for MLR and friends).  The fastsem result list is kept
#' in `model@output$fastsem` / `fit@external$fastsem`.
#'
#' @section Self-check:
#' The −2lnL that OpenMx/lavaan compute at the fastsem estimates must equal the
#' engine's own.  A difference means the translation lost something; `check`
#' decides whether that warns, errors, or is ignored.  Bounds are enforced by
#' the engine (an estimate sits exactly on a bound when it binds, as in
#' OpenMx); inequalities between two parameters cannot be sent and are only
#' checked, the same way.
#'
#' @section Supported models:
#' RAM models with any mix of labelled / unlabelled, fixed and free paths,
#' (co)variances, means and thresholds; equality through shared labels (within
#' and across groups); multi-group models with shared and group-specific
#' parameters; definition variables on paths from latent variables; `mxConstraint`
#' equalities between labels and lavaan `==` / `:=`.  Not supported (clear
#' error): umx twin supermodels built from algebras (`umxACE`, `umxCP`, ...),
#' cells bound to algebras, definition variables on variances or means,
#' lavaan models with ordered indicators.  Means fixed at a non-zero value
#' need at least one free mean in the model.
#'
#' @param model An `MxModel` or an unfitted `lavaan` object.
#' @param control Optional named list of run-control settings (`maxIter`, `tol`,
#'   `ftol`, `tryHard`, `quadrature`); see *Model directives* in [fastsem_fit()].
#' @section Ordinal models and the GPU:
#' The engine times the GPU against the CPU early in the fit, for the
#' objective and the gradient separately, and keeps the faster; the log shows
#' the result.  GPU work is split into short dispatches at any model size, so a
#' GPU that also drives the display stays responsive.
#' `options(fastsemR.ordinal_gpu = TRUE)` uses the GPU without measuring,
#' `FALSE` the CPU.
#'
#' @param check What to do when the self-check fails: `"warn"` (default),
#'   `"error"` or `"off"`.  Defaults to `getOption("fastsemR.check", "warn")`.
#'   For OpenMx models `"off"` also skips OpenMx's own evaluation at the
#'   estimates (the source of the check), so `output` carries the engine's
#'   -2lnL; use it when that single evaluation is slow (large RAM models with
#'   definition variables).
#' @param engine Deprecated and ignored.
#'
#' @return An object of the same class as `model`, fitted by fastsem.
#'
#' @seealso [fastsem_fit()] to fit fastsem syntax directly.
#'
#' @export
#' @examples
#' \dontrun{
#' # ── umx / OpenMx ─────────────────────────────────────────────────────────
#' library(umx)
#' df <- as.data.frame(scale(iris[, c(1, 3, 4)]))
#' names(df) <- c("sl", "pl", "pw")
#' m <- umxRAM("CFA",
#'   umxPath(from = "g", to = c("sl", "pl", "pw")),
#'   umxPath(v1m0 = "g"),
#'   umxPath(var  = c("sl", "pl", "pw")),
#'   data = df, autoRun = FALSE)
#' m_fit <- run_fastsem(m)
#' umxSummary(m_fit)
#'
#' # Multi-group: same labels are equal across groups, as in OpenMx
#' hs <- lavaan::HolzingerSwineford1939
#' grp <- function(nm, d) umxRAM(nm,
#'   umxPath(from = "g", to = c("x1", "x2", "x3")),
#'   umxPath(v1m0 = "g"), umxPath(var = c("x1", "x2", "x3")),
#'   umxPath(means = c("x1", "x2", "x3")),
#'   data = d[, c("x1", "x2", "x3")], autoRun = FALSE)
#' mg <- umxSuperModel("HS", grp("pasteur", hs[hs$school == "Pasteur", ]),
#'                           grp("grant",   hs[hs$school == "Grant-White", ]),
#'                     autoRun = FALSE)
#' summary(run_fastsem(mg))
#'
#' # ── lavaan ───────────────────────────────────────────────────────────────
#' library(lavaan)
#' fit0 <- cfa("visual =~ x1 + x2 + x3", HolzingerSwineford1939,
#'             meanstructure = TRUE, do.fit = FALSE)
#' fit <- run_fastsem(fit0)
#' summary(fit, fit.measures = TRUE)
#' }
run_fastsem <- function(model, control = list(),
                        check = getOption("fastsemR.check", "warn"),
                        engine = NULL) {
  if (!is.null(engine))
    warning("run_fastsem(engine = ) is deprecated and ignored.", call. = FALSE)
  check <- match.arg(check, c("warn", "error", "off"))
  if (!isTRUE(.fastsem_env$loaded))
    stop("fastsem native library is not loaded. ",
         "Run fastsem_install() or fastsem_load().")
  .require_engine_caps(.bridge_caps)
  .check_table_schema()
  if (methods::is(model, "MxModel")) {
    pt <- .ptab_from_mx(model)
    fs <- .ptab_fit(pt, control)
    return(.mx_from_fastsem(model, pt, fs, check))
  }
  if (methods::is(model, "lavaan")) {
    pt <- .ptab_from_lavaan(model)
    fs <- .ptab_fit(pt, control)
    return(.lav_from_fastsem(model, pt, fs, check))
  }
  stop("run_fastsem(): 'model' must be an OpenMx MxModel or a lavaan object, ",
       "not ", class(model)[1], ".", call. = FALSE)
}

.bridge_caps <- c("likelihood", "intercepts", "mg-instances", "bounds",
                  "fixed-means", "table")

# The bridge relies on engine fixes that older builds lack (labelled
# intercepts were silently dropped, multi-group labels ignored); refuse to run
# rather than return a wrong fit.
.require_engine_caps <- function(caps) {
  have <- tryCatch({
    sym <- getNativeSymbolInfo("engineCapsR", .fastsem_env$dll_handle)
    .Call(sym)
  }, error = function(e) character(0))
  miss <- setdiff(caps, have)
  if (length(miss))
    stop("run_fastsem() needs a newer fastsem engine (missing: ",
         paste(miss, collapse = ", "), "). Run fastsem_update(), or ",
         "fastsem_load() a current build.", call. = FALSE)
  invisible(TRUE)
}

# Send the table to the engine, fit, and attach the per-parameter results
# (the engine returns them per table row; rows sharing a plabel agree).
.ptab_fit <- function(pt, control) {
  a   <- .ptab_engine_args(pt, control)
  sym <- getNativeSymbolInfo("fitSemTableR", .fastsem_env$dll_handle)
  fs  <- .Call(sym, a$rows, a$cons, a$latent, a$manifest, a$ngroups,
               a$directives, a$data, colnames(a$data))
  if (is.null(fs))
    stop("run_fastsem(): the engine returned no result", call. = FALSE)
  if (!is.null(fs$error)) stop(fs$error, call. = FALSE)
  nf <- length(fs$freeNames)
  if (nf > 0 && length(fs$vcov) == nf * nf)
    fs$vcov <- matrix(fs$vcov, nf, nf, byrow = TRUE,
                      dimnames = list(fs$freeNames, fs$freeNames))

  first <- which(pt$free & !duplicated(pt$plabel))
  est <- setNames(fs$rowEstimates[first], pt$plabel[first])
  se  <- setNames(fs$rowSEs[first], pt$plabel[first])
  if (anyNA(est))
    stop("run_fastsem(): the engine did not return parameter(s) ",
         paste(names(est)[is.na(est)], collapse = ", "),
         ". Generated syntax:\n", fs$syntax, call. = FALSE)
  fs$fs_est <- est
  fs$fs_se  <- se
  fs
}

# An improper solution -- a free variance estimated below zero -- is a warning
# whatever `check` says (lavaan warns the same way): it may be a genuine
# Heywood case, or the optimiser may have stopped in an improper basin from
# poor starts.  Either way the user should see it, not a silently "converged"
# fit.
.warn_negative_variances <- function(pt, est) {
  v <- pt[pt$free & pt$mat == "S" & pt$row == pt$col, , drop = FALSE]
  if (!nrow(v)) return(invisible())
  val <- est[v$plabel]
  neg <- !is.na(val) & val < 0
  if (!any(neg)) return(invisible())
  v <- v[neg, , drop = FALSE]
  latent <- unique(unlist(attr(pt, "latent")))
  what <- sprintf("%s%s = %.4g%s", ifelse(v$row %in% latent, "latent ", ""),
                  v$row, val[neg],
                  if (length(unique(pt$group)) > 1L) sprintf(" (group %d)", v$group) else "")
  warning("run_fastsem(): negative variance estimate(s): ",
          paste(unique(what), collapse = ", "),
          ". The solution is improper: a Heywood case, or the optimiser ",
          "stopped in an improper region (check the start values or the model).",
          call. = FALSE)
  invisible()
}

.self_check <- function(check, what, pkg_m2ll, fs, pt, tol = NULL) {
  .warn_negative_variances(pt, fs$fs_est)        # whatever `check` says
  if (check == "off") return(invisible())
  ordinal <- any(pt$mat == "T")
  tol <- tol %||% (if (ordinal) 0.5 else 1e-3 + 1e-8 * abs(fs$neg2logL))
  msgs <- character(0)
  d <- pkg_m2ll - fs$neg2logL
  if (is.na(pkg_m2ll)) d <- 0   # not comparable (see .lav_exo_m2ll)
  if (!is.finite(d) || abs(d) > tol)
    msgs <- c(msgs, sprintf(
      "%s's -2lnL at the fastsem estimates (%.6f) differs from fastsem's (%.6f) by %.3g%s",
      what, pkg_m2ll, fs$neg2logL, d,
      if (ordinal) " (ordinal: raise control = list(quadrature = 9))" else ""))
  msgs <- c(msgs, .ptab_check_bounds(pt, fs$fs_est))
  if (!length(msgs)) return(invisible())
  txt <- paste0("run_fastsem() self-check:\n  ", paste(msgs, collapse = "\n  "))
  if (check == "error") stop(txt, call. = FALSE) else warning(txt, call. = FALSE)
}

# ── OpenMx back end ───────────────────────────────────────────────────────────

.mx_from_fastsem <- function(model, pt, fs, check) {
  groups <- .mx_groups(model)
  is_mg  <- length(model@submodels) > 0L
  est    <- fs$fs_est
  devmap <- attr(pt, "devmap")
  for (g in seq_along(groups)) {
    sub <- groups[[g]]
    ex  <- sub$expectation
    dev_g <- if (is.null(devmap)) NULL else devmap[devmap$group == g, , drop = FALSE]
    rows <- pt[pt$group == g & pt$free, , drop = FALSE]
    for (r in seq_len(nrow(rows))) {
      v  <- est[[rows$plabel[r]]]
      rv <- rows$row[r]; cv <- rows$col[r]
      switch(rows$mat[r],
        A = { sub@matrices[[ex$A]]@values[rv, cv] <- v },
        S = { sub@matrices[[ex$S]]@values[rv, cv] <- v
              sub@matrices[[ex$S]]@values[cv, rv] <- v },
        M = { sub@matrices[[ex$M]]@values[1, rv] <- v },
        T = if (is.null(dev_g) || !nrow(dev_g))
              sub@matrices[[ex$thresholds]]@values[as.integer(sub("^t", "", rv)), cv] <- v)
    }
    # Deviation thresholds: d_1 = t_1, d_i = t_i - t_{i-1}, into the free cells.
    if (!is.null(dev_g) && nrow(dev_g)) {
      th <- pt[pt$group == g & pt$mat == "T", , drop = FALSE]
      for (v in unique(dev_g$var)) {
        tv <- th[th$col == v, , drop = FALSE]
        tv <- tv[order(as.integer(sub("^t", "", tv$row))), , drop = FALSE]
        t_hat <- ifelse(tv$free, est[tv$plabel], tv$value)
        d_hat <- c(t_hat[1], diff(t_hat))
        dv <- dev_g[dev_g$var == v & dev_g$free, , drop = FALSE]
        Ynm <- dv$Y[1]
        for (r in seq_len(nrow(dv)))
          sub@matrices[[Ynm]]@values[dv$i[r], v] <- d_hat[dv$i[r]]
      }
    }
    if (is_mg) model@submodels[[sub@name]] <- sub else model <- sub
  }
  if (is_mg && is.null(model@fitfunction))
    model <- OpenMx::mxModel(model,
               OpenMx::mxFitFunctionMultigroup(names(model@submodels)))

  if (check == "off") {
    # No self-check wanted: skip OpenMx's own evaluation, which for large RAM
    # models with definition variables can take far longer than the fit (it
    # rebuilds (I - A)^-1 per row).  The output carries the engine's fit;
    # algebras and expected moments stay available via mxEval(compute = TRUE)
    # and mxGetExpected().
    model <- .mx_output_from_fastsem(model, fs)
  } else {
    # Let OpenMx evaluate its own model at the fastsem solution: fit, algebras
    # and expected moments come out exactly as after mxRun().
    model <- OpenMx::mxRun(model, useOptimizer = FALSE, silent = TRUE,
                           suppressWarnings = TRUE)
  }

  pn <- names(OpenMx::omxGetParameters(model))
  V  <- .mx_param_vcov(pn, pt, fs)
  se <- if (is.null(V)) rep(NA_real_, length(pn)) else sqrt(pmax(diag(V), 0))
  model@output$standardErrors <- matrix(se, ncol = 1L, dimnames = list(pn, "SE"))
  if (!is.null(V) && !anyNA(V)) {
    model@output$vcov <- V
    H <- tryCatch(2 * solve(V), error = function(e) NULL)
    if (!is.null(H)) model@output$hessian <- H
  }
  model@output$fastsem <- fs
  # An optimiser stopped at its iteration limit: OpenMx's own code for that.
  if (.iter_limit_warn(fs)) model@output$status$code <- 4L
  .self_check(check, "OpenMx", model@output$fit, fs, pt)
  model
}

# The output mxRun(useOptimizer = FALSE) would leave, from the engine's
# result alone: estimates, -2lnL and a converged status.
.mx_output_from_fastsem <- function(model, fs) {
  est <- OpenMx::omxGetParameters(model)
  m2ll <- fs$neg2logL
  model@output <- list(estimate = est, fit = m2ll, minimum = m2ll,
                       Minus2LogLikelihood = m2ll, fitUnits = "-2lnL",
                       status = list(code = 0L, status = 0L),
                       iterations = 0L, evaluations = 0L,
                       timestamp = Sys.time(), wallTime = 0,
                       mxVersion = utils::packageVersion("OpenMx"))
  model@.wasRun <- TRUE
  model@.modifiedSinceRun <- FALSE
  model
}

# The engine lists optimisers that used their whole iteration cap without
# converging (cap: OpenMx's max(1000, 3 * nParams), or `control$maxIter`).
# Warn, as mxRun() does at its own limit; TRUE when any did.
.iter_limit_warn <- function(fs) {
  hits <- fs$iterLimit
  if (!length(hits)) return(FALSE)
  warning("fastsem: ", paste(hits, collapse = "; "),
          " stopped at the iteration limit before converging; the estimates ",
          "may not be at the optimum.  Raise it with control = list(maxIter = ...).",
          call. = FALSE)
  TRUE
}

# Covariance of OpenMx's free parameters from the engine's covariance over
# (structural parameters, thresholds) — `vcovAug` for ordinal models, `vcov`
# otherwise — through V = G Va Gᵀ.  A structural or plain-threshold parameter
# is one column; a umx deviation d_i = t_i − t_{i−1} is +1/−1 on two threshold
# columns.  Rows that cannot be mapped are NA.
.mx_param_vcov <- function(pn, pt, fs) {
  an <- fs$vcovAugNames
  Va <- if (length(an) && length(fs$vcovAug) == length(an)^2)
          matrix(fs$vcovAug, length(an), length(an), byrow = TRUE,
                 dimnames = list(an, an))
        else if (is.matrix(fs$vcov)) fs$vcov
  if (is.null(Va)) return(NULL)
  vmap   <- setNames(fs$varTo, fs$varFrom)
  devmap <- attr(pt, "devmap")
  G <- matrix(0, length(pn), ncol(Va), dimnames = list(pn, colnames(Va)))
  ok <- logical(length(pn))
  set1 <- function(p, nm, w) {
    if (!nm %in% colnames(Va)) return(FALSE)
    G[p, nm] <<- G[p, nm] + w; TRUE
  }
  for (p in pn) {
    r <- which(pt$free & pt$omx == p)
    if (length(r)) {
      r <- r[1]
      ok[match(p, pn)] <- if (pt$mat[r] == "T")
        set1(p, paste0(vmap[[pt$col[r]]], "|", pt$row[r]), 1)
      else set1(p, fs$rowPlabels[r], 1)
      next
    }
    d <- if (is.null(devmap)) integer(0) else which(devmap$free & devmap$omx == p)
    if (length(d)) {
      d  <- devmap[d[1], ]
      vt <- vmap[[d$var]]
      a  <- set1(p, paste0(vt, "|t", d$i), 1)
      b  <- d$i == 1 || set1(p, paste0(vt, "|t", d$i - 1), -1)
      ok[match(p, pn)] <- a && b
    }
  }
  V <- G %*% Va %*% t(G)
  V[!ok, ] <- NA; V[, !ok] <- NA
  V
}

# ── lavaan back end ───────────────────────────────────────────────────────────

.lav_from_fastsem <- function(obj, pt, fs, check) {
  P   <- lavaan::parTable(obj)
  est <- fs$fs_est
  free_rows <- pt[pt$free & !is.na(pt$lav_id), , drop = FALSE]
  i <- match(free_rows$lav_id, P$id)
  P$start[i] <- est[free_rows$plabel]
  P$est[i]   <- est[free_rows$plabel]
  # Let lavaan evaluate its own model at the fastsem solution (no optimiser):
  # test statistics, SEs (incl. robust), implied moments come out natively --
  # except the standard observed-information SEs, which fastsem has already
  # computed and lavaan would recompute at length (about 90 of 100 s on a
  # k = 20, N = 10,000 missing-data CFA): those are taken from fastsem.
  own_se <- .lav_fastsem_se_ok(obj)
  fit <- .lav_refit(obj, P, se_none = own_se)
  if (own_se) fit <- .lav_set_fastsem_se(fit, pt, fs)
  fit@external$fastsem <- fs
  if (.iter_limit_warn(fs)) fit@optim$converged <- FALSE
  # With fixed.x lavaan reports the likelihood conditional on the exogenous x;
  # fastsem fitted their moments freely (same estimates), so add the x
  # marginal at its MLE before comparing.
  m2ll <- -2 * as.numeric(lavaan::logLik(fit)) + .lav_exo_m2ll(obj, pt)
  .self_check(check, "lavaan", m2ll, fs, pt)
  fit
}

# fastsem's SEs stand in for lavaan's when they are the same quantity: ML,
# standard (non-robust) SEs, from the observed information (lavaan's choice
# with missing = "ml"; complete data default to the expected information,
# which differs).  Defined (:=) parameters keep lavaan's delta-method SEs.
.lav_fastsem_se_ok <- function(obj) {
  opt <- obj@Options
  se  <- obj@call$se
  est <- toupper(opt$estimator.orig %||% opt$estimator)
  identical(est, "ML") && !.lav_weighted(obj) &&
    (is.null(se) || identical(se, "standard") || identical(se, "default")) &&
    identical(opt$information[1], "observed") &&
    !any(lavaan::parTable(obj)$op == ":=")
}

# fastsem's SEs and parameter covariance into the slots lavaan reads them from
# (ParTable$se, Fit@se, vcov), in lavaan's free-parameter order.  Equality-
# labelled lavaan parameters share one fastsem parameter, so their rows of the
# covariance repeat it.
.lav_set_fastsem_se <- function(fit, pt, fs) {
  PT <- fit@ParTable
  free_rows <- pt[pt$free & !is.na(pt$lav_id), , drop = FALSE]
  rowOf <- match(free_rows$lav_id, PT$id)
  se <- numeric(length(PT$id))
  se[rowOf] <- fs$fs_se[free_rows$plabel]
  npar <- max(PT$free)
  labs <- free_rows$plabel[match(match(seq_len(npar), PT$free), rowOf)]
  V <- as.matrix(fs$vcov)[labs, labs, drop = FALSE]
  dimnames(V) <- NULL
  fit@ParTable$se <- se
  fit@Fit@se <- se
  fit@vcov <- list(se = "standard", information = "observed", vcov = V)
  fit@Options$se <- "standard"
  fit
}

.lav_weighted <- function(obj)
  any(!vapply(obj@Data@weights, is.null, TRUE))

# Re-run lavaan on the same parameter table, data and options with
# `optim.method = "none"` at the given estimates.  Built from the object, not
# from its call: update() re-evaluates the call in the wrong frame (data held
# in a local variable are not found) and re-derives fixed.x; slot-based reuse
# trips over the `se = "none"` that do.fit = FALSE stores.
.lav_refit <- function(obj, P, se_none = FALSE) {
  opt <- obj@Options
  ng  <- lavaan::lavInspect(obj, "ngroups")
  X   <- lavaan::lavInspect(obj, "data")
  if (ng == 1L) X <- list(X)
  glab <- lavaan::lavInspect(obj, "group.label")
  # Sampling weights go back in as lavaan normalised them; normalising them
  # again (the same rule) leaves them unchanged.
  wl <- obj@Data@weights
  weighted <- .lav_weighted(obj)
  df <- do.call(rbind, lapply(seq_len(ng), function(g) {
    d <- as.data.frame(X[[g]])
    if (weighted) d$.fastsem_w <- wl[[g]] %||% rep(1, nrow(d))
    if (ng > 1L) d$.fastsem_group <- glab[g]
    d
  }))
  # do.fit = FALSE stores se = "none" (and test = "none" for plain ML), and
  # passing a resolved test list back changes lavaan's information settings;
  # take the user's literal choice from the call, else the estimator default.
  lit  <- function(x) if (is.character(x)) x else "default"
  se   <- if (se_none) "none" else lit(obj@call$se)
  test <- lit(obj@call$test)
  # With sampling weights cfa()/sem() resolve "default" to robust SEs and a
  # scaled test, but lavaan() called on a parameter table resolves it to
  # standard ones: pass the resolved choices.
  if (.lav_weighted(obj)) {
    if (!se_none) se <- opt$se
    test <- opt$test
  }
  args <- list(model = as.data.frame(obj@ParTable), data = df, start = P,
               optim.method = "none",
               estimator = opt$estimator.orig %||% opt$estimator,
               se = se, test = test, missing = opt$missing,
               fixed.x = opt$fixed.x, conditional.x = opt$conditional.x,
               likelihood = opt$likelihood)
  if (ng > 1L) { args$group <- ".fastsem_group"; args$group.label <- glab }
  if (weighted) {
    args$sampling.weights <- ".fastsem_w"
    args$sampling.weights.normalization <- opt$sampling.weights.normalization
  }
  # Passing the resolved robust test makes lavaan announce the information
  # setting it then applies -- the one the user's own fit resolved silently.
  withCallingHandlers(do.call(lavaan::lavaan, args), warning = function(w)
    if (grepl("observed.information for ALL test statistics", conditionMessage(w),
              fixed = TRUE)) invokeRestart("muffleWarning"))
}

# −2lnL of the exogenous observed covariates at their sample moments (N
# denominator), summed over groups; 0 without fixed.x, NA when x has missing
# values (the marginal is then not closed-form and the check is skipped).
.lav_exo_m2ll <- function(obj, pt) {
  if (!isTRUE(obj@Options$fixed.x)) return(0)
  data <- attr(pt, "data")
  wts  <- attr(pt, "weights")
  total <- 0
  for (g in seq_along(data)) {
    xv <- lavaan::lavNames(obj, "ov.x", block = g)
    if (!length(xv)) next
    X <- as.matrix(data[[g]][, xv, drop = FALSE])
    if (anyNA(X)) return(NA_real_)
    k <- ncol(X)
    # (weighted) moments with the N (sum of weights) denominator
    w <- wts[[g]] %||% rep(1, nrow(X))
    n <- sum(w)
    m <- colSums(X * w) / n
    Xc <- sweep(X, 2L, m)
    S <- crossprod(Xc * sqrt(w)) / n
    total <- total + n * (k * log(2 * pi) +
                            as.numeric(determinant(S, logarithm = TRUE)$modulus) + k)
  }
  total
}
