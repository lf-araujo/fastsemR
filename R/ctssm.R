#' Fit a continuous-time state-space model (Kalman filter)
#'
#' Continuous-time linear Gaussian state-space model fitted by maximum
#' likelihood with the engine's Kalman filter: \eqn{d\eta = D\eta\,dt + dW},
#' \eqn{Cov(dW) = G\,dt}, \eqn{y_t = \mu(t) + \Lambda\eta_t + \epsilon_t}.
#' Each person's rows are filtered in time order with the exact transition
#' \eqn{\Phi = expm(D\Delta t)} over the real gap between rows.  States listed
#' under `stationary:` start at, and are driven by, the stationary covariance
#' \eqn{P_\infty} from the Lyapunov equation \eqn{DP + PD^T + G = 0}; the other
#' states are constant (random intercepts), with `T0VAR` covariances.
#'
#' Matrix cells are linear in the parameters: sums of `coef*label*data.col`
#' terms (`0.5*vA`, `m0 + b1*data.agec`), and `c(e1, e2, ...)` gives one
#' expression per group (`group: col`, groups in ascending order of the
#' column's values).  Syntax lines:
#' ```
#' ctssm: on
#' id: pair
#' time: age
#' group: zyg
#' states: ...
#' obs: ...
#' stationary: ...
#' DRIFT[s, s] = expr; DIFFUSION[s, s] = expr; LAMBDA[y, s] = expr
#' MANIFESTVAR[y, y] = expr; T0VAR[s, s] = expr; MANIFESTMEANS[y] = expr
#' chol: prefix n1 n2 ...   # labels prefix_<ni>_<nj> = (L L^T)[i, j]; free prefix_L_<ni>_<nj>
#' start: label value
#' evaluate: on          # -2lnL at the starts only
#' gradcheck: on         # analytic vs finite-difference gradient at the starts
#' ```
#'
#' A `chol:` block keeps a covariance block (DIFFUSION, T0VAR) positive
#' semidefinite: its labels are derived from a lower-triangular L whose
#' elements are the free parameters; starts given on the derived labels set L.
#' The gradient is exact (reverse mode through the filter, expm and the
#' Lyapunov solve); SEs come from differences of that gradient.
#'
#' @param syntax Character, the model syntax above.
#' @param data Data frame with the id, time, group, observed and `data.`
#'   columns; one row per measurement occasion (a twin pair is one person,
#'   each twin's visit its own row with the co-twin's columns `NA`).
#' @return A list of class `fastsem_ctssm`: `table` (estimate, se, z),
#'   `derived` (chol-derived (co)variances, delta-method SEs),
#'   `neg2logL`, `aic`, `bic`, `nPersons`, `nRows`, `nobs`, `steps`.
#' @export
fastsem_ctssm <- function(syntax, data) {
  if (!isTRUE(.fastsem_env$loaded))
    stop("fastsem native library is not loaded. Run fastsem_install() or fastsem_load().")
  mat <- .df_to_numeric_matrix(data)
  sym <- getNativeSymbolInfo("fitCtSsmR", .fastsem_env$dll_handle)
  res <- .Call(sym, paste(as.character(syntax), collapse = "\n"), mat, colnames(mat))
  if (is.null(res)) stop("fastsem_ctssm: the engine returned no result; rebuild the native library")
  if (!is.null(res$error)) stop(res$error, call. = FALSE)
  res$table <- data.frame(estimate = res$estimates, se = res$se, z = res$estimates / res$se,
                          row.names = res$paramNames)
  res$derived <- if (length(res$derivedNames))
    data.frame(estimate = res$derivedEstimates, se = res$derivedSe,
               z = res$derivedEstimates / res$derivedSe, row.names = res$derivedNames)
  class(res) <- "fastsem_ctssm"
  res
}

#' @export
print.fastsem_ctssm <- function(x, digits = 3, ...) {
  cat(sprintf("CT-SSM: %d persons, %d rows, %d observed values; -2lnL = %.4f, AIC = %.2f, BIC = %.2f (%d steps)\n",
              as.integer(x$nPersons), as.integer(x$nRows), as.integer(x$nobs), x$neg2logL, x$aic, x$bic,
              as.integer(x$steps)))
  print(round(x$table, digits))
  if (!is.null(x$derived)) {
    cat("Derived (chol blocks, L L^T; delta-method SEs):\n")
    print(round(x$derived, digits))
  }
  invisible(x)
}
