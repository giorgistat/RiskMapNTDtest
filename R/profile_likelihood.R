##' @title Profile likelihood for a DSGM parameter
##'
##' @description Computes the profile of the Monte Carlo log-likelihood of a
##'   fitted DSGM with respect to one scalar parameter, by default the
##'   immediate worm burden reduction \eqn{\alpha_W} of the MDA impact
##'   function. At each grid value the parameter is held fixed and all the
##'   remaining parameters are re-optimised on the same importance sampling
##'   objective used to fit the model, warm starting from the neighbouring
##'   grid point and walking outwards from the estimate. The fitted TMB tape is
##'   reused, so no recompilation or re-taping is needed.
##'
##' @param fitted An object of class \code{RiskMapNTDtest} returned by
##'   \code{dsgm()} (\code{model = "sth"} or \code{model = "lf_mdiag"}).
##' @param which Parameter to profile. One of \code{"alpha_W"} (default),
##'   \code{"gamma_W"}, \code{"rho"}, \code{"k"}, \code{"sigma2"},
##'   \code{"phi"} and, for STH fits with \code{vary_k = TRUE},
##'   \code{"omega1"}. For \code{model = "lf_mdiag"}, \code{"rho"} is the MF
##'   detection rate per worm (\code{alpha} in \code{dsgm_mdiag.cpp}).
##' @param grid Optional numeric vector of values on the natural scale
##'   (e.g. in \eqn{(0, 1)} for \code{alpha_W}). If \code{NULL}, an equally
##'   spaced grid of \code{n_grid} points spanning \code{range_se} standard
##'   errors either side of the estimate on the internal (logit or log) scale
##'   is used.
##' @param n_grid Number of grid points when \code{grid = NULL}.
##' @param range_se Half width of the default grid, in standard errors on the
##'   internal scale.
##' @param include_penalty Logical. If \code{FALSE} (default) the penalty
##'   attached to the profiled parameter (e.g. the Beta penalty on
##'   \eqn{\alpha_W}) is removed, so the curve shows what the data alone say
##'   about the parameter. Penalties on the other parameters are kept, since
##'   they are part of the criterion used to estimate the nuisance
##'   parameters. If \code{TRUE} the full penalised objective is profiled.
##' @param level Confidence level for the profile likelihood interval.
##' @param control List of controls passed to \code{nlminb}.
##' @param messages Logical; print progress.
##' @param ... Not used.
##'
##' @return An object of class \code{profile_dsgm}: a list with
##'   \code{profile} (data frame with the grid on the natural and internal
##'   scale, negative log-likelihood, likelihood ratio statistic, importance
##'   sampling effective sample size and convergence code), \code{nuisance}
##'   (matrix of re-optimised internal parameters at each grid point),
##'   \code{estimate} (value fitted by \code{dsgm()}), \code{profile_max}
##'   (maximiser of the interpolated profile), \code{ci} and further details.
##'
##' @details The profile is computed on the MCML approximation built from the
##'   spatial samples drawn at \eqn{\theta_0}. The approximation deteriorates
##'   as the profiled value moves away from \eqn{\theta_0}; the column
##'   \code{ess} reports the importance sampling effective sample size at each
##'   grid point and a warning is issued when it falls below 10\% of the
##'   number of samples within the interval. In that case refit with
##'   \code{par0} closer to the region of interest before trusting the tails.
##'
##' @examples
##' \dontrun{
##' fit  <- dsgm(...)
##' prof <- profile(fit, which = "alpha_W")
##' prof
##' plot(prof)
##' }
##' @seealso \code{\link{dsgm}}
##' @importFrom stats profile nlminb qchisq splinefun uniroot optimize qlogis plogis
##' @method profile RiskMapNTDtest
##' @export
profile.RiskMapNTDtest <- function(fitted,
                                   which           = "alpha_W",
                                   grid            = NULL,
                                   n_grid          = 21,
                                   range_se        = 4,
                                   include_penalty = FALSE,
                                   level           = 0.95,
                                   control         = list(),
                                   messages        = TRUE,
                                   ...) {

  object <- fitted
  if (!object$family %in% c("intprev", "lf_mdiag"))
    stop("profile() is implemented for dsgm() fits only (model = 'sth' or 'lf_mdiag')")

  obj <- object$tmb_obj
  sdr <- object$tmb_sdr
  if (is.null(obj) || is.null(sdr))
    stop("The fitted object does not contain 'tmb_obj' and 'tmb_sdr'")

  info  <- .dsgm_profile_par(object$family, which)
  tname <- info$tmb_name
  tr    <- .dsgm_profile_transform(info$scale)

  xhat <- sdr$par.fixed
  j    <- which(names(xhat) == tname)
  if (length(j) != 1)
    stop(sprintf("'%s' is not a free parameter in this fit (it is fixed or inactive)", which))

  # The external pointer is lost when a fit is saved and reloaded
  f_hat <- tryCatch(obj$fn(xhat), error = function(e) NA_real_)
  if (!is.finite(f_hat)) {
    if (messages) message("Re-taping the TMB objective...")
    obj$retape()
    f_hat <- obj$fn(xhat)
  }

  # ---------------------------------------------------------------------------
  # Grid on the internal scale
  # ---------------------------------------------------------------------------
  se_hat <- sqrt(diag(sdr$cov.fixed))[j]
  if (!is.finite(se_hat) || se_hat <= 0) {
    warning(sprintf("Standard error of %s is not available; using a unit half width", tname))
    se_hat <- 1 / range_se
  }
  if (is.null(grid)) {
    g_int <- seq(xhat[j] - range_se * se_hat, xhat[j] + range_se * se_hat,
                 length.out = n_grid)
  } else {
    if (any(!is.finite(tr$to(grid))))
      stop(sprintf("'grid' contains values outside the support of %s", which))
    g_int <- tr$to(grid)
  }
  if (info$scale == "logit") g_int <- pmin(pmax(g_int, -9), 9)
  tol   <- 1e-6 * max(1, diff(range(g_int)))
  g_int <- sort(c(g_int[abs(g_int - xhat[j]) > tol], unname(xhat[j])))
  g_int <- g_int[c(TRUE, diff(g_int) > tol)]
  n_g   <- length(g_int)

  # ---------------------------------------------------------------------------
  # Penalty attached to the profiled parameter only
  # ---------------------------------------------------------------------------
  pen_fun <- .dsgm_profile_penalty(obj$env$data, object$family, which)

  # ---------------------------------------------------------------------------
  # Constrained optimisation, walking outwards from the estimate
  # ---------------------------------------------------------------------------
  ctrl <- list(eval.max = 500, iter.max = 250, step.max = 0.5, trace = 0)
  ctrl[names(control)] <- control

  full <- function(xr, a) { x <- numeric(length(xhat)); x[-j] <- xr; x[j] <- a
                            names(x) <- names(xhat); x }

  nll  <- rep(NA_real_, n_g)
  ess  <- rep(NA_real_, n_g)
  conv <- rep(NA_integer_, n_g)
  nuis <- matrix(NA_real_, n_g, length(xhat), dimnames = list(NULL, names(xhat)))

  fit_one <- function(k, start) {
    a  <- g_int[k]
    fn <- function(xr) { v <- obj$fn(full(xr, a)); if (is.finite(v)) v else 1e10 }
    gr <- function(xr) obj$gr(full(xr, a))[-j]
    op <- tryCatch(nlminb(start, fn, gr, control = ctrl), error = function(e) NULL)
    if (is.null(op)) return(start)
    x <- full(op$par, a)
    nll[k]    <<- obj$fn(x)
    rep       <- obj$report()
    ess[k]    <<- if (!is.null(rep$ess)) as.numeric(rep$ess) else NA_real_
    conv[k]   <<- op$convergence
    nuis[k, ] <<- x
    op$par
  }

  k0 <- which.min(abs(g_int - xhat[j]))
  if (messages)
    message(sprintf("Profiling %s over %d grid points...", which, n_g))
  start <- xhat[-j]
  for (k in k0:n_g) {
    start <- fit_one(k, start)
    if (messages) message(sprintf("  %s = %-10.4g  nll = %.3f", which, tr$from(g_int[k]), nll[k]))
  }
  start <- xhat[-j]
  if (k0 > 1) for (k in (k0 - 1):1) {
    start <- fit_one(k, start)
    if (messages) message(sprintf("  %s = %-10.4g  nll = %.3f", which, tr$from(g_int[k]), nll[k]))
  }
  obj$fn(xhat)   # restore the tape state to the fitted values

  # ---------------------------------------------------------------------------
  # Remove the penalty on the profiled parameter if requested
  # ---------------------------------------------------------------------------
  pen_val <- vapply(g_int, pen_fun, numeric(1))
  nll_pen <- nll
  if (!include_penalty) nll <- nll - pen_val

  ok <- is.finite(nll)
  if (sum(ok) < 3) stop("Fewer than three grid points could be evaluated")

  # ---------------------------------------------------------------------------
  # Profile maximum and likelihood ratio interval (spline on internal scale)
  # ---------------------------------------------------------------------------
  sp    <- splinefun(g_int[ok], nll[ok], method = "natural")
  i_min <- which(ok)[which.min(nll[ok])]
  lo_b  <- g_int[max(1, i_min - 1)]
  up_b  <- g_int[min(n_g, i_min + 1)]
  x_max <- if (up_b > lo_b) optimize(sp, c(lo_b, up_b))$minimum else g_int[i_min]
  nll_min <- min(sp(x_max), nll[ok])
  if (!include_penalty) {
    # nothing to compare: the fitted estimate maximises the penalised objective
  } else if (nll_min < f_hat - 1e-3) {
    warning("The profile found a lower objective than the fit; dsgm() may not have converged")
  }

  lrs  <- 2 * (nll - nll_min)
  crit <- qchisq(level, df = 1)
  dev  <- function(x) 2 * (sp(x) - nll_min) - crit

  # Walk outwards from the profile maximiser through the evaluated points
  find_bound <- function(side) {
    pts <- if (side == "lower") c(x_max, rev(g_int[ok & g_int < x_max]))
           else                 c(x_max, g_int[ok & g_int > x_max])
    for (m in seq_along(pts)[-1]) {
      a <- pts[m - 1]; b <- pts[m]
      if (dev(a) < 0 && dev(b) >= 0)
        return(uniroot(dev, sort(c(a, b)))$root)
    }
    NA_real_
  }
  ci_int <- c(find_bound("lower"), find_bound("upper"))
  if (any(is.na(ci_int)))
    warning("The likelihood ratio interval is not closed within the grid; widen 'grid' or 'range_se'")
  ci <- tr$from(ci_int)
  names(ci) <- c("lower", "upper")

  n_samp <- nrow(obj$env$data$S_samples)
  in_ci  <- ok & lrs <= crit
  if (any(is.finite(ess[in_ci])) && min(ess[in_ci], na.rm = TRUE) < 0.1 * n_samp)
    warning(sprintf(paste0("Importance sampling ESS drops to %.0f (of %d samples) inside the interval; ",
                           "the MCML approximation may be unreliable there. Consider refitting with ",
                           "par0 closer to that region."), min(ess[in_ci], na.rm = TRUE), n_samp))

  est <- tr$from(unname(xhat[j]))

  out <- list(
    which           = which,
    tmb_name        = tname,
    scale           = info$scale,
    profile         = data.frame(value       = tr$from(g_int),
                                 internal    = g_int,
                                 nll         = nll,
                                 nll_penalised = nll_pen,
                                 lrs         = lrs,
                                 ess         = ess,
                                 convergence = conv),
    nuisance        = nuis,
    estimate        = est,
    profile_max     = tr$from(x_max),
    ci              = ci,
    level           = level,
    include_penalty = include_penalty,
    n_samples       = n_samp,
    family          = object$family
  )
  class(out) <- "profile_dsgm"
  out
}


##' @keywords internal
.dsgm_profile_par <- function(family, which) {
  tab <- if (family == "intprev") {
    list(alpha_W = c("logit_alpha", "logit"),
         gamma_W = c("log_gamma",   "log"),
         rho     = c("log_rho",     "log"),
         k       = c("log_k",       "log"),
         sigma2  = c("log_sigma2",  "log"),
         phi     = c("log_phi",     "log"),
         omega1  = c("omega1",      "identity"))
  } else {
    list(alpha_W = c("logit_alpha_W", "logit"),
         gamma_W = c("log_gamma_W",   "log"),
         rho     = c("log_alpha",     "log"),
         k       = c("log_omega",     "log"),
         sigma2  = c("log_sigma2",    "log"),
         phi     = c("log_phi",       "log"))
  }
  if (!which %in% names(tab))
    stop(sprintf("'which' must be one of: %s", paste(names(tab), collapse = ", ")))
  list(tmb_name = tab[[which]][1], scale = tab[[which]][2])
}

##' @keywords internal
.dsgm_profile_transform <- function(scale) {
  switch(scale,
         logit    = list(to = qlogis,   from = plogis),
         log      = list(to = log,      from = exp),
         identity = list(to = identity, from = identity))
}

##' @title Penalty term on the profiled parameter, as coded in the TMB templates
##' @return A function of the internal-scale value returning the penalty added
##'   to the negative log-likelihood (zero if none).
##' @keywords internal
.dsgm_profile_penalty <- function(dat, family, which) {
  zero <- function(x) 0
  sth  <- family == "intprev"
  if (!sth && (is.null(dat$use_mda) || dat$use_mda != 1) && which %in% c("alpha_W", "gamma_W"))
    return(zero)

  if (which == "alpha_W") {
    use <- if (sth) dat$use_alpha_penalty  else dat$use_alpha_W_penalty
    typ <- if (sth) dat$alpha_penalty_type else dat$alpha_W_penalty_type
    p1  <- if (sth) dat$alpha_param1       else dat$alpha_W_param1
    p2  <- if (sth) dat$alpha_param2       else dat$alpha_W_param2
    if (is.null(use) || use != 1) return(zero)
    if (typ == 1) return(function(x) { a <- plogis(x); -(p1 - 1) * log(a) - (p2 - 1) * log(1 - a) })
    if (typ == 2) return(function(x) 0.5 * (x - p1)^2 / p2^2)
  }

  if (which == "gamma_W") {
    use <- if (sth) dat$use_gamma_penalty  else dat$use_gamma_W_penalty
    typ <- if (sth) dat$gamma_penalty_type else dat$gamma_W_penalty_type
    p1  <- if (sth) dat$gamma_param1       else dat$gamma_W_param1
    p2  <- if (sth) dat$gamma_param2       else dat$gamma_W_param2
    if (is.null(use) || use != 1) return(zero)
    if (typ == 1) return(function(x) -(p1 - 1) * x + p2 * exp(x))
    if (typ == 2) return(function(x) 0.5 * (exp(x) - p1)^2 / p2^2)
    if (typ == 3) return(function(x) 0.5 * (x - p1)^2 / p2^2)
  }

  if (which == "rho" && sth) {
    if (is.null(dat$use_rho_penalty) || dat$use_rho_penalty != 1) return(zero)
    p1 <- dat$rho_param1; p2 <- dat$rho_param2
    if (dat$rho_penalty_type == 1) return(function(x) -(p1 - 1) * x + p2 * exp(x))
    if (dat$rho_penalty_type == 2) return(function(x) 0.5 * (exp(x) - p1)^2 / p2^2)
    if (dat$rho_penalty_type == 3) return(function(x) 0.5 * (x - p1)^2 / p2^2)
  }

  zero
}


##' @method print profile_dsgm
##' @export
print.profile_dsgm <- function(x, digits = 4, ...) {
  cat(sprintf("Profile likelihood for %s (%s fit, %s)\n", x$which,
              if (x$family == "intprev") "STH" else "LF",
              if (x$include_penalty) "penalised" else "penalty on this parameter removed"))
  cat(sprintf("  Fitted estimate      : %s\n", format(x$estimate, digits = digits)))
  cat(sprintf("  Profile maximiser    : %s\n", format(x$profile_max, digits = digits)))
  cat(sprintf("  %g%% LR interval     : (%s, %s)\n", 100 * x$level,
              format(x$ci["lower"], digits = digits), format(x$ci["upper"], digits = digits)))
  if (any(is.finite(x$profile$ess)))
    cat(sprintf("  IS ESS over grid     : %.0f to %.0f (of %d)\n",
                min(x$profile$ess, na.rm = TRUE), max(x$profile$ess, na.rm = TRUE), x$n_samples))
  if (any(x$profile$convergence != 0, na.rm = TRUE))
    cat(sprintf("  Non-zero nlminb convergence codes at %d grid points\n",
                sum(x$profile$convergence != 0, na.rm = TRUE)))
  invisible(x)
}


##' @title Plot a DSGM profile likelihood
##' @param x A \code{profile_dsgm} object.
##' @param type \code{"lrs"} for the likelihood ratio statistic with the
##'   chi-squared cut-off, or \code{"loglik"} for the relative profile
##'   log-likelihood.
##' @param ... Not used.
##' @importFrom rlang .data
##' @method plot profile_dsgm
##' @export
plot.profile_dsgm <- function(x, type = c("lrs", "loglik"), ...) {
  type <- match.arg(type)
  df   <- x$profile[is.finite(x$profile$nll), ]
  sp   <- splinefun(df$internal, df$lrs, method = "natural")
  gi   <- seq(min(df$internal), max(df$internal), length.out = 200)
  tr   <- .dsgm_profile_transform(x$scale)
  crit <- qchisq(x$level, 1)
  fine <- data.frame(value = tr$from(gi), y = sp(gi))
  if (type == "loglik") { fine$y <- -fine$y / 2; df$y <- -df$lrs / 2; cut <- -crit / 2 }
  else                  { df$y <- df$lrs; cut <- crit }

  ylab <- if (type == "lrs") "Likelihood ratio statistic" else "Relative profile log-likelihood"
  ggplot2::ggplot(fine, ggplot2::aes(x = .data$value, y = .data$y)) +
    ggplot2::geom_line() +
    ggplot2::geom_point(data = df, ggplot2::aes(x = .data$value, y = .data$y), size = 1.2) +
    ggplot2::geom_hline(yintercept = cut, linetype = "dashed") +
    ggplot2::geom_vline(xintercept = x$ci[is.finite(x$ci)], linetype = "dotted") +
    ggplot2::geom_vline(xintercept = x$profile_max, colour = "grey40") +
    ggplot2::labs(x = x$which, y = ylab) +
    ggplot2::theme_minimal()
}
