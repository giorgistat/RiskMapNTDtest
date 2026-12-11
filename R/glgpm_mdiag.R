##' @title Compile and load the mdiag_glgpm TMB template on first use
##' @keywords internal
.load_mdiag_glgpm <- function(messages = TRUE) {
  if (isTRUE(.dsgm_cache$mdiag_glgpm_loaded)) return(invisible(NULL))
  cpp_file <- system.file("tmb/mdiag_glgpm.cpp", package = "RiskMapNTDtest")
  if (!file.exists(cpp_file))
    stop("TMB template not found: inst/tmb/mdiag_glgpm.cpp")
  if (messages)
    message("Compiling mdiag_glgpm TMB template (first use this session)...")
  TMB::compile(cpp_file, silent = !messages)
  dyn.load(TMB::dynlib(tools::file_path_sans_ext(cpp_file)))
  .dsgm_cache$mdiag_glgpm_loaded <- TRUE
  invisible(NULL)
}

## Build the TMB objective for a subset of rows of a prepared object.
## theta: full parameter vector (names as in .mdiag_par_names(p));
## fixed: names of the scalar parameters, or "all", to hold fixed.
##' @keywords internal
.mdiag_par_names <- function(p) {
  c(paste0("beta1_", seq_len(p)), paste0("beta2_", seq_len(p)),
    "alpha", "log_sigma1", "log_phi1", "log_sigma2", "log_phi2")
}

##' @keywords internal
.mdiag_make_obj <- function(prep, rows, theta, fixed = character(0)) {
  p  <- ncol(prep$X)
  l1 <- prep$loc_id[rows]
  u1 <- sort(unique(l1))
  u2 <- sort(unique(l1[prep$is_gold[rows] == 1]))
  dat <- list(y = prep$y[rows], n = prep$n[rows],
              is_gold = as.integer(prep$is_gold[rows]),
              X = prep$X[rows, , drop = FALSE],
              loc1 = as.integer(match(l1, u1) - 1L),
              loc2 = as.integer(ifelse(prep$is_gold[rows] == 1, match(l1, u2) - 1L, -1L)),
              D1 = as.matrix(dist(prep$coords_loc[u1, , drop = FALSE])),
              D2 = as.matrix(dist(prep$coords_loc[u2, , drop = FALSE])))
  pars <- list(beta1 = unname(theta[seq_len(p)]),
               beta2 = unname(theta[p + seq_len(p)]),
               alpha = unname(theta["alpha"]),
               log_sigma1 = unname(theta["log_sigma1"]),
               log_phi1 = unname(theta["log_phi1"]),
               log_sigma2 = unname(theta["log_sigma2"]),
               log_phi2 = unname(theta["log_phi2"]),
               S1 = numeric(length(u1)), S2 = numeric(length(u2)))
  if (identical(fixed, "all"))
    fixed <- c("beta1", "beta2", "alpha", "log_sigma1", "log_phi1",
               "log_sigma2", "log_phi2")
  map <- lapply(fixed, function(z) factor(rep(NA, length(pars[[z]]))))
  names(map) <- fixed
  obj <- TMB::MakeADFun(dat, pars, random = c("S1", "S2"), map = map,
                        DLL = "mdiag_glgpm", silent = TRUE)
  list(obj = obj, u1 = u1, u2 = u2)
}

## log(phi_2) used to turn S2 into a nugget: with phi_2 = 1e-6 (in the units of
## the coordinates) the correlation between distinct locations is exp(-d/1e-6),
## i.e. zero, so S2 is independent across locations (shared by surveys at the
## same location).
.mdiag_log_phi_nugget <- log(1e-6)

## Fit on a subset of rows; returns theta (full vector), opt and sdreport
##' @keywords internal
.mdiag_fit_rows <- function(prep, rows, theta0, fix_alpha = NULL, messages = TRUE,
                            mf_nugget = FALSE) {
  fixed <- character(0)
  if (!is.null(fix_alpha)) { theta0["alpha"] <- fix_alpha; fixed <- "alpha" }
  if (isTRUE(mf_nugget)) { theta0["log_phi2"] <- .mdiag_log_phi_nugget; fixed <- c(fixed, "log_phi2") }
  m <- .mdiag_make_obj(prep, rows, theta0, fixed)
  if (messages) message("Maximising the Laplace-approximate likelihood...")
  opt <- stats::nlminb(m$obj$par, m$obj$fn, m$obj$gr,
                       control = list(iter.max = 1000, eval.max = 2000,
                                      trace = if (messages) 10 else 0))
  sdr <- TMB::sdreport(m$obj)
  free  <- setdiff(.mdiag_par_names(ncol(prep$X)), fixed)
  theta <- theta0
  theta[free] <- opt$par
  V <- matrix(0, length(theta), length(theta), dimnames = list(names(theta), names(theta)))
  V[free, free] <- sdr$cov.fixed
  list(theta = theta, cov = V, opt = opt, sdr = sdr)
}

##' @title Joint geostatistical model for a gold-standard and an alternative diagnostic
##'
##' @description
##' Fits Case I of the multiple-diagnostic geostatistical framework of
##' Amoah, Diggle and Giorgi (2020), where prevalence for a gold-standard
##' diagnostic is predicted using data from a low-cost, possibly biased,
##' alternative test:
##' \deqn{\mathrm{logit}\, p_1(x) = d(x)^\top \beta_1 + S_1(x)}
##' \deqn{\mathrm{logit}\, p_2(x) = d(x)^\top \beta_2 + \alpha\, \mathrm{logit}\, p_1(x) + S_2(x)}
##' where \eqn{p_1} is the prevalence for the alternative test,
##' \eqn{p_2} the prevalence for the gold standard, and \eqn{S_1}, \eqn{S_2}
##' independent zero-mean Gaussian processes with exponential correlation
##' \eqn{\sigma_k^2 \exp(-u/\phi_k)}. Setting \eqn{\alpha = 0} gives
##' independence between the two diagnostics.
##'
##' Parameters are estimated by maximising the Laplace approximation to the
##' likelihood (TMB), rather than by Monte Carlo maximum likelihood as in
##' the original paper. A nugget can replace S_2 (see \code{mf_nugget}).
##'
##' @param formula Formula with the number of positives on the left-hand side
##'   and covariates on the right (e.g. \code{Positive ~ 1}). The same
##'   covariates enter both linear predictors, with separate coefficients.
##' @param data An \code{sf} object (or a data frame with \code{crs} and
##'   coordinates in the \code{geometry}).
##' @param den Unquoted name of the column with the number examined.
##' @param diagnostic Unquoted name of the column identifying the diagnostic.
##' @param gold Value of \code{diagnostic} identifying the gold standard;
##'   all other values are treated as the alternative test.
##' @param convert_to_crs Optional EPSG code to reproject the data to.
##' @param scale_to_km Logical; divide coordinates by 1000. Set to
##'   \code{FALSE} if the coordinates are already in km.
##' @param par0 Optional named list of starting values with elements
##'   \code{beta1}, \code{beta2}, \code{alpha}, \code{sigma2_1},
##'   \code{phi_1}, \code{sigma2_2}, \code{phi_2}.
##' @param fix_alpha Optional value at which to fix \eqn{\alpha}
##'   (e.g. 0 for the independence model).
##' @param mf_nugget Logical; if \code{TRUE}, \eqn{S_2} is replaced by a
##'   nugget, i.e. independent zero-mean Gaussian effects with variance
##'   \eqn{\sigma_2^2} at the gold-standard locations (\eqn{\phi_2} is not
##'   estimated). Default \code{FALSE}.
##' @param messages Logical; print progress.
##'
##' @return An object of class \code{c("RiskMapNTDtest_mdiag", "RiskMapNTDtest")}
##'   that can be passed to \code{\link{summary}}, \code{\link{coef}} and,
##'   inside a named list, to \code{\link{assess_pp}}.
##'
##' @references Amoah, B., Diggle, P. J. and Giorgi, E. (2020). A geostatistical
##'   framework for combining spatially referenced disease prevalence data
##'   from multiple diagnostics. \emph{Biometrics}, 76(1), 158--170.
##'   \doi{10.1111/biom.13142}
##'
##' @importFrom sf st_transform st_coordinates st_geometry st_as_text st_drop_geometry
##' @export
##' @author Emanuele Giorgi
glgpm_mdiag <- function(formula, data, den, diagnostic, gold,
                        convert_to_crs = NULL, scale_to_km = TRUE,
                        par0 = NULL, fix_alpha = NULL, mf_nugget = FALSE,
                        messages = TRUE) {
  if (!inherits(data, "sf")) stop("'data' must be an sf object")
  den_name  <- deparse(substitute(den))
  diag_name <- deparse(substitute(diagnostic))
  if (!den_name %in% names(data))  stop("'den' column not found: ", den_name)
  if (!diag_name %in% names(data)) stop("'diagnostic' column not found: ", diag_name)
  if (!is.null(convert_to_crs)) data <- sf::st_transform(data, crs = convert_to_crs)

  df <- sf::st_drop_geometry(data)
  mf <- stats::model.frame(formula, df, na.action = stats::na.fail)
  y  <- stats::model.response(mf)
  X  <- stats::model.matrix(formula, mf)
  n  <- df[[den_name]]
  if (any(n <= 0) || any(y > n) || any(y < 0)) stop("need 0 <= y <= den and den > 0")
  is_gold <- as.integer(df[[diag_name]] == gold)
  if (!any(is_gold == 1)) stop("no rows with ", diag_name, " == ", gold)
  if (all(is_gold == 1))  stop("no rows for the alternative diagnostic")

  .load_mdiag_glgpm(messages)
  prep <- .mdiag_prep(data, y, n, is_gold, X, scale_to_km)
  p    <- ncol(X)

  emp <- function(g) stats::qlogis(sum(y[is_gold == g]) / sum(n[is_gold == g]))
  pn  <- .mdiag_par_names(p)
  theta0 <- stats::setNames(numeric(length(pn)), pn)
  theta0["beta1_1"] <- emp(0); theta0["beta2_1"] <- emp(1) - emp(0)
  theta0["alpha"] <- 1
  dmed <- stats::median(dist(prep$coords_loc))
  theta0[c("log_sigma1", "log_phi1", "log_sigma2", "log_phi2")] <-
    c(0, log(dmed / 10), log(0.5), log(dmed / 10))
  if (!is.null(par0)) {
    theta0[seq_len(p)] <- par0$beta1
    theta0[p + seq_len(p)] <- par0$beta2
    theta0["alpha"] <- par0$alpha
    theta0[c("log_sigma1", "log_phi1", "log_sigma2", "log_phi2")] <-
      c(0.5 * log(par0$sigma2_1), log(par0$phi_1), 0.5 * log(par0$sigma2_2), log(par0$phi_2))
  }

  fit <- .mdiag_fit_rows(prep, seq_along(y), theta0, fix_alpha, messages, mf_nugget)
  if (fit$opt$convergence != 0) warning("nlminb: ", fit$opt$message)

  out <- list(formula = formula, data_sf = data, D = X, y = y, units_m = n,
              is_gold = is_gold, gold = gold, den_name = den_name,
              diag_name = diag_name, scale_to_km = scale_to_km,
              fix_alpha = fix_alpha, mf_nugget = mf_nugget,
              theta = fit$theta, cov = fit$cov,
              par_hat = .mdiag_par_list(fit$theta, colnames(X)),
              log.lik = -fit$opt$objective, opt = fit$opt,
              family = "mdiag_glgpm", call = match.call())
  class(out) <- c("RiskMapNTDtest_mdiag", "RiskMapNTDtest")
  out
}

##' @keywords internal
.mdiag_prep <- function(data_sf, y, n, is_gold, X, scale_to_km) {
  geom_txt <- sf::st_as_text(sf::st_geometry(data_sf))
  loc_id   <- match(geom_txt, unique(geom_txt))
  xy <- sf::st_coordinates(data_sf)[, 1:2, drop = FALSE]
  if (scale_to_km) xy <- xy / 1000
  list(y = y, n = n, is_gold = is_gold, X = X, loc_id = loc_id,
       coords_loc = xy[!duplicated(loc_id), , drop = FALSE])
}

##' @keywords internal
.mdiag_par_list <- function(theta, xnames) {
  p <- length(xnames)
  list(beta1 = stats::setNames(unname(theta[seq_len(p)]), xnames),
       beta2 = stats::setNames(unname(theta[p + seq_len(p)]), xnames),
       alpha = unname(theta["alpha"]),
       sigma2_1 = unname(exp(2 * theta["log_sigma1"])),
       phi_1 = unname(exp(theta["log_phi1"])),
       sigma2_2 = unname(exp(2 * theta["log_sigma2"])),
       phi_2 = unname(exp(theta["log_phi2"])))
}

##' @title Coefficients of a multiple-diagnostic geostatistical model
##' @param object Output of \code{\link{glgpm_mdiag}}.
##' @param ... Not used.
##' @return A named list of point estimates.
##' @method coef RiskMapNTDtest_mdiag
##' @export
coef.RiskMapNTDtest_mdiag <- function(object, ...) object$par_hat

##' @title Summary of a multiple-diagnostic geostatistical model
##' @param object Output of \code{\link{glgpm_mdiag}}.
##' @param ... Not used.
##' @param conf_level Confidence level for the intervals.
##' @method summary RiskMapNTDtest_mdiag
##' @export
summary.RiskMapNTDtest_mdiag <- function(object, ..., conf_level = 0.95) {
  z  <- stats::qnorm(1 - (1 - conf_level) / 2)
  th <- object$theta; se <- sqrt(pmax(diag(object$cov), 0))
  p  <- ncol(object$D); xn <- colnames(object$D)
  row <- function(i, tr = identity, k = 1)
    c(tr(k * th[i]), tr(k * (th[i] - z * se[i])), tr(k * (th[i] + z * se[i])))
  tab <- rbind(
    do.call(rbind, lapply(seq_len(p), function(j) row(j))),
    do.call(rbind, lapply(seq_len(p), function(j) row(p + j))),
    row("alpha"),
    row("log_sigma1", exp, 2), row("log_phi1", exp),
    row("log_sigma2", exp, 2), row("log_phi2", exp))
  rownames(tab) <- c(paste0("Alternative: ", xn), paste0("Gold standard: ", xn),
                     "alpha", "sigma2 (alternative)", "phi (alternative)",
                     "sigma2 (gold standard)", "phi (gold standard)")
  colnames(tab) <- c("Estimate", "Lower", "Upper")
  if (!is.null(object$fix_alpha)) tab["alpha", 2:3] <- NA
  if (isTRUE(object$mf_nugget)) tab["phi (gold standard)", ] <- NA
  out <- list(table = tab, log.lik = object$log.lik, gold = object$gold,
              conf_level = conf_level, convergence = object$opt$convergence)
  class(out) <- "summary.RiskMapNTDtest_mdiag"
  out
}

##' @method print summary.RiskMapNTDtest_mdiag
##' @export
print.summary.RiskMapNTDtest_mdiag <- function(x, ...) {
  cat("Joint geostatistical model for multiple diagnostics (Amoah et al., 2020)\n")
  cat("Gold standard:", x$gold, "\n\n")
  print(round(x$table, 4))
  cat(sprintf("\nLog-likelihood (Laplace): %.3f\n", x$log.lik))
  if (x$convergence != 0) cat("Warning: optimiser did not report convergence\n")
  invisible(x)
}

## Cross-validation for glgpm_mdiag fits, called from assess_pp().
## Returns list(model = <entry for out$model>, test_set = list of sf).
##' @keywords internal
.assess_mdiag_glgpm <- function(fit0, splits, keep_par_fixed, n_draw,
                                get_CRPS, get_SCRPS, get_AnPIT, messages) {
  .load_mdiag_glgpm(messages)
  prep  <- .mdiag_prep(fit0$data_sf, fit0$y, fit0$units_m, fit0$is_gold,
                       fit0$D, fit0$scale_to_km)
  u_val <- seq(0, 1, length.out = 1000)
  n_iter <- length(splits)
  CRPS <- SCRPS <- AnPIT <- AnPIT_gold <- AnPIT_alt <- vector("list", n_iter)
  test_set <- vector("list", n_iter)

  expcor <- function(A, B, phi) {
    d <- sqrt(pmax(outer(rowSums(A^2), rowSums(B^2), "+") - 2 * A %*% t(B), 0))
    exp(-d / phi)
  }
  # Conditional simulation of S at test locations given S at training locations.
  # Held-out locations very close to training locations have conditional
  # variance close to zero, so C can be numerically indefinite: it is
  # symmetrised and factorised by eigendecomposition with negative eigenvalues
  # set to zero, rather than by Cholesky.
  krige <- function(S_tr, loc_tr, loc_te, sigma, phi) {
    A_tr <- prep$coords_loc[loc_tr, , drop = FALSE]
    A_te <- prep$coords_loc[loc_te, , drop = FALSE]
    R_x  <- expcor(A_te, A_tr, phi)
    R_tr <- expcor(A_tr, A_tr, phi)
    diag(R_tr) <- diag(R_tr) + 1e-8
    U_tr <- chol(R_tr)
    W    <- t(backsolve(U_tr, forwardsolve(t(U_tr), t(R_x))))   # R_x R_tr^{-1}
    C    <- sigma^2 * (expcor(A_te, A_te, phi) - W %*% t(R_x))
    C    <- (C + t(C)) / 2
    ev   <- eigen(C, symmetric = TRUE)
    L    <- ev$vectors %*% diag(sqrt(pmax(ev$values, 0)), nrow(C))
    W %*% S_tr + L %*% matrix(stats::rnorm(nrow(C) * ncol(S_tr)), nrow(C))
  }
  npit <- function(y, Fk) {
    F_y1 <- if (y == 0) 0 else Fk[y]; F_y <- Fk[y + 1]
    ifelse(u_val <= F_y1, 0, ifelse(u_val <= F_y, (u_val - F_y1) / (F_y - F_y1), 1))
  }
  crps_d <- function(y, Fk) sum((Fk - as.numeric((seq_along(Fk) - 1) >= y))^2)
  # E|Y - Y'| / 2 for Y, Y' iid with cdf Fk, i.e. sum F(1 - F)
  exp_crps_d <- function(Fk) sum(Fk * (1 - Fk))

  for (i in seq_len(n_iter)) {
    in_id <- splits[[i]]$in_id; out_id <- splits[[i]]$out_id
    test_set[[i]] <- fit0$data_sf[out_id, ]
    theta <- fit0$theta
    if (!keep_par_fixed) {
      if (messages) message("\nRe-estimating model for subset ", i)
      theta <- .mdiag_fit_rows(prep, in_id, theta, fit0$fix_alpha, messages = FALSE,
                               mf_nugget = isTRUE(fit0$mf_nugget))$theta
    }
    if (messages) message("Spatial prediction for subset ", i)
    pl <- .mdiag_par_list(theta, colnames(fit0$D))

    # Laplace approximation to [S1, S2 | training data], parameters fixed
    m <- .mdiag_make_obj(prep, in_id, theta, fixed = "all")
    m$obj$fn(m$obj$par)
    rnd  <- m$obj$env$random
    lp   <- m$obj$env$last.par
    H    <- as.matrix(m$obj$env$spHess(lp, random = TRUE))
    U    <- chol(H)
    draws <- lp[rnd] + backsolve(U, matrix(stats::rnorm(length(rnd) * n_draw), length(rnd)))
    n1 <- length(m$u1)
    S1_tr <- draws[seq_len(n1), , drop = FALSE]
    S2_tr <- draws[-seq_len(n1), , drop = FALSE]

    te1 <- sort(unique(prep$loc_id[out_id]))
    te2 <- sort(unique(prep$loc_id[out_id][prep$is_gold[out_id] == 1]))
    S1_te <- krige(S1_tr, m$u1, te1, sqrt(pl$sigma2_1), pl$phi_1)
    S2_te <- if (length(te2) > 0)
      krige(S2_tr, m$u2, te2, sqrt(pl$sigma2_2), pl$phi_2) else NULL

    n_pred <- length(out_id)
    curves <- matrix(NA_real_, length(u_val), n_pred)
    crps <- scrps <- numeric(n_pred)
    for (j in seq_len(n_pred)) {
      r    <- out_id[j]
      xr   <- prep$X[r, ]
      eta1 <- sum(xr * pl$beta1) + S1_te[match(prep$loc_id[r], te1), ]
      eta  <- if (prep$is_gold[r] == 1)
        sum(xr * pl$beta2) + pl$alpha * eta1 + S2_te[match(prep$loc_id[r], te2), ] else eta1
      pr <- stats::plogis(eta)
      nn <- prep$n[r]; yy <- prep$y[r]
      pk <- rowMeans(vapply(pr, function(pp) stats::dbinom(0:nn, nn, pp), numeric(nn + 1)))
      Fk <- cumsum(pk)
      crps[j] <- crps_d(yy, Fk)
      if (get_SCRPS) {
        ey <- exp_crps_d(Fk)
        scrps[j] <- -0.5 * (1 + crps[j] / ey + log(2 * abs(ey)))
      }
      if (get_AnPIT) curves[, j] <- npit(yy, Fk)
    }
    if (get_CRPS)  CRPS[[i]]  <- crps
    if (get_SCRPS) SCRPS[[i]] <- scrps
    if (get_AnPIT) {
      g <- prep$is_gold[out_id] == 1
      AnPIT[[i]]      <- rowMeans(curves)
      AnPIT_gold[[i]] <- if (any(g))  rowMeans(curves[, g,  drop = FALSE]) else rep(NA_real_, length(u_val))
      AnPIT_alt[[i]]  <- if (any(!g)) rowMeans(curves[, !g, drop = FALSE]) else rep(NA_real_, length(u_val))
    }
  }

  res <- list(score = list())
  if (get_CRPS)  res$score$CRPS  <- CRPS
  if (get_SCRPS) res$score$SCRPS <- SCRPS
  if (get_AnPIT) {
    res$AnPIT <- AnPIT; res$AnPIT_gold <- AnPIT_gold; res$AnPIT_alt <- AnPIT_alt
  }
  list(model = res, test_set = test_set)
}
