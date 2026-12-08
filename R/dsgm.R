detect_stan_backend <- function(messages = TRUE) {
  if (requireNamespace("cmdstanr", quietly = TRUE)) {
    ok <- tryCatch({ cmdstanr::cmdstan_version(); TRUE }, error = function(e) FALSE)
    if (ok) {
      if (messages) message("Using cmdstanr backend")
      return("cmdstanr")
    }
  }
  if (requireNamespace("rstan", quietly = TRUE)) {
    if (messages) message("Using rstan backend (cmdstanr unavailable)")
    return("rstan")
  }
  stop("Neither rstan nor cmdstanr is available. Install cmdstanr for persistent caching across sessions.")
}


##' @title Compile and cache a Stan model
##' @keywords internal
get_stan_model <- function(model = c("sth", "lf"), backend = NULL,
                           messages = TRUE) {
  model <- match.arg(model)

  cache_model   <- paste0("stan_model_",   model)
  cache_backend <- paste0("stan_backend_", model)

  if (is.null(backend)) {
    if (!is.null(.dsgm_cache[[cache_backend]])) {
      backend <- .dsgm_cache[[cache_backend]]
    } else {
      backend <- detect_stan_backend(messages = messages)
    }
  }

  if (!is.null(.dsgm_cache[[cache_model]]) &&
      identical(.dsgm_cache[[cache_backend]], backend)) {
    if (messages) message("Using cached Stan model (", model, ")")
    return(list(model = .dsgm_cache[[cache_model]], backend = backend))
  }

  stan_file <- switch(model,
                      sth = system.file("stan/dsgm_spatial.stan", package = "RiskMapNTDtest"),
                      lf  = system.file("stan/dsgm_mdiag.stan",   package = "RiskMapNTDtest")
  )
  if (!file.exists(stan_file))
    stop("Stan model file not found: ", basename(stan_file))

  cache_dir <- tools::R_user_dir("RiskMapNTDtest", "cache")
  if (!dir.exists(cache_dir)) dir.create(cache_dir, recursive = TRUE)

  if (backend == "rstan") {
    cached_stan <- file.path(cache_dir, basename(stan_file))
    if (!file.exists(cached_stan) ||
        file.mtime(stan_file) > file.mtime(cached_stan)) {
      file.copy(stan_file, cached_stan, overwrite = TRUE)
    }
    rds_path <- sub("\\.stan$", ".rds", cached_stan)
    if (file.exists(rds_path)) {
      if (messages) message("Loading pre-compiled rstan model (", model, ")")
      compiled <- rstan::stan_model(file = cached_stan,
                                    model_name = paste0("dsgm_", model),
                                    verbose = FALSE, auto_write = TRUE)
    } else {
      if (messages) message("Compiling Stan model '", basename(stan_file), "'...")
      compiled <- rstan::stan_model(file = cached_stan,
                                    model_name = paste0("dsgm_", model),
                                    verbose = FALSE, auto_write = TRUE)
      if (messages) message("  Saved to: ", rds_path)
    }
  } else {
    exe_path <- file.path(cache_dir,
                          paste0("dsgm_", model,
                                 if (.Platform$OS.type == "windows") ".exe" else ""))
    exe_is_fresh <- file.exists(exe_path) &&
      file.mtime(exe_path) >= file.mtime(stan_file)
    if (exe_is_fresh) {
      if (messages) message("Loading pre-compiled cmdstanr model (", model, ")")
      compiled <- cmdstanr::cmdstan_model(stan_file = stan_file,
                                          exe_file  = exe_path,
                                          compile   = FALSE)
    } else {
      if (messages) message("Compiling Stan model '", basename(stan_file), "'...")
      compiled <- cmdstanr::cmdstan_model(stan_file = stan_file,
                                          exe_file  = exe_path,
                                          compile   = TRUE)
      if (messages) message("  Saved to: ", exe_path)
    }
  }

  .dsgm_cache[[cache_model]]   <- compiled
  .dsgm_cache[[cache_backend]] <- backend
  if (messages) message("Stan model ready (", model, ")")
  return(list(model = compiled, backend = backend))
}


# =============================================================================
# Internal Stan dispatch helpers
# =============================================================================

.run_stan <- function(stan_model, backend, stan_data,
                      n_samples, n_warmup, n_chains, n_cores,
                      adapt_delta, max_treedepth, messages) {
  if (backend == "rstan") {
    rstan::sampling(
      stan_model,
      data    = stan_data,
      iter    = n_samples + n_warmup,
      warmup  = n_warmup,
      chains  = n_chains,
      cores   = n_cores,
      control = list(adapt_delta = adapt_delta,
                     max_treedepth = max_treedepth),
      refresh = ifelse(messages, max(1, (n_samples + n_warmup) %/% 10), 0),
      show_messages = messages,
      verbose       = messages
    )
  } else {
    stan_model$sample(
      data            = stan_data,
      iter_warmup     = n_warmup,
      iter_sampling   = n_samples,
      chains          = n_chains,
      parallel_chains = n_cores,
      adapt_delta     = adapt_delta,
      max_treedepth   = max_treedepth,
      refresh = ifelse(messages, max(1, (n_samples + n_warmup) %/% 10), 0),
      show_messages   = messages,
      show_exceptions = messages
    )
  }
}

.extract_S <- function(fit, backend, messages) {
  if (backend == "rstan") {
    S <- rstan::extract(fit, pars = "S")$S
    if (messages) {
      n_div <- sum(rstan::get_num_divergent(fit))
      n_mtr <- sum(rstan::get_num_max_treedepth(fit))
      message(sprintf("Extracted %d samples (%d locations) | divergent: %d | max-treedepth: %d",
                      nrow(S), ncol(S), n_div, n_mtr))
      if (n_div > 0) warning("Divergent transitions detected. Consider increasing adapt_delta.")
    }
  } else {
    S <- fit$draws("S", format = "matrix")
    if (messages) {
      diag  <- fit$diagnostic_summary()
      n_div <- sum(diag$num_divergent)
      n_mtr <- sum(diag$num_max_treedepth)
      message(sprintf("Extracted %d samples (%d locations) | divergent: %d | max-treedepth: %d",
                      nrow(S), ncol(S), n_div, n_mtr))
      if (n_div > 0) warning("Divergent transitions detected. Consider increasing adapt_delta.")
    }
  }
  S
}


# =============================================================================
# Stan samplers
# =============================================================================

##' @title Sample spatial process for the LF multi-diagnostic model
##' @keywords internal
sample_spatial_process_stan_lf <- function(y_counts,
                                           units_m,
                                           which_diag,
                                           D,
                                           coords,
                                           ID_coords,
                                           par,
                                           mda_impact    = NULL,
                                           worm_family   = 0L,      # <-- NEW
                                           mating        = 0L,
                                           p_f           = 0.5,
                                           n_samples     = 1000,
                                           n_warmup      = 1000,
                                           n_chains      = 4,
                                           n_cores       = 4,
                                           adapt_delta   = 0.8,
                                           max_treedepth = 10,
                                           backend       = NULL,
                                           messages      = TRUE) {

  n     <- length(y_counts)
  n_loc <- nrow(coords)
  p     <- ncol(D)

  if (is.null(mda_impact)) mda_impact <- rep(1.0, n)
  use_mda_flag <- as.integer(!all(mda_impact == 1.0))

  worm_family_int <- as.integer(worm_family)

  # omega is unused when worm_family == 1, but Stan still validates it as
  # <lower=0>, so Inf (or a non-finite par$k) must not be passed through.
  omega_val <- if (worm_family_int == 1L || !is.finite(par$k)) 1.0 else par$k

  stan_data <- list(
    n           = n,
    n_loc       = n_loc,
    p           = p,
    y           = as.integer(y_counts),
    units_m     = as.integer(units_m),
    is_mf       = as.integer(which_diag),
    ID_coords   = as.integer(ID_coords),
    D_mat       = as.matrix(dist(coords)),
    eta_fixed   = as.numeric(D %*% par$beta),
    mda_impact  = as.numeric(mda_impact),
    use_mda     = use_mda_flag,
    worm_family = worm_family_int,     # <-- NEW
    omega       = omega_val,           # <-- guarded
    alpha       = par$rho,
    gamma_sens  = par$gamma_sens,
    mating      = as.integer(mating),
    p_f         = as.numeric(p_f),
    sigma2      = par$sigma2,
    phi         = par$phi
  )

  mod     <- get_stan_model(model = "lf", backend = backend, messages = messages)
  backend <- mod$backend

  if (messages)
    message(sprintf("Sampling %d iter (%d warmup), %d chain(s) [lf_mdiag, worm=%s]...",
                    n_samples + n_warmup, n_warmup, n_chains,
                    ifelse(worm_family_int == 1L, "poisson", "negbin")))

  fit       <- .run_stan(mod$model, backend, stan_data,
                         n_samples, n_warmup, n_chains, n_cores,
                         adapt_delta, max_treedepth, messages)
  S_samples <- .extract_S(fit, backend, messages)

  result <- list(S_samples = S_samples, stan_fit = fit,
                 n_samples = nrow(S_samples), n_loc = n_loc,
                 coords = coords, par = par, backend = backend)
  class(result) <- "dsgm_spatial_samples"
  result
}


# =============================================================================
# Utility functions for spatial samples
# =============================================================================

##' @title Thin spatial process samples
##' @keywords internal
thin_spatial_samples <- function(spatial_samples, thin = 10) {
  keep <- seq(1, nrow(spatial_samples$S_samples), by = thin)
  spatial_samples$S_samples <- spatial_samples$S_samples[keep, , drop = FALSE]
  spatial_samples$n_samples  <- nrow(spatial_samples$S_samples)
  spatial_samples
}

##' @title Effective sample size for spatial process
##' @keywords internal
compute_spatial_ess <- function(spatial_samples) {
  if (!requireNamespace("coda", quietly = TRUE))
    stop("Package 'coda' is required for ESS calculation")
  sapply(seq_len(spatial_samples$n_loc), function(i)
    coda::effectiveSize(coda::as.mcmc(spatial_samples$S_samples[, i])))
}

##' @title Print method for dsgm_spatial_samples
##' @keywords internal
print.dsgm_spatial_samples <- function(x, ...) {
  cat("DSGM Spatial Process Samples\n")
  cat(sprintf("  Samples   : %d\n", x$n_samples))
  cat(sprintf("  Locations : %d\n", x$n_loc))
  cat(sprintf("  Matrix    : %d x %d\n", nrow(x$S_samples), ncol(x$S_samples)))
  if (requireNamespace("coda", quietly = TRUE)) {
    ess <- compute_spatial_ess(x)
    cat(sprintf("  ESS       : %.0f - %.0f  (median %.0f)\n",
                min(ess), max(ess), median(ess)))
  }
  invisible(x)
}


# =============================================================================
# dsgm_initial_value  —  now accepts vary_k and omega1_start
# =============================================================================

##' @title Compute initial parameter values for the STH model
##' @param vary_k Logical; if TRUE, include omega1 (slope of log(omega) on
##'   log(mu_W)) in the simplified NLL optimisation.
##' @param omega1_start Starting value for omega1 when vary_k = TRUE.
##' @keywords internal
dsgm_initial_value <- function(y_prev, intensity_data, D, coords, ID_coords,
                               int_mat, survey_times_data, mda_times,
                               penalty, fix_alpha_W, fix_gamma_W,
                               vary_k = FALSE, omega1_start = 0.5,
                               intensity_family = 0L,
                               std_factor = NULL, cov_offset = NULL,
                               egg_overdisp = FALSE, fix_nu = NULL,
                               w_max = 60L, mating = FALSE, p_f = 0.5,
                               start_pars, messages) {

  n <- length(y_prev)
  p <- ncol(D)
  if (is.null(std_factor)) std_factor <- rep(1, n)
  if (is.null(cov_offset)) cov_offset <- rep(0, n)
  est_nu <- isTRUE(egg_overdisp) && is.null(fix_nu)

  .pen <- function(alpha_W, gamma_W, rho, nu = NULL) {
    pen <- 0
    if (est_nu && !is.null(penalty$nu_mean) && !is.null(penalty$nu_sd)) {
      d <- log(nu) - penalty$nu_mean
      pen <- pen + 0.5 * d^2 / penalty$nu_sd^2
    }
    if (!is.null(penalty)) {
      if (is.null(fix_alpha_W)) {
        if (is.function(penalty$alpha))
          pen <- pen + penalty$alpha(alpha_W)
        else if (!is.null(penalty$alpha_param1))
          pen <- pen - (penalty$alpha_param1 - 1) * log(alpha_W) -
            (penalty$alpha_param2 - 1) * log(1 - alpha_W)
      }
      if (is.null(fix_gamma_W)) {
        if (is.function(penalty$gamma)) {
          pen <- pen + penalty$gamma(gamma_W)
        } else if (!is.null(penalty$gamma_type)) {
          if (penalty$gamma_type == "gamma")
            pen <- pen - (penalty$gamma_shape - 1) * log(gamma_W) + penalty$gamma_rate * gamma_W
          else if (penalty$gamma_type == "lognormal") {
            d <- log(gamma_W) - penalty$gamma_mean
            pen <- pen + 0.5 * d^2 / penalty$gamma_sd^2
          } else {
            d <- gamma_W - penalty$gamma_mean
            pen <- pen + 0.5 * d^2 / penalty$gamma_sd^2
          }
        } else if (!is.null(penalty$gamma_shape)) {
          pen <- pen - (penalty$gamma_shape - 1) * log(gamma_W) + penalty$gamma_rate * gamma_W
        } else if (!is.null(penalty$gamma_mean)) {
          d <- gamma_W - penalty$gamma_mean
          pen <- pen + 0.5 * d^2 / penalty$gamma_sd^2
        }
      }
    }
    if (!is.null(penalty$rho_type)) {
      if (penalty$rho_type == "gamma") {
        # same parameterisation as convert_penalty_to_tmb(): mean and sd
        r_shape <- if (!is.null(penalty$rho_shape)) penalty$rho_shape
                   else (penalty$rho_mean / penalty$rho_sd)^2
        r_rate  <- if (!is.null(penalty$rho_rate)) penalty$rho_rate
                   else penalty$rho_mean / penalty$rho_sd^2
        pen <- pen - (r_shape - 1) * log(rho) + r_rate * rho
      } else if (penalty$rho_type == "normal") {
        d <- rho - penalty$rho_mean
        pen <- pen + 0.5 * d^2 / penalty$rho_sd^2
      } else if (penalty$rho_type == "lognormal") {
        d <- log(rho) - penalty$rho_mean
        pen <- pen + 0.5 * d^2 / penalty$rho_sd^2
      }
    }

    pen
  }


  # The MDA effect depends only on (survey time, MDA history), so evaluate the
  # slow R-level compute_mda_effect() once per unique combination (exact).
  mda_key <- do.call(paste, c(list(sprintf("%a", as.numeric(survey_times_data))),
                              lapply(seq_len(ncol(int_mat)),
                                     function(j) sprintf("%a", as.numeric(int_mat[, j]))),
                              sep = "|"))
  mda_first <- !duplicated(mda_key)
  mda_map   <- match(mda_key, mda_key[mda_first])
  st_u      <- survey_times_data[mda_first]
  im_u      <- int_mat[mda_first, , drop = FALSE]

  nll <- function(par) {
    beta    <- par[1:p]
    k       <- exp(par[p + 1])
    rho     <- exp(par[p + 2])
    idx     <- p + 3
    # NB: plain local assignment. The previous `idx <<- idx + 1` wrote to the
    # global environment, so gamma_W was read from the alpha_W slot and omega1
    # from the gamma_W slot whenever alpha_W was estimated.
    if (is.null(fix_alpha_W)) { alpha_W <- plogis(par[idx]); idx <- idx + 1 } else alpha_W <- fix_alpha_W
    if (is.null(fix_gamma_W)) { gamma_W <- exp(par[idx]);    idx <- idx + 1 } else gamma_W <- fix_gamma_W
    # egg-output shape: estimated, fixed, or Inf (Poisson egg layer)
    nu_val <- if (est_nu) exp(par[idx]) else if (isTRUE(egg_overdisp)) fix_nu else Inf
    inv_nu <- if (is.finite(nu_val)) 1 / nu_val else 0
    # omega1 slope (only estimated when vary_k = TRUE)
    # omega1 is held at its starting value: without S, mu_W varies only through
    # the MDA effect, so log_k and omega1 lie on a ridge and both diverge.
    omega1  <- if (vary_k) o1_0 else 0.0

    mu_star <- as.numeric(exp(D %*% beta + cov_offset)) *
      compute_mda_effect(st_u, mda_times, im_u,
                         alpha_W, gamma_W, kappa = 1)[mda_map]

    # Per-observation k when vary_k = TRUE
    k_vec <- if (vary_k) {
      pmax(exp(log(k) + omega1 * log(mu_star + 1e-10)), 1e-6)
    } else {
      rep(k, n)
    }

    rho_v <- rho / std_factor            # detection rate per worm in the sample
    pr_raw <- .sth_egg_layer(mu_star, k_vec, rho_v, nu = nu_val, w_max = w_max,
                             mating = mating, p_f = p_f)$prev
    pr <- pmax(pmin(pr_raw, 1 - 1e-10), 1e-10)

    ll <- sum(log(1 - pr[y_prev == 0])) + sum(log(pr[y_prev == 1]))

    pos    <- which(y_prev == 1)
    mu_pos <- mu_star[pos]; k_pos <- k_vec[pos]; rv_pos <- rho_v[pos]
    # intensity terms mirror src/dsgm_tmb.cpp exactly (same clamps)
    pr_pos <- pmax(pr_raw[pos], 1e-10)

    mu_C  <- rv_pos * mu_pos / pr_pos
    s2_C  <- pmax((rv_pos * mu_pos * (1 + rv_pos)) / pr_pos +
                    (rv_pos^2 * mu_pos^2 / pr_pos) * (1 / k_pos + 1 - 1 / pr_pos) +
                    rv_pos^2 * inv_nu * (mu_pos + mu_pos^2 / k_pos + mu_pos^2) / pr_pos,
                  1e-6)
    mu_C1 <- pmax(mu_C - 1, 0.1)

    if (intensity_family == 2L) {
      # Exact: log P(C = c | C > 0) by the finite sum over W
      li <- .sth_pos_lpmf(intensity_data, mu_pos, k_pos, rv_pos,
                          nu = nu_val, w_max = w_max, mating = mating, p_f = p_f)
    } else if (intensity_family == 0L) {
      # Shifted Gamma: C - 1 ~ Gamma. The old dgamma() call returned +/-Inf
      # whenever C = 1 (C - 1 = 0), which was then set to -1e10 and made the
      # whole objective flat at 1e10.
      kC <- pmax(mu_C1^2 / s2_C, 1e-6)
      tC <- pmax(s2_C / mu_C1,   1e-6)
      ys <- pmax(intensity_data - 1, 0)
      li <- (kC - 1) * log(ys + 1e-10) - ys / tC - kC * log(tC) - lgamma(kC)
    } else {
      # Shifted NegBin2: C - 1 ~ NB2(mu_C1, phi_C)
      phiC <- pmax(mu_C1^2 / pmax(s2_C - mu_C1, 1e-6), 1e-4)
      cs   <- intensity_data - 1
      li   <- lgamma(cs + phiC) - lgamma(phiC) - lgamma(cs + 1) +
        phiC * (log(phiC) - log(phiC + mu_C1)) + cs * (log(mu_C1) - log(phiC + mu_C1))
    }
    ll <- ll + sum(li)

    nll <- -(ll - .pen(alpha_W, gamma_W, rho, nu_val))
    if (!is.finite(nll) || nll > 1e10) 1e10 else nll
  }

  mc1 <- mean(intensity_data - 1, na.rm = TRUE)
  vc1 <- var(intensity_data - 1,  na.rm = TRUE)
  k0   <- if (!is.null(start_pars$k)) start_pars$k else
    if (!is.na(vc1) && vc1 > 0 && mc1 > 0) max(mc1^2 / vc1, 0.1) else 0.5
  # rho is on the standardised scale (e.g. EPG per worm), so start it where
  # the detection rate per worm in the sample, rho / v, equals one
  rho0 <- if (!is.null(start_pars$rho))     start_pars$rho     else stats::median(std_factor)
  aW0  <- if (!is.null(start_pars$alpha_W)) start_pars$alpha_W else 0.5
  gW0  <- if (!is.null(start_pars$gamma_W)) start_pars$gamma_W else 2.0
  o1_0 <- if (!is.null(start_pars$omega1))  start_pars$omega1  else omega1_start
  nu0  <- if (!is.null(start_pars$nu))      start_pars$nu      else 1.0
  b0   <- if (!is.null(start_pars$beta)) start_pars$beta else {
    b <- rep(0, p)
    b[1] <- log(max(mean(y_prev) * mean(intensity_data, na.rm = TRUE), 1)) -
      mean(cov_offset); b }

  par0 <- c(b0, log(k0), log(rho0))
  if (is.null(fix_alpha_W)) par0 <- c(par0, qlogis(aW0))
  if (is.null(fix_gamma_W)) par0 <- c(par0, log(gW0))
  if (est_nu)               par0 <- c(par0, log(nu0))

  # Box constraints keep weakly identified directions (alpha_W -> 0 makes
  # gamma_W free) at plausible values instead of drifting to +/- infinity.
  # rho bounds scale with v, so the bound on rho / v is unchanged
  lo <- c(rep(-Inf, p), log(1e-3), log(1e-3 * min(std_factor)))
  up <- c(rep( Inf, p), log(1e3),  log(1e2  * max(std_factor)))
  if (is.null(fix_alpha_W)) { lo <- c(lo, qlogis(0.01)); up <- c(up, qlogis(0.99)) }
  if (is.null(fix_gamma_W)) { lo <- c(lo, log(0.1));     up <- c(up, log(50)) }
  if (est_nu)               { lo <- c(lo, log(0.05));    up <- c(up, log(100)) }
  par0 <- pmin(pmax(par0, lo + 1e-8), up - 1e-8)

  if (messages) message("Optimising simplified model for initial values (STH)...")
  if (nll(par0) >= 1e10)
    warning("STH initial-value objective is not finite at the starting values; ",
            "the optimiser cannot move. Supply 'par0' or 'start_pars'.")
  fit <- nlminb(par0, nll, lower = lo, upper = up,
                control = list(eval.max = 2000, iter.max = 1000,
                               trace = ifelse(messages, 1, 0)))
  pe <- if (fit$convergence != 0 || fit$objective >= 1e10) {
    warning("STH initial value optimisation did not converge (code=",
            fit$convergence, "). Using starting values.")
    par0
  } else {
    if (messages) message(sprintf("  Converged: nll = %.2f", fit$objective))
    fit$par
  }

  beta_e <- pe[1:p]; k_e <- exp(pe[p + 1]); rho_e <- exp(pe[p + 2])
  idx <- p + 3
  aW_e <- if (is.null(fix_alpha_W)) { v <- plogis(pe[idx]); idx <- idx + 1; v } else fix_alpha_W
  gW_e <- if (is.null(fix_gamma_W))   { v <- exp(pe[idx]);   idx <- idx + 1; v } else fix_gamma_W
  nu_e <- if (est_nu) { v <- exp(pe[idx]); idx <- idx + 1; v } else fix_nu
  o1_e <- if (vary_k) o1_0 else 0.0

  s2_0  <- if (!is.null(start_pars$sigma2)) start_pars$sigma2 else 1.0
  phi_0 <- if (!is.null(start_pars$phi)) start_pars$phi else {
    d <- as.matrix(dist(coords)); median(d[upper.tri(d)]) / 3 }

  if (messages) {
    msg <- sprintf("  k=%.3f  rho=%.3f  alpha_W=%.3f  gamma_W=%.3f  sigma2=%.3f  phi=%.3f",
                   k_e, rho_e, aW_e, gW_e, s2_0, phi_0)
    if (vary_k) msg <- paste0(msg, sprintf("  omega1=%.3f", o1_e))
    if (isTRUE(egg_overdisp)) msg <- paste0(msg, sprintf("  nu=%.3f", nu_e))
    message(msg)
  }

  out <- list(beta = beta_e, k = k_e, rho = rho_e, alpha_W = aW_e, gamma_W = gW_e,
              sigma2 = s2_0, phi = phi_0)
  if (vary_k) out$omega1 <- o1_e
  if (isTRUE(egg_overdisp)) out$nu <- nu_e
  out
}

##' @title Fit a Doubly Stochastic Geostatistical Model (DSGM)
##'
##' @param vary_k Logical (STH model only). If \code{FALSE} (default), the
##'   NegBin aggregation parameter \eqn{\omega} is constant across all
##'   observations. If \code{TRUE}, it varies with mean worm burden according to
##'   \eqn{\log(\omega_i) = \omega_0 + \omega_1 \log(\mu_{W,i})}, adding one
##'   parameter \eqn{\omega_1}. Motivated by the empirical Coffeng relationship
##'   whereby more-burdened populations show less aggregation.
##' @param omega1_start Starting value for \eqn{\omega_1} when \code{vary_k = TRUE}.
##'   Default is 0.5, consistent with estimates from Kenya hookworm survey data.
##' @param intensity_family Distribution for C | C > 0 (STH model only).
##'   \code{"gamma"} (default) = shifted Gamma; \code{"negbin"} = shifted
##'   NegBin2 (C - 1 ~ NB2); both are moment-matched approximations.
##'   \code{"exact"} uses the model's own distribution of the count,
##'   \eqn{P(C = c) = \sum_{w=1}^{w_{max}} P(W = w) P(C = c \mid W = w)},
##'   with the egg layer set by \code{egg_overdisp}.
##' @param std_factor Optional name of a column in \code{data} (STH model only)
##'   holding a known, strictly positive standardisation factor \eqn{v_{ij}}
##'   that converts the raw count in the response into a standard unit, e.g.
##'   \eqn{v = 1000/(41.7 k)} for \eqn{k} Kato-Katz smears (24 for one smear,
##'   about 12 for two). When supplied, the response must be the RAW count and
##'   \eqn{Y \mid W \sim \mathrm{Poisson}((\rho / v) W)}, so that \eqn{\rho}
##'   is the mean EPG per worm. The factor acts on egg detection, not on the
##'   mean worm burden. \code{NULL} (default) sets \eqn{v = 1}.
##' @param egg_overdisp Logical (STH model only). If \code{FALSE} (default),
##'   \eqn{Y \mid W \sim \mathrm{Poisson}((\rho/v) W)}. If \code{TRUE}, egg
##'   output for a given worm burden has a Gamma(\eqn{\nu}, mean 1)
##'   multiplier, so that \eqn{Y \mid W \sim NB2((\rho/v) W, \nu)}. This
##'   represents day-to-day variation in egg shedding and smear sampling, with
##'   coefficient of variation \eqn{1/\sqrt{\nu}}; \eqn{\nu \to \infty}
##'   recovers the Poisson egg layer. \eqn{\nu} is estimated, optionally with
##'   a log-normal penalty set through \code{make_penalty(nu_mean, nu_sd)},
##'   unless \code{fix_nu} is supplied.
##' @param fix_nu Optional positive value at which \eqn{\nu} is held fixed
##'   (STH model only). Supplying it sets \code{egg_overdisp = TRUE}.
##' @param w_max Truncation point of the sums over the worm burden.
##'   \code{NULL} (default) gives 60 for \eqn{P(Y = 0)}; for
##'   \code{intensity_family = "exact"} the limits are set from the data and
##'   the starting values: \eqn{P(Y = 0)} is summed to the length of the
##'   worm-burden tail, and each positive count \eqn{c} to
##'   \eqn{c v / \rho_{lo}} plus that length, with \eqn{\rho_{lo}} a third of
##'   the starting \eqn{\rho} (\code{.sth_windows()}). A number sets every
##'   sum to stop there. For \eqn{P(Y = 0)} the tail beyond the limit is
##'   bounded by the next term; for positive counts it is dropped.
##' @param mating Logical (STH with \code{intensity_family = "exact"}, or LF
##'   with \code{worm_family = "poisson"}). If
##'   \code{TRUE}, eggs are produced by mated females only: the worm burden
##'   of the model is the number of females \eqn{W}, the total is
##'   \eqn{W^* \sim NB(\mu / p_f, \omega)}, and a host's females are mated
##'   if it harbours at least one male, so that
##'   \eqn{P(\tilde W = w) = NB(w; \mu, \omega) - p_f^w NB(w; \mu / p_f, \omega)}.
##'   For \code{model = "lf_mdiag"} (Poisson burden), \eqn{\mu} is the mean
##'   female burden, \eqn{P(MF > 0) = [1 - e^{-\mu (1 - p_f)/p_f}]
##'   [1 - e^{-\mu (1 - e^{-\alpha})}]} and
##'   \eqn{P(antigen) = \gamma (1 - e^{-\mu / p_f})}.
##'   Default \code{FALSE}.
##' @param p_f Probability that a worm is female (default 0.5), used when
##'   \code{mating = TRUE}.
##' @param survey_re Logical (STH only). If \code{TRUE}, adds an independent
##'   survey-level effect \eqn{Z_i \sim N(0, \tau^2)} to the log mean worm
##'   burden, a survey being a location at a given value of \code{time}
##'   (which is then required). Surveys at the same location share
##'   \eqn{S(x)}. The latent Gaussian vector is defined over surveys, with
##'   covariance \eqn{\sigma^2 R + \tau^2 I}; \eqn{\tau^2} is estimated.
##'   Default \code{FALSE}.
##' @param worm_family Distribution for the latent worm burden (LF model only).
##'   \code{"negbin"} (default) = Negative Binomial, with aggregation parameter
##'   \eqn{\omega} estimated (or fixed via \code{fix_k}). \code{"poisson"} = the
##'   \eqn{\omega \to \infty} limit, evaluated exactly (not via a large fixed
##'   \code{fix_k}, which is numerically unstable). \eqn{\omega} is inactive
##'   and not estimated in this case. Ignored with a warning if \code{model !=
##'   "lf_mdiag"}.
##' @export
dsgm <- function(formula,
                 data,
                 model            = c("sth", "lf_mdiag"),
                 intensity_family = c("gamma", "negbin", "exact"),
                 worm_family      = c("negbin", "poisson"),   # <-- NEW
                 time             = NULL,
                 mda_times        = NULL,
                 int_mat          = NULL,
                 den              = NULL,
                 std_factor       = NULL,
                 gamma_sens       = 0.97,
                 fix_k            = NULL,
                 use_mda          = NULL,
                 penalty          = NULL,
                 drop_W           = NULL,
                 decay_W          = NULL,
                 vary_k           = FALSE,
                 omega1_start     = 0.5,
                 egg_overdisp     = FALSE,
                 fix_nu           = NULL,
                 w_max            = NULL,
                 mating           = FALSE,
                 p_f              = 0.5,
                 survey_re        = FALSE,
                 crs              = NULL,
                 convert_to_crs   = NULL,
                 scale_to_km      = TRUE,
                 par0             = NULL,
                 n_samples        = 1000,
                 n_warmup         = 1000,
                 n_chains         = 1,
                 adapt_delta      = 0.8,
                 max_treedepth    = 10,
                 return_samples   = TRUE,
                 backend          = NULL,
                 messages         = TRUE,
                 start_pars       = list(beta    = NULL,
                                         k       = NULL,
                                         rho     = NULL,
                                         sigma2  = NULL,
                                         phi     = NULL,
                                         tau2    = NULL,
                                         alpha_W = NULL,
                                         gamma_W = NULL,
                                         omega1  = NULL,
                                         nu      = NULL)) {

  model            <- match.arg(model)
  intensity_family <- match.arg(intensity_family)
  intensity_family_int <- match(intensity_family, c("gamma", "negbin", "exact")) - 1L
  exact_int <- intensity_family == "exact"

  worm_family     <- match.arg(worm_family)                       # <-- NEW
  worm_family_int <- if (worm_family == "negbin") 0L else 1L      # <-- NEW

  # vary_k only makes sense for the STH model
  if (vary_k && model != "sth") {
    warning("vary_k = TRUE is only supported for model = 'sth'. Ignoring.")
    vary_k <- FALSE
  }

  # egg-output overdispersion (nu) only makes sense for the STH model
  if (!is.null(fix_nu)) {
    if (length(fix_nu) != 1 || !is.finite(fix_nu) || fix_nu <= 0)
      stop("'fix_nu' must be a single positive finite value")
    egg_overdisp <- TRUE
  }
  if (isTRUE(egg_overdisp) && model != "sth") {
    warning("egg_overdisp = TRUE is only supported for model = 'sth'. Ignoring.")
    egg_overdisp <- FALSE
    fix_nu       <- NULL
  }
  egg_overdisp <- isTRUE(egg_overdisp)
  mating <- isTRUE(mating)
  if (mating) {
    if (model == "lf_mdiag") {
      if (worm_family != "poisson")
        stop("mating = TRUE for model = 'lf_mdiag' requires worm_family = \"poisson\"")
    } else if (!identical(intensity_family, "exact")) {
      stop("mating = TRUE requires intensity_family = \"exact\"")
    }
    if (!is.numeric(p_f) || length(p_f) != 1 || p_f <= 0 || p_f >= 1)
      stop("'p_f' must be a single number in (0, 1)")
  }
  # w_max = NULL: 60, or chosen from the data and initial values for the
  # exact intensity family (see .sth_windows())
  auto_w_max <- is.null(w_max)
  if (!auto_w_max) {
    w_max <- as.integer(w_max)
    if (length(w_max) != 1 || is.na(w_max) || w_max < 1)
      stop("'w_max' must be a positive integer")
  } else {
    w_max <- 60L
  }

  # worm_family = 'poisson' only makes sense for the LF model              # <-- NEW
  if (worm_family == "poisson" && model != "lf_mdiag") {                  # <-- NEW
    warning("worm_family = 'poisson' is only supported for model = 'lf_mdiag'. Ignoring.")  # <-- NEW
    worm_family     <- "negbin"                                          # <-- NEW
    worm_family_int <- 0L                                               # <-- NEW
  }                                                                       # <-- NEW

  if (!inherits(formula, "formula"))
    stop("'formula' must be a formula object")
  if (!inherits(data, c("data.frame", "sf")))
    stop("'data' must be a data.frame or sf object")
  if (n_samples <= 0 || n_warmup < 0)
    stop("'n_samples' must be positive and 'n_warmup' non-negative")
  if (n_chains < 1) stop("'n_chains' must be at least 1")
  if (adapt_delta <= 0 || adapt_delta >= 1)
    stop("'adapt_delta' must be in (0, 1)")

  if (is.null(use_mda)) use_mda <- !is.null(mda_times)

  fix_alpha_W <- drop_W
  fix_gamma_W <- decay_W
  no_penalty  <- is.null(penalty)
  n           <- nrow(data)

  inter_f  <- interpret.formula(formula)
  gp_terms <- inter_f$gp.spec$term
  gp_dim   <- inter_f$gp.spec$dim

  if (!(length(gp_terms) == 1 && gp_terms[1] == "sf") && gp_dim != 2)
    stop("Specify a 2-D spatial GP: gp(x, y) or gp(sf)")

  gp_nugget <- inter_f$gp.spec$nugget
  fix_tau2  <- if (is.null(gp_nugget)) NULL else as.numeric(gp_nugget)

  mf         <- model.frame(inter_f$pf, data = data, na.action = na.fail)
  D          <- as.matrix(model.matrix(attr(mf, "terms"), data = data))
  p          <- ncol(D)
  cov_offset <- if (is.null(inter_f$offset)) rep(0, n) else data[[inter_f$offset]]

  den_name <- deparse(substitute(den))
  if (den_name == "NULL") {
    den_vals <- rep(1L, n)
  } else {
    if (!den_name %in% names(data))
      stop(sprintf("'den' column '%s' not found in 'data'", den_name))
    den_vals <- as.integer(data[[den_name]])
    if (any(den_vals < 1, na.rm = TRUE)) stop("'den' values must all be >= 1")
    if (any(is.na(den_vals)))            stop("Missing values detected in 'den' column")
  }

  std_name <- deparse(substitute(std_factor))
  if (std_name == "NULL") {
    std_vals <- rep(1, n)
  } else {
    if (model != "sth")
      stop("'std_factor' is only supported for model = 'sth'")
    if (!std_name %in% names(data))
      stop(sprintf("'std_factor' column '%s' not found in 'data'", std_name))
    std_vals <- as.numeric(data[[std_name]])
    if (any(is.na(std_vals)))                      stop("Missing values in 'std_factor' column")
    if (any(!is.finite(std_vals) | std_vals <= 0)) stop("'std_factor' values must be finite and > 0")
  }

  if (inherits(data, "sf")) {
    if (!is.null(convert_to_crs)) {
      data <- sf::st_transform(data, convert_to_crs); crs <- convert_to_crs
    } else {
      crs <- sf::st_crs(data)$input
    }
    coords_all <- sf::st_coordinates(data)
  } else {
    cn <- gp_terms[1:2]
    if (!all(cn %in% names(data)))
      stop("Coordinate columns specified in gp() not found in 'data'")
    coords_all <- as.matrix(data[, cn])
  }
  if (scale_to_km) {
    coords_all <- coords_all / 1000
    if (messages) message("Coordinates scaled to kilometres")
  }
  coords_u  <- unique(coords_all)
  n_loc     <- nrow(coords_u)
  ID_coords <- apply(coords_all, 1, function(x)
    which(apply(coords_u, 1, function(y) all(abs(x - y) < 1e-10)))[1])
  if (messages) message(sprintf("Identified %d unique spatial locations", n_loc))

  survey_re <- isTRUE(survey_re)
  if (survey_re && model != "sth")
    stop("survey_re = TRUE is currently implemented for model = 'sth' only")
  if (survey_re && !use_mda) {
    time_name <- deparse(substitute(time))
    if (time_name == "NULL" || !time_name %in% names(data))
      stop("'time' column not found in 'data' (required when survey_re = TRUE)")
  }
  if (use_mda) {
    time_name <- deparse(substitute(time))
    if (time_name == "NULL" || !time_name %in% names(data))
      stop("'time' column not found in 'data' (required when use_mda = TRUE)")
    survey_times_data <- data[[time_name]]
    if (any(is.na(survey_times_data))) stop("Missing values in 'time' variable")
    if (is.null(mda_times)) stop("'mda_times' required when use_mda = TRUE")
    if (is.null(int_mat))   stop("'int_mat' required when use_mda = TRUE")
    int_mat <- as.matrix(int_mat)
    if (nrow(int_mat) != n)
      stop(sprintf("'int_mat' must have %d rows", n))
    if (ncol(int_mat) != length(mda_times))
      stop(sprintf("'int_mat' must have %d columns", length(mda_times)))
  } else {
    survey_times_data <- if (survey_re) as.numeric(data[[time_name]]) else rep(0, n)
    if (survey_re && any(is.na(survey_times_data))) stop("Missing values in 'time' variable")
    mda_times         <- 0
    int_mat           <- matrix(0, nrow = n, ncol = 1)
  }

  # ===========================================================================
  # STH branch  (unchanged — worm_family not applicable here)
  # ===========================================================================
  if (model == "sth") {

    egg_counts <- as.numeric(model.response(mf))
    if (any(egg_counts < 0, na.rm = TRUE)) stop("Egg counts cannot be negative")
    if (any(is.na(egg_counts)))            stop("Missing values in egg count response")
    if (std_name != "NULL" && any(abs(egg_counts - round(egg_counts)) > 1e-8))
      stop("With 'std_factor' supplied the response must be the raw egg count ",
           "(integer), e.g. EPG / std_factor")

    y_prev         <- as.integer(egg_counts > 0)
    intensity_data <- egg_counts[egg_counts > 0]
    n_pos          <- sum(y_prev)
    if (n_pos == 0) stop("No positive egg counts; model cannot be fitted")

    if (messages) {
      msg <- sprintf("STH data: %d observations, %d (%.1f%%) egg-positive [intensity: %s]",
                     n, n_pos, 100 * n_pos / n, intensity_family)
      if (vary_k) msg <- paste0(msg, "  [omega ~ mu_W]")
      if (egg_overdisp)
        msg <- paste0(msg, if (is.null(fix_nu)) "  [egg layer: NB2, nu estimated]"
                      else sprintf("  [egg layer: NB2, nu fixed at %g]", fix_nu))
      if (std_name != "NULL")
        msg <- paste0(msg, sprintf("  [std_factor: %s, range %g-%g]", std_name,
                                   min(std_vals), max(std_vals)))
      message(msg)
    }

    if (is.null(par0)) {
      if (messages) {
        message("\n=== Computing initial parameter values (STH) ===")
      }

      par0 <- dsgm_initial_value(
        y_prev            = y_prev,
        intensity_data    = intensity_data,
        D                 = D,
        coords            = coords_u,
        ID_coords         = ID_coords,
        int_mat           = int_mat,
        survey_times_data = survey_times_data,
        mda_times         = mda_times,
        penalty           = penalty,
        fix_alpha_W       = fix_alpha_W,
        fix_gamma_W       = fix_gamma_W,
        vary_k            = vary_k,
        omega1_start      = omega1_start,
        intensity_family  = intensity_family_int,
        std_factor        = std_vals,
        cov_offset        = cov_offset,
        egg_overdisp      = egg_overdisp,
        fix_nu            = fix_nu,
        w_max             = if (auto_w_max && exact_int) 200L else w_max,
        mating            = mating,
        p_f               = p_f,
        start_pars        = start_pars,
        messages          = messages)
    }
    # Survey-level effect: the latent Gaussian vector is defined over surveys
    # (location x time), with covariance sigma2 R + tau2 I; surveys at the
    # same location are at distance zero, so they share S(x)
    if (survey_re) {
      ukey        <- paste(ID_coords, survey_times_data)
      first       <- !duplicated(ukey)
      ID_units    <- match(ukey, ukey[first])
      coords_units <- coords_u[ID_coords[first], , drop = FALSE]
      if (is.null(par0$tau2) || !is.finite(par0$tau2) || par0$tau2 <= 0)
        par0$tau2 <- if (!is.null(start_pars$tau2)) start_pars$tau2 else 0.2 * par0$sigma2
      if (messages)
        message(sprintf("Survey-level effect: %d surveys at %d locations (tau2 start %.3g)",
                        nrow(coords_units), n_loc, par0$tau2))
    } else {
      ID_units     <- ID_coords
      coords_units <- coords_u
      par0$tau2    <- NULL
    }

    # Limits of the sums over W. Exact family with w_max = NULL: P(Y = 0) to
    # the worm-burden tail length, each positive count c to c / (rho_lo / v)
    # plus that length (see .sth_windows()); otherwise every sum stops at w_max.
    pos_hi <- rep(w_max, n_pos)
    if (auto_w_max && exact_int) {
      # largest plausible mean burden: fixed effects at theta_0 plus 3 SD of S
      eta_max <- max(as.numeric(D %*% par0$beta + cov_offset)) +
        3 * sqrt(par0$sigma2 + if (survey_re) par0$tau2 else 0)
      o1_w    <- if (!is.null(par0$omega1)) par0$omega1 else omega1_start
      k_fun   <- if (vary_k) function(m) par0$k * m^o1_w else function(m) rep(par0$k, length(m))
      win     <- .sth_windows(intensity_data, std_vals[y_prev == 1], par0$rho,
                              mu_max = exp(eta_max), k_fun = k_fun)
      w_max   <- win$w_max
      pos_hi  <- win$hi
      if (messages)
        message(sprintf(paste0("  Exact likelihood: P(Y = 0) summed to w = %d; positive counts ",
                               "to w = %d-%d (median %d), valid for rho >= %.3g"),
                        w_max, min(pos_hi), max(pos_hi), as.integer(stats::median(pos_hi)),
                        win$rho_lo))
    }
    # nu at theta_0: fixed value, else par0 (e.g. a previous fit), else start
    if (egg_overdisp) {
      if (!is.null(fix_nu)) {
        par0$nu <- fix_nu
      } else if (is.null(par0$nu) || !is.finite(par0$nu)) {
        par0$nu <- if (!is.null(start_pars$nu)) start_pars$nu else 1.0
      }
    } else {
      par0$nu <- NULL
    }
    req  <- c("beta", "k", "rho", "sigma2", "phi")
    if (is.null(fix_alpha_W)) req <- c(req, "alpha_W")
    if (is.null(fix_gamma_W)) req <- c(req, "gamma_W")
    miss <- setdiff(req, names(par0))
    if (length(miss) > 0)
      stop("Missing initial parameters: ", paste(miss, collapse = ", "))

    if (messages) {
      message("\n=== Sampling spatial process (STH, Stan) ===")
      message(sprintf("  n_samples=%d  n_warmup=%d  n_chains=%d  adapt_delta=%.2f",
                      n_samples, n_warmup, n_chains, adapt_delta))
    }
    sp <- sample_spatial_process_stan(
      y_prev            = y_prev,
      intensity_data    = intensity_data,
      D                 = D,
      coords            = coords_units,
      ID_coords         = ID_units,
      nu2               = if (survey_re) par0$tau2 / par0$sigma2 else 0,
      int_mat           = int_mat,
      survey_times_data = survey_times_data,
      mda_times         = mda_times,
      par               = par0,
      vary_k            = vary_k,
      egg_overdisp      = egg_overdisp,
      w_max             = w_max,
      pos_hi            = pos_hi,
      mating            = mating,
      p_f               = p_f,
      n_samples         = n_samples,
      n_warmup          = n_warmup,
      n_chains          = n_chains,
      n_cores           = 1,
      adapt_delta       = adapt_delta,
      max_treedepth     = max_treedepth,
      intensity_family  = intensity_family_int,
      std_factor        = std_vals,
      cov_offset        = cov_offset,
      backend           = backend,
      messages          = messages)

    if (messages) message("\n=== Fitting via TMB-MCML (STH) ===")
    if (messages) {
      if (vary_k) {
        message("\n * Varying aggregation parameter as a function of worm burden")
      } else {
        message("\n * Constant aggregation parameter")
      }
      if (egg_overdisp)
        message(if (is.null(fix_nu)) " * Egg-output overdispersion: nu estimated"
                else sprintf(" * Egg-output overdispersion: nu fixed at %g", fix_nu))
    }
    fit <- dsgm_fit_tmb(
      model             = "sth",
      y_prev            = y_prev,
      intensity_data    = intensity_data,
      D                 = D,
      coords            = coords_units,
      ID_coords         = ID_units,
      survey_re         = survey_re,
      int_mat           = int_mat,
      survey_times_data = survey_times_data,
      mda_times         = mda_times,
      par0              = par0,
      cov_offset        = cov_offset,
      fix_alpha_W       = fix_alpha_W,
      fix_gamma_W       = fix_gamma_W,
      fix_tau2          = fix_tau2,
      use_mda           = use_mda,
      penalty           = penalty,
      S_samples_obj     = sp,
      intensity_family  = intensity_family_int,
      std_factor        = std_vals,
      vary_k            = vary_k,
      omega1_start      = if (!is.null(par0$omega1)) par0$omega1 else omega1_start,
      egg_overdisp      = egg_overdisp,
      fix_nu            = fix_nu,
      w_max             = w_max,
      pos_hi            = pos_hi,
      auto_windows      = auto_w_max && exact_int,
      mating            = mating,
      p_f               = p_f,
      use_hessian_refinement = TRUE,
      messages          = messages)

    if (auto_w_max && exact_int && !is.null(fit$params$rho) &&
        fit$params$rho < 1.2 * win$rho_lo)
      warning(sprintf(paste0("rho = %.3g is close to or below %.3g, the smallest value for which ",
                             "the sums over W were set; refit starting from this fit ",
                             "(par0 = fit$model_params) to reset them."),
                      fit$params$rho, win$rho_lo))

    res <- list(
      family            = "intprev",
      intensity_family  = intensity_family,
      vary_k            = vary_k,
      egg_overdisp      = egg_overdisp,
      fix_nu            = fix_nu,
      w_max             = w_max,
      pos_hi            = pos_hi,
      mating            = mating,
      p_f               = p_f,
      prevalence_data   = y_prev,
      intensity_data    = intensity_data,
      egg_counts        = egg_counts,
      std_factor        = std_vals,
      std_name          = if (std_name == "NULL") NULL else std_name,
      n_positive        = n_pos,
      D                 = D,
      coords            = coords_u,
      mda_times         = mda_times,
      survey_times_data = survey_times_data,
      int_mat           = int_mat,
      ID_coords         = ID_coords,
      survey_re         = survey_re,
      ID_units          = ID_units,
      coords_units      = coords_units,
      fix_alpha_W       = fix_alpha_W,
      fix_gamma_W       = fix_gamma_W,
      use_mda           = use_mda,
      formula           = formula,
      crs               = crs,
      scale_to_km       = scale_to_km,
      data_sf           = data,
      kappa             = 0.5,
      cov_offset        = cov_offset,
      penalty           = if (!no_penalty) penalty else NULL,
      model_params      = fit$params,
      params_se         = fit$params_se,
      tmb_sdr           = fit$tmb_sdr,
      tmb_obj           = fit$tmb_obj,
      convergence       = fit$convergence,
      log_likelihood    = fit$log_likelihood,
      n_locations       = n_loc,
      n_observations    = n,
      n_covariates      = p,
      n_mda_rounds      = if (use_mda) length(mda_times) else 0L,
      stan_settings     = list(n_samples = n_samples, n_warmup = n_warmup,
                               n_chains = n_chains, adapt_delta = adapt_delta,
                               max_treedepth = max_treedepth),
      call              = match.call()
    )
    if (return_samples) res$spatial_samples <- sp
    class(res) <- "RiskMapNTDtest"
    return(res)
  }

  # ===========================================================================
  # LF multi-diagnostic branch
  # ===========================================================================
  if (model == "lf_mdiag") {

    if ("diagnostic" %in% names(data)) {
      diag_raw <- data[["diagnostic"]]
      if (!all(diag_raw %in% c("par", "ser")))
        stop("Column 'diagnostic' must contain only 'par' or 'ser'.")
      which_diag <- ifelse(diag_raw == "par", 1L, 0L)
    } else {
      if (messages)
        message("No 'diagnostic' column found: assuming all observations are parasitological (MF).")
      which_diag <- rep(1L, n)
    }
    if (gamma_sens <= 0 || gamma_sens > 1)
      stop("'gamma_sens' must be in (0, 1]")

    y_counts <- as.integer(model.response(mf))
    if (any(y_counts < 0, na.rm = TRUE)) stop("Response (positive counts) cannot be negative")
    if (any(is.na(y_counts)))            stop("Missing values in response variable")

    units_m <- den_vals

    if (messages) {
      msg <- sprintf("LF data: %d observations (%d MF, %d serological)",
                     n, sum(which_diag == 1), sum(which_diag == 0))
      msg <- paste0(msg, sprintf("  [worm_family: %s]", worm_family))   # <-- NEW
      message(msg)
    }

    if (is.null(par0)) {
      if (messages) message("\n=== Computing initial parameter values (LF) ===")
      # NOTE: dsgm_initial_value_lf() is not reprinted here — its source was
      # not available for editing. Under worm_family = "poisson" it will
      # still optimise/return a value for 'k', which is harmless (par0$k
      # is simply ignored downstream once fix_omega/worm_family maps
      # log_omega out), but it means the initial-value step does slightly
      # unnecessary work. See note at the end of this listing.
      par0 <- dsgm_initial_value_lf(
        y_counts = y_counts, units_m = units_m, which_diag = which_diag, D = D,
        coords = coords_u,
        int_mat = int_mat, survey_times_data = survey_times_data,
        mda_times = mda_times, gamma_sens = gamma_sens, penalty = penalty,
        fix_k = fix_k, fix_alpha_W = fix_alpha_W, fix_gamma_W = fix_gamma_W,
        use_mda = use_mda, start_pars = start_pars, messages = messages)
    }
    par0$gamma_sens <- gamma_sens
    if (!is.null(fix_tau2)) {
      par0$tau2 <- fix_tau2
    } else if (is.null(par0$tau2)) {
      par0$tau2 <- if (!is.null(start_pars$tau2)) start_pars$tau2 else 0.1
    }

    mda_impact <- if (use_mda)
      compute_mda_effect(survey_times_data, mda_times, int_mat,
                         par0$alpha_W, par0$gamma_W, kappa = 1)
    else
      rep(1.0, n)

    if (messages) {
      message("\n=== Sampling spatial process (LF, Stan) ===")
      message(sprintf("  n_samples=%d  n_warmup=%d  n_chains=%d  adapt_delta=%.2f",
                      n_samples, n_warmup, n_chains, adapt_delta))
    }
    # NOTE: sample_spatial_process_stan_lf() and the underlying
    # dsgm_mdiag.stan template also compute p_mf/p_ag for the spatial-
    # process proposal. If that Stan file hard-codes the NegBin form, it
    # needs the same worm_family branch added for the Stan proposal to
    # stay consistent with the TMB/MCML objective below. Source not
    # available — not edited here.
    sp <- sample_spatial_process_stan_lf(
      y_counts = y_counts, units_m = units_m, which_diag = which_diag, D = D,
      coords = coords_u, ID_coords = ID_coords, par = par0,
      mda_impact = mda_impact,
      worm_family = worm_family_int,     # <-- NEW
      mating = as.integer(mating), p_f = p_f,
      n_samples = n_samples, n_warmup = n_warmup,
      n_chains = n_chains, n_cores = 1,
      adapt_delta = adapt_delta, max_treedepth = max_treedepth,
      backend = backend, messages = messages)

    if (messages) message("\n=== Fitting via TMB-MCML (LF) ===")
    fit <- dsgm_fit_tmb(
      model             = "lf_mdiag",
      y_counts          = y_counts,
      units_m           = units_m,
      which_diag        = which_diag,
      D                 = D,
      coords            = coords_u,
      ID_coords         = ID_coords,
      int_mat           = int_mat,
      survey_times_data = survey_times_data,
      mda_times         = mda_times,
      par0              = par0,
      cov_offset        = cov_offset,
      gamma_sens        = gamma_sens,
      fix_k             = fix_k,
      worm_family       = worm_family_int,      # <-- NEW
      mating            = mating,
      p_f               = p_f,
      use_mda           = use_mda,
      fix_alpha_W       = fix_alpha_W,
      fix_gamma_W       = fix_gamma_W,
      fix_tau2          = fix_tau2,
      penalty           = penalty,
      S_samples_obj     = sp,
      use_hessian_refinement = TRUE,
      messages          = messages)

    res <- list(
      family            = "lf_mdiag",
      worm_family       = worm_family,          # <-- NEW
      mating            = mating,
      p_f               = p_f,
      vary_k            = FALSE,
      y_counts          = y_counts,
      units_m           = units_m,
      which_diag        = which_diag,
      D                 = D,
      coords            = coords_u,
      mda_times         = mda_times,
      survey_times_data = survey_times_data,
      int_mat           = int_mat,
      ID_coords         = ID_coords,
      fix_alpha_W       = fix_alpha_W,
      fix_gamma_W       = fix_gamma_W,
      fix_k             = fix_k,
      gamma_sens        = gamma_sens,
      use_mda           = use_mda,
      formula           = formula,
      crs               = crs,
      scale_to_km       = scale_to_km,
      data_sf           = data,
      kappa             = 0.5,
      cov_offset        = cov_offset,
      penalty           = if (!no_penalty) penalty else NULL,
      model_params      = fit$params,
      params_se         = fit$params_se,
      tmb_sdr           = fit$tmb_sdr,
      tmb_obj           = fit$tmb_obj,
      convergence       = fit$convergence,
      log_likelihood    = fit$log_likelihood,
      n_locations       = n_loc,
      n_observations    = n,
      n_covariates      = p,
      n_mda_rounds      = length(mda_times),
      stan_settings     = list(n_samples = n_samples, n_warmup = n_warmup,
                               n_chains = n_chains, adapt_delta = adapt_delta,
                               max_treedepth = max_treedepth),
      call              = match.call()
    )
    if (return_samples) res$spatial_samples <- sp
    class(res) <- "RiskMapNTDtest"
    return(res)
  }
}


##' @title Sample spatial process for the STH model
##' @param vary_k Logical; if TRUE, passes log_k and omega1 to Stan so that
##'   the per-observation aggregation parameter is computed as
##'   exp(log_k + omega1 * log(mu_W[i])). Must match the vary_k setting used
##'   in dsgm_fit_tmb().
##' @param intensity_family Integer; 0 = shifted Gamma (default), 1 = shifted NegBin2 (C - 1 ~ NB2), 2 = exact.
##' @param std_factor Numeric vector of known standardisation factors (length n); NULL = 1.
##' @param cov_offset Numeric offset on log(mu_W) (length n); NULL = 0.
##' @param egg_overdisp Logical; if TRUE the egg layer is NB2 with shape par$nu.
##' @param w_max Truncation of the sum over W for P(Y = 0) (egg_overdisp only).
##' @param pos_hi Upper limit of the sum over W for each positive count (exact
##'   family); \code{NULL} = \code{w_max} for all.
##' @keywords internal
sample_spatial_process_stan <- function(y_prev,
                                        intensity_data,
                                        D,
                                        coords,
                                        ID_coords,
                                        int_mat,
                                        survey_times_data,
                                        mda_times,
                                        par,
                                        n_samples        = 1000,
                                        n_warmup         = 1000,
                                        n_chains         = 4,
                                        n_cores          = 4,
                                        adapt_delta      = 0.8,
                                        max_treedepth    = 10,
                                        intensity_family = 0L,
                                        vary_k           = FALSE,
                                        std_factor       = NULL,
                                        cov_offset       = NULL,
                                        egg_overdisp     = FALSE,
                                        w_max            = 60L,
                                        pos_hi           = NULL,
                                        mating           = FALSE,
                                        p_f              = 0.5,
                                        nu2              = 0,
                                        backend          = NULL,
                                        messages         = TRUE) {

  n       <- length(y_prev)
  if (is.null(std_factor)) std_factor <- rep(1, n)
  if (is.null(cov_offset)) cov_offset <- rep(0, n)
  if (is.null(survey_times_data)) survey_times_data <- rep(0, n)
  if (is.null(int_mat)) int_mat <- matrix(0, nrow = n, ncol = 1)
  n_loc   <- nrow(coords)
  p       <- ncol(D)
  pos_idx <- which(y_prev == 1)
  n_pos   <- length(pos_idx)
  egg_overdisp <- isTRUE(egg_overdisp)
  nu_val  <- if (egg_overdisp) par$nu else 1.0
  if (egg_overdisp && (is.null(nu_val) || !is.finite(nu_val) || nu_val <= 0))
    stop("egg_overdisp = TRUE requires a positive finite par$nu")

  mda_impact <- compute_mda_effect(survey_times_data, mda_times, int_mat,
                                   par$alpha_W, par$gamma_W, kappa = 1)

  # When vary_k = TRUE, pass log_k and omega1 separately so Stan can compute
  # k_i = exp(log_k + omega1 * log(mu_W[i])).
  # When vary_k = FALSE, omega1 = 0 so k_i = exp(log_k) = k (constant).
  log_k_val  <- log(par$k)
  omega1_val <- if (vary_k && !is.null(par$omega1)) par$omega1 else 0.0

  # Collapse observations sharing mu_W into groups (exact; as in the TMB fit)
  grp     <- .sth_obs_groups(y_prev         = y_prev,
                             intensity_data = intensity_data,
                             D              = D,
                             cov_offset     = cov_offset,
                             ID_coords      = ID_coords - 1L,
                             survey_times   = survey_times_data,
                             int_mat        = int_mat,
                             std_factor     = std_factor,
                             pos_hi         = if (is.null(pos_hi)) rep(w_max, n_pos) else pos_hi)
  rep_obs <- grp$grp_rep + 1L
  eta_all <- as.numeric(D %*% par$beta + cov_offset)               # matches TMB
  # largest c v / rho_lo per group (rho_lo = rho / 3), for the exact family's
  # sums over W; capped by ex_hi
  yr_pos  <- as.integer(ceiling(intensity_data * std_factor[pos_idx] * 3 / par$rho))
  yr_g    <- integer(length(rep_obs))
  if (n_pos > 0) {
    m <- tapply(yr_pos, grp$pos_grp, max)
    yr_g[as.integer(names(m))] <- as.integer(m)
  }

  stan_data <- list(
    n_loc            = n_loc,
    G                = length(rep_obs),
    n_pos            = n_pos,
    grp_loc          = as.integer(ID_coords[rep_obs]),
    eta_g            = eta_all[rep_obs],
    mda_g            = as.numeric(mda_impact[rep_obs]),
    std_g            = as.numeric(std_factor[rep_obs]),
    grp_npos         = grp$grp_npos,
    grp_nneg         = grp$grp_nneg,
    C_pos            = intensity_data,
    C_pos_int        = as.integer(intensity_data),
    pos_grp          = grp$pos_grp,
    ex_C             = as.integer(grp$ex_y),
    ex_hi            = grp$ex_hi,
    pg_start         = grp$pg_start,
    pg_n             = grp$pg_n,
    yr_g             = yr_g,
    win_tol          = 1e-8,
    mating           = as.integer(isTRUE(mating)),
    p_f              = p_f,
    D_mat            = as.matrix(dist(coords)),
    log_k            = log_k_val,    # replaces scalar k
    omega1           = omega1_val,   # = 0 when vary_k = FALSE
    rho              = par$rho,
    sigma2           = par$sigma2,
    phi              = par$phi,
    nu2              = nu2,
    nu               = nu_val,
    vary_k           = as.integer(vary_k),
    intensity_family = as.integer(intensity_family),
    egg_overdisp     = as.integer(egg_overdisp),
    w_max            = as.integer(w_max)
  )

  mod     <- get_stan_model(model = "sth", backend = backend, messages = messages)
  backend <- mod$backend

  if (messages)
    message(sprintf(
      "Sampling %d iter (%d warmup), %d chain(s) [sth, family=%s, vary_k=%s, %d groups%s]...",
      n_samples + n_warmup, n_warmup, n_chains,
      c("shifted Gamma", "shifted NegBin2", "exact")[intensity_family + 1L],
      ifelse(vary_k, "TRUE", "FALSE"), length(rep_obs),
      if (egg_overdisp) sprintf(", nu=%.3g", nu_val) else ""))

  fit       <- .run_stan(mod$model, backend, stan_data,
                         n_samples, n_warmup, n_chains, n_cores,
                         adapt_delta, max_treedepth, messages)
  S_samples <- .extract_S(fit, backend, messages)

  result <- list(S_samples = S_samples, stan_fit = fit,
                 n_samples = nrow(S_samples), n_loc = n_loc,
                 coords = coords, par = par, backend = backend)
  class(result) <- "dsgm_spatial_samples"
  result
}

