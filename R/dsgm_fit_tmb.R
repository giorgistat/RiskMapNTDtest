##' @title Compile and load the dsgm_mdiag TMB template on first use
##' @keywords internal
.load_dsgm_mdiag <- function(messages = TRUE) {
  if (isTRUE(.dsgm_cache$mdiag_loaded)) return(invisible(NULL))

  cpp_file <- system.file("tmb/dsgm_mdiag.cpp", package = "RiskMapNTDtest")
  if (!file.exists(cpp_file))
    stop("TMB template not found: inst/tmb/dsgm_mdiag.cpp")

  if (messages)
    message("Compiling dsgm_mdiag TMB template (first use this session)...")

  TMB::compile(cpp_file, silent = !messages)
  dyn.load(TMB::dynlib(tools::file_path_sans_ext(cpp_file)))

  .dsgm_cache$mdiag_loaded <- TRUE
  if (messages) message("dsgm_mdiag compiled and loaded.")
  invisible(NULL)
}


##' @title Convert penalty list to TMB format
##' @keywords internal
convert_penalty_to_tmb <- function(penalty) {

  tmb_penalty <- list(
    use_alpha_penalty  = 0,
    alpha_penalty_type = 1,
    alpha_param1       = 2,
    alpha_param2       = 2,
    use_gamma_penalty  = 0,
    gamma_penalty_type = 1,
    gamma_param1       = 2,
    gamma_param2       = 1,
    use_rho_penalty    = 0,
    rho_penalty_type   = 3,
    rho_param1         = 0,
    rho_param2         = 1,
    use_nu_penalty     = 0,
    nu_param1          = 0,
    nu_param2          = 1
  )

  if (is.null(penalty)) return(tmb_penalty)

  # ===========================================================================
  # ALPHA PENALTY
  # ===========================================================================
  if (!is.null(penalty$alpha_param1) && !is.null(penalty$alpha_param2)) {
    tmb_penalty$use_alpha_penalty  <- 1
    tmb_penalty$alpha_penalty_type <- 1
    tmb_penalty$alpha_param1       <- penalty$alpha_param1
    tmb_penalty$alpha_param2       <- penalty$alpha_param2

  } else if (!is.null(penalty$alpha) && is.function(penalty$alpha)) {
    tmb_penalty$use_alpha_penalty  <- 1
    tmb_penalty$alpha_penalty_type <- 1
    if (!is.null(penalty$alpha_grad)) {
      grad_val  <- penalty$alpha_grad(0.5)
      a_minus_1 <- -grad_val / 2
      tmb_penalty$alpha_param1 <- a_minus_1 + 1
      tmb_penalty$alpha_param2 <- a_minus_1 + 1
    } else {
      warning("Could not infer Beta parameters from alpha function. Using Beta(2,2).")
      tmb_penalty$alpha_param1 <- 2
      tmb_penalty$alpha_param2 <- 2
    }
  }

  # ===========================================================================
  # GAMMA_W PENALTY
  # ===========================================================================
  if (!is.null(penalty$gamma_type)) {

    tmb_penalty$use_gamma_penalty <- 1

    if (penalty$gamma_type == "gamma") {
      tmb_penalty$gamma_penalty_type <- 1
      tmb_penalty$gamma_param1       <- penalty$gamma_shape
      tmb_penalty$gamma_param2       <- penalty$gamma_rate

    } else if (penalty$gamma_type == "normal") {
      tmb_penalty$gamma_penalty_type <- 2
      tmb_penalty$gamma_param1       <- penalty$gamma_mean
      tmb_penalty$gamma_param2       <- penalty$gamma_sd

    } else if (penalty$gamma_type == "lognormal") {
      tmb_penalty$gamma_penalty_type <- 3
      tmb_penalty$gamma_param1       <- penalty$gamma_mean
      tmb_penalty$gamma_param2       <- penalty$gamma_sd

    } else {
      warning(sprintf("Unknown gamma_type '%s'. No gamma penalty applied.", penalty$gamma_type))
      tmb_penalty$use_gamma_penalty <- 0
    }

  } else if (!is.null(penalty$gamma_shape) && !is.null(penalty$gamma_rate)) {
    tmb_penalty$use_gamma_penalty  <- 1
    tmb_penalty$gamma_penalty_type <- 1
    tmb_penalty$gamma_param1       <- penalty$gamma_shape
    tmb_penalty$gamma_param2       <- penalty$gamma_rate

  } else if (!is.null(penalty$gamma_mean) && !is.null(penalty$gamma_sd)) {
    warning("gamma_type not specified; defaulting to 'lognormal'. Set gamma_type explicitly.")
    tmb_penalty$use_gamma_penalty  <- 1
    tmb_penalty$gamma_penalty_type <- 3
    tmb_penalty$gamma_param1       <- penalty$gamma_mean
    tmb_penalty$gamma_param2       <- penalty$gamma_sd

  } else if (!is.null(penalty$gamma) && is.function(penalty$gamma)) {
    warning("Using function-based gamma penalty. Defaulting to Gamma(2,1).")
    tmb_penalty$use_gamma_penalty  <- 1
    tmb_penalty$gamma_penalty_type <- 1
    tmb_penalty$gamma_param1       <- 2
    tmb_penalty$gamma_param2       <- 1
  }

  # ===========================================================================
  # RHO PENALTY
  # ===========================================================================
  if (!is.null(penalty$rho_type)) {
    tmb_penalty$use_rho_penalty <- 1
    if (penalty$rho_type == "gamma") {
      # Gamma with mean rho_mean and sd rho_sd (natural scale) -> shape, rate;
      # explicit rho_shape / rho_rate take precedence if supplied
      tmb_penalty$rho_penalty_type <- 1
      tmb_penalty$rho_param1 <- if (!is.null(penalty$rho_shape)) penalty$rho_shape
                                else (penalty$rho_mean / penalty$rho_sd)^2
      tmb_penalty$rho_param2 <- if (!is.null(penalty$rho_rate)) penalty$rho_rate
                                else penalty$rho_mean / penalty$rho_sd^2
    } else if (penalty$rho_type == "normal") {
      tmb_penalty$rho_penalty_type <- 2
      tmb_penalty$rho_param1       <- penalty$rho_mean
      tmb_penalty$rho_param2       <- penalty$rho_sd
    } else if (penalty$rho_type == "lognormal") {
      tmb_penalty$rho_penalty_type <- 3
      tmb_penalty$rho_param1       <- penalty$rho_mean
      tmb_penalty$rho_param2       <- penalty$rho_sd
    }
  } else if (!is.null(penalty$rho_mean) && !is.null(penalty$rho_sd)) {
    tmb_penalty$use_rho_penalty  <- 1
    tmb_penalty$rho_penalty_type <- 3
    tmb_penalty$rho_param1       <- penalty$rho_mean
    tmb_penalty$rho_param2       <- penalty$rho_sd
  }

  # ===========================================================================
  # NU PENALTY (log-normal on the egg-output shape; on the log scale)
  # ===========================================================================
  if (!is.null(penalty$nu_mean) && !is.null(penalty$nu_sd)) {
    tmb_penalty$use_nu_penalty <- 1
    tmb_penalty$nu_param1      <- penalty$nu_mean
    tmb_penalty$nu_param2      <- penalty$nu_sd
  }

  # omega1 has no penalty and no corresponding TMB data fields.

  return(tmb_penalty)
}

##' @title Fit DSGM using TMB
##' @description MCML estimation using TMB for automatic differentiation.
##'
##' @param vary_k Logical. STH only — see \code{dsgm()}.
##' @param omega1_start Starting value for \eqn{\omega_1} when \code{vary_k = TRUE}.
##' @param intensity_family Integer; 0 = shifted Gamma, 1 = shifted NegBin2 (C - 1 ~ NB2), 2 = exact (STH only).
##' @param worm_family Integer; 0 = Negative Binomial, 1 = Poisson (LF only).
##'   Passed straight through to \code{.dsgm_fit_tmb_lf_mdiag()}; ignored for
##'   \code{model = "sth"}.
##' @param egg_overdisp Logical (STH only). If \code{TRUE}, the egg layer is
##'   \eqn{Y \mid W \sim NB2((\rho/v) W, \nu)}; see \code{dsgm()}.
##' @param fix_nu Optional value at which \eqn{\nu} is held fixed (STH only).
##' @param w_max Truncation of the sum over \eqn{W} in \eqn{P(Y = 0)} (STH only).
##' @param pos_hi Upper limit of the sum over \eqn{W} for each positive count
##'   (exact family, STH only); \code{NULL} = \code{w_max} for all.
##' @param mating,p_f Mated-female egg production (exact family); see \code{dsgm()}.
##' @param auto_windows Logical (exact family). If \code{TRUE}, the limits of
##'   the sums over \eqn{W} are reset per observation group from the samples
##'   of \eqn{S}: the worm-burden tail length of a group is taken at three
##'   times its largest sampled mean burden, \eqn{P(Y = 0)} is summed to that
##'   length and each positive count \eqn{c} to \eqn{c v / \rho_{lo}} plus
##'   that length, with \eqn{\rho_{lo} = \rho_0 / 3}.
##' @keywords internal
##' @importFrom TMB MakeADFun sdreport
##' @importFrom stats nlminb
dsgm_fit_tmb <- function(y_prev            = NULL,
                         intensity_data    = NULL,
                         D,
                         coords,
                         ID_coords,
                         int_mat           = NULL,
                         survey_times_data = NULL,
                         mda_times         = NULL,
                         par0,
                         cov_offset,
                         fix_alpha_W       = NULL,
                         fix_gamma_W       = NULL,
                         penalty           = NULL,
                         S_samples_obj,
                         model             = "sth",
                         y_counts          = NULL,
                         units_m           = NULL,
                         which_diag        = NULL,
                         gamma_sens        = 0.97,
                         fix_k             = NULL,
                         worm_family       = 0L,        # <-- NEW
                         fix_tau2          = NULL,
                         use_mda           = TRUE,
                         intensity_family  = 0L,
                         std_factor        = NULL,
                         vary_k            = FALSE,
                         omega1_start      = 0.5,
                         egg_overdisp      = FALSE,
                         fix_nu            = NULL,
                         w_max             = 60L,
                         pos_hi            = NULL,
                         auto_windows      = FALSE,
                         mating            = FALSE,
                         p_f               = 0.5,
                         survey_re         = FALSE,
                         use_hessian_refinement = TRUE,
                         messages          = TRUE) {

  model <- match.arg(model, c("sth", "lf_mdiag"))

  if (model == "lf_mdiag") {
    return(.dsgm_fit_tmb_lf_mdiag(
      y_counts          = y_counts,
      units_m           = units_m,
      which_diag        = which_diag,
      D                 = D,
      coords            = coords,
      ID_coords         = ID_coords,
      cov_offset        = cov_offset,
      gamma_sens        = gamma_sens,
      fix_k             = fix_k,
      worm_family       = worm_family,       # <-- NEW
      mating            = mating,
      p_f               = p_f,
      fix_tau2          = fix_tau2,
      use_mda           = use_mda,
      int_mat           = int_mat,
      survey_times_data = survey_times_data,
      mda_times         = mda_times,
      fix_alpha_W       = fix_alpha_W,
      fix_gamma_W       = fix_gamma_W,
      penalty           = penalty,
      par0              = par0,
      S_samples_obj     = S_samples_obj,
      messages          = messages
    ))
  }

  # ---------------------------------------------------------------------------
  # STH branch — unchanged, worm_family not applicable
  # ---------------------------------------------------------------------------
  n         <- length(y_prev)
  n_loc     <- nrow(coords)
  S_samples <- S_samples_obj$S_samples
  pos_idx   <- which(y_prev == 1) - 1L
  if (is.null(std_factor)) std_factor <- rep(1, n)
  if (length(std_factor) != n) stop("'std_factor' must have length n")

  vary_k_int <- as.integer(vary_k)

  if (messages) message("Preprocessing sparse MDA matrix...")
  mda_sparse_idx <- which(int_mat > 0, arr.ind = TRUE)
  if (nrow(mda_sparse_idx) > 0) {
    mda_i        <- as.integer(mda_sparse_idx[, 1] - 1)
    mda_j        <- as.integer(mda_sparse_idx[, 2] - 1)
    mda_coverage <- as.numeric(int_mat[mda_sparse_idx])
    n_mda_pairs  <- length(mda_i)
  } else {
    mda_i <- integer(0); mda_j <- integer(0)
    mda_coverage <- numeric(0); n_mda_pairs <- 0L
  }
  if (messages) {
    sparsity <- 100 * (1 - n_mda_pairs / (n * length(mda_times)))
    message(sprintf("  MDA matrix sparsity: %.1f%% (reduced from %d to %d entries)",
                    sparsity, n * length(mda_times), n_mda_pairs))
  }

  if (messages) message("Compressing distance matrix...")
  dist_vec <- as.numeric(dist(coords))
  if (messages) {
    full_size       <- n_loc * n_loc * 8 / (1024^2)
    compressed_size <- length(dist_vec) * 8 / (1024^2)
    message(sprintf("  Distance matrix: %.2f MB -> %.2f MB (%.1f%% reduction)",
                    full_size, compressed_size,
                    100 * (1 - compressed_size / full_size)))
  }

  tmb_penalty <- convert_penalty_to_tmb(penalty)

  # Collapse observations sharing mu_W (same location, survey time, covariates,
  # offset and MDA history); exact, see R/sth_obs_groups.R
  grp_data <- .sth_obs_groups(y_prev         = y_prev,
                              intensity_data = intensity_data,
                              D              = D,
                              cov_offset     = cov_offset,
                              ID_coords      = ID_coords - 1L,
                              survey_times   = survey_times_data,
                              int_mat        = int_mat,
                              std_factor     = std_factor,
                              pos_hi         = if (is.null(pos_hi)) rep(w_max, sum(y_prev == 1)) else pos_hi)
  if (messages)
    message(sprintf("  Observation groups: %d observations -> %d groups (%d with positives)",
                    n, grp_data$n_groups, length(grp_data$pgrp)))
  grp_data$n_groups <- NULL
  grp_data$pos_grp  <- NULL       # used by the Stan sampler only
  grp_data$pg_start <- NULL
  grp_data$pg_n     <- NULL

  # Limits of the sums over W (exact family): per group, from the S samples
  G_all <- length(grp_data$grp_rep)
  w0_g  <- rep(as.integer(w_max), G_all)
  if (isTRUE(auto_windows) && as.integer(intensity_family) == 2L) {
    rep_obs  <- grp_data$grp_rep + 1L
    aW_0 <- if (!is.null(fix_alpha_W)) fix_alpha_W else if (!is.null(par0$alpha_W)) par0$alpha_W else 0
    gW_0 <- if (!is.null(fix_gamma_W)) fix_gamma_W else if (!is.null(par0$gamma_W)) par0$gamma_W else 1
    mda_par0 <- if (use_mda) compute_mda_effect(survey_times_data, mda_times, int_mat,
                                                aW_0, gW_0, kappa = 1) else rep(1, n)
    eta_g    <- as.numeric(D %*% par0$beta + cov_offset)[rep_obs] +
      log(pmax(mda_par0[rep_obs], 1e-300))
    Smax_g   <- apply(S_samples[, ID_coords[rep_obs], drop = FALSE], 2, max)
    mu_max_g <- 3 * exp(eta_g + Smax_g)
    o1_w     <- if (vary_k) { if (!is.null(par0$omega1)) par0$omega1 else omega1_start } else 0
    wt_g <- vapply(mu_max_g, function(mm) {
      mg <- exp(seq(log(mm) - 12, log(mm), length.out = 30))
      max(stats::qnbinom(1 - 1e-10, size = par0$k * mg^o1_w, mu = mg), 1)
    }, numeric(1))
    w0_g <- as.integer(pmin(pmax(wt_g, 10), 5000))
    ex_g <- rep(grp_data$pgrp + 1L, grp_data$ex_n)          # group of each ordered positive
    v_g  <- as.numeric(std_factor[rep_obs])
    grp_data$ex_hi <- as.integer(pmin(ceiling(grp_data$ex_y * v_g[ex_g] * 3 / par0$rho) +
                                        wt_g[ex_g], 5000))
    if (messages)
      message(sprintf(paste0("  Exact likelihood: P(Y = 0) summed to w = %d-%d (median %d); ",
                             "positive counts to w = %d-%d (median %d)"),
                      min(w0_g), max(w0_g), as.integer(stats::median(w0_g)),
                      min(grp_data$ex_hi), max(grp_data$ex_hi),
                      as.integer(stats::median(grp_data$ex_hi))))
  }

  # nu: estimated when egg_overdisp = TRUE and fix_nu is NULL; penalised only then
  est_nu <- isTRUE(egg_overdisp) && is.null(fix_nu)
  if (!est_nu) tmb_penalty$use_nu_penalty <- 0

  make_data <- function(compute_denom, log_denom_vals) {
    c(grp_data, list(
      y_prev                   = y_prev,
      intensity_data           = intensity_data,
      pos_idx                  = pos_idx,
      D                        = D,
      cov_offset               = cov_offset,
      std_factor               = as.numeric(std_factor),
      S_samples                = S_samples,
      ID_coords                = ID_coords - 1L,
      dist_vec                 = dist_vec,
      n_loc                    = as.integer(n_loc),
      use_nugget               = as.integer(isTRUE(survey_re)),
      survey_times             = survey_times_data,
      mda_times                = mda_times,
      mda_i                    = mda_i,
      mda_j                    = mda_j,
      mda_coverage             = mda_coverage,
      n_mda_pairs              = as.integer(n_mda_pairs),
      use_alpha_penalty        = tmb_penalty$use_alpha_penalty,
      alpha_penalty_type       = tmb_penalty$alpha_penalty_type,
      alpha_param1             = tmb_penalty$alpha_param1,
      alpha_param2             = tmb_penalty$alpha_param2,
      use_gamma_penalty        = tmb_penalty$use_gamma_penalty,
      gamma_penalty_type       = tmb_penalty$gamma_penalty_type,
      gamma_param1             = tmb_penalty$gamma_param1,
      gamma_param2             = tmb_penalty$gamma_param2,
      use_rho_penalty          = tmb_penalty$use_rho_penalty,
      rho_penalty_type         = tmb_penalty$rho_penalty_type,
      rho_param1               = tmb_penalty$rho_param1,
      rho_param2               = tmb_penalty$rho_param2,
      compute_denominator_only = as.integer(compute_denom),
      log_denominator_vals     = log_denom_vals,
      intensity_family         = as.integer(intensity_family),
      vary_k                   = vary_k_int,
      egg_overdisp             = as.integer(isTRUE(egg_overdisp)),
      w_max                    = as.integer(max(w0_g)),
      w0_g                     = as.integer(w0_g),
      mating                   = as.integer(isTRUE(mating)),
      p_f                      = p_f,
      use_nu_penalty           = as.integer(tmb_penalty$use_nu_penalty),
      nu_param1                = tmb_penalty$nu_param1,
      nu_param2                = tmb_penalty$nu_param2
    ))
  }

  omega1_init <- if (!is.null(par0$omega1)) par0$omega1 else omega1_start

  parameters <- list(
    beta        = par0$beta,
    log_k       = log(par0$k),
    log_rho     = log(par0$rho),
    logit_alpha = qlogis(par0$alpha_W),
    log_gamma   = log(par0$gamma_W),
    log_sigma2  = log(par0$sigma2),
    log_phi     = log(par0$phi),
    omega1      = omega1_init,
    log_nu      = if (!is.null(fix_nu)) log(fix_nu)
                  else if (!is.null(par0$nu) && is.finite(par0$nu)) log(par0$nu)
                  else 0.0,
    log_nu2     = if (isTRUE(survey_re)) log(par0$tau2 / par0$sigma2) else 0.0
  )

  map_list <- list()

  if (!est_nu) {
    if (!isTRUE(egg_overdisp)) parameters$log_nu <- 0.0
    map_list$log_nu <- factor(NA)
  }

  if (!vary_k) {
    parameters$omega1 <- 0.0
    map_list$omega1   <- factor(NA)
  }

  if (!isTRUE(survey_re)) map_list$log_nu2 <- factor(NA)

  if (!use_mda) {
    map_list$logit_alpha <- factor(NA)
    map_list$log_gamma   <- factor(NA)
  } else {
    if (!is.null(fix_alpha_W)) {
      parameters$logit_alpha <- qlogis(fix_alpha_W)
      map_list$logit_alpha   <- factor(NA)
    }
    if (!is.null(fix_gamma_W)) {
      parameters$log_gamma <- log(fix_gamma_W)
      map_list$log_gamma   <- factor(NA)
    }
  }
  tmb_map <- if (length(map_list) > 0) map_list else NULL

  obj_d <- TMB::MakeADFun(
    data       = make_data(1L, numeric(nrow(S_samples))),
    parameters = parameters,
    map        = tmb_map,
    DLL        = "RiskMapNTDtest",
    silent     = TRUE
  )
  obj_d$fn()
  log_denominator_vals <- obj_d$report()$log_f_vals
  rm(obj_d); gc()   # release the denominator tape before building the main objective

  if (messages) message("Building TMB objective for optimization...")
  obj <- TMB::MakeADFun(
    data       = make_data(0L, log_denominator_vals),
    parameters = parameters,
    map        = tmb_map,
    DLL        = "RiskMapNTDtest",
    silent     = !messages
  )

  obj_at_par0      <- obj$fn(obj$par)
  expected_penalty <- 0
  if (tmb_penalty$use_alpha_penalty == 1 && tmb_penalty$alpha_penalty_type == 1) {
    expected_penalty <- expected_penalty -
      (tmb_penalty$alpha_param1 - 1) * log(par0$alpha_W) -
      (tmb_penalty$alpha_param2 - 1) * log(1 - par0$alpha_W)
  }
  if (tmb_penalty$use_gamma_penalty == 1) {
    if (tmb_penalty$gamma_penalty_type == 1) {
      expected_penalty <- expected_penalty -
        (tmb_penalty$gamma_param1 - 1) * log(par0$gamma_W) +
        tmb_penalty$gamma_param2 * par0$gamma_W
    } else if (tmb_penalty$gamma_penalty_type == 2) {
      d <- par0$gamma_W - tmb_penalty$gamma_param1
      expected_penalty <- expected_penalty + 0.5 * d^2 / tmb_penalty$gamma_param2^2
    } else if (tmb_penalty$gamma_penalty_type == 3) {
      d <- log(par0$gamma_W) - tmb_penalty$gamma_param1
      expected_penalty <- expected_penalty + 0.5 * d^2 / tmb_penalty$gamma_param2^2
    }
  }
  if (tmb_penalty$use_rho_penalty == 1) {
    if (tmb_penalty$rho_penalty_type == 1) {
      expected_penalty <- expected_penalty -
        (tmb_penalty$rho_param1 - 1) * log(par0$rho) +
        tmb_penalty$rho_param2 * par0$rho
    } else if (tmb_penalty$rho_penalty_type == 2) {
      d <- par0$rho - tmb_penalty$rho_param1
      expected_penalty <- expected_penalty + 0.5 * d^2 / tmb_penalty$rho_param2^2
    } else if (tmb_penalty$rho_penalty_type == 3) {
      d <- log(par0$rho) - tmb_penalty$rho_param1
      expected_penalty <- expected_penalty + 0.5 * d^2 / tmb_penalty$rho_param2^2
    }
  }

  if (tmb_penalty$use_nu_penalty == 1) {
    d <- parameters$log_nu - tmb_penalty$nu_param1
    expected_penalty <- expected_penalty + 0.5 * d^2 / tmb_penalty$nu_param2^2
  }

  if (abs(obj_at_par0 - expected_penalty) > 0.1)
    stop("SANITY CHECK FAILED: NLL at theta_0 != penalty. Check denominator computation.")

  if (messages) message("Optimising...")
  opt <- nlminb(obj$par, obj$fn, obj$gr,
                control = list(eval.max = 500,
                               iter.max = 250,
                               step.min = 1e-4,
                               step.max = 0.5,
                               trace    = ifelse(messages, 1, 0)))

  if (messages) message("Computing standard errors...")
  sdr     <- TMB::sdreport(obj)
  par_est <- summary(sdr, "report")

  omega1_est <- par_est["omega1", "Estimate"]
  omega1_se  <- par_est["omega1", "Std. Error"]

  result <- list(
    params = c(
      list(
        beta   = obj$env$parList()$beta,
        k      = par_est["k", "Estimate"],
        rho    = par_est["rho", "Estimate"],
        sigma2 = par_est["sigma2", "Estimate"],
        phi    = par_est["phi", "Estimate"]
      ),
      if (use_mda) list(
        alpha_W = par_est["alpha_W", "Estimate"],
        gamma_W = par_est["gamma_W", "Estimate"]
      ),
      if (vary_k) list(omega1 = omega1_est),
      if (isTRUE(egg_overdisp)) list(nu = if (est_nu) par_est["nu", "Estimate"] else fix_nu),
      if (isTRUE(survey_re)) list(tau2 = par_est["tau2", "Estimate"])
    ),
    params_se = c(
      list(
        beta   = summary(sdr, "fixed")[grepl("beta", rownames(summary(sdr, "fixed"))), "Std. Error"],
        k      = par_est["k",      "Std. Error"],
        rho    = par_est["rho",    "Std. Error"],
        sigma2 = par_est["sigma2", "Std. Error"],
        phi    = par_est["phi",    "Std. Error"]
      ),
      if (use_mda) list(
        alpha_W = par_est["alpha_W", "Std. Error"],
        gamma_W = par_est["gamma_W", "Std. Error"]
      ),
      if (vary_k) list(omega1 = omega1_se),
      if (isTRUE(egg_overdisp)) list(nu = if (est_nu) par_est["nu", "Std. Error"] else NA_real_),
      if (isTRUE(survey_re)) list(tau2 = par_est["tau2", "Std. Error"])
    ),
    vary_k           = vary_k,
    survey_re        = isTRUE(survey_re),
    egg_overdisp     = isTRUE(egg_overdisp),
    fix_nu           = fix_nu,
    convergence      = opt$convergence,
    log_likelihood   = -opt$objective,
    message          = opt$message,
    iterations       = opt$iterations,
    evaluations      = opt$evaluations,
    tmb_obj          = obj,
    tmb_opt          = opt,
    tmb_sdr          = sdr,
    posterior_samples = S_samples_obj
  )
  return(result)
}


##' @title Fit LF multi-diagnostic model via TMB-MCML
##' @description Internal engine for fitting \code{dsgm(model = "lf_mdiag")}
##'   via Monte Carlo Maximum Likelihood using TMB. Supports both a
##'   Negative Binomial and an exact Poisson (omega -> infinity limit)
##'   latent worm burden.
##' @param mating,p_f Mated-female MF production (Poisson branch only); see
##'   \code{dsgm()}.
##' @param worm_family Integer; 0 = Negative Binomial, 1 = Poisson. Under
##'   Poisson, \code{log_omega} is mapped out of the TMB optimisation via
##'   \code{map=} (fixed at its initial value, never differentiated), since
##'   the likelihood in \code{dsgm_mdiag.cpp} does not read \code{omega} in
##'   that branch. \code{k} is reported as \code{Inf} in the returned params.
##' @keywords internal
.dsgm_fit_tmb_lf_mdiag <- function(y_counts, units_m, which_diag, D, coords,
                                   ID_coords, cov_offset, gamma_sens,
                                   fix_k, worm_family = 0L,
                                   mating = FALSE, p_f = 0.5,
                                   fix_tau2 = NULL, use_mda,
                                   int_mat, survey_times_data, mda_times,
                                   fix_alpha_W, fix_gamma_W, penalty,
                                   par0, S_samples_obj, messages) {

  .load_dsgm_mdiag(messages = messages)

  # Defensive: worm_family must never reach as.integer() as NULL/zero-length.
  # If a caller upstream fails to pass it through, fall back to Negative
  # Binomial (0L) rather than producing a zero-length DATA_INTEGER that
  # MakeADFun rejects with "Expected scalar. Got length=0".
  if (is.null(worm_family) || length(worm_family) == 0)
    worm_family <- 0L
  worm_family_int <- as.integer(worm_family)   # 0 = negbin, 1 = poisson

  n         <- length(y_counts)
  n_loc     <- nrow(coords)
  S_samples <- S_samples_obj$S_samples
  n_samples <- nrow(S_samples)
  dist_vec  <- as.numeric(dist(coords))

  tmb_penalty <- convert_penalty_to_tmb(penalty)

  if (use_mda) {
    if (messages) message("  Preprocessing MDA matrix (lf_mdiag)...")
    mda_sparse   <- which(int_mat > 0, arr.ind = TRUE)
    mda_i        <- as.integer(mda_sparse[, 1] - 1L)
    mda_j        <- as.integer(mda_sparse[, 2] - 1L)
    mda_coverage <- as.numeric(int_mat[mda_sparse])
    n_mda_pairs  <- length(mda_i)
  } else {
    mda_i <- integer(0); mda_j <- integer(0)
    mda_coverage <- numeric(0); n_mda_pairs <- 0L
    survey_times_data <- rep(0, n); mda_times <- 0
  }

  tmb_data <- list(
    y                    = as.integer(y_counts),
    units_m              = as.integer(units_m),
    is_mf                = as.integer(which_diag),
    D                    = D,
    cov_offset           = cov_offset,
    S_samples            = S_samples,
    ID_coords            = as.integer(ID_coords - 1L),
    dist_vec             = dist_vec,
    n_loc                = as.integer(n_loc),
    gamma_sens           = gamma_sens,
    mating               = as.integer(isTRUE(mating)),
    p_f                  = as.numeric(p_f),
    worm_family          = worm_family_int,
    fix_omega            = as.integer(!is.null(fix_k)),
    fixed_omega_val      = if (!is.null(fix_k)) as.numeric(fix_k) else 0.0,
    use_mda              = as.integer(use_mda),
    survey_times         = survey_times_data,
    mda_times            = mda_times,
    mda_i                = mda_i,
    mda_j                = mda_j,
    mda_coverage         = mda_coverage,
    n_mda_pairs          = as.integer(n_mda_pairs),
    use_alpha_W_penalty  = as.integer(tmb_penalty$use_alpha_penalty),
    alpha_W_penalty_type = as.integer(tmb_penalty$alpha_penalty_type),
    alpha_W_param1       = tmb_penalty$alpha_param1,
    alpha_W_param2       = tmb_penalty$alpha_param2,
    use_gamma_W_penalty  = as.integer(tmb_penalty$use_gamma_penalty),
    gamma_W_penalty_type = as.integer(tmb_penalty$gamma_penalty_type),
    gamma_W_param1       = tmb_penalty$gamma_param1,
    gamma_W_param2       = tmb_penalty$gamma_param2
  )

  tmb_params <- list(
    beta          = par0$beta,
    log_sigma2    = log(par0$sigma2),
    log_phi       = log(par0$phi),
    log_nu2       = log(max(if (!is.null(fix_tau2)) fix_tau2 else par0$tau2,
                            1e-10) / par0$sigma2),
    # par0$k may be NULL (worm_family = "poisson", where omega does not
    # exist) or Inf (returned by a previous Poisson fit). Under Poisson
    # log_omega is mapped out below and never enters the likelihood, but
    # MakeADFun still needs a finite starting value.
    log_omega     = log(if (!is.null(fix_k)) fix_k
                        else if (!is.null(par0$k) && is.finite(par0$k)) par0$k
                        else 1.0),
    log_alpha     = log(par0$rho),
    logit_alpha_W = if (use_mda) qlogis(par0$alpha_W) else 0.0,
    log_gamma_W   = if (use_mda) log(par0$gamma_W)    else 0.0
  )

  map_list <- list()
  if (!is.null(fix_tau2)) map_list$log_nu2   <- factor(NA)

  # omega is only active under the Negative Binomial branch, and only
  # when it isn't separately fixed via fix_k.
  if (worm_family_int == 1L) {
    tmb_params$log_omega <- 0.0
    map_list$log_omega   <- factor(NA)
  } else if (!is.null(fix_k)) {
    map_list$log_omega <- factor(NA)
  }

  if (!use_mda) {
    map_list$logit_alpha_W <- factor(NA)
    map_list$log_gamma_W   <- factor(NA)
  } else {
    if (!is.null(fix_alpha_W)) {
      tmb_params$logit_alpha_W <- qlogis(fix_alpha_W)
      map_list$logit_alpha_W   <- factor(NA)
    }
    if (!is.null(fix_gamma_W)) {
      tmb_params$log_gamma_W <- log(fix_gamma_W)
      map_list$log_gamma_W   <- factor(NA)
    }
  }
  make_map <- function() if (length(map_list) > 0) map_list else NULL

  if (messages) message("  Computing IS denominator at theta_0 (lf_mdiag)...")
  obj_d <- TMB::MakeADFun(
    data       = c(tmb_data, list(compute_denominator_only = 1L,
                                  log_denominator_vals = numeric(n_samples))),
    parameters = tmb_params,
    map        = make_map(),
    DLL        = "dsgm_mdiag",
    silent     = TRUE
  )
  obj_d$fn()
  log_denom <- obj_d$report()$log_f_vals
  rm(obj_d); gc()   # release the denominator tape before building the main objective

  if (messages) message("  Building MCML objective (lf_mdiag)...")
  obj <- TMB::MakeADFun(
    data       = c(tmb_data, list(compute_denominator_only = 0L,
                                  log_denominator_vals = log_denom)),
    parameters = tmb_params,
    map        = make_map(),
    DLL        = "dsgm_mdiag",
    silent     = !messages
  )

  if (messages) message("  Optimising...")
  opt <- nlminb(obj$par, obj$fn, obj$gr,
                control = list(eval.max = 1000, iter.max = 500,
                               trace = ifelse(messages, 1, 0)))

  if (messages) message("  Computing standard errors...")
  sdr     <- TMB::sdreport(obj)
  par_rep <- summary(sdr, "report")
  fix_par <- summary(sdr, "fixed")
  b_rows  <- grepl("^beta", rownames(fix_par))

  ge  <- function(nm) par_rep[nm, "Estimate"]
  gse <- function(nm) par_rep[nm, "Std. Error"]

  params <- list(
    beta   = fix_par[b_rows, "Estimate"],
    sigma2 = ge("sigma2"),
    phi    = ge("phi"),
    tau2   = if (!is.null(fix_tau2)) fix_tau2 else ge("tau2"),
    # 'k' (omega) does not exist in ADREPORT under Poisson (see
    # dsgm_mdiag.cpp: only ADREPORT'd when !poisson_worm). Report Inf so
    # downstream code that reads coef(fit)$k still works: the NB
    # prevalence formula 1-(k/(k+mu*c))^k -> 1-exp(-mu*c) as k -> Inf
    # in ordinary R arithmetic.
    k      = if (worm_family_int == 1L) Inf
    else if (!is.null(fix_k)) fix_k else ge("omega"),
    rho    = ge("alpha")
  )
  params_se <- list(
    beta   = fix_par[b_rows, "Std. Error"],
    sigma2 = gse("sigma2"),
    phi    = gse("phi"),
    tau2   = if (!is.null(fix_tau2)) NA else gse("tau2"),
    k      = if (worm_family_int == 1L || !is.null(fix_k)) NA
    else gse("omega"),
    rho    = gse("alpha")
  )
  if (use_mda) {
    params$alpha_W    <- ge("alpha_W");  params_se$alpha_W <- gse("alpha_W")
    params$gamma_W    <- ge("gamma_W");  params_se$gamma_W <- gse("gamma_W")
  }

  list(
    params            = params,
    params_se         = params_se,
    vary_k            = FALSE,
    worm_family       = if (worm_family_int == 1L) "poisson" else "negbin",
    convergence       = opt$convergence,
    log_likelihood    = -opt$objective,
    message           = opt$message,
    iterations        = opt$iterations,
    evaluations       = opt$evaluations,
    gamma_sens        = gamma_sens,
    fix_k             = fix_k,
    use_mda           = use_mda,
    tmb_obj           = obj,
    tmb_opt           = opt,
    tmb_sdr           = sdr,
    posterior_samples = S_samples_obj
  )
}
