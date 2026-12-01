##' Prevalence and conditional moments of the STH egg layer
##'
##' Computes, for a negative binomial worm burden \eqn{W \sim NB(\mu, k)} and
##' an egg layer with detection rate per worm \eqn{r = \rho / v}, the
##' probability of a positive count and the mean and variance of the count
##' given that it is positive.
##'
##' With \code{nu = Inf} the egg layer is \eqn{Y \mid W \sim Poisson(r W)} and
##' \eqn{P(Y > 0) = 1 - [k / (k + \mu(1 - e^{-r}))]^k}. With finite \code{nu}
##' it is \eqn{Y \mid W \sim NB2(r W, \nu)}, i.e. egg output for a given burden
##' has a Gamma(\eqn{\nu}, mean 1) multiplier with coefficient of variation
##' \eqn{1/\sqrt{\nu}}, and
##' \deqn{P(Y = 0) = \sum_{w \ge 0} P(W = w) (1 + r w / \nu)^{-\nu},}
##' evaluated up to \code{w_max}; the remaining tail mass is multiplied by the
##' term at \code{w_max + 1}, exactly as in \code{src/dsgm_tmb.cpp} and
##' \code{inst/stan/dsgm_spatial.stan}.
##'
##' All arguments may be scalars, vectors or matrices of conformable size.
##'
##' @param mu Mean worm burden.
##' @param k Aggregation parameter of the worm burden.
##' @param r Mean number of eggs per worm in the sample examined, \eqn{\rho / v}.
##' @param nu Shape of the egg-output multiplier; \code{Inf} gives the Poisson layer.
##' @param w_max Truncation point of the sum over \eqn{W} (finite \code{nu} only).
##' @param mating Logical. If \code{TRUE}, eggs come from mated females only:
##'   \eqn{W} is the number of females, \eqn{W^* \sim NB(\mu / p_f, k)} the
##'   total and a host's females are mated if it harbours at least one male.
##' @param p_f Probability that a worm is female (\code{mating = TRUE}).
##' @return A list with \code{prev} (\eqn{P(Y > 0)}), \code{mu_C}
##'   (\eqn{E[Y \mid Y > 0]}) and \code{sigma2_C} (\eqn{Var[Y \mid Y > 0]}),
##'   each with the dimensions of \code{mu}. No clamping is applied.
##' @keywords internal
.sth_egg_layer <- function(mu, k, r, nu = Inf, w_max = 60L,
                           mating = FALSE, p_f = 0.5) {

  if (isTRUE(mating)) {
    # Mated females: P(W~ = w) = NB(w; mu, k) - p_f^w NB(w; mu / p_f, k), w >= 1
    if (is.null(nu) || !is.finite(nu)) {
      eta  <- 1 + (1 - p_f) * mu / (p_f * k)
      prev <- 1 - eta^(-k) - (k / (k + mu * (1 - exp(-r))))^k +
        (k / (k + mu * (1 / p_f - exp(-r))))^k
    } else {
      hz  <- function(w) (1 + r * w / nu)^(-nu)
      q1  <- mu / (mu + k)
      mu2 <- mu / p_f
      q2  <- mu2 / (mu2 + k) * p_f
      p1  <- (k / (k + mu))^k                 # P(W = 0)
      p2  <- (k / (k + mu2))^k                # p_f^0 NB(0; mu / p_f, k)
      cum <- p1
      p0  <- p1
      for (w in seq_len(w_max)) {
        p1  <- p1 * (w - 1 + k) / w * q1
        p2  <- p2 * (w - 1 + k) / w * q2
        cum <- cum + p1
        p0  <- p0 + p1 * hz(w) + p2 * (1 - hz(w))
      }
      p0   <- p0 + pmax(1 - cum, 0) * hz(w_max + 1)
      prev <- 1 - p0
    }
    return(list(prev = prev, mu_C = r * .sth_mated_mean(mu, k, p_f) / prev,
                sigma2_C = NA_real_))
  }

  if (is.null(nu) || !is.finite(nu)) {
    prev   <- 1 - (k / (k + mu * (1 - exp(-r))))^k
    inv_nu <- 0
  } else {
    q   <- mu / (mu + k)
    pw  <- (k / (k + mu))^k
    cum <- pw
    p0  <- pw
    for (w in seq_len(w_max)) {
      pw  <- pw * (w - 1 + k) / w * q
      cum <- cum + pw
      p0  <- p0 + pw * (1 + r * w / nu)^(-nu)
    }
    p0     <- p0 + pmax(1 - cum, 0) * (1 + r * (w_max + 1) / nu)^(-nu)
    prev   <- 1 - p0
    inv_nu <- 1 / nu
  }

  mu_C     <- r * mu / prev
  sigma2_C <- (r * mu * (1 + r)) / prev +
    (r^2 * mu^2 / prev) * (1 / k + 1 - 1 / prev) +
    r^2 * inv_nu * (mu + mu^2 / k + mu^2) / prev

  list(prev = prev, mu_C = mu_C, sigma2_C = sigma2_C)
}

##' Mean number of mated female worms
##'
##' \eqn{E(\tilde W) = \mu \{1 - \eta^{-(k+1)}\}}, with
##' \eqn{\eta = 1 + (1 - p_f)\mu / (p_f k)}, when each host's females are
##' mated if it harbours at least one male (\eqn{W^* \sim NB(\mu / p_f, k)},
##' \eqn{W \mid W^* \sim Bin(W^*, p_f)}).
##' @keywords internal
.sth_mated_mean <- function(mu, k, p_f = 0.5) {
  eta <- 1 + (1 - p_f) * mu / (p_f * k)
  mu * (1 - eta^(-(k + 1)))
}

##' Exact distribution of a positive STH egg count
##'
##' \code{.sth_pos_lpmf()} returns \eqn{\log P(Y = y \mid Y > 0)} under
##' \eqn{W \sim NB(\mu, k)} and \eqn{Y \mid W \sim NB2(r W, \nu)} (Poisson
##' when \code{nu = Inf}), with the sum over \eqn{W} truncated at
##' \code{w_max} as in \code{src/dsgm_tmb.cpp} (\code{intensity_family = 2}).
##' All arguments are vectors of the same length (or length one).
##'
##' @param y Positive egg counts.
##' @inheritParams .sth_egg_layer
##' @return A numeric vector of log-probabilities.
##' @keywords internal
.sth_pos_lpmf <- function(y, mu, k, r, nu = Inf, w_max = 60L,
                          mating = FALSE, p_f = 0.5) {
  n  <- max(length(y), length(mu), length(k), length(r))
  y  <- rep_len(y, n); mu <- rep_len(mu, n); k <- rep_len(k, n); r <- rep_len(r, n)
  w  <- seq_len(w_max)
  W  <- rep(w, each = n)                                     # n x w_max, column-major
  if (isTRUE(mating)) {
    # P(W~ = w) = NB(w; mu, k) - p_f^w NB(w; mu / p_f, k)
    pw <- stats::dnbinom(W, size = rep(k, w_max), mu = rep(mu, w_max)) -
      p_f^W * stats::dnbinom(W, size = rep(k, w_max), mu = rep(mu / p_f, w_max))
    lpw <- matrix(log(pmax(pw, 0)), n)
  } else {
    lpw <- matrix(stats::dnbinom(W, size = rep(k, w_max), mu = rep(mu, w_max), log = TRUE), n)
  }
  m   <- r * W
  lF  <- if (is.null(nu) || !is.finite(nu))
    matrix(stats::dpois(rep(y, w_max), m, log = TRUE), n)
  else
    matrix(stats::dnbinom(rep(y, w_max), size = nu, mu = m, log = TRUE), n)
  A  <- lpw + lF
  mx <- apply(A, 1, max)
  lj <- mx + log(rowSums(exp(A - mx)))                      # log P(Y = y)
  lj - log(.sth_egg_layer(mu, k, r, nu = nu, w_max = w_max,
                         mating = mating, p_f = p_f)$prev)
}

##' Simulate STH egg counts from the exact model
##'
##' \code{.sth_rsim()} draws \eqn{Y} and \code{.sth_rpos()} draws \eqn{Y} given
##' \eqn{Y > 0}, one value per element of \code{mu}. \code{.sth_rpos()} draws
##' \eqn{W} from its distribution given \eqn{W \ge 1} by inversion and redraws
##' only the elements with \eqn{Y = 0}.
##' @inheritParams .sth_egg_layer
##' @noRd
.sth_ry_given_w <- function(w, r, nu) {
  m <- r * w
  if (is.null(nu) || !is.finite(nu)) stats::rpois(length(m), m)
  else stats::rnbinom(length(m), size = nu, mu = m)
}

##' @noRd
.sth_rmated <- function(mu, k, p_f) {
  # W* ~ NB(mu / p_f, k), W | W* ~ Bin(W*, p_f); females mated if a male is present
  n  <- length(mu)
  ws <- stats::rnbinom(n, size = k, mu = mu / p_f)
  wf <- stats::rbinom(n, ws, p_f)
  wf * (ws - wf >= 1)
}

##' @noRd
.sth_rsim <- function(mu, k, r, nu = Inf, mating = FALSE, p_f = 0.5) {
  n <- length(mu); k <- rep_len(k, n); r <- rep_len(r, n)
  w <- if (isTRUE(mating)) .sth_rmated(mu, k, p_f) else stats::rnbinom(n, size = k, mu = mu)
  .sth_ry_given_w(w, r, nu)
}

##' @noRd
.sth_rpos <- function(mu, k, r, nu = Inf, max_iter = 1000L, mating = FALSE, p_f = 0.5) {
  n <- length(mu); k <- rep_len(k, n); r <- rep_len(r, n)
  y <- integer(n); todo <- seq_len(n)
  if (isTRUE(mating)) {
    # rejection: redraw the whole model for the elements still at zero
    for (it in seq_len(max_iter)) {
      if (!length(todo)) break
      yt <- .sth_ry_given_w(.sth_rmated(mu[todo], k[todo], p_f), r[todo], nu)
      y[todo] <- yt
      todo <- todo[yt == 0]
    }
    if (length(todo)) y[todo] <- 1L
    return(y)
  }
  p0 <- stats::dnbinom(0, size = k, mu = mu)
  for (it in seq_len(max_iter)) {
    if (!length(todo)) break
    u <- stats::runif(length(todo), p0[todo], 1)
    w <- pmax(stats::qnbinom(u, size = k[todo], mu = mu[todo]), 1)
    yt <- .sth_ry_given_w(w, r[todo], nu)
    y[todo] <- yt
    todo <- todo[yt == 0]
  }
  if (length(todo)) y[todo] <- 1L
  y
}

##' Limits of the sums over the worm burden for the exact likelihood
##'
##' The worm-burden tail length \code{w_tail} is the largest
##' \eqn{(1 - tol)} quantile of \eqn{W \sim NB(\mu, k(\mu))} over
##' \eqn{\mu \le} \code{mu_max}. \eqn{P(Y = 0)} is summed to
##' \code{max(w_min, w_tail)} (with the tail bound). The sum for a positive
##' count \eqn{c} with standardisation factor \eqn{v} stops at
##' \eqn{\lceil c v / \rho_{lo} \rceil + w_{tail}}, with
##' \eqn{\rho_{lo} = \rho_0 / } \code{rho_factor}: it covers the burdens
##' that produce \eqn{c} for any \eqn{\rho \ge \rho_{lo}}, plus the length
##' over which \eqn{P(W = w)} decays by \code{tol} beyond them.
##'
##' @param y Positive counts. @param v Their standardisation factors.
##' @param rho0 Current value of \eqn{\rho}. @param mu_max Largest plausible
##'   mean burden. @param k_fun Function giving the aggregation at \eqn{\mu}.
##' @return A list with \code{hi} (one limit per positive) and \code{w_max}
##'   (limit for \eqn{P(Y = 0)}).
##' @keywords internal
.sth_windows <- function(y, v, rho0, mu_max, k_fun, tol = 1e-10,
                         rho_factor = 3, w_min = 60L, cap = 5000L) {
  mu_grid <- exp(seq(log(mu_max) - 12, log(mu_max), length.out = 60))
  w_tail  <- max(stats::qnbinom(1 - tol, size = k_fun(mu_grid), mu = mu_grid), 1)
  hi <- pmin(ceiling(y * v * rho_factor / rho0) + w_tail, cap)
  list(hi = as.integer(hi), w_max = as.integer(min(max(w_min, w_tail), cap)),
       w_tail = w_tail, rho_lo = rho0 / rho_factor)
}
