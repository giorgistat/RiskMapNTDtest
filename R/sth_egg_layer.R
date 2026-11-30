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
##' @return A list with \code{prev} (\eqn{P(Y > 0)}), \code{mu_C}
##'   (\eqn{E[Y \mid Y > 0]}) and \code{sigma2_C} (\eqn{Var[Y \mid Y > 0]}),
##'   each with the dimensions of \code{mu}. No clamping is applied.
##' @keywords internal
.sth_egg_layer <- function(mu, k, r, nu = Inf, w_max = 60L) {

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
