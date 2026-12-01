#' @importFrom stats as.formula binomial coef complete.cases
#' @importFrom stats glm median model.frame model.matrix
#' @importFrom stats model.response na.fail na.omit nlminb pnorm
#' @importFrom stats poisson printCoefmat qnorm reformulate rnorm
#' @importFrom stats runif sd step terms terms.formula update

##' @title Convex Hull of an sf Object
##'
##' @description Computes the convex hull of an `sf` object, returning the boundaries of the smallest polygon that can enclose all geometries in the input.
##'
##' @param sf_object An `sf` data frame object containing geometries.
##'
##' @return An `sf` object representing the convex hull of the input geometries.
##'
##' @details The convex hull is the smallest convex polygon that encloses all points in the input `sf` object. This function computes the convex hull by first uniting all geometries in the input using `st_union()`, and then applying `st_convex_hull()` to obtain the polygonal boundary. The result is returned as an `sf` object containing the convex hull geometry.
##'
##' @seealso \code{\link[sf]{st_convex_hull}}, \code{\link[sf]{st_union}}
##'
##' @examples
##' library(sf)
##'
##' # Create example sf object
##' points <- st_sfc(st_point(c(0,0)), st_point(c(1,1)), st_point(c(2,2)), st_point(c(0,2)))
##' sf_points <- st_sf(geometry = points)
##'
##' # Calculate the convex hull
##' convex_hull_result <- convex_hull_sf(sf_points)
##'
##' # Plot the result
##' plot(sf_points, col = 'blue', pch = 19)
##' plot(convex_hull_result, add = TRUE, border = 'red')
##' @importFrom sf st_geometry st_convex_hull st_sf st_union
##' @export
convex_hull_sf <- function(sf_object) {
  # Check if the input is an sf object
  if (!inherits(sf_object, "sf")) {
    stop("`sf_object` must be an sf object")
  }

  # Get the geometry from the sf object
  geometry <- st_geometry(sf_object)

  # Compute the convex hull
  convex_hull <- st_convex_hull(st_union(geometry))

  # Return the convex hull as an sf object
  return(st_sf(geometry = convex_hull))
}


##' @title EPSG of the UTM Zone
##' @description Suggests the EPSG code for the UTM zone where the majority of the data falls.
##' @param data An object of class \code{sf} containing the coordinates.
##' @details The function determines the UTM zone and hemisphere where the majority of the data points are located and proposes the corresponding EPSG code.
##' @return An integer indicating the EPSG code of the UTM zone.
##' @author
##' Emanuele Giorgi \email{e.giorgi@@lancaster.ac.uk}
##' Claudio Fronterre \email{c.fronterr@@lancaster.ac.uk}
##' @importFrom sf st_transform st_coordinates
##' @export
propose_utm <- function (data) {
  if (class(data)[1] != "sf")
    stop("'data' must be an object of class sf")
  if (is.na(st_crs(data)))
    stop("the CRS of the data is missing and must be specified; see ?st_crs")

  # Transform to WGS84 (EPSG:4326) to ensure coordinates are in lon/lat
  data <- st_transform(data, crs = 4326)

  # Calculate UTM Zone
  utm_z <- floor((st_coordinates(data)[, 1] + 180)/6) + 1
  utm_z_u <- unique(utm_z)

  if (length(utm_z_u) > 1) {
    tab_utm <- table(utm_z)
    if (all(diff(tab_utm) == 0))
      warning("An equal amount of locations falls in different UTM zones")
    utm_z_u <- as.numeric(names(which.max(tab_utm)))
  }

  # Determine Hemisphere (fixing the latitude check)
  ns <- sign(st_coordinates(data)[, 2])  # Use latitude, not longitude
  ns_u <- unique(ns)

  if (length(ns_u) > 1) {
    tab_ns <- table(ns_u)
    if (all(diff(tab_ns) == 0))
      warning("An equal amount of locations falls north and south of the Equator")
    ns_u <- as.numeric(names(which.max(tab_ns)))
  }

  # Construct EPSG code for UTM zone
  if (ns_u == 1) {
    out <- as.numeric(paste0(326, utm_z_u))  # Northern Hemisphere
  } else if (ns_u == -1) {
    out <- as.numeric(paste0(327, utm_z_u))  # Southern Hemisphere
  }

  return(out)
}


##' @title Matern Correlation Function
##' @description Computes the Matern correlation function.
##' @param u A vector of distances between pairs of data locations.
##' @param phi The scale parameter \eqn{\phi}.
##' @param kappa The smoothness parameter \eqn{\kappa}.
##' @param return_sym_matrix A logical value indicating whether to return a symmetric correlation matrix. Defaults to \code{FALSE}.
##' @details The Matern correlation function is defined as
##' @author Emanuele Giorgi \email{e.giorgi@@lancaster.ac.uk}
##' @author Claudio Fronterre \email{c.fronterr@@lancaster.ac.uk}
##' \deqn{\rho(u; \phi; \kappa) = (2^{\kappa-1})^{-1}(u/\phi)^\kappa K_{\kappa}(u/\phi)}
##' where \eqn{\phi} and \eqn{\kappa} are the scale and smoothness parameters, and \eqn{K_{\kappa}(\cdot)} denotes the modified Bessel function of the third kind of order \eqn{\kappa}. The parameters \eqn{\phi} and \eqn{\kappa} must be positive.
##' @return A vector of the same length as \code{u} with the values of the Matern correlation function for the given distances, if \code{return_sym_matrix=FALSE}. If \code{return_sym_matrix=TRUE}, a symmetric correlation matrix is returned.
##' @importFrom sf st_transform st_coordinates
##' @export
matern_cor <- function(u, phi, kappa, return_sym_matrix = FALSE) {
  if (is.vector(u))
    names(u) <- NULL
  if (is.matrix(u))
    dimnames(u) <- list(NULL, NULL)
  uphi <- u / phi
  uphi <- ifelse(u > 0, (((2^(-(kappa - 1)))/ifelse(0, Inf,
                                                    gamma(kappa))) * (uphi^kappa) * besselK(x = uphi, nu = kappa)),
                 1)
  uphi[u > 600 * phi] <- 0

  if(return_sym_matrix) {
    n <- (1 + sqrt(1 + 8 * length(uphi))) / 2
    varcov <- matrix(NA, n, n)
    varcov[lower.tri(varcov)] <- uphi
    varcov <- t(varcov)
    varcov[lower.tri(varcov)] <- uphi
    diag(varcov) <- 1
    out <- varcov
  } else {
    out <- uphi
  }
  return(out)
}

##' @title First Derivative with Respect to \eqn{\phi}
##' @description Computes the first derivative of the Matern correlation function with respect to \eqn{\phi}.
##' @param U A vector of distances between pairs of data locations.
##' @param phi The scale parameter \eqn{\phi}.
##' @param kappa The smoothness parameter \eqn{\kappa}.
##' @return A matrix with the values of the first derivative of the Matern function with respect to \eqn{\phi} for the given distances.
##' @author Emanuele Giorgi \email{e.giorgi@@lancaster.ac.uk}
##' @author Claudio Fronterre \email{c.fronterr@@lancaster.ac.uk}
##' @export
matern.grad.phi <- function(U, phi, kappa) {
  der.phi <- function(u, phi, kappa) {
    u <- u + 10e-16
    if(kappa == 0.5) {
      out <- (u * exp(-u / phi)) / phi^2
    } else {
      out <- ((besselK(u / phi, kappa + 1) + besselK(u / phi, kappa - 1)) *
                phi^(-kappa - 2) * u^(kappa + 1)) / (2^kappa * gamma(kappa)) -
        (kappa * 2^(1 - kappa) * besselK(u / phi, kappa) * phi^(-kappa - 1) *
           u^kappa) / gamma(kappa)
    }
    out
  }

  n <- attr(U, "Size")
  grad.phi.mat <- matrix(NA, nrow = n, ncol = n)
  ind <- lower.tri(grad.phi.mat)
  grad.phi <- der.phi(as.numeric(U), phi, kappa)
  grad.phi.mat[ind] <-  grad.phi
  grad.phi.mat <- t(grad.phi.mat)
  grad.phi.mat[ind] <-  grad.phi
  diag(grad.phi.mat) <- rep(der.phi(0, phi, kappa), n)
  grad.phi.mat
}

##' @title Second Derivative with Respect to \eqn{\phi}
##' @description Computes the second derivative of the Matern correlation function with respect to \eqn{\phi}.
##' @param U A vector of distances between pairs of data locations.
##' @param phi The scale parameter \eqn{\phi}.
##' @param kappa The smoothness parameter \eqn{\kappa}.
##' @return A matrix with the values of the second derivative of the Matern function with respect to \eqn{\phi} for the given distances.
##' @author Emanuele Giorgi \email{e.giorgi@@lancaster.ac.uk}
##' @author Claudio Fronterre \email{c.fronterr@@lancaster.ac.uk}
##' @export
matern.hessian.phi <- function(U, phi, kappa) {
  der2.phi <- function(u, phi, kappa) {
    u <- u + 10e-16
    if(kappa == 0.5) {
      out <- (u * (u - 2 * phi) * exp(-u / phi)) / phi^4
    } else {
      bk <- besselK(u / phi, kappa)
      bk.p1 <- besselK(u / phi, kappa + 1)
      bk.p2 <- besselK(u / phi, kappa + 2)
      bk.m1 <- besselK(u / phi, kappa - 1)
      bk.m2 <- besselK(u / phi, kappa - 2)
      out <- (2^(-kappa - 1) * phi^(-kappa - 4) * u^kappa * (bk.p2 * u^2 + 2 * bk * u^2 +
                                                               bk.m2 * u^2 - 4 * kappa * bk.p1 * phi * u - 4 *
                                                               bk.p1 * phi * u - 4 * kappa * bk.m1 * phi * u - 4 * bk.m1 * phi * u +
                                                               4 * kappa^2 * bk * phi^2 + 4 * kappa * bk * phi^2)) / (gamma(kappa))
    }
    out
  }
  n <- attr(U, "Size")
  hess.phi.mat <- matrix(NA, nrow = n, ncol = n)
  ind <- lower.tri(hess.phi.mat)
  hess.phi <- der2.phi(as.numeric(U), phi, kappa)
  hess.phi.mat[ind] <-  hess.phi
  hess.phi.mat <- t(hess.phi.mat)
  hess.phi.mat[ind] <-  hess.phi
  diag(hess.phi.mat) <- rep(der2.phi(0, phi, kappa), n)
  hess.phi.mat
}
##' @title Gaussian Process Model Specification
##' @description Specifies the terms, smoothness, and nugget effect for a Gaussian Process (GP) model.
##' @param ... Variables representing the spatial coordinates or covariates for the GP model.
##' @param kappa The smoothness parameter \eqn{\kappa}. Default is 0.5.
##' @param nugget The nugget effect, which represents the variance of the measurement error. Default is 0. A positive numeric value must be provided if not using the default.
##' @details The function constructs a list that includes the specified terms (spatial coordinates or covariates), the smoothness parameter \eqn{\kappa}, and the nugget effect. This list can be used as a specification for a Gaussian Process model.
##' @return A list of class \code{gp.spec} containing the following elements:
##' \item{term}{A character vector of the specified terms.}
##' \item{kappa}{The smoothness parameter \eqn{\kappa}.}
##' \item{nugget}{The nugget effect.}
##' \item{dim}{The number of specified terms.}
##' \item{label}{A character string representing the full call for the GP model.}
##' @note The nugget effect must be a positive real number if specified.
##' @author Emanuele Giorgi \email{e.giorgi@@lancaster.ac.uk}
##' @author Claudio Fronterre \email{c.fronterr@@lancaster.ac.uk}
##' @export
gp <- function (..., kappa = 0.5, nugget = 0) {
  vars <- as.list(substitute(list(...)))[-1]
  d <- length(vars)
  term <- NULL

  if(length(nugget) > 0) {
    if(!is.numeric(nugget) |
       (is.numeric(nugget) & nugget <0)) stop("when 'nugget' is not NULL, this must be a positive
                                 real number")
  }

  if (d == 0) {
    term <- "sf"
  } else {
    if (d > 0) {
      for (i in 1:d) {
        term[i] <- deparse(vars[[i]], backtick = TRUE, width.cutoff = 500)
      }
    }

    for (i in 1:d) term[i] <- attr(terms(reformulate(term[i])),
                                   "term.labels")
  }
  full.call <- paste("gp(", term[1], sep = "")
  if (d > 1)
    for (i in 2:d) full.call <- paste(full.call, ",", term[i],
                                      sep = "")
  label <- gsub("sf", "", paste(full.call, ")", sep = ""))
  ret <- list(term = term, kappa = kappa, nugget = nugget, dim = d,
              label = label)
  class(ret) <- "gp.spec"
  ret
}
##' @title Random Effect Model Specification
##' @description Specifies the terms for a random effect model.
##' @param ... Variables representing the random effects in the model.
##' @details The function constructs a list that includes the specified terms for the random effects. This list can be used as a specification for a random effect model.
##' @return A list of class \code{re.spec} containing the following elements:
##' \item{term}{A character vector of the specified terms.}
##' \item{dim}{The number of specified terms.}
##' \item{label}{A character string representing the full call for the random effect model.}
##' @note At least one variable must be provided as input.
##' @author Emanuele Giorgi \email{e.giorgi@@lancaster.ac.uk}
##' @author Claudio Fronterre \email{c.fronterr@@lancaster.ac.uk}
##' @export
re <- function (...) {
  vars <- as.list(substitute(list(...)))[-1]
  d <- length(vars)
  term <- NULL

  if (d == 0) {
    stop("You need to provide at least one variable.")
  } else {
    if (d > 0) {
      for (i in 1:d) {
        term[i] <- deparse(vars[[i]], backtick = TRUE, width.cutoff = 500)
      }
    }
    for (i in 1:d) term[i] <- attr(terms(reformulate(term[i])),
                                   "term.labels")
  }
  full.call <- paste("re(", term[1], sep = "")
  if (d > 1)
    for (i in 2:d) full.call <- paste(full.call, ",", term[i],
                                      sep = "")
  label <- gsub("sf", "", paste(full.call, ")", sep = ""))
  ret <- list(term = term, dim = d, label = label)
  class(ret) <- "re.spec"
  ret
}

interpret.formula <- function(formula) {
  p.env <- environment(formula)
  tf <- terms.formula(formula, specials = c("gp", "re"))
  terms <- attr(tf, "term.labels")
  nt <- length(terms)

  if (attr(tf, "response") > 0) {
    response <- as.character(attr(tf, "variables")[2])
  } else {
    response <- NULL
  }

  gp <- attr(tf, "specials")$gp
  re <- attr(tf, "specials")$re
  off <- attr(tf, "offset")
  vtab <- attr(tf, "factors")

  if (length(gp) > 0) {
    for (i in 1:length(gp)) {
      ind <- (1:nt)[as.logical(vtab[gp[i], ])]
      gp[i] <- ind
    }
  }

  if (length(re) > 0) {
    for (i in 1:length(re)) {
      ind <- (1:nt)[as.logical(vtab[re[i], ])]
      re[i] <- ind
    }
  }

  len.gp <- length(gp)
  len.re <- length(re)
  gp.spec <- eval(parse(text = terms[gp]), envir = p.env)
  re.spec <- eval(parse(text = terms[re]), envir = p.env)

  if (length(off) > 0) {
    offset <- as.character(attr(tf, "variables")[[off[i] + 1]])[2]
  } else {
    offset <- NULL
  }

  if (length(terms[-c(gp, re)]) > 0) {
    pf <- paste(response, "~", paste(terms[-c(gp, re)], collapse = " + "))
  } else if (length(terms[-c(gp, re)]) == 0) {
    pf <- paste(response, "~ 1")
  }

  if (attr(tf, "intercept") == 0) {
    pf <- paste(pf, "-1", sep = "")
  }

  ret <- list(
    pf = as.formula(pf, p.env),
    gp.spec = gp.spec,
    re.spec = re.spec,
    offset = offset,
    response = response
  )
  ret
}

##' @title Extract Model Coefficients
##' @description \code{coef} method for objects of class \code{"RiskMapNTDtest"},
##'   covering DSGM model fits (\code{family \%in\% c("intprev", "lf_mdiag")}),
##'   produced by \code{\link{dsgm}}, as well as standard geostatistical and
##'   DAST fits produced by \code{\link{glgpm}}/\code{\link{dast}}.
##' @param object An object of class \code{"RiskMapNTDtest"}.
##' @param ... other parameters (currently unused).
##' @return A named list of parameter estimates on the natural (not
##'   transformed/link) scale. For DSGM \code{lf_mdiag} fits with
##'   \code{worm_family = "poisson"}, the aggregation parameter \code{k} is
##'   returned as \code{Inf}, reflecting the absence of a Negative Binomial
##'   aggregation parameter in that limit.
##' @method coef RiskMapNTDtest
##' @export
coef.RiskMapNTDtest <- function(object, ...) {

  `%||%` <- function(a, b) if (!is.null(a)) a else b

  # ===========================================================================
  # DSGM MODELS: intprev (STH) and lf_mdiag (LF)
  # Both store estimates in $model_params rather than $estimate
  # ===========================================================================
  is_dsgm <- !is.null(object$family) &&
    object$family %in% c("intprev", "lf_mdiag")

  if (is_dsgm) {

    if (is.null(object$model_params))
      stop("DSGM model object does not contain 'model_params'")

    params <- object$model_params

    # Named beta vector
    beta_est <- params$beta
    if (!is.null(object$D) && !is.null(colnames(object$D))) {
      names(beta_est) <- colnames(object$D)
    } else if (length(beta_est) == 1) {
      names(beta_est) <- "Intercept"
    } else {
      names(beta_est) <- paste0("beta", seq_along(beta_est))
    }

    res        <- list()
    res$beta   <- beta_est

    # LF fits may use a Poisson latent worm burden (omega -> infinity
    # limit). In that case there is no aggregation parameter: force k to
    # Inf here regardless of what params$k happens to hold, so coef() is
    # correct even if the upstream fit object was built before this guard
    # existed elsewhere in the package.
    is_poisson_lf <- identical(object$family, "lf_mdiag") &&
      identical(object$worm_family %||% "negbin", "poisson")

    if (is_poisson_lf) {
      res$k <- Inf
    } else if (object$vary_k) {
      res$k      <- as.numeric(params$k)
      res$omega1 <- as.numeric(params$omega1)
    } else {
      res$k      <- as.numeric(params$k)
    }
    res$rho    <- as.numeric(params$rho)
    if (isTRUE(object$egg_overdisp) && !is.null(params$nu)) {
      res$nu <- as.numeric(params$nu)
      if (!is.null(object$fix_nu)) attr(res$nu, "fixed") <- TRUE
    }

    # LF-specific: gamma_sens (fixed by user, stored on object) and tau2
    if (object$family == "lf_mdiag") {
      res$gamma_sens <- object$gamma_sens
      if (!is.null(params$tau2) && params$tau2 > 0)
        res$tau2 <- as.numeric(params$tau2)
    }

    # MDA parameters — estimated or fixed
    if (!is.null(params$alpha_W)) {
      res$alpha_W <- as.numeric(params$alpha_W)
    } else if (!is.null(object$fix_alpha_W)) {
      res$alpha_W <- object$fix_alpha_W
      attr(res$alpha_W, "fixed") <- TRUE
    }

    if (!is.null(params$gamma_W)) {
      res$gamma_W <- as.numeric(params$gamma_W)
    } else if (!is.null(object$fix_gamma_W)) {
      res$gamma_W <- object$fix_gamma_W
      attr(res$gamma_W, "fixed") <- TRUE
    }

    res$sigma2 <- as.numeric(params$sigma2)
    res$phi    <- as.numeric(params$phi)

    return(res)
  }

  # ===========================================================================
  # STANDARD RISKMAPNTDTEST MODEL (glgpm / dast)  -- unchanged
  # ===========================================================================

  n_re <- length(object$re)
  if (n_re > 0) re_names <- names(object$re)

  p        <- ncol(as.matrix(object$D))
  ind_beta <- 1:p

  if (p == 1) {
    object$D <- as.matrix(object$D)
    names(object$estimate)[ind_beta] <- "Intercept"
  } else {
    names(object$estimate)[ind_beta] <- colnames(object$D)
  }
  ind_sigma2 <- p + 1
  names(object$estimate)[ind_sigma2] <- "sigma2"
  ind_phi <- p + 2
  names(object$estimate)[ind_phi] <- "phi"

  if (is.null(object$fix_tau2)) {
    ind_tau2 <- p + 3
    names(object$estimate)[ind_tau2] <- "tau2"
    object$estimate[ind_tau2] <- object$estimate[ind_tau2] + object$estimate[ind_sigma2]
    if (object$family == "gaussian") {
      if (is.null(object$fix_var_me)) {
        ind_sigma2_me <- p + 4
        if (n_re > 0) ind_sigma2_re <- (p + 5):(p + 4 + n_re)
      } else {
        ind_sigma2_me <- NULL
        if (n_re > 0) ind_sigma2_re <- (p + 4):(p + 3 + n_re)
      }
    } else {
      ind_sigma2_me <- NULL
      if (n_re > 0) ind_sigma2_re <- (p + 4):(p + 3 + n_re)
    }
  } else {
    ind_tau2 <- NULL
    if (object$family == "gaussian") {
      if (is.null(object$fix_var_me)) {
        ind_sigma2_me <- p + 3
        names(object$estimate)[ind_sigma2_me] <- "sigma2_me"
        if (n_re > 0) ind_sigma2_re <- (p + 4):(p + 3 + n_re)
      } else {
        ind_sigma2_me <- NULL
        if (n_re > 0) ind_sigma2_re <- (p + 3):(p + 2 + n_re)
      }
    } else {
      if (n_re > 0) ind_sigma2_re <- (p + 3):(p + 2 + n_re)
    }
  }

  ind_sp <- c(ind_sigma2, ind_phi, ind_tau2)
  object$estimate[ind_sp] <- exp(object$estimate[ind_sp])

  if (n_re > 0) {
    for (i in seq_len(n_re))
      names(object$estimate)[ind_sigma2_re[i]] <-
        paste0(re_names[i], "_sigma2_re")
  }

  res        <- list()
  res$beta   <- object$estimate[ind_beta]
  res$sigma2 <- as.numeric(object$estimate[ind_sigma2])
  res$phi    <- as.numeric(object$estimate[ind_phi])
  if (object$family == "gaussian" && !is.null(ind_sigma2_me))
    res$sigma2_me <- as.numeric(exp(object$estimate[ind_sigma2_me]))
  if (!is.null(ind_tau2))
    res$tau2 <- object$estimate[ind_tau2]
  if (n_re > 0)
    res$sigma2_re <- as.numeric(object$estimate[ind_sigma2_re])

  dast_model <- !is.null(object$power_val)
  if (dast_model) {
    if (!is.null(ind_tau2)) {
      if (is.null(object$fix_alpha)) { ind_alpha <- p + n_re + 4; ind_gamma <- p + n_re + 5 }
      else                           { ind_gamma <- p + n_re + 4 }
    } else {
      if (is.null(object$fix_alpha)) { ind_alpha <- p + n_re + 3; ind_gamma <- p + n_re + 4 }
      else                           { ind_gamma <- p + n_re + 3 }
    }
    if (is.null(object$fix_alpha))
      res$alpha <- as.numeric(1 / (1 + exp(-object$estimate[ind_alpha])))
    res$gamma <- as.numeric(exp(object$estimate[ind_gamma]))
  }

  if (object$sst) {
    ind_psi <- length(object$estimate)
    res$psi  <- as.numeric(exp(object$estimate[ind_psi]))
  }

  return(res)
}

##' @title Summarize Model Fits
##' @description Provides a \code{summary} method for the "RiskMapNTDtest" class that
##'   computes standard errors and confidence intervals for likelihood-based
##'   model fits, including DSGM models (STH joint prevalence-intensity and
##'   LF multi-diagnostic).
##' @param object An object of class "RiskMapNTDtest" from \code{\link{glgpm}} or
##'   \code{\link{dsgm}}.
##' @param ... other parameters.
##' @param conf_level Confidence level for intervals (default 0.95).
##' @return A list of class \code{"summary.RiskMapNTDtest"} with parameter estimates,
##'   standard errors, and confidence intervals.
##' @method summary RiskMapNTDtest
##' @export
summary.RiskMapNTDtest <- function(object, ..., conf_level = 0.95) {

  `%||%` <- function(a, b) if (!is.null(a)) a else b

  alpha  <- 1 - conf_level
  z_crit <- qnorm(1 - alpha / 2)
  res    <- list()

  # ---------------------------------------------------------------------------
  # Helper: log-normal CI (for positive parameters)
  # ---------------------------------------------------------------------------
  lnCI <- function(est, se)
    c(Estimate      = est,
      "Lower limit" = exp(log(est) - z_crit * se / est),
      "Upper limit" = exp(log(est) + z_crit * se / est))

  # ===========================================================================
  # DSGM MODELS  (family == "intprev"  or  family == "lf_mdiag")
  # ===========================================================================

  is_dsgm <- !is.null(object$family) &&
    object$family %in% c("intprev", "lf_mdiag")

  if (is_dsgm) {

    params <- object$model_params
    p      <- length(params$beta)

    # LF fits may use a Poisson latent worm burden (omega -> infinity limit).
    # In that case there is no aggregation parameter: it is not estimated,
    # not ADREPORT'd by the TMB template, and params$k / params_se$k come
    # back as Inf / NA respectively (see .dsgm_fit_tmb_lf_mdiag()).
    pois_flag <- identical(object$worm_family, "poisson")

    # -- Standard errors -------------------------------------------------------
    if (!is.null(object$params_se)) {
      params_se <- object$params_se
    } else if (!is.null(object$tmb_sdr)) {
      sdr       <- object$tmb_sdr
      fix_s     <- summary(sdr, "fixed")
      rep_s     <- summary(sdr, "report")
      b_idx     <- grep("^beta", rownames(fix_s))
      params_se <- list(
        beta   = as.numeric(fix_s[b_idx, "Std. Error"]),
        # "k" (omega) is not ADREPORT'd under the Poisson branch of the TMB
        # template, so rep_s["k", ...] would error there.
        k      = if (pois_flag) NA_real_ else as.numeric(rep_s["k", "Std. Error"]),
        omega1 = if(object$vary_k) as.numeric(rep_s["omega1","Std. Error"]) else NULL,
        rho    = as.numeric(rep_s["rho",    "Std. Error"]),
        sigma2 = as.numeric(rep_s["sigma2", "Std. Error"]),
        phi    = as.numeric(rep_s["phi",    "Std. Error"])
      )
      if ("tau2"    %in% rownames(rep_s))
        params_se$tau2    <- as.numeric(rep_s["tau2",    "Std. Error"])
      if ("alpha_W" %in% rownames(rep_s))
        params_se$alpha_W <- as.numeric(rep_s["alpha_W", "Std. Error"])
      if ("gamma_W" %in% rownames(rep_s))
        params_se$gamma_W <- as.numeric(rep_s["gamma_W", "Std. Error"])
      if (isTRUE(object$egg_overdisp))
        params_se$nu <- if (is.null(object$fix_nu))
          as.numeric(rep_s["nu", "Std. Error"]) else NA_real_
    } else {
      stop("No standard errors available in fitted object")
    }

    if (length(params_se$beta) != p)
      stop(sprintf(
        "params$beta length %d != params_se$beta length %d",
        p, length(params_se$beta)))

    # ---- 1. Regression coefficients -----------------------------------------
    b_est   <- as.numeric(params$beta)
    b_se    <- as.numeric(params_se$beta)
    b_names <- if (!is.null(colnames(object$D))) colnames(object$D) else
      paste0("beta", seq_len(p))
    zval <- b_est / b_se

    res$reg_coef <- cbind(
      Estimate      = b_est,
      "Lower limit" = b_est - b_se * z_crit,
      "Upper limit" = b_est + b_se * z_crit,
      StdErr        = b_se,
      z.value       = zval,
      p.value       = 2 * pnorm(-abs(zval))
    )
    rownames(res$reg_coef) <- b_names

    # ---- 2. Spatial process parameters --------------------------------------
    sp_rows <- rbind(
      "Spatial process var." = lnCI(params$sigma2, params_se$sigma2),
      "Spatial corr. scale"  = lnCI(params$phi,    params_se$phi)
    )
    if (!is.null(params$tau2) && params$tau2 > 0) {
      if (!is.null(params_se$tau2) && !is.na(params_se$tau2)) {
        sp_rows <- rbind(sp_rows,
                         "Nugget variance" = lnCI(params$tau2, params_se$tau2))
      } else {
        sp_rows <- rbind(sp_rows,
                         "Nugget variance (fixed)" = c(Estimate      = params$tau2,
                                                       "Lower limit" = NA,
                                                       "Upper limit" = NA))
      }
    }
    res$sp <- sp_rows

    # ---- 3. Worm burden parameters (k and rho) -------------------------------
    res$vary_k      <- object$vary_k
    res$worm_family <- object$worm_family %||% "negbin"

    if (pois_flag) {
      # omega -> infinity limit: no aggregation parameter exists to report.
      # lnCI(Inf, NA) would otherwise produce a row of Inf/NaN.
      res$overdispersion <- NULL
    } else if (!object$vary_k) {
      res$overdispersion <- rbind(
        "Aggregation param." = lnCI(params$k, params_se$k)
      )
    } else {
      res$overdispersion <- rbind(
        "Aggregation param. (Intercept)" = lnCI(params$k, params_se$k),
        "Aggregation param. (Log-Worm burden)" = lnCI(params$omega1, params_se$omega1)
      )
    }

    rho_label <- if (object$family == "lf_mdiag")
      "Detection rate per worm (rho)"
    else
      "Fecundity rate (rho)"
    res$fecundity <- rbind(setNames(
      list(lnCI(params$rho, params_se$rho)), rho_label)[[1L]],
      deparse.level = 0
    )
    rownames(res$fecundity) <- rho_label

    # Egg-output shape nu (STH, egg_overdisp = TRUE)
    if (isTRUE(object$egg_overdisp) && !is.null(params$nu)) {
      if (is.null(object$fix_nu)) {
        res$fecundity <- rbind(res$fecundity,
                               "Egg output shape (nu)" = lnCI(params$nu, params_se$nu))
      } else {
        res$fecundity <- rbind(res$fecundity,
                               "Egg output shape (nu, fixed)" = c(Estimate = params$nu,
                                                                  "Lower limit" = NA,
                                                                  "Upper limit" = NA))
      }
    }

    # ---- 4. LF-specific extras ----------------------------------------------
    if (object$family == "lf_mdiag") {
      res$gamma_sens <- object$gamma_sens
      if (!is.null(object$fix_k))
        res$k_fixed <- object$fix_k
    }

    # ---- 5. MDA parameters --------------------------------------------------
    use_mda_flag <- isTRUE(object$use_mda) ||
      (is.null(object$use_mda) &&
         (!is.null(params$alpha_W) || !is.null(object$fix_alpha_W)))
    alpha_W_est <- if (use_mda_flag) params$alpha_W %||% object$fix_alpha_W else NULL
    gamma_W_est <- if (use_mda_flag) params$gamma_W %||% object$fix_gamma_W else NULL
    has_mda     <- !is.null(alpha_W_est) || !is.null(gamma_W_est)

    if (has_mda) {
      mda_rows <- NULL

      if (is.null(object$fix_alpha_W) && !is.null(alpha_W_est)) {
        a_se     <- as.numeric(params_se$alpha_W)
        mda_rows <- rbind(mda_rows,
                          "Worm burden reduction (alpha_W)" = c(
                            Estimate      = alpha_W_est,
                            "Lower limit" = pmax(0, pmin(1, alpha_W_est - z_crit * a_se)),
                            "Upper limit" = pmax(0, pmin(1, alpha_W_est + z_crit * a_se))))
      } else if (!is.null(object$fix_alpha_W)) {
        res$alpha_W_fixed <- object$fix_alpha_W
      }

      if (is.null(object$fix_gamma_W) && !is.null(gamma_W_est)) {
        g_se     <- as.numeric(params_se$gamma_W)
        mda_rows <- rbind(mda_rows,
                          "Decay rate (gamma_W)" = lnCI(gamma_W_est, g_se))
      } else if (!is.null(object$fix_gamma_W)) {
        res$gamma_W_fixed <- object$fix_gamma_W
      }

      if (!is.null(mda_rows)) res$mda_par <- mda_rows
    }

    # ---- 6. Intensity family (STH only) -------------------------------------
    res$intensity_family <- object$intensity_family %||% "gamma"
    res$w_max <- object$w_max
    res$mating <- object$mating
    res$p_f <- object$p_f

    # ---- metadata -----------------------------------------------------------
    res$conf_level      <- conf_level
    res$family          <- object$family
    res$kappa           <- object$kappa
    res$log.lik         <- object$log_likelihood %||% NA
    res$cov_offset_used <- !is.null(object$cov_offset) &&
      !all(object$cov_offset == 0)
    res$n_obs           <- object$n_observations
    res$n_loc           <- object$n_locations
    res$call            <- object$call %||% NULL
    res$is_dsgm         <- TRUE

    class(res) <- "summary.RiskMapNTDtest"
    return(res)
  }

  # ===========================================================================
  # STANDARD RISKMAPNTDTEST MODELS (glgpm / DAST)  -- unchanged
  # ===========================================================================

  link_name <- NULL
  inv_expr  <- NULL
  if (!is.null(object$linkf) && is.list(object$linkf) &&
      is.function(object$linkf$inv)) {
    link_name <- object$linkf$name %||% "custom"
    inv_expr  <- tryCatch(
      paste0("Inverse link function = ",
             paste(deparse(body(object$linkf$inv), width.cutoff = 500L),
                   collapse = " ")),
      error = function(e) "Inverse link function = <user-supplied function>"
    )
  } else {
    if (identical(object$family, "poisson")) {
      link_name <- "canonical (log)"
      inv_expr  <- "Inverse link function = exp(x)"
    } else if (identical(object$family, "binomial")) {
      link_name <- "canonical (logit)"
      inv_expr  <- "Inverse link function = 1 / (1 + exp(-x))"
    } else if (identical(object$family, "gaussian")) {
      link_name <- "identity"
      inv_expr  <- "Inverse link function = x"
    }
  }

  n_re <- length(object$re)
  if (n_re > 0) re_names <- names(object$re)

  p        <- ncol(object$D)
  ind_beta <- seq_len(p)

  names(object$estimate)[ind_beta] <- colnames(object$D)
  ind_sigma2 <- p + 1; names(object$estimate)[ind_sigma2] <- "Spatial process var."
  ind_phi    <- p + 2; names(object$estimate)[ind_phi]    <- "Spatial corr. scale"
  dast_model <- !is.null(object$power_val)
  sst        <- object$sst

  if (sst) ind_psi <- length(object$estimate)

  if (is.null(object$fix_tau2)) {
    ind_tau2 <- p + 3
    names(object$estimate)[ind_tau2] <- "Variance of the nugget"
    object$estimate[ind_tau2] <- object$estimate[ind_tau2] + object$estimate[ind_sigma2]
    if (object$family == "gaussian") {
      ind_sigma2_me <- if (is.null(object$fix_var_me)) p + 4 else NULL
      if (n_re > 0) ind_sigma2_re <- (p + 5):(p + 4 + n_re)
    } else {
      ind_sigma2_re <- (p + 4):(p + 3 + n_re)
    }
    if (dast_model) {
      if (is.null(object$fix_alpha)) {
        ind_alpha <- p + n_re + 4; ind_gamma <- p + n_re + 5
      } else {
        ind_gamma <- p + n_re + 4
      }
    } else {
      ind_alpha <- ind_gamma <- NULL
    }
  } else {
    ind_tau2 <- NULL
    if (object$family == "gaussian") {
      if (is.null(object$fix_var_me)) {
        ind_sigma2_me <- p + 3
        names(object$estimate)[ind_sigma2_me] <- "Measurement error var."
        object$estimate[ind_sigma2_me] <- exp(object$estimate[ind_sigma2_me])
      } else {
        ind_sigma2_me <- NULL
      }
      if (n_re > 0) ind_sigma2_re <- (p + 4):(p + 3 + n_re)
    } else {
      ind_sigma2_re <- (p + 3):(p + 2 + n_re)
    }
    if (is.null(object$fix_alpha)) {
      ind_alpha <- p + n_re + 3; ind_gamma <- p + n_re + 4
    } else {
      ind_alpha <- NULL; ind_gamma <- p + n_re + 3
    }
  }

  ind_sp <- c(ind_sigma2, ind_phi, ind_tau2)

  if (dast_model) {
    if (!is.null(object$fix_alpha))
      names(object$estimate)[ind_gamma] <- "Scale of the decay (gamma)"
    else {
      names(object$estimate)[ind_alpha] <- "Drop (alpha)"
      names(object$estimate)[ind_gamma] <- "Scale of the decay (gamma)"
    }
  }

  n_p <- length(object$estimate)
  object$estimate[-c(ind_beta, ind_alpha, ind_gamma)] <-
    exp(object$estimate[-c(ind_beta, ind_alpha, ind_gamma)])

  if (n_re > 0)
    for (i in seq_len(n_re))
      names(object$estimate)[ind_sigma2_re[i]] <-
    paste0(re_names[i], " (random eff. var.)")

  J <- diag(n_p)
  if (length(ind_tau2) > 0) J[ind_tau2, ind_sigma2] <- 1
  H_new          <- t(J) %*% solve(-object$covariance) %*% J
  covariance_new <- solve(-H_new)
  se_par         <- sqrt(diag(covariance_new))

  zval <- object$estimate[ind_beta] / se_par[ind_beta]
  res$reg_coef <- cbind(
    Estimate      = object$estimate[ind_beta],
    "Lower limit" = object$estimate[ind_beta] - se_par[ind_beta] * z_crit,
    "Upper limit" = object$estimate[ind_beta] + se_par[ind_beta] * z_crit,
    StdErr        = se_par[ind_beta],
    z.value       = zval,
    p.value       = 2 * pnorm(-abs(zval))
  )

  if (object$family == "gaussian") {
    if (is.null(object$fix_var_me)) {
      res$me <- cbind(
        Estimate      = object$estimate[ind_sigma2_me],
        "Lower limit" = exp(log(object$estimate[ind_sigma2_me]) -
                              z_crit * se_par[ind_sigma2_me]),
        "Upper limit" = exp(log(object$estimate[ind_sigma2_me]) +
                              z_crit * se_par[ind_sigma2_me])
      )
    } else {
      res$me <- object$fix_var_me
    }
  }

  res$sp <- cbind(
    Estimate      = object$estimate[ind_sp],
    "Lower limit" = exp(log(object$estimate[ind_sp]) - z_crit * se_par[ind_sp]),
    "Upper limit" = exp(log(object$estimate[ind_sp]) + z_crit * se_par[ind_sp])
  )
  if (!is.null(object$fix_tau2)) res$tau2 <- object$fix_tau2

  if (n_re > 0)
    res$ranef <- cbind(
      Estimate      = object$estimate[ind_sigma2_re],
      "Lower limit" = exp(log(object$estimate[ind_sigma2_re]) -
                            z_crit * se_par[ind_sigma2_re]),
      "Upper limit" = exp(log(object$estimate[ind_sigma2_re]) +
                            z_crit * se_par[ind_sigma2_re])
    )

  if (dast_model) {
    anti_logit <- function(x) 1 / (1 + exp(-x))
    if (is.null(object$fix_alpha)) {
      est_alpha   <- anti_logit(object$estimate[ind_alpha])
      lower_alpha <- anti_logit(object$estimate[ind_alpha] -
                                  z_crit * se_par[ind_alpha])
      upper_alpha <- anti_logit(object$estimate[ind_alpha] +
                                  z_crit * se_par[ind_alpha])
    } else {
      est_alpha <- lower_alpha <- upper_alpha <- NULL
      res$alpha <- object$fix_alpha
    }
    est_gamma   <- exp(object$estimate[ind_gamma])
    lower_gamma <- exp(object$estimate[ind_gamma] - z_crit * se_par[ind_gamma])
    upper_gamma <- exp(object$estimate[ind_gamma] + z_crit * se_par[ind_gamma])
    res$dast_par <- cbind(
      Estimate      = c(est_alpha,   est_gamma),
      "Lower limit" = c(lower_alpha, lower_gamma),
      "Upper limit" = c(upper_alpha, upper_gamma)
    )
    res$power_val <- object$power_val
  }

  if (sst) {
    est_psi   <- exp(object$estimate[ind_psi])
    lower_psi <- exp(object$estimate[ind_psi] - z_crit * se_par[ind_psi])
    upper_psi <- exp(object$estimate[ind_psi] + z_crit * se_par[ind_psi])
    res$sp    <- rbind(res$sp, c(est_psi, lower_psi, upper_psi))
    rownames(res$sp)[3] <- "Temporal corr. scale"
  }

  res$conf_level      <- conf_level
  res$sst             <- sst
  res$family          <- object$family
  res$dast            <- dast_model
  res$kappa           <- object$kappa
  res$log.lik         <- object$log.lik
  res$cov_offset_used <- !(is.null(object$cov_offset) ||
                             all(object$cov_offset == 0))
  if (object$family == "gaussian") {
    res$aic <- 2 * length(object$estimate) - 2 * res$log.lik
  }

  res$call               <- object$call %||% NULL
  res$link_name          <- link_name
  res$invlink_expression <- inv_expr
  res$is_dsgm            <- FALSE

  class(res) <- "summary.RiskMapNTDtest"
  return(res)
}

##' @title Print Summary of RiskMapNTDtest Model
##' @description Print method for objects of class \code{"summary.RiskMapNTDtest"}.
##' @param x An object of class \code{"summary.RiskMapNTDtest"}.
##' @param ... other parameters.
##' @return Invisibly returns \code{x}.
##' @method print summary.RiskMapNTDtest
##' @export
print.summary.RiskMapNTDtest <- function(x, ...) {

  `%||%` <- function(a, b) if (!is.null(a)) a else b

  if (!is.null(x$call)) {
    cat("Call:\n")
    cat(paste(deparse(x$call), collapse = "\n"), "\n\n", sep = "")
  }

  # ===========================================================================
  # DSGM MODELS
  # ===========================================================================

  if (isTRUE(x$is_dsgm)) {

    worm_label <- if (identical(x$worm_family %||% "negbin", "poisson"))
      "Poisson" else "Negative Binomial"

    if (identical(x$family, "lf_mdiag")) {
      cat("Doubly stochastic geostatistical model: multiple diagnostics\n")
      cat(sprintf("Latent worm burden: %s\n\n", worm_label))
    } else {
      cat("Doubly stochastic geostatistical model\n")
      cat(sprintf("Latent worm burden: %s\n", worm_label))
      # Show intensity likelihood family
      fam_label <- if (identical(x$intensity_family, "negbin"))
        "shifted Negative Binomial, C - 1 ~ NB2 (moment-matched)"
      else if (identical(x$intensity_family, "exact"))
        sprintf("exact%s", if (isTRUE(x$mating))
          sprintf(", eggs from mated females (p_f = %s)", x$p_f %||% 0.5) else "")
      else
        "shifted Gamma (moment-matched)"
      cat(sprintf("Intensity likelihood C | C > 0: %s\n\n", fam_label))
    }

    cat("'Lower limit' and 'Upper limit' refer to ",
        x$conf_level * 100, "% confidence intervals\n", sep = "")
    if (!is.null(x$n_obs))
      cat(sprintf("Observations: %d  |  Spatial locations: %d\n",
                  x$n_obs, x$n_loc))

    # ---- Regression coefficients --------------------------------------------
    cat("\nRegression coefficients (log mean worm burden)\n")
    printCoefmat(x$reg_coef, P.values = TRUE, has.Pvalue = TRUE)
    if (isTRUE(x$cov_offset_used)) cat("Offset included in the linear predictor\n")

    # ---- Spatial process ----------------------------------------------------
    cat("\nSpatial Gaussian process\n")
    cat("Exponential covariance function (kappa = ", x$kappa, ")\n", sep = "")
    printCoefmat(x$sp, P.values = FALSE, has.Pvalue = FALSE)

    # ---- Worm burden parameters ----------------------------------------------
    # x$overdispersion is NULL when worm_family == "poisson" (no aggregation
    # parameter exists in that limit); print only rho in that case.
    cat(sprintf("\n%s worm burden\n", worm_label))
    if (!is.null(x$overdispersion)) {
      printCoefmat(rbind(x$overdispersion, x$fecundity),
                   P.values = FALSE, has.Pvalue = FALSE)
    } else {
      printCoefmat(x$fecundity, P.values = FALSE, has.Pvalue = FALSE)
    }

    # LF extras
    if (identical(x$family, "lf_mdiag")) {
      if (!is.null(x$gamma_sens))
        cat(sprintf("Serological sensitivity (gamma_sens) fixed at %.4f\n",
                    x$gamma_sens))
      if (!is.null(x$k_fixed))
        cat(sprintf("Aggregation parameter k fixed at %.4f\n", x$k_fixed))
    }

    # ---- MDA parameters -----------------------------------------------------
    has_mda_output <- !is.null(x$mda_par) ||
      !is.null(x$alpha_W_fixed) ||
      !is.null(x$gamma_W_fixed)
    if (has_mda_output) {
      cat("\nMDA impact on worm burden\n")
      cat("phi(t) = prod_m [1 - alpha_W * exp(-(t - u_m) / gamma_W)]\n")
      if (!is.null(x$mda_par))
        printCoefmat(x$mda_par, P.values = FALSE, has.Pvalue = FALSE)
      if (!is.null(x$alpha_W_fixed))
        cat(sprintf("alpha_W fixed at %.4f\n", x$alpha_W_fixed))
      if (!is.null(x$gamma_W_fixed))
        cat(sprintf("gamma_W fixed at %.4f\n", x$gamma_W_fixed))
    }

    cat(sprintf("\nLog-likelihood: %.3f\n", x$log.lik))
    return(invisible(x))
  }

  # ===========================================================================
  # STANDARD RISKMAPNTDTEST MODELS  -- unchanged
  # ===========================================================================

  if (identical(x$family, "gaussian")) {
    cat("Linear geostatistical model\n")
  } else if (identical(x$family, "binomial")) {
    cat(if (isTRUE(x$dast)) "Decay adjusted spatio-temporal model\n"
        else                 "Binomial geostatistical model\n")
  } else if (identical(x$family, "poisson")) {
    cat("Poisson geostatistical model\n")
  }

  if (!is.null(x$link_name))          cat("Link:", x$link_name, "\n")
  if (!is.null(x$invlink_expression)) cat(x$invlink_expression, "\n\n")

  cat("'Lower limit' and 'Upper limit' refer to ",
      x$conf_level * 100, "% confidence intervals\n", sep = "")

  cat("\nRegression coefficients\n")
  printCoefmat(x$reg_coef, P.values = TRUE, has.Pvalue = TRUE)
  if (isTRUE(x$cov_offset_used)) cat("Offset included in the linear predictor\n")

  if (identical(x$family, "gaussian")) {
    if (length(x$me) > 1) {
      cat("\n"); printCoefmat(x$me, P.values = FALSE, has.Pvalue = FALSE)
    } else {
      cat("\nMeasurement error var. fixed at ", x$me, "\n", sep = "")
    }
  }

  if (!isTRUE(x$sst)) {
    cat("\nSpatial Gaussian process\n")
    cat("Matern covariance parameters (kappa = ", x$kappa, ")\n", sep = "")
  } else {
    cat("\nSpatio-temporal Gaussian process\n")
    cat("Separable correlation: Matern (kappa = ", x$kappa,
        ") x Exponential (time)\n", sep = "")
  }
  printCoefmat(x$sp, P.values = FALSE, has.Pvalue = FALSE)
  if (!is.null(x$tau2))
    cat("Variance of the nugget effect fixed at ", x$tau2, "\n", sep = "")

  if (isTRUE(x$dast)) {
    cat("\nMDA impact function\n")
    cat("f(v) = alpha * exp(-(v/gamma)^delta),  delta fixed at ",
        x$power_val, "\n", sep = "")
    if (!is.null(x$alpha))
      cat("alpha fixed at ", x$alpha, "\n", sep = "")
    printCoefmat(x$dast_par, P.values = FALSE, has.Pvalue = FALSE)
  }

  if (!is.null(x$ranef)) {
    cat("\nUnstructured random effects\n")
    printCoefmat(x$ranef, P.values = FALSE, has.Pvalue = FALSE)
  }

  cat("\nLog-likelihood: ", x$log.lik, "\n", sep = "")
  if (identical(x$family, "gaussian") && !is.null(x$aic))
    cat("AIC: ", x$aic, "\n", sep = "")

  return(invisible(x))
}

##' @title Print Summary of RiskMapNTDtest Model
##' @description Print method for objects of class \code{"summary.RiskMapNTDtest"}.
##' @param x An object of class \code{"summary.RiskMapNTDtest"}.
##' @param ... other parameters.
##' @return Invisibly returns \code{x}.
##' @method print summary.RiskMapNTDtest
##' @export
print.summary.RiskMapNTDtest <- function(x, ...) {

  if (!is.null(x$call)) {
    cat("Call:\n")
    cat(paste(deparse(x$call), collapse = "\n"), "\n\n", sep = "")
  }

  # ===========================================================================
  # DSGM MODELS
  # ===========================================================================

  if (isTRUE(x$is_dsgm)) {

    # Model title
    if (identical(x$family, "lf_mdiag")) {
      cat("Doubly stochastic geostatistical model: multiple diagnostics (LF)\n")
      cat("Latent worm burden: Negative Binomial\n\n")
    } else {
      cat("Doubly stochastic geostatistical model: joint prevalence-intensity (STH)\n")
      cat("Latent worm burden: Negative Binomial\n\n")
    }

    cat("'Lower limit' and 'Upper limit' refer to ",
        x$conf_level * 100, "% confidence intervals\n", sep = "")
    if (!is.null(x$n_obs))
      cat(sprintf("Observations: %d  |  Spatial locations: %d\n",
                  x$n_obs, x$n_loc))

    # ---- Regression coefficients --------------------------------------------
    cat("\nRegression coefficients (log mean worm burden)\n")
    printCoefmat(x$reg_coef, P.values = TRUE, has.Pvalue = TRUE)
    if (isTRUE(x$cov_offset_used)) cat("Offset included in the linear predictor\n")

    # ---- Spatial process ----------------------------------------------------
    cat("\nSpatial Gaussian process\n")
    cat("Exponential covariance function (kappa = ", x$kappa, ")\n", sep = "")
    printCoefmat(x$sp, P.values = FALSE, has.Pvalue = FALSE)

    # ---- NB worm burden parameters ------------------------------------------
    cat("\nNegative binomial worm burden\n")
    printCoefmat(rbind(x$overdispersion, x$fecundity),
                 P.values = FALSE, has.Pvalue = FALSE)

    # LF extras
    if (identical(x$family, "lf_mdiag")) {
      if (!is.null(x$gamma_sens))
        cat(sprintf("Serological sensitivity (gamma_sens) fixed at %.4f\n",
                    x$gamma_sens))
      if (!is.null(x$k_fixed))
        cat(sprintf("Aggregation parameter k fixed at %.4f\n", x$k_fixed))
    }

    # ---- MDA parameters (only when MDA was used) ----------------------------
    has_mda_output <- !is.null(x$mda_par) ||
      !is.null(x$alpha_W_fixed) ||
      !is.null(x$gamma_W_fixed)
    if (has_mda_output) {
      cat("\nMDA impact on worm burden\n")
      cat("phi(t) = prod_m [1 - alpha_W * exp(-(t - u_m) / gamma_W)]\n")
      if (!is.null(x$mda_par))
        printCoefmat(x$mda_par, P.values = FALSE, has.Pvalue = FALSE)
      if (!is.null(x$alpha_W_fixed))
        cat(sprintf("alpha_W fixed at %.4f\n", x$alpha_W_fixed))
      if (!is.null(x$gamma_W_fixed))
        cat(sprintf("gamma_W fixed at %.4f\n", x$gamma_W_fixed))
    }

    # ---- Model fit ----------------------------------------------------------
    cat(sprintf("\nLog-likelihood: %.3f\n", x$log.lik))

    return(invisible(x))
  }

  # ===========================================================================
  # STANDARD RISKMAPNTDTEST MODELS
  # ===========================================================================

  if (identical(x$family, "gaussian")) {
    cat("Linear geostatistical model\n")
  } else if (identical(x$family, "binomial")) {
    cat(if (isTRUE(x$dast)) "Decay adjusted spatio-temporal model\n"
        else                 "Binomial geostatistical model\n")
  } else if (identical(x$family, "poisson")) {
    cat("Poisson geostatistical model\n")
  }

  if (!is.null(x$link_name))        cat("Link:", x$link_name, "\n")
  if (!is.null(x$invlink_expression)) cat(x$invlink_expression, "\n\n")

  cat("'Lower limit' and 'Upper limit' refer to ",
      x$conf_level * 100, "% confidence intervals\n", sep = "")

  cat("\nRegression coefficients\n")
  printCoefmat(x$reg_coef, P.values = TRUE, has.Pvalue = TRUE)
  if (isTRUE(x$cov_offset_used)) cat("Offset included in the linear predictor\n")

  if (identical(x$family, "gaussian")) {
    if (length(x$me) > 1) {
      cat("\n"); printCoefmat(x$me, P.values = FALSE, has.Pvalue = FALSE)
    } else {
      cat("\nMeasurement error var. fixed at ", x$me, "\n", sep = "")
    }
  }

  if (!isTRUE(x$sst)) {
    cat("\nSpatial Gaussian process\n")
    cat("Matern covariance parameters (kappa = ", x$kappa, ")\n", sep = "")
  } else {
    cat("\nSpatio-temporal Gaussian process\n")
    cat("Separable correlation: Matern (kappa = ", x$kappa,
        ") x Exponential (time)\n", sep = "")
  }
  printCoefmat(x$sp, P.values = FALSE, has.Pvalue = FALSE)
  if (!is.null(x$tau2))
    cat("Variance of the nugget effect fixed at ", x$tau2, "\n", sep = "")

  if (isTRUE(x$dast)) {
    cat("\nMDA impact function\n")
    cat("f(v) = alpha * exp(-(v/gamma)^delta),  delta fixed at ",
        x$power_val, "\n", sep = "")
    if (!is.null(x$alpha))
      cat("alpha fixed at ", x$alpha, "\n", sep = "")
    printCoefmat(x$dast_par, P.values = FALSE, has.Pvalue = FALSE)
  }

  if (!is.null(x$ranef)) {
    cat("\nUnstructured random effects\n")
    printCoefmat(x$ranef, P.values = FALSE, has.Pvalue = FALSE)
  }

  cat("\nLog-likelihood: ", x$log.lik, "\n", sep = "")
  if (identical(x$family, "gaussian") && !is.null(x$aic))
    cat("AIC: ", x$aic, "\n", sep = "")

  return(invisible(x))
}


##' @title Print Summary of RiskMapNTDtest Model
##' @description Print method for objects of class \code{"summary.RiskMapNTDtest"}.
##' @param x An object of class \code{"summary.RiskMapNTDtest"}.
##' @param ... other parameters.
##' @return Invisibly returns \code{x}.
##' @method print summary.RiskMapNTDtest
##' @export
print.summary.RiskMapNTDtest <- function(x, ...) {

  if (!is.null(x$call)) {
    cat("Call:\n")
    cat(paste(deparse(x$call), collapse = "\n"), "\n\n", sep = "")
  }

  # ===========================================================================
  # DSGM MODELS
  # ===========================================================================

  if (isTRUE(x$is_dsgm)) {

    # Model title
    if (identical(x$family, "lf_mdiag")) {
      cat("Doubly stochastic geostatistical model: multiple diagnostics (LF)\n")
      cat("Latent worm burden: Negative Binomial\n\n")
    } else {
      cat("Doubly stochastic geostatistical model: joint prevalence-intensity (STH)\n")
      cat("Latent worm burden: Negative Binomial\n\n")
    }

    cat("'Lower limit' and 'Upper limit' refer to ",
        x$conf_level * 100, "% confidence intervals\n", sep = "")
    if (!is.null(x$n_obs))
      cat(sprintf("Observations: %d  |  Spatial locations: %d\n",
                  x$n_obs, x$n_loc))

    # ---- Regression coefficients --------------------------------------------
    cat("\nRegression coefficients (log mean worm burden)\n")
    printCoefmat(x$reg_coef, P.values = TRUE, has.Pvalue = TRUE)
    if (isTRUE(x$cov_offset_used)) cat("Offset included in the linear predictor\n")

    # ---- Spatial process ----------------------------------------------------
    cat("\nSpatial Gaussian process\n")
    cat("Exponential covariance function (kappa = ", x$kappa, ")\n", sep = "")
    printCoefmat(x$sp, P.values = FALSE, has.Pvalue = FALSE)

    # ---- NB worm burden parameters ------------------------------------------
    cat("\nNegative binomial worm burden\n")
    printCoefmat(rbind(x$overdispersion, x$fecundity),
                 P.values = FALSE, has.Pvalue = FALSE)

    # LF extras
    if (identical(x$family, "lf_mdiag")) {
      if (!is.null(x$gamma_sens))
        cat(sprintf("Serological sensitivity (gamma_sens) fixed at %.4f\n",
                    x$gamma_sens))
      if (!is.null(x$k_fixed))
        cat(sprintf("Aggregation parameter k fixed at %.4f\n", x$k_fixed))
    }

    # ---- MDA parameters (only when MDA was used) ----------------------------
    has_mda_output <- !is.null(x$mda_par) ||
      !is.null(x$alpha_W_fixed) ||
      !is.null(x$gamma_W_fixed)
    if (has_mda_output) {
      cat("\nMDA impact on worm burden\n")
      cat("phi(t) = prod_m [1 - alpha_W * exp(-(t - u_m) / gamma_W)]\n")
      if (!is.null(x$mda_par))
        printCoefmat(x$mda_par, P.values = FALSE, has.Pvalue = FALSE)
      if (!is.null(x$alpha_W_fixed))
        cat(sprintf("alpha_W fixed at %.4f\n", x$alpha_W_fixed))
      if (!is.null(x$gamma_W_fixed))
        cat(sprintf("gamma_W fixed at %.4f\n", x$gamma_W_fixed))
    }

    # ---- Model fit ----------------------------------------------------------
    cat(sprintf("\nLog-likelihood: %.3f\n", x$log.lik))

    return(invisible(x))
  }

  # ===========================================================================
  # STANDARD RISKMAPNTDTEST MODELS
  # ===========================================================================

  if (identical(x$family, "gaussian")) {
    cat("Linear geostatistical model\n")
  } else if (identical(x$family, "binomial")) {
    cat(if (isTRUE(x$dast)) "Decay adjusted spatio-temporal model\n"
        else                 "Binomial geostatistical model\n")
  } else if (identical(x$family, "poisson")) {
    cat("Poisson geostatistical model\n")
  }

  if (!is.null(x$link_name))        cat("Link:", x$link_name, "\n")
  if (!is.null(x$invlink_expression)) cat(x$invlink_expression, "\n\n")

  cat("'Lower limit' and 'Upper limit' refer to ",
      x$conf_level * 100, "% confidence intervals\n", sep = "")

  cat("\nRegression coefficients\n")
  printCoefmat(x$reg_coef, P.values = TRUE, has.Pvalue = TRUE)
  if (isTRUE(x$cov_offset_used)) cat("Offset included in the linear predictor\n")

  if (identical(x$family, "gaussian")) {
    if (length(x$me) > 1) {
      cat("\n"); printCoefmat(x$me, P.values = FALSE, has.Pvalue = FALSE)
    } else {
      cat("\nMeasurement error var. fixed at ", x$me, "\n", sep = "")
    }
  }

  if (!isTRUE(x$sst)) {
    cat("\nSpatial Gaussian process\n")
    cat("Matern covariance parameters (kappa = ", x$kappa, ")\n", sep = "")
  } else {
    cat("\nSpatio-temporal Gaussian process\n")
    cat("Separable correlation: Matern (kappa = ", x$kappa,
        ") x Exponential (time)\n", sep = "")
  }
  printCoefmat(x$sp, P.values = FALSE, has.Pvalue = FALSE)
  if (!is.null(x$tau2))
    cat("Variance of the nugget effect fixed at ", x$tau2, "\n", sep = "")

  if (isTRUE(x$dast)) {
    cat("\nMDA impact function\n")
    cat("f(v) = alpha * exp(-(v/gamma)^delta),  delta fixed at ",
        x$power_val, "\n", sep = "")
    if (!is.null(x$alpha))
      cat("alpha fixed at ", x$alpha, "\n", sep = "")
    printCoefmat(x$dast_par, P.values = FALSE, has.Pvalue = FALSE)
  }

  if (!is.null(x$ranef)) {
    cat("\nUnstructured random effects\n")
    printCoefmat(x$ranef, P.values = FALSE, has.Pvalue = FALSE)
  }

  cat("\nLog-likelihood: ", x$log.lik, "\n", sep = "")
  if (identical(x$family, "gaussian") && !is.null(x$aic))
    cat("AIC: ", x$aic, "\n", sep = "")

  return(invisible(x))
}

##' @title Generate LaTeX Tables from RiskMapNTDtest Model Fits and Validation
##' @description Converts a fitted "RiskMapNTDtest" model or cross-validation results into an \code{xtable} object, formatted for easy export to LaTeX or HTML.
##' @param object An object of class "RiskMapNTDtest" resulting from a call to \code{\link{glgpm}}, or a summary object of class "summary.RiskMapNTDtest.spatial.cv" containing cross-validation results.
##' @param ... Additional arguments to be passed to \code{\link[xtable]{xtable}} for customization.
##' @details This function creates a summary table from a fitted "RiskMapNTDtest" model or cross-validation results for multiple models, returning it as an \code{xtable} object.
##'
##' When the input is a "RiskMapNTDtest" model object, the table includes:
##' \itemize{
##'   \item Regression coefficients with their estimates, confidence intervals, and p-values.
##'   \item Parameters for the spatial process.
##'   \item Random effect variances.
##'   \item Measurement error variance, if applicable.
##' }
##'
##' When the input is a cross-validation summary object ("summary.RiskMapNTDtest.spatial.cv"), the table includes:
##' \itemize{
##'   \item A row for each model being compared.
##'   \item Performance metrics such as CRPS and SCRPS for each model.
##' }
##'
##' The resulting \code{xtable} object can be further customized with additional formatting options and printed as a LaTeX or HTML table for reports or publications.
##' @return An object of class "xtable", which contains the formatted table as a \code{data.frame} and several attributes specifying table formatting options.
##' @importFrom xtable xtable
##' @export
##' @seealso \code{\link{glgpm}}, \code{\link[xtable]{xtable}}, \code{\link{summary.RiskMapNTDtest.spatial.cv}}
##' @author Emanuele Giorgi \email{e.giorgi@@lancaster.ac.uk}
##' @author Claudio Fronterre \email{c.fronterr@@lancaster.ac.uk}
to_table <- function(object, ...) {
  summary_out <- summary(object)
  if(inherits(summary_out,
               what = "summary.RiskMapNTDtest", which = FALSE)) {
    tab <- rbind(summary_out$reg_coef[,1:3], summary_out$sp, summary_out$ranef,
                 summary_out$me)
    out <- xtable(x = tab,...)
  } else if (inherits(summary_out,
                      what = "summary.RiskMapNTDtest.spatial.cv", which = FALSE)) {
    n_models <- nrow(summary_out)
    n_metrics <- ncol(summary_out)
    model_names <- rownames(summary_out)
    metric_names <- toupper(colnames(summary_out))
    tab <- data.frame(Model = model_names)
    for(i in 1:n_metrics) {
      tab[[paste(metric_names[i])]] <- summary_out[,i]
    }
    out <- xtable(x = tab,...)
  }
  return(out)
}

##' @title Compute Unique Coordinate Identifiers
##'
##' @description
##' This function identifies unique coordinates from a `sf` (simple feature) object
##' and assigns an identifier to each coordinate occurrence. It returns a list
##' containing the identifiers for each row and a vector of unique identifiers.
##'
##' @param data_sf An `sf` object containing geometrical data from which coordinates are extracted.
##'
##' @return A list with the following elements:
##' \describe{
##'   \item{ID_coords}{An integer vector where each element corresponds to a row in the input,
##'   indicating the index of the unique coordinate in the full set of unique coordinates.}
##'   \item{s_unique}{An integer vector containing the unique identifiers of all distinct coordinates.}
##' }
##'
##' @details
##' The function extracts the coordinate pairs from the `sf` object and determines the unique
##' coordinates. It then assigns each row in the input data an identifier corresponding
##' to the unique coordinate it matches.
##'
##' @importFrom sf st_coordinates
##' @export
##' @author Emanuele Giorgi \email{e.giorgi@@lancaster.ac.uk}
##'
##'
compute_ID_coords <- function(data_sf) {
  if(!inherits(data_sf,
               what = c("sfc","sf"), which = FALSE)) {
    stop("The object passed to 'grid_pred' must be an object
         of class 'sfc'")
  }
  coords_o <- st_coordinates(data_sf)
  coords <- unique(coords_o)

  m <- nrow(coords_o)
  ID_coords <- sapply(1:m, function(i)
    which(coords_o[i,1]==coords[,1] &
            coords_o[i,2]==coords[,2]))
  out <- list()
  out$ID_coords <- ID_coords
  out$s_unique <- unique(ID_coords)
  return(out)
}


##' @title Summarize Cross-Validation Scores for Spatial RiskMapNTDtest Models
##'
##' @description This function summarizes cross-validation scores for different spatial models obtained
##' from \code{\link{assess_pp}}.
##'
##' @param object A `RiskMapNTDtest.spatial.cv` object containing cross-validation scores for each
##'               model, as obtained from \code{\link{assess_pp}}.
##' @param view_all Logical. If `TRUE`, stores the average scores across test sets for each
##'                 model alongside the overall average across all models. Defaults to `TRUE`.
##' @param ... Additional arguments passed to or from other methods.
##'
##' @details
##' The function computes and returns a matrix where rows correspond to models and columns
##' correspond to performance metrics (e.g., CRPS, SCRPS). Scores are weighted by subset sizes
##' to compute averages. Attributes of the returned object include:
##' \itemize{
##'   \item `test_set_means`: A list of average scores for each test set and model.
##'   \item `overall_averages`: Overall averages for each metric across all models.
##'   \item `view_all`: Indicates whether averages across test sets are available for visualization.
##' }
##'
##' @return A matrix of summary scores with models as rows and metrics as columns, with class
##' `"summary.RiskMapNTDtest.spatial.cv"`.
##'
##' @seealso \code{\link{assess_pp}}
##'
##' @export
##' @method summary RiskMapNTDtest.spatial.cv
##' @author Emanuele Giorgi \email{e.giorgi@@lancaster.ac.uk}
summary.RiskMapNTDtest.spatial.cv <- function(object, view_all = TRUE, ...) {
  model_names <- names(object$model)
  n_models <- length(model_names)

  metric_names <- names(object$model[[1]]$score)
  if (is.null(metric_names)) stop("No metrics of predictive performance were computed when running 'assess_pp'")
  n_metrics <- length(metric_names)

  res <- matrix(NA, ncol = n_metrics, nrow = n_models)
  colnames(res) <- metric_names
  rownames(res) <- model_names

  test_set_means <- list()

  n_subs <- length(object$model[[1]]$score[[1]])
  w <- unlist(lapply(object$model[[1]]$score[[1]], length))

  for (i in 1:n_models) {
    model_scores <- list()
    for (j in 1:n_metrics) {
      score_j <- rep(NA, n_subs)
      for (h in 1:n_subs) {
        score_j[h] <- mean(object$model[[i]]$score[[j]][[h]])
      }
      model_scores[[j]] <- score_j
      res[i, j] <- sum(w * score_j) / sum(w)
    }
    test_set_means[[model_names[i]]] <- model_scores
  }

  overall_averages <- colMeans(res, na.rm = TRUE)

  # Attach additional attributes for printing
  attr(res, "test_set_means") <- test_set_means
  attr(res, "overall_averages") <- overall_averages
  attr(res, "view_all") <- view_all

  class(res) <- "summary.RiskMapNTDtest.spatial.cv"
  return(res)
}

##' @title Print Summary of RiskMapNTDtest Spatial Cross-Validation Scores
##'
##' @description This function prints the matrix of cross-validation scores produced by
##' `summary.RiskMapNTDtest.spatial.cv` in a readable format.
##'
##' @param x An object of class `"summary.RiskMapNTDtest.spatial.cv"`, typically the output of
##'          `summary.RiskMapNTDtest.spatial.cv`.
##' @param ... Additional arguments passed to or from other methods.
##'
##' @details
##' This method is primarily used to format and display the summary score matrix,
##' printing it to the console. It provides a clear view of the cross-validation performance
##' metrics across different spatial models.
##'
##' @return This function is used for its side effect of printing to the console. It does not
##'         return a value.
##' @author Emanuele Giorgi \email{e.giorgi@@lancaster.ac.uk}
##' @export
##' @method print summary.RiskMapNTDtest.spatial.cv
print.summary.RiskMapNTDtest.spatial.cv <- function(x, ...) {
  # Extract attributes
  test_set_means <- attr(x, "test_set_means")
  overall_averages <- attr(x, "overall_averages")
  view_all <- attr(x, "view_all")

  cat("Summary of Cross-Validation Scores\n")
  cat("----------------------------------\n")

  for (model_name in names(test_set_means)) {
    cat(sprintf("Model: %s\n", model_name))

    if (view_all) {
      # Print scores for each test set
      model_test_set_means <- test_set_means[[model_name]]
      n_test_sets <- length(model_test_set_means[[1]])  # Number of test sets (assumes all metrics have same length)

      for (test_set_idx in seq_len(n_test_sets)) {
        cat(sprintf("  Test Set %d:\n", test_set_idx))
        for (metric_idx in seq_along(model_test_set_means)) {
          metric_name <- colnames(x)[metric_idx]
          test_set_value <- model_test_set_means[[metric_idx]][test_set_idx]
          cat(sprintf("    %s: %.4f\n", metric_name, test_set_value))
        }
      }
    }

    # Print overall average across test sets for the model
    cat("  Overall average across test sets:\n")
    for (metric_idx in seq_along(overall_averages)) {
      metric_name <- colnames(x)[metric_idx]
      overall_avg <- x[model_name, metric_idx]
      cat(sprintf("    %s: %.4f\n", metric_name, overall_avg))
    }
    cat("\n")
  }
}


##' @title Plot Calibration Curves (AnPIT / PIT) from Spatial Cross-Validation
##'
##' @description
##' Produce calibration plots from a \code{RiskMapNTDtest.spatial.cv} object returned by
##' \code{\link{assess_pp}}.
##' * For Binomial or Poisson models the function visualises the
##'   \emph{Aggregated normalised Probability Integral Transform} (AnPIT)
##'   curves stored in \code{$AnPIT}.
##' * For Gaussian models it detects the list \code{$PIT} and instead plots
##'   the empirical \emph{Probability Integral Transform} curve
##'   (ECDF of PIT values) on the same \eqn{u}-grid.
##'
##' A 45° dashed red line indicates perfect calibration.
##'
##' @param object       A \code{RiskMapNTDtest.spatial.cv} object.
##' @param mode         One of \code{"average"} (average curve across test sets),
##'                     \code{"single"} (a specific test set),
##'                     or \code{"all"} (every test set separately).
##' @param test_set     Integer; required when \code{mode = "single"}.
##' @param model_name   Optional character string; if supplied,
##'                     only that model is plotted.
##' @param combine_panels Logical; when \code{mode = "average"}, draw
##'                       all models in a single panel (\code{TRUE})
##'                       or one panel per model (\code{FALSE}, default).
##'
##' @return A \pkg{ggplot2} object (single plot) or a \pkg{grid} object
##'   from \pkg{gridExtra} (multiple panels).
##'
##' @importFrom ggplot2 ggplot aes geom_line geom_abline labs theme_minimal guides guide_legend
##' @importFrom dplyr   filter group_by summarize %>%
##' @importFrom stats    ecdf
##' @export
plot_AnPIT <- function(object,
                       mode = "average",
                       which = c("marginal", "conditional"),
                       test_set = NULL,
                       model_name = NULL,
                       combine_panels = FALSE) {
  if (!inherits(object, "RiskMapNTDtest.spatial.cv"))
    stop("`object` must be a 'RiskMapNTDtest.spatial.cv' produced by assess_pp().")
  which <- match.arg(which)
  all_models <- names(object$model)
  if (!is.null(model_name)) {
    if (!model_name %in% all_models)
      stop("Model name '", model_name, "' not found in `object$model`.")
    all_models <- model_name
  }
  make_df <- function(mname) {
    m <- object$model[[mname]]

    ## ----- NEW: pull from AnPIT_cond when which = "conditional" -----
    pit_field <- if (which == "conditional") "AnPIT_cond" else "AnPIT"

    if (which == "conditional" && is.null(m[[pit_field]]))
      stop("Model '", mname, "' has no `AnPIT_cond` — re-run assess_pp() ",
           "with the hurdle-decomposition edits, and only DSGM/intprev ",
           "models produce this.")

    if (!is.null(m[[pit_field]])) {
      lapply(seq_along(m[[pit_field]]), function(j) {
        curve_vals <- m[[pit_field]][[j]]
        if (length(curve_vals) == 0 || all(is.na(curve_vals))) return(NULL)
        data.frame(
          u_val   = seq(0, 1, length.out = length(curve_vals)),
          value   = curve_vals,
          test_set = j,
          model    = mname,
          type     = if (which == "conditional") "AnPIT (Y > 0)" else "AnPIT"
        )
      })
    } else if (!is.null(m$PIT)) {
      u_grid <- seq(0, 1, length.out = 1000)
      lapply(seq_along(m$PIT), function(j) {
        pit_vec <- m$PIT[[j]]
        if (length(pit_vec) == 0) return(NULL)
        data.frame(
          u_val   = u_grid,
          value   = ecdf(pit_vec)(u_grid),
          test_set = j,
          model    = mname,
          type     = "PIT"
        )
      })
    } else {
      NULL
    }
  }
  plot_data <- do.call(rbind, unlist(lapply(all_models, make_df), recursive = FALSE))
  if (is.null(plot_data) || nrow(plot_data) == 0)
    stop("No AnPIT or PIT data available for plotting.")
  y_label <- unique(plot_data$type)
  if (length(y_label) > 1) y_label <- "Calibration curve"
  id_line <- geom_abline(intercept = 0, slope = 1,
                         linetype = "dashed", colour = "red")
  if (mode == "average" && combine_panels) {
    avg <- plot_data %>%
      dplyr::group_by(model, u_val) %>%
      dplyr::summarize(value = mean(value, na.rm = TRUE), .groups = "drop")
    return(
      ggplot(avg, aes(u_val, value, colour = model)) +
        geom_line() + id_line +
        labs(title = "Average calibration curves",
             x = "", y = y_label) +
        theme_minimal() +
        guides(colour = guide_legend(title = "Model"))
    )
  }
  build_plot <- function(df, title_suffix = "") {
    ggplot(df, aes(u_val, value,
                   colour = if (mode == "all") as.factor(test_set) else NULL)) +
      geom_line() + id_line +
      labs(title = title_suffix, x = "", y = unique(df$type)) +
      theme_minimal() +
      guides(colour = guide_legend(title = "Test set"))
  }
  plots <- list()
  for (mname in all_models) {
    df_model <- dplyr::filter(plot_data, model == mname)
    p <- switch(mode,
                average = {
                  avg <- df_model %>%
                    dplyr::group_by(u_val) %>%
                    dplyr::summarize(value = mean(value, na.rm = TRUE), .groups = "drop")
                  avg$type <- unique(df_model$type)
                  build_plot(avg, paste("Model", mname, ": average"))
                },
                single  = {
                  if (is.null(test_set))
                    stop("Provide `test_set` when mode = 'single'.")
                  df_ts <- dplyr::filter(df_model, test_set == test_set)
                  if (nrow(df_ts) == 0)
                    stop("No data for test_set ", test_set, " in model ", mname)
                  build_plot(df_ts,
                             paste("Model", mname, "- test set", test_set))
                },
                all     = build_plot(df_model,
                                     paste("Model", mname, "- all test sets")),
                stop("Invalid `mode`. Use 'average', 'single' or 'all'.")
    )
    plots[[mname]] <- p
  }
  if (length(plots) == 1) {
    plots[[1]]
  } else {
    ncol <- ifelse(length(plots) == 2, 2, 2)
    nrow <- ceiling(length(plots) / ncol)
    do.call(gridExtra::grid.arrange, c(plots, ncol = ncol, nrow = nrow))
  }
}



#' Reliability diagnostics for the hurdle/zero-inflation gate
#'
#' Assesses how well a hurdle-type model (e.g. a DSGM \code{"intprev"} fit)
#' captures the fraction of zero counts in held-out data. Uses the
#' \code{pos_cal} component produced by \code{\link{assess_pp}}, which stores,
#' for every held-out observation and cross-validation fold, the observed
#' positivity indicator \eqn{1(Y > 0)} and the model's predicted positivity
#' probability \eqn{P(Y > 0)} (averaged over posterior draws).
#'
#' Two diagnostic panels are produced:
#' \itemize{
#'   \item \strong{Reliability diagram}: held-out points are grouped into
#'     \code{n_bins} bins by predicted \eqn{P(Y > 0)}, and for each bin the
#'     mean predicted probability is plotted against the observed frequency
#'     of \eqn{Y > 0}. Points falling on the 1:1 line indicate a
#'     well-calibrated gate; systematic departures indicate the model is
#'     over- or under-predicting positivity in that probability range.
#'   \item \strong{Per-fold zero-fraction comparison}: for each cross-validation
#'     fold, the observed fraction of zeros (\eqn{1 -} mean observed
#'     positivity) is plotted against the model-implied fraction of zeros
#'     (\eqn{1 -} mean predicted positivity), connected by a line segment so
#'     that discrepancies are immediately visible.
#' }
#'
#' This complements \code{\link{plot_AnPIT}} with \code{which = "conditional"}:
#' together the two show whether any miscalibration in the overall (mixture)
#' AnPIT curve arises from the zero-inflation gate, the positive-count
#' distribution, or both.
#'
#' @param object An object of class \code{"RiskMapNTDtest.spatial.cv"}, as returned
#'   by \code{\link{assess_pp}}. Must contain a \code{pos_cal} component for
#'   at least one model (currently only produced for DSGM models with
#'   \code{family = "intprev"}).
#' @param model_name Character string giving the name of a single model in
#'   \code{object$model} to plot. If \code{NULL} (the default), all models
#'   with a \code{pos_cal} component are included and, where relevant,
#'   distinguished by colour.
#' @param n_bins Integer; the number of equal-width bins used to group
#'   predicted \eqn{P(Y > 0)} values for the reliability diagram. Default is
#'   \code{10}.
#' @param combine_panels Logical. If \code{TRUE}, the reliability diagram and
#'   the per-fold zero-fraction plot are arranged side by side via
#'   \code{gridExtra::grid.arrange} (if the \pkg{gridExtra} package is
#'   available). If \code{FALSE} (the default), the two plots are printed
#'   sequentially.
#' @param by_location Logical. If \code{FALSE} (the default), every held-out
#'   individual contributes one observation to the diagnostics, so locations
#'   with more sampled individuals are weighted more heavily. If \code{TRUE},
#'   observed and predicted positivity are first averaged within each unique
#'   held-out location (using the \code{loc_id} field produced by
#'   \code{\link{assess_pp}}), so every location contributes exactly one
#'   observation regardless of how many individuals were sampled there.
#'   Requires \code{assess_pp()} to have been run with the location-ID edit
#'   (i.e. \code{pos_cal} entries must include \code{loc_id}).
#' @param title1,xlab1,ylab1,ylim1 Title, axis labels, and y-axis limits
#'   (as a length-2 numeric vector) for the reliability diagram (panel 1).
#' @param title2,xlab2,ylab2,ylim2 Title, axis labels, and y-axis limits
#'   for the per-fold zero-fraction plot (panel 2). \code{ylim2} defaults
#'   to \code{NULL} (auto-scaled).
#'
#' When \code{by_location = TRUE}, a third panel is also produced: a scatter
#' plot of observed vs predicted prevalence, one point per unique held-out
#' location (averaged over individuals at that location), coloured by fold /
#' test set.
#'
#' @return Invisibly, a list with:
#'   \describe{
#'     \item{\code{reliability}}{A data frame with one row per model/bin,
#'       giving \code{pred_mean} (mean predicted \eqn{P(Y > 0)} in the bin),
#'       \code{obs_mean} (observed fraction \eqn{Y > 0} in the bin), and
#'       \code{n} (number of held-out points in the bin).}
#'     \item{\code{fold_summary}}{A data frame with one row per model/fold,
#'       giving \code{obs_frac}/\code{pred_frac} (observed/predicted fraction
#'       \eqn{Y > 0}) and \code{obs_zero_frac}/\code{pred_zero_frac} (their
#'       complements, i.e. the zero fractions).}
#'     \item{\code{pooled}}{The point-level data frame underlying the plots.
#'       When \code{by_location = FALSE}, one row per held-out individual,
#'       with columns \code{model}, \code{obs} (0/1 indicator), \code{pred}
#'       (predicted probability), \code{fold}, and \code{bin}. When
#'       \code{by_location = TRUE}, one row per (model, fold, location),
#'       with \code{obs}/\code{pred} averaged within location.}
#'     \item{\code{by_location}}{The value of the \code{by_location} argument
#'       used, for traceability.}
#'     \item{\code{p_reliability}, \code{p_fold}}{The two ggplot objects,
#'       returned so they can be re-printed, saved, or recombined.}
#'     \item{\code{p_location}}{The location-level scatter plot (a ggplot
#'       object) when \code{by_location = TRUE}, otherwise \code{NULL}.}
#'   }
#'   The plots are also printed (or arranged and printed) as a side effect.
#'
#' @seealso \code{\link{assess_pp}} for generating \code{object};
#'   \code{\link{plot_AnPIT}} for the (marginal and conditional-on-positive)
#'   non-randomized PIT calibration curves.
#'
#' @examples
#' \dontrun{
#' anpit_hk <- assess_pp(list(DSGM_hk = fit_t),
#'                       method = "regularized",
#'                       n_size = 29,
#'                       min_dist = 5,
#'                       iter = 2)
#'
#' # Both panels, printed sequentially
#' plot_zero_calibration(anpit_hk)
#'
#' # Side by side, coarser binning, custom title and y-limit
#' res <- plot_zero_calibration(anpit_hk, n_bins = 5, combine_panels = TRUE,
#'                              title1 = "Hookworm positivity calibration",
#'                              ylim1 = c(0, 0.6))
#' res$fold_summary
#' }
#'
#' @export
plot_zero_calibration <- function(object,
                                  model_name = NULL,
                                  n_bins = 10,
                                  combine_panels = FALSE,
                                  by_location = FALSE,
                                  title1 = "Positivity-gate reliability: predicted vs observed P(Y > 0)",
                                  xlab1 = "Mean predicted P(Y > 0) in bin",
                                  ylab1 = "Observed fraction Y > 0 in bin",
                                  ylim1 = c(0, 1),
                                  title2 = "Fraction of zeros: observed vs model-implied, by test fold",
                                  xlab2 = "Test fold",
                                  ylab2 = "Fraction Y = 0",
                                  ylim2 = NULL) {
  missing_title1 <- missing(title1)
  missing_title2 <- missing(title2)

  if (!inherits(object, "RiskMapNTDtest.spatial.cv"))
    stop("`object` must be a 'RiskMapNTDtest.spatial.cv' produced by assess_pp().")

  all_models <- names(object$model)
  if (!is.null(model_name)) {
    if (!model_name %in% all_models)
      stop("Model name '", model_name, "' not found in `object$model`.")
    all_models <- model_name
  }

  ## pool obs_ind / pred_prob / loc_id across test-set folds, per model
  make_pool <- function(mname) {
    m <- object$model[[mname]]
    if (is.null(m$pos_cal))
      stop("Model '", mname, "' has no `pos_cal` — this diagnostic is only ",
           "produced for DSGM/intprev models by the updated assess_pp().")

    obs_ind   <- unlist(lapply(m$pos_cal, `[[`, "obs_ind"))
    pred_prob <- unlist(lapply(m$pos_cal, `[[`, "pred_prob"))
    fold_id   <- rep(seq_along(m$pos_cal),
                     vapply(m$pos_cal, function(x) length(x$obs_ind), integer(1)))

    if (by_location) {
      if (is.null(m$pos_cal[[1]]$loc_id))
        stop("Model '", mname, "' has no `loc_id` in `pos_cal` — re-run ",
             "assess_pp() with the location-ID edit to use by_location = TRUE.")
      loc_id <- unlist(lapply(m$pos_cal, `[[`, "loc_id"))
      ## loc_id is only unique *within* a fold, so combine with fold_id
      ## to get a globally unique location key across folds.
      loc_key <- paste(fold_id, loc_id, sep = "_")
    } else {
      loc_key <- NA_character_
    }

    data.frame(model = mname, obs = obs_ind, pred = pred_prob,
               fold = fold_id, loc_key = loc_key)
  }

  pooled <- do.call(rbind, lapply(all_models, make_pool))

  ## If by_location: collapse to one row per (model, fold, location) by
  ## averaging obs/pred within location first, so every location counts
  ## once regardless of how many individuals were sampled there.
  if (by_location) {
    pooled <- pooled %>%
      dplyr::group_by(model, fold, loc_key) %>%
      dplyr::summarize(
        obs  = mean(obs,  na.rm = TRUE),
        pred = mean(pred, na.rm = TRUE),
        .groups = "drop"
      )
  }

  ## per-fold summary (headline numbers: observed vs model-implied zero fraction).
  ## Computed from `pooled` so it respects by_location -- the obs_frac/pred_frac
  ## stored directly in pos_cal are always individual-weighted, so we recompute
  ## here rather than reuse them when by_location = TRUE.
  fold_summary <- pooled %>%
    dplyr::group_by(model, fold) %>%
    dplyr::summarize(
      obs_frac  = mean(obs,  na.rm = TRUE),
      pred_frac = mean(pred, na.rm = TRUE),
      .groups   = "drop"
    ) %>%
    as.data.frame()
  fold_summary$obs_zero_frac  <- 1 - fold_summary$obs_frac
  fold_summary$pred_zero_frac <- 1 - fold_summary$pred_frac

  ## reliability bins: bin by predicted P(Y>0), compare to observed frequency
  pooled$bin <- cut(pooled$pred, breaks = seq(0, 1, length.out = n_bins + 1),
                    include.lowest = TRUE)

  reliability <- pooled %>%
    dplyr::group_by(model, bin) %>%
    dplyr::summarize(
      pred_mean = mean(pred, na.rm = TRUE),
      obs_mean  = mean(obs,  na.rm = TRUE),
      n         = dplyr::n(),
      .groups   = "drop"
    )

  if (by_location) {
    if (missing_title1) title1 <- paste(title1, "(location-level)")
    if (missing_title2) title2 <- paste(title2, "(location-level)")
  }

  id_line <- ggplot2::geom_abline(intercept = 0, slope = 1,
                                  linetype = "dashed", colour = "red")

  ## Location-level scatter: observed vs predicted prevalence per location,
  ## coloured by fold/test set. Only meaningful when by_location = TRUE,
  ## since `pooled` then has exactly one row per (model, fold, location).
  p_location <- NULL
  if (by_location) {
    p_location <- ggplot2::ggplot(pooled,
                                  ggplot2::aes(pred, obs, colour = factor(fold))) +
      ggplot2::geom_point(alpha = 0.8) +
      id_line +
      ggplot2::coord_cartesian(xlim = c(0, 1), ylim = c(0, 1)) +
      ggplot2::labs(title = "Observed vs predicted prevalence by location",
                    x = "Predicted prevalence (location mean)",
                    y = "Observed prevalence (location mean)",
                    colour = "Test set") +
      ggplot2::theme_minimal() +
      { if (length(all_models) > 1) ggplot2::facet_wrap(~model) else NULL }
  }

  ## Only connect points with a line for models that have >=2 populated
  ## bins -- geom_line() warns (and draws nothing useful) for a group with
  ## a single observation, which can happen with small held-out samples.
  reliability_line <- reliability %>%
    dplyr::group_by(model) %>%
    dplyr::filter(dplyr::n() >= 2) %>%
    dplyr::ungroup()

  p_reliability <- ggplot2::ggplot(reliability,
                                   ggplot2::aes(pred_mean, obs_mean,
                                                size = n,
                                                colour = if (length(all_models) > 1) model else NULL)) +
    ggplot2::geom_point(alpha = 0.8) +
    { if (nrow(reliability_line) > 0)
      ggplot2::geom_line(data = reliability_line,
                         ggplot2::aes(group = model), alpha = 0.5, linewidth = 0.6)
      else NULL } +
    id_line +
    ggplot2::coord_cartesian(xlim = c(0, 1), ylim = ylim1) +
    ggplot2::labs(title = title1,
                  x = xlab1,
                  y = ylab1,
                  size = "n points") +
    ggplot2::theme_minimal() +
    ggplot2::guides(colour = ggplot2::guide_legend(title = "Model"))

  ## per-fold check on the zero fraction specifically
  p_fold <- ggplot2::ggplot(fold_summary,
                            ggplot2::aes(x = factor(fold), colour = model)) +
    ggplot2::geom_point(ggplot2::aes(y = obs_zero_frac, shape = "Observed"), size = 3) +
    ggplot2::geom_point(ggplot2::aes(y = pred_zero_frac, shape = "Predicted (model)"), size = 3) +
    ggplot2::geom_segment(ggplot2::aes(xend = factor(fold), y = obs_zero_frac, yend = pred_zero_frac),
                          alpha = 0.4) +
    ggplot2::labs(title = title2,
                  x = xlab2, y = ylab2, shape = "") +
    ggplot2::theme_minimal() +
    { if (!is.null(ylim2)) ggplot2::coord_cartesian(ylim = ylim2) else NULL }

  if (combine_panels && requireNamespace("gridExtra", quietly = TRUE)) {
    if (!is.null(p_location)) {
      gridExtra::grid.arrange(p_reliability, p_fold, p_location, ncol = 2)
    } else {
      gridExtra::grid.arrange(p_reliability, p_fold, ncol = 2)
    }
  } else {
    print(p_reliability)
    print(p_fold)
    if (!is.null(p_location)) print(p_location)
  }

  invisible(list(reliability = reliability, fold_summary = fold_summary,
                 pooled = pooled, by_location = by_location,
                 p_reliability = p_reliability, p_fold = p_fold,
                 p_location = p_location))
}
##' @title Plot Spatial Scores for a Specific Model and Metric
##'
##' @description This function visualizes spatial scores for a specified model and metric.
##' It combines test set data, handles duplicate locations by averaging scores,
##' and creates a customizable map using ggplot2.
##'
##' @param object A list containing test sets and model scores. The structure should include
##'   `object$test_set` (list of sf objects) and `object$model[[which_model]]$score[[which_score]]`.
##' @param which_score A string specifying the score to visualize. Must match a score computed in the model.
##' @param which_model A string specifying the model whose scores to visualize.
##' @param ... Additional arguments to customize ggplot, such as `scale_color_gradient` or `scale_color_manual`.
##' @return A ggplot object visualizing the spatial distribution of the specified score.
##' @export
plot_score <- function(object, which_score, which_model, ...) {
  geometry <- NULL
  score <- NULL

  # Check if "which_score" exists
  if (!which_score %in% names(object$model[[which_model]]$score)) {
    stop(paste("Error: The score", shQuote(which_score), "was not computed for model", shQuote(which_model)))
  }

  # Extract the test sets and number of test sets
  test_sets <- object$test_set
  n_test <- length(test_sets)

  # Combine the data and add the score variable
  data_full <- st_as_sf(test_sets[[1]])
  data_full$score <- object$model[[which_model]]$score[[which_score]][[1]]

  if (n_test > 1) {
    for (i in 1:n_test) {
      test_sets[[i]]$score <- object$model[[which_model]]$score[[which_score]][[i]]
      data_full <- rbind(data_full, test_sets[[i]])
    }
  }

  # Check for duplicate locations and average the score
  data_full <- data_full %>%
    mutate(geom_id = st_as_text(geometry)) %>%
    group_by(geom_id) %>%
    summarize(score = mean(score, na.rm = TRUE),
              geometry = first(geometry), .groups = "drop") %>%
    st_as_sf()


  # Create the base plot
  out <- ggplot(data = data_full) +
    geom_sf(aes(color = score), size = 2) +
    ggtitle(paste("Visualizing", which_score, "for model", which_model)) +
    theme_minimal()


  return(out)
}

#' Plot MDA impact for a fitted DSGM object
#'
#' Visualises the estimated temporal decay of worm burden following one or more
#' MDA rounds, with uncertainty bands propagated from the estimated covariance
#' of (delta, kappa). Optionally adds curves showing the implied reduction in
#' prevalence for a set of user-specified baseline prevalence levels.
#'
#' @param object   A fitted RiskMapNTDtest object of family \code{"intprev"}.
#' @param mda_history  Numeric vector of MDA event times (years since baseline,
#'   starting at 0), or a 0/1 vector on a yearly grid. Defaults to a single
#'   round at time 0.
#' @param show_prevalence Logical. If \code{TRUE}, adds a second panel showing
#'   the relative reduction in prevalence for each baseline level in
#'   \code{baseline_prev}. Default \code{FALSE}.
#' @param baseline_prev  Numeric vector of baseline worm-burden prevalence
#'   levels P(W>0) for which to show prevalence curves. Only used when
#'   \code{show_prevalence = TRUE}. Default \code{c(0.10, 0.35, 0.65)}.
#' @param n_sim      Number of Monte Carlo draws for uncertainty bands. Default 1000.
#' @param x_min      Left limit of time axis (years). Default 1e-6.
#' @param x_max      Right limit of time axis (years). Default 10.
#' @param conf_level Confidence level for the uncertainty band. Default 0.95.
#' @param ...        Further arguments (currently unused).
#'
#' @return A \code{ggplot} object (single panel) or a patchwork of two panels.

#' @export
plot_mda <- function(object, ...) {
  if (object$family %in% c("binomial", "dast")) {
    return(plot_mda_dast(object, ...))
  }
  if (object$family == "intprev") {
    return(plot_mda_intprev(object, ...))
  }
  stop(sprintf("plot_mda not implemented for family '%s'", object$family))
}

plot_mda_intprev <- function(object,
                             mda_history      = NULL,
                             show_prevalence  = FALSE,
                             baseline_prev    = NULL,
                             n_sim            = 1000,
                             x_min            = 1e-6,
                             x_max            = 10,
                             conf_level       = 0.95,
                             ...) {

  stopifnot(inherits(object, "RiskMapNTDtest"))
  stopifnot(object$family == "intprev")

  library(ggplot2)
  library(patchwork)

  # -------------------------------------------------------------------------
  # 1. Extract MDA parameters and their joint covariance
  # -------------------------------------------------------------------------
  mp   <- object$model_params
  sdr  <- object$tmb_sdr

  # delta = alpha_W (immediate worm burden reduction), kappa = gamma_W (recovery)
  delta_hat <- mp$alpha_W   # in (0,1)
  kappa_hat <- mp$gamma_W   # > 0
  omega     <- mp$k         # NB aggregation parameter

  # Locate MDA parameters on the transformed scale in tmb_sdr$par.fixed.
  # Name variants depend on TMB model version.
  par_names  <- names(sdr$par.fixed)
  find_par   <- function(candidates) {
    idx <- which(par_names %in% candidates)
    if (length(idx) == 0)
      stop(sprintf("Could not find any of {%s} in par.fixed names: {%s}",
                   paste(candidates, collapse = ", "),
                   paste(par_names,  collapse = ", ")))
    idx[1]
  }

  idx_delta <- find_par(c("logit_alpha", "logit_alpha_W"))
  idx_kappa <- find_par(c("log_gamma",   "log_gamma_W"))
  idx       <- c(idx_delta, idx_kappa)

  Sigma_par  <- sdr$cov.fixed[idx, idx, drop = FALSE]
  par_hat_t  <- c(sdr$par.fixed[idx_delta], sdr$par.fixed[idx_kappa])

  # Cholesky factor for simulation
  Sigma_root <- t(chol(Sigma_par))
  par_sim <- t(replicate(n_sim, par_hat_t + as.numeric(Sigma_root %*% rnorm(2))))

  deltas <- plogis(par_sim[, 1])   # logit  -> (0,1)
  kappas <- exp(par_sim[, 2])      # log    -> (0,inf)

  # -------------------------------------------------------------------------
  # 2. Parse MDA schedule
  # -------------------------------------------------------------------------
  if (is.null(mda_history)) {
    mda_times <- 0
  } else if (all(mda_history %in% c(0, 1))) {
    mda_times <- which(mda_history == 1) - 1
  } else {
    mda_times <- sort(unique(as.numeric(mda_history)))
  }

  # -------------------------------------------------------------------------
  # 3. phi(t): relative worm burden remaining after all MDA rounds
  # -------------------------------------------------------------------------
  t_seq <- seq(x_min, x_max, length.out = 300)

  phi_fun <- function(t, delta, kappa) {
    # product over MDA rounds administered before t
    past <- mda_times[mda_times < t]
    if (length(past) == 0) return(1)
    prod(1 - delta * exp(-(t - past) / kappa))
  }
  phi_fun <- Vectorize(phi_fun, "t")

  # Matrix: rows = time points, cols = MC draws
  phi_mat <- mapply(function(d, k) phi_fun(t_seq, d, k),
                    deltas, kappas)       # 300 x n_sim

  alpha_q   <- (1 - conf_level) / 2
  wb_med    <- apply(phi_mat, 1, median)
  wb_lower  <- apply(phi_mat, 1, quantile, probs = alpha_q)
  wb_upper  <- apply(phi_mat, 1, quantile, probs = 1 - alpha_q)

  df_wb <- data.frame(
    time  = t_seq,
    med   = wb_med,
    lower = wb_lower,
    upper = wb_upper
  )

  # -------------------------------------------------------------------------
  # 4. Panel A: relative worm burden
  # -------------------------------------------------------------------------
  p_wb <- ggplot(df_wb, aes(x = time)) +
    geom_ribbon(aes(ymin = (1 - upper) * 100,
                    ymax = (1 - lower) * 100),
                fill = "steelblue", alpha = 0.25) +
    geom_line(aes(y = (1 - med) * 100),
              colour = "steelblue", linewidth = 1) +
    geom_vline(xintercept = mda_times,
               linetype = "dashed", colour = "grey40", linewidth = 0.5) +
    scale_y_continuous(limits = c(0, 100)) +
    labs(x = "Years since baseline",
         y = "Worm burden reduction (%)") +
    theme_bw(base_size = 11) +
    theme(panel.grid.minor = element_blank())

  if (!show_prevalence) return(p_wb)

  # -------------------------------------------------------------------------
  # 5. Panel B: prevalence impact at different baseline levels
  #
  # P(W > 0 | mu) = 1 - [omega / (omega + mu)]^omega
  # Invert to get mu_0 from baseline prevalence p_0:
  #   mu_0 = omega * [(1 - p_0)^(-1/omega) - 1]
  # Post-MDA:
  #   mu(t) = mu_0 * phi(t)
  #   p(t)  = 1 - [omega / (omega + mu(t))]^omega
  # -------------------------------------------------------------------------
  prev_from_mu <- function(mu, omega)
    1 - (omega / (omega + mu))^omega

  mu_from_prev <- function(p0, omega)
    omega * ((1 - p0)^(-1 / omega) - 1)

  prev_colours <- c("#2166AC", "#F4A582", "#B2182B",
                    "#1B7837", "#762A83", "#E66101")[
                      seq_along(baseline_prev)]

  prev_list <- lapply(seq_along(baseline_prev), function(j) {
    p0  <- baseline_prev[j]
    mu0 <- mu_from_prev(p0, omega)

    # For each MC draw compute relative prevalence over time
    prev_mat <- matrix(NA_real_, nrow = length(t_seq), ncol = n_sim)
    for (s in seq_len(n_sim)) {
      mu_t        <- mu0 * phi_mat[, s]
      prev_mat[, s] <- prev_from_mu(mu_t, omega) / p0 * 100
    }

    data.frame(
      time  = t_seq,
      med   = apply(prev_mat, 1, median),
      lower = apply(prev_mat, 1, quantile, probs = alpha_q),
      upper = apply(prev_mat, 1, quantile, probs = 1 - alpha_q),
      label = sprintf("p* = %d%%", round(p0 * 100))
    )
  })
  df_prev <- do.call(rbind, prev_list)
  df_prev$label <- factor(df_prev$label,
                          levels = sprintf("p* = %d%%",
                                           round(baseline_prev * 100)))

  p_prev <- ggplot(df_prev, aes(x = time, colour = label, fill = label)) +
    geom_ribbon(aes(ymin = lower, ymax = upper), alpha = 0.15,
                colour = NA) +
    geom_line(aes(y = med), linewidth = 0.9) +
    geom_vline(xintercept = mda_times,
               linetype = "dashed", colour = "grey40", linewidth = 0.5) +
    scale_colour_manual(values = prev_colours, name = "Baseline prev.") +
    scale_fill_manual(values   = prev_colours, name = "Baseline prev.") +
    scale_y_continuous(limits = c(0, 100)) +
    labs(x = "Years since baseline",
         y = "Prevalence relative to baseline (%)") +
    theme_bw(base_size = 11) +
    theme(panel.grid.minor = element_blank(),
          legend.position  = "bottom")


  # -------------------------------------------------------------------------
  # 6. Return separate plots
  # -------------------------------------------------------------------------
  return(list(
    worm_burden = p_wb,
    prevalence  = p_prev
  ))
}

# -----------------------------------------------------------------------------
# DAST wrapper — delegates to the original plot_mda logic for binomial models
# -----------------------------------------------------------------------------
plot_mda_dast <- function(object,
                          mda_history      = NULL,
                          n_sim            = 1000,
                          x_min            = 1e-6,
                          x_max            = 10,
                          conf_level       = 0.95,
                          lower_f          = NULL,
                          upper_f          = NULL,
                          ...) {

  stopifnot(inherits(object, "RiskMapNTDtest"))
  # object$family assumed "binomial" or "dast" given wrapper logic

  library(ggplot2)

  survey_times <- seq(x_min, x_max, length.out = 200)
  n_t          <- length(survey_times)

  # ---- MDA schedule parsing (same logic as intprev) ----
  if (is.null(mda_history)) {
    mda_times <- 0
  } else if (all(mda_history %in% c(0, 1))) {
    mda_times <- which(mda_history == 1) - 1
  } else {
    mda_times <- sort(unique(as.numeric(mda_history)))
  }

  # ---- parameter simulation ----
  par_hat   <- coef(object)
  n_par     <- length(object$estimate)
  power_val <- object$power_val

  if (is.null(par_hat$alpha)) {
    ind_dast    <- n_par
    par_dast    <- log(par_hat$gamma)
    alpha_fixed <- object$fix_alpha
    has_alpha   <- FALSE
  } else {
    ind_dast    <- (n_par - 1):n_par
    par_dast    <- c(log(par_hat$alpha / (1 - par_hat$alpha)),
                     log(par_hat$gamma))
    alpha_fixed <- NA_real_
    has_alpha   <- TRUE
  }

  Sigma_par       <- as.matrix(object$covariance[ind_dast, ind_dast])
  Sigma_par_sroot <- t(chol(Sigma_par))

  par_hat_sim <- t(vapply(
    seq_len(n_sim),
    function(i) par_dast + Sigma_par_sroot %*% stats::rnorm(length(ind_dast)),
    numeric(length(ind_dast))
  ))

  alphas <- if (has_alpha) plogis(par_hat_sim[, 1]) else rep(alpha_fixed, n_sim)
  gammas <- if (has_alpha) exp(par_hat_sim[, 2])    else exp(par_hat_sim[, 1])

  intervention_mat <- matrix(1, nrow = n_t, ncol = length(mda_times))

  one_sim <- function(j) {
    eff <- compute_mda_effect(
      survey_times_data = survey_times,
      mda_times         = mda_times,
      intervention      = intervention_mat,
      alpha             = alphas[j],
      gamma             = gammas[j],
      kappa             = power_val
    )
    # eff is typically "remaining fraction"; you currently plot 1-eff
    1 - eff
  }

  effects_mat <- do.call(cbind, lapply(seq_len(n_sim), one_sim))

  alpha_q <- (1 - conf_level) / 2
  med     <- apply(effects_mat, 1, stats::median,   na.rm = TRUE)
  lower   <- apply(effects_mat, 1, stats::quantile, probs = alpha_q,     na.rm = TRUE)
  upper   <- apply(effects_mat, 1, stats::quantile, probs = 1 - alpha_q, na.rm = TRUE)

  # convert to percent to match plot_mda_dsgm conventions
  plot_data <- data.frame(
    time   = survey_times,
    median = med   * 100,
    lower  = lower * 100,
    upper  = upper * 100
  )

  # default y-limits like DSGM: 0..100, unless user overrides
  if (is.null(lower_f)) lower_f <- 0
  if (is.null(upper_f)) upper_f <- 100

  ggplot(plot_data, aes(x = time)) +
    geom_ribbon(aes(ymin = lower, ymax = upper),
                fill = "steelblue", alpha = 0.25) +
    geom_line(aes(y = median),
              colour = "steelblue", linewidth = 1) +
    geom_vline(xintercept = mda_times,
               linetype = "dashed", colour = "grey40", linewidth = 0.5) +
    scale_y_continuous(limits = c(lower_f, upper_f)) +
    coord_cartesian(xlim = c(x_min, x_max)) +
    labs(
      x = "Years since baseline",
      y = "Prevalence reduction (%)"
    ) +
    theme_bw(base_size = 11) +
    theme(panel.grid.minor = element_blank())


}
