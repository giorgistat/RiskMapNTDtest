// =============================================================================
// dsgm_mdiag.stan
//
// Stan sampler for the doubly stochastic geostatistical model with
// multiple diagnostics.  Used to draw MCMC samples of the spatial process
// S at fixed parameter values theta_0, which are then passed to the TMB
// MCML engine (dsgm_mdiag.cpp) for parameter estimation.
//
// Two Binomial outcomes per observation, sharing a latent worm burden
// driven by a log-Gaussian spatial process S(x).
//
// worm_family == 0 (Negative Binomial, default):
//   Parasitological (is_mf[i] == 1):
//     P(Y > 0) = 1 - [omega / (omega + mu*(1-exp(-alpha)))]^omega
//   Serological (is_mf[i] == 0):
//     P(Y = 1) = gamma_sens * {1 - [omega / (omega + mu)]^omega}
//
// worm_family == 1 (Poisson):
//   The omega -> infinity limit of the above, evaluated exactly rather than
//   via a large finite omega (which suffers catastrophic cancellation in
//   pow(omega/(omega + mu*c), omega)):
//     Parasitological : P(Y > 0) = 1 - exp(-mu*(1-exp(-alpha)))
//     Serological     : P(Y = 1) = gamma_sens * {1 - exp(-mu)}
//   omega is inactive in this branch. It must still be passed as data (Stan
//   requires all declared data), but its value is never read -- pass any
//   finite positive dummy (e.g. 1.0), NOT Inf, which would fail Stan's
//   <lower=0> validation.
//
// This flag must match the worm_family passed to dsgm_mdiag.cpp. If the Stan
// proposal targets the NB posterior while TMB evaluates the Poisson
// likelihood (or vice versa), the importance sampler is still formally valid
// but the weights degrade badly, collapsing the effective sample size.
//
// Optional MDA effect (use_mda == 1):
//   mu_W[i] = exp(eta[i]) * mda_impact[i]
//   mda_impact is pre-computed in R via compute_mda_effect() and passed
//   as data, exactly as in the STH Stan sampler.
//
// Spatial process:
//   S = sqrt(sigma2) * L * S_raw,  S_raw ~ N(0, I)
//   R[i,j] = exp(-D_mat[i,j] / phi),  L = cholesky(R)
//   L is computed once in transformed_data since phi is fixed.
//
// All model parameters (sigma2, phi, omega, alpha, gamma_sens) are FIXED
// at their theta_0 values and passed as data.  Only S_raw is sampled.
// =============================================================================

functions {

  // ---- Negative Binomial branch --------------------------------------------

  // P(detect >= 1 MF) via NB PGF evaluated at exp(-alpha)
  real p_mf_nb(real mu_W, real omega, real alpha) {
    real c_alpha = 1.0 - exp(-alpha);
    real ratio   = omega / (omega + mu_W * c_alpha);
    real pr      = 1.0 - pow(ratio, omega);
    pr = fmax(pr, 1e-10);
    pr = fmin(pr, 1.0 - 1e-10);
    return pr;
  }

  // P(detect antigen) -- sensitivity-adjusted NB zero probability
  real p_cfa_nb(real mu_W, real omega, real gamma_sens) {
    real ratio = omega / (omega + mu_W);
    real pr    = gamma_sens * (1.0 - pow(ratio, omega));
    pr = fmax(pr, 1e-10);
    pr = fmin(pr, 1.0 - 1e-10);
    return pr;
  }

  // ---- Poisson branch (exact omega -> infinity limit) ----------------------

  // With mating = 1, mu_W is the mean FEMALE burden: MF requires a mated
  // female (Poisson females and males, polygamy), antigen any worm, so the
  // total burden mu_W / p_f enters the serological probability.
  real p_mf_pois(real mu_W, real alpha, int mating, real p_f) {
    real c_alpha = 1.0 - exp(-alpha);
    real pr      = 1.0 - exp(-mu_W * c_alpha);
    if (mating == 1) pr *= 1.0 - exp(-mu_W * (1.0 - p_f) / p_f);
    pr = fmax(pr, 1e-10);
    pr = fmin(pr, 1.0 - 1e-10);
    return pr;
  }

  real p_cfa_pois(real mu_W, real gamma_sens, int mating, real p_f) {
    real pr = gamma_sens * (1.0 - exp(-mu_W / (mating == 1 ? p_f : 1.0)));
    pr = fmax(pr, 1e-10);
    pr = fmin(pr, 1.0 - 1e-10);
    return pr;
  }

}

data {

  int<lower=1> n;       // Total observations (both diagnostics)
  int<lower=1> n_loc;   // Unique spatial locations
  int<lower=1> p;       // Number of fixed-effect covariates

  // Binomial response
  array[n] int<lower=0>  y;        // Positive counts
  array[n] int<lower=1>  units_m;  // Individuals tested

  // Diagnostic type: 1 = Parasitological (MF), 0 = Serological
  array[n] int<lower=0, upper=1> is_mf;

  // Location mapping (1-indexed)
  array[n] int<lower=1, upper=n_loc> ID_coords;

  // Distance matrix between unique locations
  matrix[n_loc, n_loc] D_mat;

  // Fixed-effects linear predictor: D * beta  (computed in R, passed as data)
  vector[n] eta_fixed;

  // Latent worm burden family: 0 = Negative Binomial, 1 = Poisson.
  // Must match the worm_family used in dsgm_mdiag.cpp.
  int<lower=0, upper=1>  worm_family;

  // Fixed parameters at theta_0
  real<lower=0>          sigma2;      // GP variance
  real<lower=0>          phi;         // GP range
  real<lower=0>          omega;       // NB aggregation parameter (unused if worm_family == 1)
  real<lower=0>          alpha;       // MF detection rate per worm
  real<lower=0,upper=1>  gamma_sens;  // Serological sensitivity (fixed by user)
  int<lower=0, upper=1>  mating;      // 1 = MF from mated females only (Poisson branch)
  real<lower=0,upper=1>  p_f;         // probability that a worm is female

  // Optional MDA effect
  // use_mda = 0: no MDA; mda_impact is ignored (pass a vector of ones)
  // use_mda = 1: multiply exp(eta) by mda_impact[i]
  //   mda_impact must be pre-computed in R via compute_mda_effect() at theta_0
  int<lower=0, upper=1>  use_mda;
  vector<lower=0>[n]     mda_impact;  // MDA decay factor per obs (1.0 if use_mda=0)

}

transformed data {

  // Correlation matrix and its Cholesky factor, computed once at fixed phi.
  matrix[n_loc, n_loc] R;
  matrix[n_loc, n_loc] L;

  for (i in 1:n_loc) {
    R[i, i] = 1.0;
    for (j in (i + 1):n_loc) {
      R[i, j] = exp(-D_mat[i, j] / phi);
      R[j, i] = R[i, j];
    }
  }

  L = cholesky_decompose(R);

}

parameters {

  // Standardised spatial random effects.
  // Actual process: S = sqrt(sigma2) * L * S_raw ~ N(0, sigma2 * R)
  vector[n_loc] S_raw;

}

transformed parameters {

  vector[n_loc] S;
  vector[n]     mu_W;    // Expected worm burden per observation
  vector[n]     prob;    // Detection probability per observation

  S = sqrt(sigma2) * (L * S_raw);

  for (i in 1:n) {
    // Worm burden: fixed effects + spatial effect, optionally adjusted by MDA
    real eta_i = eta_fixed[i] + S[ID_coords[i]];
    mu_W[i] = use_mda ? exp(eta_i) * mda_impact[i] : exp(eta_i);

    // Detection probability depends on diagnostic type and worm-burden family
    if (worm_family == 1) {
      // Poisson (exact omega -> infinity limit); omega is not read here
      if (is_mf[i] == 1) {
        prob[i] = p_mf_pois(mu_W[i], alpha, mating, p_f);
      } else {
        prob[i] = p_cfa_pois(mu_W[i], gamma_sens, mating, p_f);
      }
    } else {
      // Negative Binomial
      if (is_mf[i] == 1) {
        prob[i] = p_mf_nb(mu_W[i], omega, alpha);
      } else {
        prob[i] = p_cfa_nb(mu_W[i], omega, gamma_sens);
      }
    }
  }

}

model {

  // Prior on standardised spatial process
  S_raw ~ std_normal();

  // Binomial likelihood -- identical form for both diagnostic types;
  // the difference is encoded in prob[] computed above.
  for (i in 1:n) {
    target += binomial_lpmf(y[i] | units_m[i], prob[i]);
  }

}
