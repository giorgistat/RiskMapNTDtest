// =============================================================================
// dsgm_spatial.stan
//
// Stan sampler for the doubly stochastic geostatistical model for joint
// prevalence-intensity modelling of soil-transmitted helminths (STH).
// Used to draw MCMC samples of the spatial process S(x) at fixed parameter
// values theta_0, which are then passed to the TMB MCML engine (dsgm_tmb.cpp).
//
// Model:
//   W_j(x_i) | S(x_i) ~ NegBin(mu(x_i), omega_i)
//     mu(x_i) = exp(eta_fixed + S(x_i)) * mda_impact
//
//   Aggregation parameter (controlled by vary_k):
//     vary_k = 0:  omega_i = exp(log_k)                          [constant]
//     vary_k = 1:  log(omega_i) = log_k + omega1 * log(mu_W)      [varies with burden]
//
//   Egg layer (controlled by egg_overdisp):
//     egg_overdisp = 0:  Y | W ~ Poisson((rho / v) W)
//     egg_overdisp = 1:  Y | W ~ NB2((rho / v) W, nu)   [Gamma(nu, mean 1) multiplier]
//   Y is the raw egg count and v a known standardisation factor.
//   Under egg_overdisp = 1, P(Y = 0) is a finite sum over W up to w_max, with
//   the remaining tail mass multiplied by the term at w_max + 1 (as in TMB).
//
// Intensity likelihood for C | C > 0 (controlled by intensity_family):
//   0 = Shifted Gamma:           C - 1 ~ Gamma(kappa_C, rate_C)
//   1 = Shifted NegBin2:         C - 1 ~ NB2(mu_C - 1, phi_C)
//   2 = Exact:   P(C = c) = sum_{w=1}^{w_max} P(W = w) f(c | w), with
//                f the NB2((rho/v) w, nu) or Poisson((rho/v) w) pmf. Positives
//                contribute log P(C = c), negatives log P(C = 0).
//                log f(c | w) is fixed data here and computed once.
//
// Observations sharing location, survey time, covariates, offset, standardisation
// factor and MDA history share mu_W and are collapsed into G groups (built by
// .sth_obs_groups() in R). Prevalence terms are summed per group; intensity
// terms are evaluated per positive using its group's quantities. This is exact.
//
// Spatial process:
//   S = sqrt(sigma2) * L * S_raw,   S_raw ~ N(0, I)
//   R[i,j] = exp(-D_mat[i,j] / phi),  L = cholesky(R)
//
// All model parameters are FIXED at their theta_0 values and passed as data.
// Only S_raw is sampled.
// =============================================================================

data {

  int<lower=1> n_loc;    // Number of unique spatial locations
  int<lower=1> G;        // Number of observation groups
  int<lower=0> n_pos;    // Number of egg-positive observations

  // Group-level data
  array[G] int<lower=1, upper=n_loc> grp_loc;   // location of each group
  vector[G]           eta_g;       // fixed-effects predictor D * beta + offset
  vector<lower=0>[G]  mda_g;       // MDA decay factor (1.0 = no MDA)
  vector<lower=0>[G]  std_g;       // standardisation factor v
  vector<lower=0>[G]  grp_npos;    // number of egg-positives per group
  vector<lower=0>[G]  grp_nneg;    // number of egg-negatives per group

  // Positive observations
  vector<lower=1>[n_pos]              C_pos;      // real, used by Gamma branch
  array[n_pos] int<lower=1>           C_pos_int;  // integer, used by NegBin branch
  array[n_pos] int<lower=1, upper=G>  pos_grp;    // group of each positive

  // Pairwise distance matrix between unique locations
  matrix[n_loc, n_loc] D_mat;

  // Fixed parameters at theta_0
  real log_k;
  real omega1;
  real<lower=0> rho;     // Eggs per standardised unit (e.g. EPG) per worm
  real<lower=0> sigma2;  // GP variance
  real<lower=0> phi;     // GP range
  real<lower=0> nu;      // Egg-output shape (unused when egg_overdisp = 0)

  int<lower=0, upper=1> vary_k;
  int<lower=0, upper=2> intensity_family;
  int<lower=0, upper=1> egg_overdisp;
  int<lower=1>          w_max;

}

transformed data {

  matrix[n_loc, n_loc] R;
  matrix[n_loc, n_loc] L;
  vector[G] rho_v;       // detection rate per worm in the sample, rho / v
  vector[G] c_rho;       // 1 - exp(-rho / v)
  real inv_nu = egg_overdisp == 1 ? 1.0 / nu : 0.0;
  matrix[G, w_max + 2] hz;           // P(Y = 0 | W = w), w = 0..w_max+1
  matrix[intensity_family == 2 ? n_pos : 0, w_max] lF;   // log P(C = c | W = w)

  for (g in 1:G) {
    rho_v[g] = rho / std_g[g];
    c_rho[g] = 1.0 - exp(-rho_v[g]);
  }

  for (g in 1:G)
    for (w in 0:(w_max + 1))
      hz[g, w + 1] = egg_overdisp == 1 ? pow(1.0 + rho_v[g] * w / nu, -nu)
                                       : exp(-rho_v[g] * w);

  if (intensity_family == 2) {
    for (idx in 1:n_pos) {
      real rv = rho_v[pos_grp[idx]];
      for (w in 1:w_max) {
        if (egg_overdisp == 1)
          lF[idx, w] = neg_binomial_2_lpmf(C_pos_int[idx] | rv * w, nu);
        else
          lF[idx, w] = poisson_lpmf(C_pos_int[idx] | rv * w);
      }
    }
  }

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

  vector[n_loc] S_raw;

}

transformed parameters {

  vector[n_loc] S;
  vector[G]     mu_g;
  vector[G]     k_g;
  vector[G]     pr_g;

  S = sqrt(sigma2) * (L * S_raw);

  for (g in 1:G) {
    real mu = exp(eta_g[g] + S[grp_loc[g]]) * mda_g[g];
    real k;
    real pr;
    mu_g[g] = mu;

    if (vary_k == 1) {
      k = exp(log_k + omega1 * log(fmax(mu, 1e-10)));
    } else {
      k = exp(log_k);
    }
    k_g[g] = k;

    if (egg_overdisp == 1) {
      real q   = mu / (mu + k);
      real pw  = pow(k / (k + mu), k);
      real cum = pw;
      real p0  = pw;
      for (w in 1:w_max) {
        pw  *= (w - 1 + k) / w * q;
        cum += pw;
        p0  += pw * hz[g, w + 1];
      }
      p0 += fmax(1.0 - cum, 0.0) * hz[g, w_max + 2];
      pr = 1.0 - p0;
    } else {
      pr = 1.0 - pow(k / (k + mu * c_rho[g]), k);
    }
    pr_g[g] = fmax(fmin(pr, 1.0 - 1e-10), 1e-10);
  }

}

model {

  // Prior on standardised spatial process
  S_raw ~ std_normal();

  // ----- Exact family: log P(C = c) per positive -----
  if (intensity_family == 2) {
    target += dot_product(grp_nneg, log1m(pr_g));
    {
      // log P(W = w), w = 1..w_max, for groups holding positives
      array[G] vector[w_max] lpw;
      for (g in 1:G) {
        if (grp_npos[g] > 0.5) {
          real k  = k_g[g];
          real mu = mu_g[g];
          real lq = log(mu) - log(mu + k);
          real l  = k * (log(k) - log(k + mu));
          for (w in 1:w_max) {
            l += log((w - 1 + k) / w) + lq;
            lpw[g][w] = l;
          }
        }
      }
      for (idx in 1:n_pos)
        target += log_sum_exp(lpw[pos_grp[idx]] + lF[idx]');
    }
  } else {

  // ----- Prevalence likelihood (per group) -----
  target += dot_product(grp_npos, log(pr_g)) + dot_product(grp_nneg, log1m(pr_g));

  // ----- Intensity likelihood (positives only) -----
  for (idx in 1:n_pos) {
    int  g   = pos_grp[idx];
    real k_i = k_g[g];
    real rv  = rho_v[g];
    real mu  = mu_g[g];
    real pr  = pr_g[g];

    // Conditional moments of C | C > 0
    real mu_C     = (rv * mu) / pr;
    real sigma2_C = fmax(
      (rv * mu * (1.0 + rv)) / pr
      + (rv^2 * mu^2 / pr) * (1.0 / k_i + 1.0 - 1.0 / pr)
      + rv^2 * inv_nu * (mu + mu^2 / k_i + mu^2) / pr,
      1e-6);

    if (intensity_family == 0) {

      // Shifted Gamma: C - 1 ~ Gamma(kappa_C, rate_C)
      real mu_C1   = fmax(mu_C - 1.0, 0.1);
      real kappa_C = fmax(square(mu_C1) / sigma2_C, 1e-6);
      real rate_C  = fmax(mu_C1 / sigma2_C,          1e-6);
      target += gamma_lpdf(C_pos[idx] - 1.0 | kappa_C, rate_C);

    } else {

      // Shifted NegBin2: C - 1 ~ NB2(mu_C1, phi_C)
      real mu_C1    = fmax(mu_C - 1.0, 0.1);
      real denom_nb = fmax(sigma2_C - mu_C1, 1e-6);
      real phi_C    = fmax(square(mu_C1) / denom_nb, 1e-4);
      target += neg_binomial_2_lpmf(C_pos_int[idx] - 1 | mu_C1, phi_C);
    }
  }

  }

}
