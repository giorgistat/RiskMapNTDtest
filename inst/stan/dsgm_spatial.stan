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
//   2 = Exact:   P(C = c) = sum_{w=1}^{hi_c} P(W = w) f(c | w), with
//                f the NB2((rho/v) w, nu) or Poisson((rho/v) w) pmf. Positives
//                contribute log P(C = c), negatives log P(C = 0).
//                f(c | w) is fixed data here (zero beyond hi_c); per group the
//                sums are one data-matrix x vector product.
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

  // Exact family: positives ordered by group
  array[n_pos] int<lower=1> ex_C;     // counts
  array[n_pos] int<lower=1> ex_hi;    // upper limit of the sum over W
  array[G] int<lower=0> pg_start;     // first index in ex_C of each group (0 = none)
  array[G] int<lower=0> pg_n;         // number of positives of each group
  array[G] int<lower=0> yr_g;         // largest c v / rho_lo among the group's positives
  real<lower=0, upper=1> win_tol;     // tolerance for the worm-burden tail length
  int<lower=0, upper=1> mating;       // 1 = eggs from mated females only (exact family)
  real<lower=0, upper=1> p_f;         // probability that a worm is female

  // Pairwise distance matrix between unique locations
  matrix[n_loc, n_loc] D_mat;

  // Fixed parameters at theta_0
  real log_k;
  real omega1;
  real<lower=0> rho;     // Eggs per standardised unit (e.g. EPG) per worm
  real<lower=0> sigma2;  // GP variance
  real<lower=0> phi;     // GP range
  real<lower=0> nu2;     // nugget ratio tau2 / sigma2 (0 = none; units are surveys if > 0)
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
  int W_all = 1;
  array[G] int W_g;                  // longest sum over W in each group
  for (g in 1:G) {
    W_g[g] = 1;
    for (j in 1:pg_n[g]) W_g[g] = max(W_g[g], ex_hi[pg_start[g] + j - 1]);
    W_all = max(W_all, W_g[g]);
  }
  matrix[intensity_family == 2 ? n_pos : 0, intensity_family == 2 ? W_all : 0] Fx;
  int W_top = max(w_max, W_all);
  vector[W_top] wseq = linspaced_vector(W_top, 1, W_top);
  vector[W_top] lgw1 = lgamma(wseq + 1);

  for (g in 1:G) {
    rho_v[g] = rho / std_g[g];
    c_rho[g] = 1.0 - exp(-rho_v[g]);
  }

  for (g in 1:G)
    for (w in 0:(w_max + 1))
      hz[g, w + 1] = egg_overdisp == 1 ? pow(1.0 + rho_v[g] * w / nu, -nu)
                                       : exp(-rho_v[g] * w);

  if (intensity_family == 2) {
    Fx = rep_matrix(0, n_pos, W_all);
    for (g in 1:G) {
      for (j in 1:pg_n[g]) {
        int idx = pg_start[g] + j - 1;
        for (w in 1:ex_hi[idx]) {
          if (egg_overdisp == 1)
            Fx[idx, w] = exp(neg_binomial_2_lpmf(ex_C[idx] | rho_v[g] * w, nu));
          else
            Fx[idx, w] = exp(poisson_lpmf(ex_C[idx] | rho_v[g] * w));
        }
      }
    }
  }

  for (i in 1:n_loc) {
    R[i, i] = 1.0 + nu2;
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
  vector[G]     lpos_g = rep_vector(0, G);   // exact: sum of log P(C = c) over the group's positives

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

    if (egg_overdisp == 1 || intensity_family == 2) {
      // (exact family: P(Y = 0) is always the finite sum; hz is exp(-rho_v w)
      //  for the Poisson egg layer)
      // P(W = w), w = 1..Wt, vectorised; P(W = 0) = exp(lp0).
      // Exact family: the sums stop where P(W = w) has decayed below win_tol,
      // at the current mu (w_tail); the zero sum adds the tail bound below.
      real lp0 = k * (log(k) - log(k + mu));
      int  w0  = w_max;
      int  Wp  = 1;
      if (intensity_family == 2) {
        real lq = log(mu) - log(mu + k);
        int  wt = w_max;
        if (lq < -1e-8) {
          real wr = 1.2 * (log(win_tol) - lp0) / lq + 2 * mu + 5;
          if (wr < w_max) {
            wt = 5;                    // smallest integer >= wr (Stan has no real -> int)
            while (wt < wr) wt += 1;
          }
        }
        w0 = wt;
        if (pg_n[g] > 0) Wp = min(W_g[g], yr_g[g] + wt);
      }
      int  Wt  = max(w0, Wp);
      // log{Gamma(w + k) / (Gamma(k) w!)}, shared by both distributions below
      vector[Wt] lc = lgamma(segment(wseq, 1, Wt) + k) - lgamma(k) - segment(lgw1, 1, Wt);
      vector[Wt] pw = exp(lc + lp0 + segment(wseq, 1, Wt) * (log(mu) - log(mu + k)));
      // Mating: P(W~ = w) = pw[w] - pw2[w], pw2[w] = p_f^w NB(w; mu / p_f, k)
      vector[Wt] pw2 = rep_vector(0, Wt);
      if (intensity_family == 2 && mating == 1) {
        real mu2 = mu / p_f;
        pw2 = exp(lc + k * (log(k) - log(k + mu2))
                  + segment(wseq, 1, Wt) * (log(mu2) - log(mu2 + k) + log(p_f)));
      }
      if (egg_overdisp == 1 || intensity_family == 2) {
        real P0  = exp(lp0);
        real cum = P0 + sum(pw[1:w0]);
        real p0  = P0 + dot_product(pw[1:w0], hz[g, 2:(w0 + 1)])
                   + fmax(1.0 - cum, 0.0) * hz[g, w0 + 2];
        if (intensity_family == 2 && mating == 1)
          p0 += dot_product(pw2[1:w0], 1 - hz[g, 2:(w0 + 1)]);
        pr = 1.0 - p0;
      } else {
        pr = 1.0 - pow(k / (k + mu * c_rho[g]), k);
      }
      if (intensity_family == 2 && pg_n[g] > 0)
        lpos_g[g] = sum(log(block(Fx, pg_start[g], 1, pg_n[g], Wp)
                            * (pw[1:Wp] - pw2[1:Wp]) + 1e-300));
    } else {
      pr = 1.0 - pow(k / (k + mu * c_rho[g]), k);
    }
    pr_g[g] = fmax(fmin(pr, 1.0 - 1e-10), 1e-10);
  }

}

model {

  // Prior on standardised spatial process
  S_raw ~ std_normal();

  // ----- Exact family: negatives log P(C = 0), positives log P(C = c) -----
  if (intensity_family == 2) {
    target += dot_product(grp_nneg, log1m(pr_g)) + sum(lpos_g);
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
