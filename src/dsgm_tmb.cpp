#include <TMB.hpp>
#include <vector>
#include <algorithm>

// =============================================================================
// dsgm_tmb.cpp
//
// TMB template for the doubly stochastic geostatistical model for joint
// prevalence-intensity modelling of soil-transmitted helminths (STH).
//
// Hierarchical model:
//   W_j(x_i) | S(x_i) ~ NegBin(mu(x_i), omega_i)
//     log mu*(x_i) = D_i * beta + S(x_i)
//     mu(x_i)      = mu*(x_i) * MDA_effect(x_i, t)
//
//   Aggregation parameter (vary_k controls which form is used):
//     vary_k = 0:  omega_i = exp(log_k)                      [constant, default]
//     vary_k = 1:  log(omega_i) = log_k + omega1*log(mu_W_i) [varies with burden]
//
//   omega1 is a free, unpenalised regression slope — well-identified from data.
//
//   Y_ij | W_j(x_i) ~ Poisson((rho / v_ij) * W_j(x_i))          [egg_overdisp = 0]
//   Y_ij | W_j(x_i) ~ NB2((rho / v_ij) * W_j(x_i), nu)          [egg_overdisp = 1]
//
//   egg_overdisp = 1 adds a Gamma(nu, mean 1) multiplier on egg output for a
//   given worm burden (day-to-day shedding, smear sampling), with CV 1/sqrt(nu).
//   nu -> Inf recovers the Poisson model. Under egg_overdisp = 1,
//     P(Y = 0) = sum_w P(W = w) (1 + (rho/v) w / nu)^(-nu)
//   is evaluated as a finite sum up to w0_g (per group); the remaining tail mass is
//   multiplied by the term at w0_g + 1, an upper bound since the term
//   decreases in w. nu is estimated (optionally with a log-normal penalty) or
//   fixed through the TMB map.
//
//   Y_ij is the RAW egg count and v_ij a known standardisation factor (e.g.
//   24 for one Kato-Katz smear, 12 for two), so that rho is the mean number
//   of eggs per gram (EPG) per worm and rho / v_ij the mean number of eggs
//   detected per worm in the sample examined. v_ij = 1 recovers the original
//   model. The factor acts on detection only, not on mu_W.
//
// Intensity likelihood for C | C > 0 (controlled by intensity_family):
//   0 = Shifted Gamma:           C - 1 ~ Gamma(kappa_C, theta_C)
//   1 = Shifted NegBin2:         C - 1 ~ NB2(mu_C - 1, phi_C)
//   2 = Exact:                   P(C = c) = sum_{w=1}^{hi_c} P(W = w) f(c | w),
//                                f = NB2((rho/v) w, nu) or Poisson((rho/v) w)
//   Families 0 and 1 are moment-matched approximations. Family 2 is the
//   model's own distribution of a positive count. Each positive contributes
//   log P(C = c) and negatives log P(C = 0), so the two parts share one
//   distribution. The sum for count c stops at hi_c (data, ex_hi), set in R
//   as c / (rho_lo / v) plus the length of the worm-burden tail, so that it
//   covers the burdens that can produce c; P(Y = 0) is summed to w0_g with
//   the tail bound above. For each group, all these sums for all MC samples
//   are one call of the atomic nbmix (analytic derivatives), so the tape
//   holds one node per group rather than one per term and sample.
//
// MDA effect (exponential decay):
//   MDA_effect(i) = prod_{m: t_i > u_m} [1 - alpha_W * cov_m * exp(-(t_i-u_m)/gamma_W)]
//
// Inference: MCML with importance sampling.
//   Step 1: compute_denominator_only = 1  -> report log_f_vals at theta_0
//   Step 2: compute_denominator_only = 0  -> MCML objective
//
// Memory design (tape size of the MCML objective):
//   * R^{-1} and log|R| via atomic::matinvpd, and all quadratic forms
//     S_s' R^{-1} S_s via one atomic::matmul, as in inst/tmb/dsgm_mdiag.cpp.
//     The previous AD Cholesky plus per-sample triangular solves cost
//     O(n_loc^3 + n_samples * n_loc^2) taped operations.
//   * Observations are collapsed into groups that share mu_W and v (same
//     location, survey time, covariates, offset, std factor and MDA history; see
//     R/sth_obs_groups.R). Prevalence and intensity terms are summed exactly
//     per group, so the Monte Carlo loop costs O(G + n_pos) per sample instead
//     of O(n). Only the NegBin term lgamma(c + phi_C) remains per positive,
//     and only for c = C - 1 != 0.
//   The objective is identical to the ungrouped dense-Cholesky version up to
//   floating-point summation order.
// =============================================================================


// =============================================================================
// Atomic nbmix: for one observation group, all MC samples at once,
//   y(0, s) = sum_w C(0, w) P1_s(w) - f sum_w z2(w) P2_s(w)
//   y(j, s) = sum_w C(j, w) {P1_s(w) - f P2_s(w)},   j >= 1,
// with P1_s(w) = NB(w; mu_s, k_s), P2_s(w) = p_f^w NB(w; mu_s / p_f, k_s) and
// f = 1 with mating (P1 - P2 is then the distribution of mated females,
// w >= 1), f = 0 without.
// Input  x = [B, W, m, f, p_f, mu_1..mu_B, k_1..k_B, C (m x (W+1), row-major),
//             z2 (W+1)]. Output y (m x B, row-major).
// Row 0 holds the P(Y = 0) coefficients; rows j >= 1 hold P(Y = c_j | W = w).
// Probabilities follow from P(w+1) = P(w) (w + k) / (w + 1) q, and the
// derivatives are analytic. For a negative binomial with mean m and size k,
//   d log P(w) / d m = k / (m + k) (w / m - 1)
//   d log P(w) / d k = sum_{i=1}^{w} 1 / (i - 1 + k) - w / (m + k)
//                      + log(k / (m + k)) + m / (m + k),
// and P2 uses m = mu / p_f (so d / d mu carries a factor 1 / p_f).
// The tape holds one node per group instead of O(W x B) nodes, and the
// O(m x W x B) loop runs once whether or not mating is modelled.
// =============================================================================
template<class T>
void nb_seq(T m, T k, int W, std::vector<T>& P, T scale) {
  // P(w) = scale^w NB(w; m, k), w = 0..W
  T lp0 = k * (log(k) - log(m + k));
  T r   = m / (m + k) * scale;
  if (lp0 < T(-600)) {                       // start would underflow: log scale
    T lw = lp0, lr = log(r);
    for (int w = 0; w <= W; w++) {
      P[w] = exp(lw);
      lw += log((T(w) + k) / T(w + 1)) + lr;
    }
  } else {
    T pw = exp(lp0);
    for (int w = 0; w <= W; w++) {
      P[w] = pw;
      pw *= (T(w) + k) / T(w + 1) * r;
    }
  }
}

template<class T>
void nbmix_fwd(const CppAD::vector<T>& tx, CppAD::vector<T>& ty) {
  const int B = CppAD::Integer(tx[0]);
  const int W = CppAD::Integer(tx[1]);
  const int m = CppAD::Integer(tx[2]);
  const bool mate = CppAD::Integer(tx[3]) == 1;
  const T pf = tx[4];
  const int o_mu = 5, o_k = 5 + B, o_C = 5 + 2 * B, o_z = o_C + m * (W + 1);
  std::vector<T> P1(W + 1), P2(W + 1, T(0)), Pt(W + 1);
  for (int s = 0; s < B; s++) {
    T mu = tx[o_mu + s];
    T k  = tx[o_k + s];
    nb_seq(mu, k, W, P1, T(1));
    if (mate) nb_seq(mu / pf, k, W, P2, pf);
    for (int w = 0; w <= W; w++) Pt[w] = P1[w] - P2[w];
    T acc = T(0);
    for (int w = 0; w <= W; w++) acc += tx[o_C + w] * P1[w] - tx[o_z + w] * P2[w];
    ty[s] = acc;
    for (int j = 1; j < m; j++) {
      const int row = o_C + j * (W + 1);
      acc = T(0);
      for (int w = 0; w <= W; w++) acc += tx[row + w] * Pt[w];
      ty[j * B + s] = acc;
    }
  }
}

template<class T>
void nbmix_rev(const CppAD::vector<T>& tx, const CppAD::vector<T>& py,
               CppAD::vector<T>& px) {
  const int B = CppAD::Integer(tx[0]);
  const int W = CppAD::Integer(tx[1]);
  const int m = CppAD::Integer(tx[2]);
  const bool mate = CppAD::Integer(tx[3]) == 1;
  const T pf = tx[4];
  const int o_mu = 5, o_k = 5 + B, o_C = 5 + 2 * B, o_z = o_C + m * (W + 1);
  for (size_t i = 0; i < px.size(); i++) px[i] = T(0);
  std::vector<T> P1(W + 1), P2(W + 1, T(0)), a(W + 1);
  for (int s = 0; s < B; s++) {
    T mu = tx[o_mu + s];
    T k  = tx[o_k + s];
    nb_seq(mu, k, W, P1, T(1));
    if (mate) nb_seq(mu / pf, k, W, P2, pf);
    // a(w) = sum_{j >= 1} py(j, s) C(j, w); px(C(j, w)) += py(j, s) (P1 - P2)(w)
    for (int w = 0; w <= W; w++) a[w] = T(0);
    for (int j = 1; j < m; j++) {
      const T pj = py[j * B + s];
      const int row = o_C + j * (W + 1);
      for (int w = 0; w <= W; w++) {
        a[w] += pj * tx[row + w];
        px[row + w] += pj * (P1[w] - P2[w]);
      }
    }
    const T p0 = py[s];
    for (int w = 0; w <= W; w++) {
      px[o_C + w] += p0 * P1[w];
      px[o_z + w] -= p0 * P2[w];
    }
    // derivatives with respect to mu and k
    T gmu = T(0), gk = T(0);
    {
      T aa = k / (mu + k), c0 = log(k) - log(mu + k) + mu / (mu + k), H = T(0);
      for (int w = 0; w <= W; w++) {
        T t = (a[w] + p0 * tx[o_C + w]) * P1[w];
        gmu += t * aa * (T(w) / mu - T(1));
        gk  += t * (H - T(w) / (mu + k) + c0);
        H   += T(1) / (T(w) + k);
      }
    }
    if (mate) {
      T m2 = mu / pf;
      T aa = k / (m2 + k), c0 = log(k) - log(m2 + k) + m2 / (m2 + k), H = T(0);
      for (int w = 0; w <= W; w++) {
        T t = (a[w] + p0 * tx[o_z + w]) * P2[w];
        gmu -= t * aa * (T(w) / m2 - T(1)) / pf;
        gk  -= t * (H - T(w) / (m2 + k) + c0);
        H   += T(1) / (T(w) + k);
      }
    }
    px[o_mu + s] = gmu;
    px[o_k + s]  = gk;
  }
}

TMB_ATOMIC_VECTOR_FUNCTION(
  nbmix,
  (size_t) (CppAD::Integer(tx[0]) * CppAD::Integer(tx[2])),
  nbmix_fwd(tx, ty),
  nbmix_rev(tx, py, px)
)

template<class Type>
Type get_distance_sth(int i, int j, const vector<Type>& dist_vec, int n_loc) {
  if (i == j) return Type(0);
  if (i > j)  { int tmp = i; i = j; j = tmp; }
  int idx = i * n_loc - (i * (i + 1)) / 2 + (j - i - 1);
  return dist_vec(idx);
}

template<class Type>
Type objective_function<Type>::operator() ()
{
  // ===========================================================================
  // DATA
  // ===========================================================================

  DATA_VECTOR(y_prev);

  DATA_MATRIX(D);
  DATA_VECTOR(cov_offset);
  DATA_VECTOR(std_factor);     // known standardisation factor v_ij (> 0), length n

  DATA_MATRIX(S_samples);
  DATA_IVECTOR(ID_coords);

  DATA_VECTOR(dist_vec);
  DATA_INTEGER(n_loc);
  DATA_INTEGER(use_nugget);   // 1: units are surveys, Sigma = sigma2 (R + nu2 I)

  // MDA block
  DATA_VECTOR(survey_times);
  DATA_VECTOR(mda_times);
  DATA_IVECTOR(mda_i);
  DATA_IVECTOR(mda_j);
  DATA_VECTOR(mda_coverage);
  DATA_INTEGER(n_mda_pairs);

  // Observation groups (built by .sth_obs_groups() in R)
  DATA_IVECTOR(grp_rep);       // representative observation of each group (0-based)
  DATA_VECTOR(grp_npos);       // number of egg-positives per group
  DATA_VECTOR(grp_nneg);       // number of egg-negatives per group
  DATA_IVECTOR(pgrp);          // groups holding at least one positive (0-based)
  DATA_VECTOR(pgrp_n);         // positives per positive-group
  DATA_VECTOR(pgrp_nlg);       // positives with C - 1 != 0 per positive-group
  DATA_VECTOR(pgrp_sumc);      // sum of (C - 1)
  DATA_VECTOR(pgrp_const);     // -sum lgamma(C)            [NegBin constant]
  DATA_VECTOR(pgrp_sumy);      // sum of max(C - 1, 0)      [Gamma]
  DATA_VECTOR(pgrp_sumlogy);   // sum of log(max(C-1,0)+1e-10) [Gamma]
  DATA_VECTOR(lg_c);           // C - 1 for positives with C - 1 != 0
  DATA_IVECTOR(lg_pg);         // their positive-group index (0-based)
  DATA_VECTOR(ex_y);           // positive counts ordered by positive-group [exact]
  DATA_IVECTOR(ex_start);      // first index in ex_y of each positive-group [exact]
  DATA_IVECTOR(ex_n);          // number of positives of each positive-group  [exact]
  DATA_IVECTOR(ex_hi);         // upper limit of the sum over W for each positive [exact]

  // Alpha penalty
  DATA_INTEGER(use_alpha_penalty);
  DATA_INTEGER(alpha_penalty_type);  // 1 = Beta(a,b); 2 = Normal on logit
  DATA_SCALAR(alpha_param1);
  DATA_SCALAR(alpha_param2);

  // Gamma_W penalty
  DATA_INTEGER(use_gamma_penalty);
  DATA_INTEGER(gamma_penalty_type);  // 1 = Gamma; 2 = Normal; 3 = Log-Normal [preferred]
  DATA_SCALAR(gamma_param1);
  DATA_SCALAR(gamma_param2);

  // Rho penalty
  DATA_INTEGER(use_rho_penalty);
  DATA_INTEGER(rho_penalty_type);    // 1 = Gamma; 2 = Normal; 3 = Log-Normal [preferred]
  DATA_SCALAR(rho_param1);
  DATA_SCALAR(rho_param2);

  // Importance sampling
  DATA_INTEGER(compute_denominator_only);
  DATA_VECTOR(log_denominator_vals);

  // Intensity likelihood family: 0 = shifted Gamma, 1 = shifted NegBin2, 2 = exact
  DATA_INTEGER(intensity_family);

  // Aggregation flag: 0 = constant omega, 1 = omega varies with mu_W
  DATA_INTEGER(vary_k);

  // Egg-output overdispersion: 0 = Poisson egg layer, 1 = NB2 with shape nu
  DATA_INTEGER(egg_overdisp);
  DATA_INTEGER(w_max);               // largest truncation of the sum over W for P(Y = 0)
  DATA_IVECTOR(w0_g);                // truncation for P(Y = 0) in each group (<= w_max)
  DATA_INTEGER(mating);              // 1 = eggs from mated females only (exact family)
  DATA_SCALAR(p_f);                  // probability that a worm is female (mating = 1)

  // Nu penalty (log-normal: log(nu) ~ N(nu_param1, nu_param2^2))
  DATA_INTEGER(use_nu_penalty);
  DATA_SCALAR(nu_param1);
  DATA_SCALAR(nu_param2);

  // ===========================================================================
  // PARAMETERS
  // ===========================================================================

  PARAMETER_VECTOR(beta);
  PARAMETER(log_k);       // log baseline aggregation (omega_0)
  PARAMETER(log_rho);
  PARAMETER(logit_alpha);
  PARAMETER(log_gamma);
  PARAMETER(log_sigma2);
  PARAMETER(log_phi);
  PARAMETER(omega1);      // slope of log(omega) on log(mu_W); fixed at 0 when vary_k=0
  PARAMETER(log_nu);      // log shape of the egg-output multiplier; mapped out when egg_overdisp=0
  PARAMETER(log_nu2);     // log(tau2 / sigma2), survey-level nugget; mapped out when use_nugget=0

  const Type k       = exp(log_k);
  const Type rho     = exp(log_rho);
  const Type alpha_W = Type(1.0) / (Type(1.0) + exp(-logit_alpha));
  const Type gamma_W = exp(log_gamma);
  const Type sigma2  = exp(log_sigma2);
  const Type phi     = exp(log_phi);
  const Type nu2     = (use_nugget == 1) ? exp(log_nu2) : Type(0.0);
  const Type tau2    = sigma2 * nu2;
  const Type nu      = exp(log_nu);
  const Type inv_nu  = (egg_overdisp == 1) ? Type(1.0) / nu : Type(0.0);

  int n         = y_prev.size();
  int n_samples = S_samples.rows();
  int G         = grp_rep.size();
  int Gp        = pgrp.size();
  int n_lg      = lg_c.size();

  // ===========================================================================
  // MDA EFFECT
  // ===========================================================================

  vector<Type> mda_effect(n);
  mda_effect.setOnes();

  for (int idx = 0; idx < n_mda_pairs; idx++) {
    int  i        = mda_i(idx);
    int  m        = mda_j(idx);
    Type coverage = mda_coverage(idx);
    Type dt       = survey_times(i) - mda_times(m);
    if (dt > Type(0))
      mda_effect(i) *= (Type(1.0) - alpha_W * coverage * exp(-dt / gamma_W));
  }

  // ===========================================================================
  // CORRELATION MATRIX R, INVERSE AND LOG-DETERMINANT
  // ===========================================================================

  matrix<Type> R(n_loc, n_loc);
  for (int i = 0; i < n_loc; i++) {
    R(i, i) = Type(1.0) + nu2;
    for (int j = i + 1; j < n_loc; j++) {
      Type r  = exp(-get_distance_sth(i, j, dist_vec, n_loc) / phi);
      R(i, j) = r;
      R(j, i) = r;
    }
  }

  Type log_det_R;
  matrix<Type> Rinv = atomic::matinvpd(R, log_det_R);

  // ===========================================================================
  // BATCHED QUADRATIC FORMS   quad(s) = S_s' R^{-1} S_s
  // ===========================================================================

  matrix<Type> St = S_samples.transpose();      // n_loc x n_samples
  matrix<Type> M  = atomic::matmul(Rinv, St);   // n_loc x n_samples, one node

  vector<Type> quad(n_samples);
  for (int s = 0; s < n_samples; s++) {
    Type q = Type(0.0);
    for (int i = 0; i < n_loc; i++) q += St(i, s) * M(i, s);
    quad(s) = q;
  }

  const Type log_prior_const = Type(n_loc) * log(sigma2) + log_det_R;

  // ===========================================================================
  // FIXED-EFFECTS LINEAR PREDICTOR (group representatives only)
  // ===========================================================================

  vector<Type> mu_fixed = D * beta + cov_offset;

  vector<Type> eta_g(G);   // fixed-effects predictor, per group
  vector<Type> mda_g(G);   // MDA effect, per group
  vector<Type> rho_g(G);   // detection rate per worm in the sample, rho / v
  vector<Type> crho_g(G);  // 1 - exp(-rho / v)
  vector<int>  loc_g(G);
  for (int g = 0; g < G; g++) {
    int i     = grp_rep(g);
    eta_g(g)  = mu_fixed(i);
    mda_g(g)  = mda_effect(i);
    rho_g(g)  = rho / std_factor(i);
    crho_g(g) = Type(1.0) - exp(-rho_g(g));
    loc_g(g)  = ID_coords(i);
  }

  // ===========================================================================
  // EGG-LAYER TERMS THAT DO NOT DEPEND ON S
  // ===========================================================================

  const bool exact  = (intensity_family == 2);
  const bool use_pw = (egg_overdisp == 1) || exact;   // P(W = w) needed per sample

  // P(Y = 0 | W = w) = (1 + rho_v w / nu)^(-nu), w = 0..w_max+1  [egg_overdisp]
  matrix<Type> hz(G, w_max + 2);
  if (egg_overdisp == 1) {
    for (int g = 0; g < G; g++)
      for (int w = 0; w <= w_max + 1; w++)
        hz(g, w) = pow(Type(1.0) + rho_g(g) * Type(w) / nu, -nu);
  }

  // P(Y = 0 | W = w) for the Poisson egg layer, used by the exact family
  if (egg_overdisp == 0 && exact) {
    for (int g = 0; g < G; g++)
      for (int w = 0; w <= w_max + 1; w++)
        hz(g, w) = exp(-rho_g(g) * Type(w));
  }

  // Exact family: per group, the coefficient matrix of nbmix (row 0: zeros;
  // rows 1..n_h: P(Y = c_j | W = w) for the group's positives), W_g columns + 1
  vector<int> h_of_g(G);
  h_of_g.fill(-1);
  for (int h = 0; h < Gp; h++) h_of_g(pgrp(h)) = h;

  vector<int> W_g(G);            // largest w in the sums of each group
  for (int g = 0; g < G; g++) W_g(g) = w0_g(g);
  // With mating, P(W~ = w) = NB(w; mu, k) - p_f^w NB(w; mu / p_f, k), w >= 1:
  // positive rows use C with this difference, and for the zero row
  //   P(Y = 0) = sum_w NB(w; mu, k) hz(w) + sum_{w >= 1} p_f^w NB(w; mu / p_f, k) (1 - hz(w)),
  // so nbmix receives z2(w) = -(1 - hz(w)) (Cg2) as the second zero-row coefficient.
  std::vector< vector<Type> > Cg, Cg2;
  if (exact) {
    for (int h = 0; h < Gp; h++)
      for (int j = 0; j < ex_n(h); j++)
        W_g(pgrp(h)) = std::max(W_g(pgrp(h)), ex_hi(ex_start(h) + j));
    Cg.resize(G);
    if (mating == 1) Cg2.resize(G);
    for (int g = 0; g < G; g++) {
      int h  = h_of_g(g);
      int nh = (h >= 0) ? ex_n(h) : 0;
      int Wc = W_g(g) + 1;
      int w0 = w0_g(g);
      Cg[g].resize((1 + nh) * Wc);
      Cg[g].setZero();
      for (int w = 0; w <= w0; w++) Cg[g](w) = hz(g, w) - hz(g, w0 + 1);
      Type rv = rho_g(g);
      for (int j = 0; j < nh; j++) {
        Type c   = ex_y(ex_start(h) + j);
        Type lgc = lgamma(c + Type(1.0));
        int  hi  = ex_hi(ex_start(h) + j);
        for (int w = 1; w <= hi; w++) {
          Type m = rv * Type(w);
          Type lf;
          if (egg_overdisp == 1) {
            lf = lgamma(c + nu) - lgamma(nu) - lgc
               + nu * (log_nu - log(nu + m)) + c * (log(m) - log(nu + m));
          } else {
            lf = -m + c * log(m) - lgc;
          }
          Cg[g]((1 + j) * Wc + w) = exp(lf);
        }
      }
      if (mating == 1) {
        // zero row: P(Y = 0) gains + sum_{w >= 1} P2(w) (1 - hz(w)); nbmix subtracts z2
        Cg2[g].resize(Wc);
        Cg2[g].setZero();
        for (int w = 1; w <= w0; w++) Cg2[g](w) = -(Type(1.0) - hz(g, w));
      }
    }
  }
  matrix<Type> MU(exact ? G : 0, exact ? n_samples : 0), KK(exact ? G : 0, exact ? n_samples : 0);

  // ===========================================================================
  // MONTE CARLO LOOP
  // ===========================================================================

  vector<Type> log_f_vals(n_samples);
  vector<Type> mu_g(G), k_g(G), praw_g(G);
  vector<Type> phiC_h(Gp);
  vector<Type> pwv(w_max + 1);

  for (int s = 0; s < n_samples; s++) {

    Type ll = Type(0.0);

    // ----- Prevalence likelihood (per group) -----
    for (int g = 0; g < G; g++) {
      Type mu_W = exp(eta_g(g) + S_samples(s, loc_g(g))) * mda_g(g);
      Type k_i  = (vary_k == 1) ?
        exp(log_k + omega1 * log(mu_W + Type(1e-10))) : k;

      if (exact) { MU(g, s) = mu_W; KK(g, s) = k_i; continue; }

      // P(W = w), w = 0..w0, by the NB recursion; cum = P(W <= w0)
      int  w0  = w0_g(g);
      Type cum = Type(0.0);
      if (use_pw) {
        Type q = mu_W / (mu_W + k_i);
        pwv(0) = pow(k_i / (k_i + mu_W), k_i);
        cum    = pwv(0);
        for (int w = 1; w <= w0; w++) {
          pwv(w) = pwv(w - 1) * (Type(w - 1) + k_i) / Type(w) * q;
          cum   += pwv(w);
        }
      }

      Type pr_r;
      if (egg_overdisp == 1) {
        // P(Y = 0) = sum_w NB(w; mu_W, k_i) (1 + rho_v w / nu)^(-nu)
        Type p0 = Type(0.0);
        for (int w = 0; w <= w0; w++) p0 += pwv(w) * hz(g, w);
        Type tail = Type(1.0) - cum;
        tail = CppAD::CondExpLt(tail, Type(0.0), Type(0.0), tail);
        p0  += tail * hz(g, w0 + 1);
        pr_r = Type(1.0) - p0;
      } else {
        Type ratio = k_i / (k_i + mu_W * crho_g(g));
        pr_r = Type(1.0) - pow(ratio, k_i);
      }
      mu_g(g) = mu_W; k_g(g) = k_i; praw_g(g) = pr_r;

      Type pr = CppAD::CondExpLt(pr_r, Type(1e-10),             Type(1e-10),             pr_r);
      pr      = CppAD::CondExpGt(pr,   Type(1.0) - Type(1e-10), Type(1.0) - Type(1e-10), pr);

      if (grp_npos(g) > Type(0.5)) ll += grp_npos(g) * log(pr);
      if (grp_nneg(g) > Type(0.5)) ll += grp_nneg(g) * log(Type(1.0) - pr);
    }

    // ----- Intensity likelihood (per positive-group, approximate families) -----
    for (int h = 0; h < Gp && !exact; h++) {
      int  g    = pgrp(h);
      Type mu_i = mu_g(g);
      Type k_i  = k_g(g);
      Type pr_i = CppAD::CondExpLt(praw_g(g), Type(1e-10), Type(1e-10), praw_g(g));
      Type rv   = rho_g(g);

      Type mu_C     = (rv * mu_i) / pr_i;
      Type sigma2_C = (rv * mu_i * (Type(1.0) + rv)) / pr_i
        + (rv * rv * mu_i * mu_i / pr_i)
        * (Type(1.0)/k_i + Type(1.0) - Type(1.0)/pr_i);
      // extra egg-output variance: E[(rv W)^2] / nu, zero when egg_overdisp = 0
      sigma2_C += rv * rv * inv_nu
        * (mu_i + mu_i * mu_i / k_i + mu_i * mu_i) / pr_i;
      sigma2_C = CppAD::CondExpLt(sigma2_C, Type(1e-6), Type(1e-6), sigma2_C);

      if (intensity_family == 0) {

        // Shifted Gamma: C - 1 ~ Gamma(kappa_C, theta_C), summed over the group
        Type mu_C1 = mu_C - Type(1.0);
        mu_C1 = CppAD::CondExpLt(mu_C1, Type(0.1), Type(0.1), mu_C1);

        Type kappa_C = (mu_C1 * mu_C1) / sigma2_C;
        Type theta_C = sigma2_C / mu_C1;
        kappa_C = CppAD::CondExpLt(kappa_C, Type(1e-6), Type(1e-6), kappa_C);
        theta_C = CppAD::CondExpLt(theta_C, Type(1e-6), Type(1e-6), theta_C);

        ll += (kappa_C - Type(1.0)) * pgrp_sumlogy(h)
          - pgrp_sumy(h) / theta_C
          - pgrp_n(h) * (kappa_C * log(theta_C) + lgamma(kappa_C));

      } else {

        // Shifted NegBin2: C - 1 ~ NB2(mu_C1, phi_C), group-level terms
        Type mu_C1 = mu_C - Type(1.0);
        mu_C1 = CppAD::CondExpLt(mu_C1, Type(0.1), Type(0.1), mu_C1);

        Type denom_nb = sigma2_C - mu_C1;
        denom_nb = CppAD::CondExpLt(denom_nb, Type(1e-6), Type(1e-6), denom_nb);
        Type phi_C = mu_C1 * mu_C1 / denom_nb;
        phi_C = CppAD::CondExpLt(phi_C, Type(1e-4), Type(1e-4), phi_C);
        phiC_h(h) = phi_C;

        Type log_r   = log(phi_C) - log(phi_C + mu_C1);
        Type log_1mr = log(mu_C1) - log(phi_C + mu_C1);

        ll += - pgrp_nlg(h) * lgamma(phi_C)
          + pgrp_n(h) * phi_C * log_r
          + pgrp_sumc(h) * log_1mr
          + pgrp_const(h);
      }
    }

    // ----- NegBin per-positive term lgamma(c + phi_C), c = C - 1 != 0 -----
    if (intensity_family == 1) {
      for (int j = 0; j < n_lg; j++)
        ll += lgamma(lg_c(j) + phiC_h(lg_pg(j)));
    }

    // ----- GP prior (quad(s) precomputed above) -----
    Type log_prior = -Type(0.5) * (log_prior_const + quad(s) / sigma2);

    log_f_vals(s) = ll + log_prior;
  }

  // ----- Exact family: negatives log P(C = 0), positives log P(C = c) -----
  if (exact) {
    for (int g = 0; g < G; g++) {
      int h  = h_of_g(g);
      int nh = (h >= 0) ? ex_n(h) : 0;
      int Wc = W_g(g) + 1;
      const int o_C = 5 + 2 * n_samples;
      CppAD::vector<Type> x(o_C + (2 + nh) * Wc);
      x[0] = Type(n_samples); x[1] = Type(W_g(g)); x[2] = Type(1 + nh);
      x[3] = Type(mating == 1 ? 1 : 0); x[4] = p_f;
      for (int s = 0; s < n_samples; s++) {
        x[5 + s]             = MU(g, s);
        x[5 + n_samples + s] = KK(g, s);
      }
      for (int i = 0; i < (1 + nh) * Wc; i++) x[o_C + i] = Cg[g](i);
      for (int w = 0; w < Wc; w++)
        x[o_C + (1 + nh) * Wc + w] = (mating == 1) ? Cg2[g](w) : Type(0.0);
      CppAD::vector<Type> yv = nbmix(x);
      Type hz_end = hz(g, w0_g(g) + 1);
      for (int s = 0; s < n_samples; s++) {
        if (grp_nneg(g) > Type(0.5)) {
          Type p0 = yv[s] + hz_end;
          p0 = CppAD::CondExpLt(p0, Type(1e-10),             Type(1e-10),             p0);
          p0 = CppAD::CondExpGt(p0, Type(1.0) - Type(1e-10), Type(1.0) - Type(1e-10), p0);
          log_f_vals(s) += grp_nneg(g) * log(p0);
        }
        for (int j = 0; j < nh; j++) {
          Type L = yv[(1 + j) * n_samples + s];
          L = CppAD::CondExpLt(L, Type(1e-300), Type(1e-300), L);
          log_f_vals(s) += log(L);
        }
      }
    }
  }

  if (!compute_denominator_only) log_f_vals -= log_denominator_vals;

  if (compute_denominator_only) {
    REPORT(log_f_vals);
    return Type(0);
  }

  // ===========================================================================
  // MC LOG-LIKELIHOOD (log-sum-exp stable)
  // ===========================================================================

  Type max_lf     = log_f_vals.maxCoeff();
  vector<Type> ef = exp(log_f_vals - max_lf);
  Type mc_loglik  = log(ef.mean()) + max_lf;

  // ===========================================================================
  // PENALTIES  (alpha_W, gamma_W, rho, nu — omega1 is free)
  // ===========================================================================

  Type penalty = Type(0.0);

  if (use_alpha_penalty == 1) {
    if (alpha_penalty_type == 1) {
      penalty -= (alpha_param1 - Type(1.0)) * log(alpha_W);
      penalty -= (alpha_param2 - Type(1.0)) * log(Type(1.0) - alpha_W);
    } else if (alpha_penalty_type == 2) {
      Type d = logit_alpha - alpha_param1;
      penalty += Type(0.5) * d * d / (alpha_param2 * alpha_param2);
    }
  }

  if (use_gamma_penalty == 1) {
    if (gamma_penalty_type == 1) {
      penalty -= (gamma_param1 - Type(1.0)) * log(gamma_W);
      penalty += gamma_param2 * gamma_W;
    } else if (gamma_penalty_type == 2) {
      Type d = gamma_W - gamma_param1;
      penalty += Type(0.5) * d * d / (gamma_param2 * gamma_param2);
    } else if (gamma_penalty_type == 3) {
      Type d = log_gamma - gamma_param1;
      penalty += Type(0.5) * d * d / (gamma_param2 * gamma_param2);
    }
  }

  if (use_rho_penalty == 1) {
    if (rho_penalty_type == 1) {
      penalty -= (rho_param1 - Type(1.0)) * log(rho);
      penalty += rho_param2 * rho;
    } else if (rho_penalty_type == 2) {
      Type d = rho - rho_param1;
      penalty += Type(0.5) * d * d / (rho_param2 * rho_param2);
    } else if (rho_penalty_type == 3) {
      Type d = log_rho - rho_param1;
      penalty += Type(0.5) * d * d / (rho_param2 * rho_param2);
    }
  }

  if (use_nu_penalty == 1) {
    Type d = log_nu - nu_param1;
    penalty += Type(0.5) * d * d / (nu_param2 * nu_param2);
  }

  Type nll = -(mc_loglik - penalty);

  ADREPORT(k);
  ADREPORT(rho);
  ADREPORT(alpha_W);
  ADREPORT(gamma_W);
  ADREPORT(sigma2);
  ADREPORT(phi);
  ADREPORT(omega1);
  ADREPORT(nu);
  ADREPORT(tau2);

  return nll;
}
