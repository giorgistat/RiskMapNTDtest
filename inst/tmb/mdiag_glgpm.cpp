// Joint geostatistical model for a gold-standard and an alternative
// diagnostic, Case I of Amoah, Diggle & Giorgi (2020, Biometrics):
//   alternative:   logit p1(x) = d(x)'beta1 + S1(x)
//   gold standard: logit p2(x) = d(x)'beta2 + alpha * logit p1(x) + S2(x)
// S1, S2 independent zero-mean Gaussian processes with exponential
// correlation. S1 is defined at all locations, S2 only at locations with
// gold-standard data. No nugget.
#include <TMB.hpp>

template<class Type>
Type objective_function<Type>::operator() ()
{
  DATA_VECTOR(y);          // positives
  DATA_VECTOR(n);          // examined
  DATA_IVECTOR(is_gold);   // 1 = gold standard, 0 = alternative
  DATA_MATRIX(X);          // design matrix (rows = observations)
  DATA_IVECTOR(loc1);      // 0-based index into S1
  DATA_IVECTOR(loc2);      // 0-based index into S2 (-1 for alternative rows)
  DATA_MATRIX(D1);         // distances between S1 locations
  DATA_MATRIX(D2);         // distances between S2 locations

  PARAMETER_VECTOR(beta1);
  PARAMETER_VECTOR(beta2);
  PARAMETER(alpha);
  PARAMETER(log_sigma1);
  PARAMETER(log_phi1);
  PARAMETER(log_sigma2);
  PARAMETER(log_phi2);
  PARAMETER_VECTOR(S1);
  PARAMETER_VECTOR(S2);

  Type sigma1 = exp(log_sigma1), phi1 = exp(log_phi1);
  Type sigma2 = exp(log_sigma2), phi2 = exp(log_phi2);

  using namespace density;
  Type nll = 0;

  matrix<Type> R1(D1.rows(), D1.cols());
  for (int i = 0; i < D1.rows(); i++)
    for (int j = 0; j < D1.cols(); j++) R1(i, j) = exp(-D1(i, j) / phi1);
  nll += MVNORM(R1)(S1 / sigma1) + Type(S1.size()) * log_sigma1;

  if (S2.size() > 0) {
    matrix<Type> R2(D2.rows(), D2.cols());
    for (int i = 0; i < D2.rows(); i++)
      for (int j = 0; j < D2.cols(); j++) R2(i, j) = exp(-D2(i, j) / phi2);
    nll += MVNORM(R2)(S2 / sigma2) + Type(S2.size()) * log_sigma2;
  }

  vector<Type> xb1 = X * beta1;
  vector<Type> xb2 = X * beta2;
  for (int i = 0; i < y.size(); i++) {
    Type eta1 = xb1(i) + S1(loc1(i));
    Type eta  = eta1;
    if (is_gold(i) == 1) eta = xb2(i) + alpha * eta1 + S2(loc2(i));
    nll -= dbinom_robust(y(i), n(i), eta, true);
  }
  return nll;
}
