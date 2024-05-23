data {
  int N;        // number of covariate patterns
  int nrX;      // number of treatment groups
  int nrW;      // number of eligible ages
  int ncX;      // number of design parameters
  int ncW;      // number of additional covariates

  array[N] int y;    // number of responses
  array[N] int n;    // number of trials
  array[N] int arm;  // arm indicator
  array[N] int age;  // age for eligible vaccination

  matrix[nrX, ncX] Xdes; // treatment design matrix (13 treatments)
  matrix[nrW, ncW] Wdes; // additional covariate design matrix

  vector[ncX] sd_trt;
  vector[ncW] sd_age;
}
transformed data {
  matrix[N, ncX] X = Xdes[arm];
  matrix[N, ncW] W = Wdes[age];
}
parameters {
  vector[ncX] z_trt;
  vector[ncW] z_age;
}
transformed parameters {
  // implies beta_trt ~ normal(0, sd_beta)
  vector[ncX] beta_trt = sd_trt .* z_trt;
  // implies beta_age ~ normal(0, sd_age)
  vector[ncW] beta_age = sd_age .* z_age;
  beta_trt[1] += inv_logit(0.8); // for intercept, ~ normal(inv_logit(0.8), sd_trt[1])
}
model {
  // linear predictor
  vector[N] eta;
  eta = X * beta_trt + W * beta_age;

  // likelihood
  target += binomial_logit_lpmf(y | n, eta);

  // prior
  target += std_normal_lpdf(z_trt)
          + std_normal_lpdf(z_age);
}
