data {
  int N; // number of covariate patterns
  int nrX; // number of treatment groups
  int ncX; // number of design parameters
  int ncW; // number of additional covariates
  int M_clinic; // number of clinics
  
  array[N] int y; // responses
  array[N] int arm; // arm indicator
  array[nrX] row_vector[ncX] Xdes;
  array[N] int<lower=1, upper=M_clinic> clinic; // clinic indicator
  
  vector[ncX] sd_trt;
  real<lower=0> sd_clinic;
}
transformed data {
  array[N] row_vector[ncX] X = Xdes[arm];
}
parameters {
  vector[ncX] z_trt;
  vector[M_clinic] z_clinic;
  real<lower=0> tau_clinic;
}
transformed parameters {
  vector[ncX] beta_trt;
  vector[M_clinic] gamma_clinic;
  
  beta_trt = sd_trt .* z_trt;
  beta_trt[1] += inv_logit(0.8);
  gamma_clinic = tau_clinic * z_clinic;
}
model {
  // linear predictor
  vector[N] eta;
  for (i in 1 : N) {
    eta[i] = X[i] * beta_trt + gamma_clinic[clinic[i]];
  }
  
  // likelihood
  target += bernoulli_logit_lpmf(y | eta);
  
  // prior
  target += std_normal_lpdf(z_clinic)
            + std_normal_lpdf(z_trt)
            + student_t_lpdf(tau_clinic | 3, 0, sd_clinic)
            - student_t_lccdf(0 | 3, 0, sd_clinic);
}
generated quantities {
  vector[N] log_lik;
  for (n in 1 : N) {
    log_lik[n] = bernoulli_logit_lpmf(y[n] | X[n] * beta_trt
                                             + gamma_clinic[clinic[n]]);
  }
}
