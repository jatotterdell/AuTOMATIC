data {
  int N; // number of covariate patterns
  int nrX; // number of treatment groups
  int nrW; // number of eligible ages
  int ncX; // number of design parameters
  int ncW; // number of additional covariates
  int M_clinic; // number of clinics
  int M_epoch; // number of epochs
  
  array[N] int y; // responses
  array[N] int arm; // arm indicator
  array[N] int age; // age for eligible vaccination
  
  matrix[nrX, ncX] Xdes; // treatment design matrix (13 treatments)
  matrix[nrW, ncW] Wdes; // additional covariate design matrix
  
  array[N] int<lower=1, upper=M_clinic> clinic; // clinic indicator
  array[N] int<lower=1, upper=M_epoch> epoch; // epoch indicator
  
  vector[ncX] sd_trt;
  vector[ncW] sd_age;
  real<lower=0> sd_clinic;
  real<lower=0> sd_epoch;
}
transformed data {
  matrix[N, ncX] X = Xdes[arm];
  matrix[N, ncW] W = Wdes[age];
  vector[ncX] offset_trt = rep_vector(0, ncX);
  offset_trt[1] += inv_logit(0.8);
}
parameters {
  real<lower=0> tau_clinic;
  real<lower=0> tau_epoch;
  vector<offset=offset_trt, multiplier=sd_trt>[ncX] beta_trt;
  vector<multiplier=sd_age>[ncW] beta_age;
  vector<multiplier=tau_clinic>[M_clinic] gamma_clinic;
  vector[M_epoch - 1] z_epoch;
}
transformed parameters {
  // implies gamma_epoch[t] ~ normal(gamma_epoch[t-1], tau_epoch)
  // with    gamma_epoch[1] = 0
  vector[M_epoch] gamma_epoch;
  gamma_epoch[1] = 0;
  gamma_epoch[2 : M_epoch] = tau_epoch * cumulative_sum(z_epoch);
}
model {
  // linear predictor
  vector[N] eta;
  eta = X * beta_trt + W * beta_age + gamma_clinic[clinic]
        + gamma_epoch[epoch];
  
  // likelihood
  target += bernoulli_logit_lpmf(y | eta);
  
  // prior
  target += normal_lpdf(beta_trt | offset_trt, sd_trt)
            + normal_lpdf(beta_age | 0, sd_age)
            + normal_lpdf(gamma_clinic | 0, tau_clinic)
            + std_normal_lpdf(z_epoch)
            + student_t_lpdf(tau_clinic | 3, 0, sd_clinic)
            - student_t_lccdf(0 | 3, 0, sd_clinic)
            + student_t_lpdf(tau_epoch | 3, 0, sd_epoch)
            - student_t_lccdf(0 | 3, 0, sd_epoch);
}
generated quantities {
  vector[N] log_lik;
  for (n in 1 : N) {
    log_lik[n] = bernoulli_logit_lpmf(y[n] | X[n] * beta_trt
                                             + W[n] * beta_age
                                             + gamma_clinic[clinic[n]]
                                             + gamma_epoch[epoch[n]]);
  }
}
