data {
  int N; // number of covariate patterns
  int nrX; // number of treatment groups
  int nrW; // number of eligible ages
  int ncX; // number of design parameters
  int ncW; // number of additional covariates
  int M_clinic; // number of clinics
  int M_epoch; // number of epochs
  int M_parent; // number of parents
  
  array[N] int y; // on time vaccination
  array[N] int arm; // arm indicator
  array[N] int age; // age for eligible vaccination
  array[N] int parent; // parent indicator
  
  matrix[nrX, ncX] Xdes; // treatment design matrix (13 treatments)
  matrix[nrW, ncW] Wdes; // additional covariate design matrix
  
  array[N] int<lower=1, upper=M_clinic> clinic; // clinic indicator
  array[N] int<lower=1, upper=M_epoch> epoch; // epoch indicator
  
  vector[ncX] sd_trt;
  real<lower=0> sd_clinic;
  real<lower=0> sd_epoch;
}
transformed data {
  matrix[N, ncX] X = Xdes[arm];
  matrix[N, ncW] W = Wdes[age];
}
parameters {
  array[nrW] vector[ncX] z_trt;
  vector[M_clinic] z_clinic;
  vector[M_epoch - 1] z_epoch;
  vector[M_parent] z_parent;
  
  real<lower=0> tau_clinic;
  real<lower=0> tau_epoch;
  real<lower=0> tau_parent;
}
transformed parameters {
  // implies beta_trt ~ normal(0, sd_beta)
  array[nrW] vector[ncX] beta_trt;
  // implies gamma_clinic ~ normal(0, tau_clinic)
  vector[M_clinic] gamma_clinic = tau_clinic * z_clinic;
  vector[M_parent] gamma_parent = tau_parent * z_parent;
  // implies gamma_epoch[t] ~ normal(gamma_epoch[t-1], tau_epoch)
  // with    gamma_epoch[1] = 0
  vector[M_epoch] gamma_epoch;
  
  for (a in 1 : nrW) {
    beta_trt[a] = sd_trt .* z_trt[a];
    beta_trt[a][1] += inv_logit(0.8);
  }
  gamma_epoch[1] = 0;
  gamma_epoch[2 : M_epoch] = tau_epoch * cumulative_sum(z_epoch);
  beta_trt[1] += inv_logit(0.8); // for intercept, ~ normal(inv_logit(0.8), sd_trt[1])
}
model {
  // linear predictor
  vector[N] eta;
  for (i in 1 : N) {
    eta[i] = X[i] * beta_trt[age[i]] + gamma_clinic[clinic[i]]
             + gamma_epoch[epoch[i]] + gamma_parent[parent[i]];
  }
  
  // likelihood
  target += bernoulli_logit_lpmf(y | eta);
  
  // prior
  for (a in 1 : 6) {
    target += std_normal_lpdf(z_trt[a]);
  }
  target += std_normal_lpdf(z_clinic) + std_normal_lpdf(z_epoch)
            + std_normal_lpdf(z_parent)
            + student_t_lpdf(tau_clinic | 3, 0, sd_clinic)
            - student_t_lccdf(0 | 3, 0, sd_clinic)
            + student_t_lpdf(tau_parent | 3, 0, 1)
            - student_t_lccdf(0 | 3, 0, 1)
            + student_t_lpdf(tau_epoch | 3, 0, sd_epoch)
            - student_t_lccdf(0 | 3, 0, sd_epoch);
}
generated quantities {
  vector[N] log_lik;
  for (n in 1 : N) {
    log_lik[n] = bernoulli_logit_lpmf(y[n] | X[n] * beta_trt[age[n]]
                                             + gamma_clinic[clinic[n]]
                                             + gamma_epoch[epoch[n]]
                                             + gamma_parent[parent[n]]);
  }
}
