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
  array[N] int parent; // parent indicator
  
  matrix[nrX, ncX] Xdes; // treatment design matrix
  
  array[N] int<lower=1, upper=M_clinic> clinic; // clinic indicator
  array[N] int<lower=1, upper=M_epoch> epoch; // epoch indicator
  
  vector[ncX] sd_trt;
  real<lower=0> sd_clinic;
  real<lower=0> sd_epoch;
}
transformed data {
  matrix[N, ncX] X = Xdes[arm];
  vector[ncX] offset_trt = rep_vector(0, ncX);
  offset_trt[1] += inv_logit(0.5);
}
parameters {
  real<lower=0> tau_clinic;
  real<lower=0> tau_epoch;
  real<lower=0> tau_parent;
  vector<offset=offset_trt, multiplier=sd_trt>[ncX] beta_trt;
  vector<multiplier=tau_clinic>[M_clinic] gamma_clinic;
  vector<multiplier=tau_parent>[M_parent] gamma_parent;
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
  eta = X * beta_trt + gamma_clinic[clinic]
        + gamma_epoch[epoch] + gamma_parent[parent];
  // likelihood
  target += bernoulli_logit_lpmf(y | eta);
  
  // prior
  target += normal_lpdf(beta_trt | offset_trt, sd_trt)
            + normal_lpdf(gamma_clinic | 0, tau_clinic)
            + normal_lpdf(gamma_parent | 0, tau_parent)
            + std_normal_lpdf(z_epoch)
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
    log_lik[n] = bernoulli_logit_lpmf(y[n] | X[n] * beta_trt
                                             + gamma_clinic[clinic[n]]
                                             + gamma_epoch[epoch[n]]
                                             + gamma_parent[parent[n]]);
  }
}
