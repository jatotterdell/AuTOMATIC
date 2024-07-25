data {
  int N;
  int N_clinics;
  int N_epochs;
  int ncX; // number of columns of X
  int ncW; // number of columns of W
  int ncZ; // number of columns of Z
  int nsW; // number of age groups
  int S; // number of parameters per spline basis
  
  array[N] int y; // number of responses
  array[N] int n; // number of trials
  array[N] int age;
  array[N] int<lower=1, upper=N_clinics> clinic;
  array[N] int<lower=1, upper=N_epochs> epoch;
  
  array[N] row_vector[ncX] X;
  array[N] row_vector[ncW] W;
  array[N] row_vector[ncZ] Z;
  
  vector[ncX] sd_trt;
  real<lower=0> sd_age;
  real<lower=0> sd_time;
  real<lower=0> sd_clinic;
  real<lower=0> sd_epoch;
}
parameters {
  array[nsW] vector[ncX] z_trt;
  vector[ncW] z_age;
  vector[ncZ] z_time;
  vector[N_clinics] z_clinic;
  vector[N_epochs - 1] z_epoch;
  array[nsW] real<lower=0> tau_time;
  real<lower=0> tau_clinic;
  real<lower=0> tau_epoch;
}
transformed parameters {
  // implies beta_trt ~ normal(0, sd_beta)
  array[nsW] vector[ncX] beta_trt;
  // implies beta_age ~ normal(0, sd_age)
  vector[ncW] beta_age = sd_age * z_age;
  // implies beta_time ~ normal(0, tau_time)
  vector[ncZ] beta_time;
  // implies gamma_clinic ~ normal(0, tau_clinic)
  vector[N_clinics] gamma_clinic = tau_clinic * z_clinic;
  // implies gamma_epoch[t] ~ normal(gamma_epoch[t-1], tau_epoch)
  // with    gamma_epoch[1] = 0
  vector[N_epochs] gamma_epoch;
  for (a in 1 : nsW) {
    beta_trt[a] = sd_trt .* z_trt[a];
  }
  gamma_epoch[1] = 0;
  gamma_epoch[2 : N_epochs] = tau_epoch * cumulative_sum(z_epoch);
  // age-specific spline smooths
  for (i in 1 : nsW) {
    beta_time[(1 + (i - 1) * S) : (i * S)] = tau_time[i]
                                             * z_time[(1 + (i - 1) * S) : (
                                             i * S)];
  }
}
model {
  // linear predictor
  vector[N] eta;
  for (i in 1 : N) {
    eta[i] = X[i] * beta_trt[age[i]] + W[i] * beta_age + Z[i] * beta_time
             + gamma_clinic[clinic[i]] + gamma_epoch[epoch[i]];
  }
  
  // likelihood
  y ~ binomial_logit(n, eta);
  
  // prior
  for (a in 1 : nsW) {
    target += std_normal_lpdf(z_trt[a]);
  }
  z_age ~ std_normal();
  z_time ~ std_normal();
  z_clinic ~ std_normal();
  z_epoch ~ std_normal();
  tau_time ~ student_t(3, 0, sd_time);
  tau_clinic ~ student_t(3, 0, sd_clinic);
  tau_epoch ~ student_t(3, 0, sd_epoch);
}
