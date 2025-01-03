data {
  int N;
  int N_clinics;
  int N_epochs;
  int ncX; // number of columns of X
  int ncW; // number of columns of W
  int ncZ; // number of columns of Z
  int ncXZ;
  int nsW; // number of age groups
  int nsX; // number of trt groups
  int S; // number of parameters per spline basis
  
  array[N] int y; // number of responses
  array[N] int n; // number of trials
  array[N] int<lower=1, upper=N_clinics> clinic;
  array[N] int<lower=1, upper=N_epochs> epoch;
  
  matrix[N, ncX] X;
  matrix[N, ncW] W;
  matrix[N, ncZ] Z;
  matrix[N, ncXZ] XZ;
  
  vector[ncX] sd_trt;
  real<lower=0> sd_age;
  real<lower=0> sd_time;
  real<lower=0> sd_clinic;
  real<lower=0> sd_epoch;
}
parameters {
  vector[ncX] z_trt;
  vector[ncW] z_age;
  vector[ncZ] z_time;
  vector[ncXZ] z_trt_time;
  vector[N_clinics] z_clinic;
  vector[N_epochs - 1] z_epoch;
  array[nsW] real<lower=0> tau_time;
  array[nsX] real<lower=0> tau_trt_time;
  real<lower=0> tau_clinic;
  real<lower=0> tau_epoch;
}
transformed parameters {
  // implies beta_trt ~ normal(0, sd_beta)
  vector[ncX] beta_trt = sd_trt .* z_trt;
  // implies beta_age ~ normal(0, sd_age)
  vector[ncW] beta_age = sd_age * z_age;
  // implies beta_time ~ normal(0, tau_time)
  vector[ncZ] beta_time;
  vector[ncXZ] beta_trt_time;
  // implies gamma_clinic ~ normal(0, tau_clinic)
  vector[N_clinics] gamma_clinic = tau_clinic * z_clinic;
  // implies gamma_epoch[t] ~ normal(gamma_epoch[t-1], tau_epoch)
  // with    gamma_epoch[1] = 0
  vector[N_epochs] gamma_epoch;
  gamma_epoch[1] = 0;
  gamma_epoch[2 : N_epochs] = tau_epoch * cumulative_sum(z_epoch);
  // age-specific spline smooths
  for (i in 1 : nsW) {
    beta_time[(1 + (i - 1) * S) : (i * S)] = tau_time[i]
                                             * z_time[(1 + (i - 1) * S) : (
                                             i * S)];
  }
  for (i in 1 : nsX) {
    beta_trt_time[(1 + (i - 1) * S) : (i * S)] = tau_trt_time[i]
                                                 * z_trt_time[(1
                                                               + (i - 1) * S) : (
                                                 i * S)];
  }
}
model {
  // linear predictor
  vector[N] eta;
  eta = X * beta_trt + W * beta_age + Z * beta_time + XZ * beta_trt_time
        + gamma_clinic[clinic] + gamma_epoch[epoch];
  
  // likelihood
  y ~ binomial_logit(n, eta);
  
  // prior
  z_trt ~ std_normal();
  z_age ~ std_normal();
  z_time ~ std_normal();
  z_trt_time ~ std_normal();
  z_clinic ~ std_normal();
  z_epoch ~ std_normal();
  tau_time ~ student_t(3, 0, sd_time);
  tau_trt_time ~ student_t(3, 0, sd_time);
  tau_clinic ~ student_t(3, 0, sd_clinic);
  tau_epoch ~ student_t(3, 0, sd_epoch);
}
