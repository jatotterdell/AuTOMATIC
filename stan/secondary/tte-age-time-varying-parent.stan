data {
  int N;
  int N_clinics;
  int N_epochs;
  int N_parents;
  int ncX; // number of columns of X
  int ncW; // number of columns of W
  int ncZ; // number of columns of Z
  int ncXZ;
  int nsW; // number of age groups
  int nsX; // number of trt groups
  int S; // number of parameters per spline basis
  
  array[N] int y; // number of responses
  array[N] int<lower=1, upper=N_clinics> clinic;
  array[N] int<lower=1, upper=N_epochs> epoch;
  array[N] int parent;
  
  matrix[N, ncX] X;
  matrix[N, ncW] W;
  matrix[N, ncZ] Z;
  matrix[N, ncXZ] XZ;
  
  vector[ncX] sd_trt;
  real<lower=0> sd_age;
  real<lower=0> sd_time;
  real<lower=0> sd_clinic;
  real<lower=0> sd_epoch;
  real<lower=0> sd_parent;
}
parameters {
  vector<multiplier=sd_trt>[ncX] beta_trt;
  vector<multiplier=sd_age>[ncW] beta_age;
  vector[ncZ] z_time;
  vector[ncXZ] z_trt_time;
  vector[N_clinics] z_clinic;
  vector[N_epochs - 1] z_epoch;
  array[nsW] real<lower=0> tau_time;
  array[nsX] real<lower=0> tau_trt_time;
  real<lower=0> tau_clinic;
  vector<multiplier=tau_clinic>[N_clinics] gamma_clinic;
  real<lower=0> tau_epoch;
  real<lower=0> tau_parent;
  vector<multiplier=tau_parent>[N_parents] gamma_parent;
}
transformed parameters {
  // implies beta_time ~ normal(0, tau_time)
  vector[ncZ] beta_time;
  vector[ncXZ] beta_trt_time;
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
        + gamma_clinic[clinic] + gamma_epoch[epoch] + gamma_parent[parent];
  
  // likelihood
  y ~ bernoulli_logit(eta);
  
  // prior
  beta_trt ~ normal(0, sd_trt);
  beta_age ~ normal(0, sd_age);
  z_time ~ std_normal();
  z_trt_time ~ std_normal();
  z_epoch ~ std_normal();
  gamma_clinic ~ normal(0, tau_clinic);
  gamma_parent ~ normal(0, tau_parent);
  tau_time ~ student_t(3, 0, sd_time);
  tau_trt_time ~ student_t(3, 0, sd_time);
  tau_clinic ~ student_t(3, 0, sd_clinic);
  tau_epoch ~ student_t(3, 0, sd_epoch);
  tau_parent ~ student_t(3, 0, sd_parent);
}
