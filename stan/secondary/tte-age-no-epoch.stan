data {
  int N;
  int N_clinics;
  int N_age;
  int ncX; // number of columns of X
  int ncW; // number of columns of W (time fixed)
  int ncZ; // number of columns of Z (time penalised)
  int S; // number of parameters per spline basis
  
  array[N] int y; // number of responses
  array[N] int n; // number of trials
  array[N] int<lower=1, upper=N_clinics> clinic;
  array[N] int<lower=1, upper=N_age> age;
  
  matrix[N, ncX] X;
  matrix[N, ncW] W;
  matrix[N, ncZ] Z;
  
  vector<lower=0>[ncX] sd_trt;
  vector<lower=0>[ncW] sd_age;
  real<lower=0> sd_time;
  real<lower=0> sd_clinic;
}
parameters {
  vector<multiplier=sd_trt>[ncX] beta_trt;
  real<lower=0> tau_clinic;
  vector<multiplier=tau_clinic>[N_clinics] gamma_clinic;
  array[N_age] vector[ncW] z_age;
  array[N_age] vector[ncZ] z_time;
  array[N_age] real<lower=0> tau_time;
}
transformed parameters {
  array[N_age] vector[ncW] beta_age;
  array[N_age] vector[ncZ] beta_time;
  for (i in 1 : N_age) {
    beta_age[i] = sd_age .* z_age[i];
    beta_time[i] = tau_time[i] * z_time[i];
  }
}
model {
  // linear predictor
  vector[N] eta;
  for (i in 1:N) {
    eta[i] = X[i] * beta_trt + W[i] * beta_age[age[i]] + Z[i] * beta_time[age[i]] + gamma_clinic[clinic[i]];
  }
  
  // likelihood
  y ~ binomial_logit(n, eta);
  
  // prior
  beta_trt ~ normal(0, sd_trt);
  tau_clinic ~ student_t(3, 0, sd_clinic);
  gamma_clinic ~ normal(0, tau_clinic);
  tau_time ~ student_t(3, 0, sd_time);
  for(a in 1:N_age) {
    z_age[a] ~ std_normal();
    z_time[a] ~ std_normal();
  }
}
