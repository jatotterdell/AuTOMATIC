data {
  int N;
  int N_clinics;
  int N_epochs;
  int N_age;
  int nrX; // number of rows of X
  int ncX; // number of columns of X
  int nrW; // number of rows of W
  int ncW; // number of columns of W
  int nrZ; // number of rows of Z
  int ncZ; // number of columns of Z
  
  array[N] int y; // event
  array[N] int trt;
  array[N] int age;
  array[N] int tim;
  array[N] int<lower=1, upper=N_clinics> clinic;
  array[N] int epoch;
  
  matrix[nrX, ncX] X;
  matrix[nrW, ncW] W;
  matrix[nrZ, ncZ] Z;
  
  vector<lower=0>[ncX] sd_trt;
  vector<lower=0>[ncW] sd_age;
  real<lower=0> sd_time;
  real<lower=0> sd_clinic;
  real<lower=0> sd_epoch;
}
parameters {
  vector<multiplier=sd_trt>[ncX] beta_trt;
  matrix[ncW, N_age] z_age;
  real<lower=0> tau_clinic;
  vector<multiplier=tau_clinic>[N_clinics] gamma_clinic;
  array[N_age] real<lower=0> tau_time;
  matrix[ncZ, N_age] z_time;
  real<lower=0> tau_epoch;
  vector[N_epochs - 1] z_epoch;
}
transformed parameters {
  matrix[ncZ, N_age] beta_time;
  matrix[ncW, N_age] beta_age;
  vector[N_epochs] gamma_epoch;
  gamma_epoch[1] = 0;
  gamma_epoch[2 : N_epochs] = tau_epoch * cumulative_sum(z_epoch);
  // age-specific spline smooths
  for (i in 1 : N_age) {
    beta_age[:,i] = sd_age .* z_age[:,i];
    beta_time[i] = tau_time[i] * z_time[i];
  }
}
model {
  // linear predictor
  vector[nrX] Xb = X * beta_trt;
  matrix[nrW, N_age] Wb = W * beta_age;
  matrix[nrZ, N_age] Zb = Z * beta_time;
  vector[N] eta;
  for (i in 1 : N) {
    eta[i] = Xb[trt[i]] + Wb[tim[i], age[i]] + Zb[tim[i], age[i]]
             + gamma_clinic[clinic[i]] + gamma_epoch[epoch[i]];
  }
  
  // likelihood
  y ~ bernoulli_logit(eta);
  
  // prior
  beta_trt ~ normal(0, sd_trt);
  to_vector(z_age) ~ std_normal();
  gamma_clinic ~ normal(0, tau_clinic);
  tau_clinic ~ student_t(3, 0, sd_clinic);
  tau_time ~ student_t(3, 0, sd_time);
  to_vector(z_time) ~ std_normal();
  tau_epoch ~ student_t(3, 0, sd_epoch);
  z_epoch ~ std_normal();
}
