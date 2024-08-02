data {
  int N;
  int N_clinics;
  int ncX; // number of columns of X
  int ncW; // number of columns of W
  int ncZ; // number of columns of Z
  int nsW; // number of age groups
  int S; // number of parameters per spline basis
  
  array[N] int y; // number of responses
  array[N] int n; // number of trials
  array[N] int<lower=1, upper=N_clinics> clinic;
  
  matrix[N, ncX] X;
  matrix[N, ncW] W;
  matrix[N, ncZ] Z;
  
  vector[ncX] sd_trt;
  real<lower=0> sd_age;
  real<lower=0> sd_time;
  real<lower=0> sd_clinic;
}
parameters {
  vector<multiplier=sd_trt>[ncX] beta_trt;
  vector<multiplier=sd_age>[ncW] beta_age;
  real<lower=0> tau_clinic;
  vector<multiplier=tau_clinic>[N_clinics] gamma_clinic;
  vector[ncZ] z_time;
  array[nsW] real<lower=0> tau_time;
}
transformed parameters {
  // implies beta_time ~ normal(0, tau_time)
  vector[ncZ] beta_time;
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
  eta = X * beta_trt + W * beta_age + Z * beta_time + gamma_clinic[clinic];
  
  // likelihood
  y ~ binomial_logit(n, eta);
  
  // prior
  beta_trt ~ normal(0, sd_trt);
  beta_age ~ normal(0, sd_age);
  tau_clinic ~ student_t(3, 0, sd_clinic);
  gamma_clinic ~ normal(0, tau_clinic);
  tau_time ~ student_t(3, 0, sd_time);
  z_time ~ std_normal();
}
