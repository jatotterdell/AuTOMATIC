data {
  int N;
  int N_clinics;
  int N_parents;
  int ncX; // number of columns of X
  int ncW; // number of columns of W
  int ncZ; // number of columns of Z
  int nsW; // number of age groups
  int S; // number of parameters per spline basis
  
  array[N] int y; // event
  array[N] int<lower=1, upper=N_clinics> clinic;
  array[N] int parent;
  
  matrix[N, ncX] X;
  matrix[N, ncW] W;
  matrix[N, ncZ] Z;
  
  vector[ncX] sd_trt;
  real<lower=0> sd_age;
  real<lower=0> sd_time;
  real<lower=0> sd_clinic;
  real<lower=0> sd_parent;
}
parameters {
  vector<multiplier=sd_trt>[ncX] beta_trt;
  vector<multiplier=sd_age>[ncW] beta_age;
  real<lower=0> tau_clinic;
  vector<multiplier=tau_clinic>[N_clinics] gamma_clinic;
  real<lower=0> tau_parent;
  vector<multiplier=tau_parent>[N_parents] gamma_parent;
  array[nsW] real<lower=0> tau_time;
  vector[ncZ] z_time;
}
transformed parameters {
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
  eta = X * beta_trt + W * beta_age + Z * beta_time + gamma_clinic[clinic]
        + gamma_parent[parent];
  
  // likelihood
  y ~ bernoulli_logit(eta);
  
  // prior
  beta_trt ~ normal(0, sd_trt);
  beta_age ~ normal(0, sd_age);
  gamma_clinic ~ normal(0, tau_clinic);
  gamma_parent ~ normal(0, tau_parent);
  tau_clinic ~ student_t(3, 0, sd_clinic);
  tau_parent ~ student_t(3, 0, sd_parent);
  tau_time ~ student_t(3, 0, sd_time);
  z_time ~ std_normal();
}
