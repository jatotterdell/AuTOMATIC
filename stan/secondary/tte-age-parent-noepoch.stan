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
}
parameters {
  vector[ncX] z_trt;
  vector[ncW] z_age;
  vector[ncZ] z_time;
  vector[N_clinics] z_clinic;
  vector[N_parents] z_parent;
  array[nsW] real<lower=0> tau_time;
  real<lower=0> tau_clinic;
  real<lower=0> tau_parent;
}
transformed parameters {
  vector[ncX] beta_trt = sd_trt .* z_trt;
  vector[ncW] beta_age = sd_age * z_age;
  vector[ncZ] beta_time;
  vector[N_clinics] gamma_clinic = tau_clinic * z_clinic;
  vector[N_parents] gamma_parent = tau_clinic * z_parent;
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
  z_trt ~ std_normal();
  z_age ~ std_normal();
  z_time ~ std_normal();
  z_clinic ~ std_normal();
  z_parent ~ std_normal();
  tau_time ~ student_t(3, 0, sd_time);
  tau_clinic ~ student_t(3, 0, sd_clinic);
  tau_parent ~ student_t(3, 0, 1);
}
