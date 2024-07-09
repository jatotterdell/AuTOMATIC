data {
  int N;
  int N_clinics;
  int N_epochs;
  int N_age;
  int ncX; // number of columns of X
  int nrX;
  int ncW; // number of columns of W
  int nrW;
  int ncZ; // number of columns of Z
  int nrZ;
  
  array[N] int y; // number of responses
  array[N] int n; // number of trials
  array[N] int arm; // SMS arm
  array[N] int arm_active; // is arm active at time[i]?
  array[N] int age;
  array[N] int time;
  array[N] int<lower=1, upper=N_clinics> clinic;
  array[N] int<lower=1, upper=N_epochs> epoch;
  
  matrix[nrX, ncX] X;
  matrix[nrW, ncW] W;
  matrix[nrZ, ncZ] Z;
  
  vector[ncX] sd_trt;
  real<lower=0> sd_age;
  real<lower=0> sd_time;
  real<lower=0> sd_clinic;
  real<lower=0> sd_epoch;
}
parameters {
  vector[ncX] z_trt;
  array[N_age] vector[ncW] z_age;
  array[N_age] vector[ncZ] z_time;
  vector[N_clinics] z_clinic;
  vector[N_epochs - 1] z_epoch;
  array[N_age] real<lower=0> tau_time;
  real<lower=0> tau_clinic;
  real<lower=0> tau_epoch;
}
transformed parameters {
  vector[ncX] beta_trt;
  array[N_age] vector[ncW] beta_age;
  array[N_age] vector[ncZ] beta_time;
  vector[N_clinics] gamma_clinic;
  vector[N_epochs] gamma_epoch;
  
  beta_trt = sd_trt .* z_trt;
  for (j in 1 : N_age) {
    beta_age[j] = sd_age * z_age[j];
    beta_time[j] = tau_time[j] * z_time[j];
  }
  
  gamma_epoch[1] = 0;
  gamma_epoch[2 : N_epochs] = tau_epoch * cumulative_sum(z_epoch);
  gamma_clinic = tau_clinic * z_clinic;
}
model {
  // linear predictor
  vector[N] eta;
  for (i in 1 : N) {
    eta[i] = (X[arm[i]] * beta_trt) * arm_active[i]
             + W[time[i]] * beta_age[age[i]] + Z[time[i]] * beta_time[age[i]]
             + gamma_clinic[clinic[i]] + gamma_epoch[epoch[i]];
  }
  
  // likelihood
  y ~ binomial_logit(n, eta);
  
  // prior
  z_trt ~ std_normal();
  for (j in 1 : N_age) {
    z_age[j] ~ std_normal();
    z_time[j] ~ std_normal();
  }
  z_clinic ~ std_normal();
  z_epoch ~ std_normal();
  tau_time ~ student_t(3, 0, sd_time);
  tau_clinic ~ student_t(3, 0, sd_clinic);
  tau_epoch ~ student_t(3, 0, sd_epoch);
}
