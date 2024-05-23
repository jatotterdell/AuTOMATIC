data {
  int N;        // number of covariate patterns
  int nrX;      // number of treatment groups
  int nrW;      // number of eligible ages
  int nrZ;      // number of time points for spline
  int ncX;      // number of design parameters
  int ncW;      // number of additional covariates
  int ncZ;      // number of spline coefficients
  int nsX;
  int M_clinic; // number of clinics
  int M_epoch;  // number of epochs

  array[N] int y;    // number of responses
  array[N] int n;    // number of trials
  array[N] int arm;  // arm indicator
  array[N] int age;  // age for eligible vaccination
  array[N] int time; // time from -14 days relative to due date

  // matrix[nrX, ncX] Xdes[nsX]; // treatment design array (time x covariate x arm)
  matrix[N, ncX]   X;
  // matrix[nrW, ncW] Wdes; // additional covariate design matrix
  matrix[N, ncW]   W;
  // matrix[nrZ, ncZ] Zdes; // spline basis evaluations
  matrix[N, ncZ]   Z;

  array[N] int<lower=1,upper=M_clinic> clinic; // clinic indicator
  array[N] int<lower=1,upper=M_epoch>  epoch;  // epoch indicator

  vector[ncX]     sd_trt;
  vector[ncW]     sd_age;
  real<lower=0>   sd_time;
  real<lower=0>   sd_clinic;
  real<lower=0>   sd_epoch;
}
// transformed data {
//   matrix[N, ncX] X;
//   matrix[N, ncW] W = Wdes[age];
//   matrix[N, ncZ] Z = Zdes[time];
//   for(i in 1:N) {
//     X[i] = Xdes[arm[i]][time[i]];
//   }
// }
parameters {
  vector[ncX]       z_trt;
  vector[ncW]       z_age;
  vector[ncZ]       z_time;
  vector[M_clinic]  z_clinic;
  vector[M_epoch-1] z_epoch;
  real<lower=0>     tau_time;
  real<lower=0>     tau_clinic;
  real<lower=0>     tau_epoch;
}
transformed parameters {
  // implies beta_trt ~ normal(0, sd_beta)
  vector[ncX] beta_trt = sd_trt .* z_trt;
  // implies beta_age ~ normal(0, sd_age)
  vector[ncW] beta_age = sd_age .* z_age;
  // implies beta_time ~ normal(0, tau_time)
  vector[ncZ] beta_time = tau_time * z_time;
  // implies gamma_clinic ~ normal(0, tau_clinic)
  vector[M_clinic] gamma_clinic = tau_clinic * z_clinic;
  // implies gamma_epoch[t] ~ normal(gamma_epoch[t-1], tau_epoch)
  // with    gamma_epoch[1] = 0
  vector[M_epoch] gamma_epoch;
  gamma_epoch[1] = 0;
  gamma_epoch[2:M_epoch] = tau_epoch * cumulative_sum(z_epoch);
}
model {
  // linear predictor
  vector[N] eta;
  if(M_clinic > 1) {
    eta = X * beta_trt + W * beta_age + Z * beta_time +
          gamma_clinic[clinic] + gamma_epoch[epoch];
  } else {
    eta = X * beta_trt + W * beta_age + Z * beta_time +
          gamma_epoch[epoch];
  }

  // likelihood
  y ~ binomial_logit(n, eta);

  // prior
  tau_clinic ~ student_t(3, 0, sd_clinic);
  tau_epoch ~ student_t(3, 0, sd_epoch);
  tau_time ~ student_t(3, 0, sd_time);
  z_trt ~ std_normal();
  z_age ~ std_normal();
  z_time ~ std_normal();
  z_clinic ~ std_normal();
  z_epoch ~ std_normal();
}
