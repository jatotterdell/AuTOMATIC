data {
  int N;        // number of covariate patterns
  int S;        // number of parameters per spline basis
  int nrX;      // number of treatment groups
  int nrW;      // number of eligible ages
  int nrZ;      // number of time points for spline
  int ncX;      // number of design parameters
  int ncW;      // number of additional covariates
  int ncZ;      // number of spline coefficients
  int nsX;      // number of treatment arms
  int M_clinic; // number of clinics
  int M_epoch;  // number of epochs

  array[N] int y;    // number of responses
  array[N] int n;    // number of trials
  // int arm[N];  // arm indicator
  // int age[N];  // age for eligible vaccination
  // int time[N]; // time from -14 days relative to due date

  // matrix[nrX, ncX] Xdes[nsX]; // treatment design array (time x covariate x arm)
  matrix[N, ncX]   X;
  // matrix[nrW, ncW] Wdes; // additional covariate design matrix
  matrix[N, ncW]   W;
  // matrix[nrZ, ncZ] Zdes[nsX]; // spline basis evaluations
  matrix[N, ncZ]   Z;

  // sparse representations
  int nZu;
  int nZw;
  int nZv;
  vector[nZw] Zw;
  array[nZv] int Zv;
  array[nZu] int Zu;

  array[N] int<lower=1,upper=M_clinic> clinic; // clinic indicator
  array[N] int<lower=1,upper=M_epoch>  epoch;  // epoch indicator

  vector[ncX]   sd_trt;
  vector[ncW]   sd_age;
  real<lower=0> sd_time;
  real<lower=0> sd_clinic;
  real<lower=0> sd_epoch;

  int use_sparse;
}
// transformed data {
//   vector[rows(csr_extract_w(Z))] Zw;
//   int Zv[rows(Zw)];
//   int Zu[size(csr_extract_u(Z))];
//   vector[rows(csr_extract_w(X))] Xw;
//   int Xv[rows(Xw)];
//   int Xu[size(csr_extract_u(X))];
//
//   Zw = csr_extract_w(Z);
//   Zv = csr_extract_v(Z);
//   Zu = csr_extract_u(Z);
//
//   Xw = csr_extract_w(X);
//   Xv = csr_extract_v(X);
//   Xu = csr_extract_u(X);
// }
parameters {
  vector[ncX]       z_trt;
  vector[ncW]       z_age;
  vector[ncZ]       z_time;
  vector[M_clinic]  z_clinic;
  vector[M_epoch-1] z_epoch;
  array[nsX] real<lower=0>     tau_time;
  real<lower=0>     tau_clinic;
  real<lower=0>     tau_epoch;
}
transformed parameters {
  // implies beta_trt ~ normal(0, sd_beta)
  vector[ncX] beta_trt = sd_trt .* z_trt;
  // implies beta_age ~ normal(0, sd_age)
  vector[ncW] beta_age = sd_age .* z_age;
  // implies beta_time ~ normal(0, tau_time)
  vector[ncZ] beta_time;
  // implies gamma_clinic ~ normal(0, tau_clinic)
  vector[M_clinic] gamma_clinic = tau_clinic * z_clinic;
  // implies gamma_epoch[t] ~ normal(gamma_epoch[t-1], tau_epoch)
  // with    gamma_epoch[1] = 0
  vector[M_epoch] gamma_epoch;
  gamma_epoch[1] = 0;
  gamma_epoch[2:M_epoch] = tau_epoch * cumulative_sum(z_epoch);
  for(i in 1:nsX) {
    beta_time[(1 + (i-1)*S):(i*S)] = tau_time[i] * z_time[(1 + (i-1)*S):(i*S)];
  }
}
model {
  // linear predictor
  vector[N] eta;
  if(M_clinic > 1) {
    if(use_sparse == 1) {
      eta = X * beta_trt + W * beta_age +
            csr_matrix_times_vector(N, ncZ, Zw, Zv, Zu, beta_time) +
            gamma_clinic[clinic] + gamma_epoch[epoch];
    } else {
      eta = X * beta_trt + W * beta_age + Z * beta_time + gamma_clinic[clinic] + gamma_epoch[epoch];
    }
  } else {
    if(use_sparse == 1) {
      eta = X * beta_trt + W * beta_age +
            csr_matrix_times_vector(N, ncZ, Zw, Zv, Zu, beta_time) +
            gamma_epoch[epoch];
    } else {
      eta = X * beta_trt + W * beta_age + Z * beta_time + gamma_epoch[epoch];
    }
  }

  // likelihood
  target += binomial_logit_lpmf(y | n, eta);

  // prior
  target += normal_lpdf(z_trt | 0, 1)
          + normal_lpdf(z_age | 0, 1)
          + normal_lpdf(z_time | 0, 1)
          + normal_lpdf(z_clinic | 0, 1)
          + normal_lpdf(z_epoch | 0, 1)
          + student_t_lpdf(tau_time | 3, 0, sd_time) - student_t_lccdf(0 | 3, 0, sd_time)
          + student_t_lpdf(tau_clinic | 3, 0, sd_clinic) - student_t_lccdf(0 | 3, 0, sd_clinic)
          + student_t_lpdf(tau_epoch | 3, 0, sd_epoch) - student_t_lccdf(0 | 3, 0, sd_epoch);
}
