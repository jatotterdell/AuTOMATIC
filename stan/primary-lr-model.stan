data {
  int N;
  int N_arms;
  int N_ages;
  int N_clinics;
  int N_epochs;

  array[N] int y;    // number of responses
  array[N] int n;    // number of trials
  array[N] int arm;  // arm indicator
  array[N] int age;  // age for eligible vaccination
  array[N] int<lower=1,upper=N_clinics> clinic;
  array[N] int<lower=1,upper=N_epochs>  epoch;

  matrix[N_arms, N_arms-1] Xdes; // treatment design matrix (13 treatments)
  matrix[N_ages, N_ages-1] Wdes; // additional covariate design matrix
}

parameters {
  real alpha;
  vector[N_arms-1]   z_trt;
  vector[N_ages-1]   z_age;
  vector[N_clinics]  z_clinic;
  vector[N_epochs-1] z_epoch;
  real<lower=0>     tau_clinic;
  real<lower=0>     tau_epoch;
}

transformed parameters {
  // beta_trt ~ normal(0, sd_beta)
  vector[N_arms-1] beta_trt = sd_trt .* z_trt;
  // beta_age ~ normal(0, sd_age)
  vector[N_ages-1] beta_age = sd_age .* z_age;
  // gamma_clinic ~ normal(0, tau_clinic)
  vector[N_clinics] gamma_clinic = tau_clinic * z_clinic;
  // gamma_epoch[t] ~ normal(gamma_epoch[t-1], tau_epoch)
  // gamma_epoch[1] = 0
  vector[N_epochs] gamma_epoch;
  gamma_epoch[1] = 0;
  gamma_epoch[2:M_epoch] = tau_epoch * cumulative_sum(z_epoch);
  beta_trt[1] += inv_logit(0.8); // for intercept, ~ normal(inv_logit(0.8), sd_trt[1])
}

model {
  // linear predictor
  vector[N] eta;
  eta = alpha + X[arm] * beta_trt + W[age] * beta_age + gamma_clinic[clinic] + gamma_epoch[epoch];

  // likelihood
  target += binomial_logit_lpmf(y | n, eta);

  // prior
  target += normal_lpdf(inv_logit(0.8), 2.5)
          + std_normal_lpdf(z_trt)
          + std_normal_lpdf(z_age)
          + std_normal_lpdf(z_clinic)
          + std_normal_lpdf(z_epoch)
          + student_t_lpdf(tau_clinic | 3, 0, sd_clinic) - student_t_lccdf(0 | 3, 0, sd_clinic)
          + student_t_lpdf(tau_epoch | 3, 0, sd_epoch) - student_t_lccdf(0 | 3, 0, sd_epoch);
}
