data {
  int<lower=1> N; // individuals
  int<lower=0> K; // number of parameters
  int<lower=1> J; // number of intervals
  int<lower=1> A; // number of age groups
  int M_site; // total number of sites across all regions
  int M_epoch; // number of epochs
  array[N] int v; // event indicator
  matrix[N, K] X; // design matrix
  array[N] int<lower=1> interval;
  array[N] int<lower=1> age; // age indicator
  array[N] int<lower=1> site; // site indicator
  array[N] int<lower=1> epoch; // epoch indicator
  matrix[J, A] a0;
  matrix[J, A] b0;
  vector[K] b_sd; // prior for design coefficient parameters
  array[J] vector[K] b_des; // time-varying design
}
parameters {
  // matrix<lower=0>[J, A] lambda;
  matrix[J, A] logit_lambda_raw;
  array[J] vector[K] b_raw;
  vector[M_site] epsilon_site; // site coefficients
  vector[M_epoch - 1] epsilon_epoch; // epoch coefficients, first term = 0.
  real<lower=0> tau_site; // region-specific site sd
  real<lower=0> tau_epoch; // cohort sd
}
transformed parameters {
  array[J] vector[K] b;
  // matrix[J, A] logit_lambda;
  matrix[J, A] logit_lambda = -3 + 5 * logit_lambda_raw;
  vector[M_site] gamma_site;
  vector[M_epoch] gamma_epoch;
  
  for (j in 1 : J) {
    b[j] = b_raw[j] .* b_sd .* b_des[j];
  }
  
  // logit_lambda = logit(lambda);
  
  gamma_site = tau_site .* epsilon_site;
  // define random-walk(1) prior
  gamma_epoch[1] = 0.0;
  gamma_epoch[2 : M_epoch] = tau_epoch * cumulative_sum(epsilon_epoch);
}
model {
  // Linear predictor
  vector[N] eta;
  for (n in 1 : N) {
    eta[n] = logit_lambda[interval[n], age[n]] + X[n] * b[interval[n]]
             + gamma_site[site[n]] + gamma_epoch[epoch[n]];
  }
  
  // Prior
  for (a in 1 : A) {
    // target += gamma_lpdf(lambda[ : , a] | a0[ : , a], b0[ : , a]);
    target += std_normal_lpdf(logit_lambda_raw[ : , a]);
  }
  for (j in 1 : J) {
    target += std_normal_lpdf(b_raw[j]);
  }
  target += std_normal_lpdf(epsilon_epoch) + std_normal_lpdf(epsilon_site)
            + student_t_lpdf(tau_site | 3, 0, 1)
            - student_t_lccdf(0 | 3, 0, 1)
            + student_t_lpdf(tau_epoch | 3, 0, 1)
            - student_t_lccdf(0 | 3, 0, 1);
  
  // Likelihood
  for (n in 1 : N) {
    target += bernoulli_logit_lpmf(v[n] | eta[n]);
  }
}
