data {
  int<lower=1> N; // individuals
  int<lower=0> K; // number of parameters
  int<lower=1> J; // number of intervals
  int<lower=1> A; // number of age groups
  int M_site; // total number of sites across all regions
  int M_epoch; // number of epochs
  int M_parent;
  array[N] int v; // event indicator
  matrix[N, K] X; // design matrix
  array[N] int<lower=1> interval;
  array[N] int<lower=1> age; // age indicator
  array[N] int<lower=1> site; // site indicator
  array[N] int<lower=1> epoch; // epoch indicator
  array[N] int<lower=1> parent; // parent indicator
  matrix[J, A] a0;
  matrix[J, A] b0;
  vector[K] b_sd; // prior for design coefficient parameters
}
transformed data {
  real lambda_mn = 0.0;
  real lambda_sd = 5.0;
}
parameters {
  matrix<offset=lambda_mn, multiplier=lambda_sd>[J, A] logit_lambda;
  vector[K] b_raw;
  vector[M_epoch - 1] epsilon_epoch;
  real<lower=0> tau_site;
  vector<multiplier=tau_site>[M_site] gamma_site;
  real<lower=0> tau_parent;
  vector<multiplier=tau_parent>[M_parent] gamma_parent;
  real<lower=0> tau_epoch;
}
transformed parameters {
  vector[K] b;
  vector[M_epoch] gamma_epoch;
  
  b = b_raw .* b_sd;
  // define random-walk(1) prior
  gamma_epoch[1] = 0.0;
  gamma_epoch[2 : M_epoch] = tau_epoch * cumulative_sum(epsilon_epoch);
}
model {
  // Linear predictor
  vector[N] eta = X * b + gamma_site[site] + gamma_epoch[epoch] + gamma_parent[parent];
  for (n in 1 : N) {
    eta[n] += logit_lambda[interval[n], 2];
    if(age[n] != 2) {
      eta[n] += logit_lambda[interval[n], age[n]];
    }
  }
  
  // Prior
  for (j in 1 : J) {
    target += normal_lpdf(logit_lambda[j] | lambda_mn, lambda_sd);
  }
  target += std_normal_lpdf(b_raw) 
            + std_normal_lpdf(epsilon_epoch)
            + normal_lpdf(gamma_site | 0, tau_site) 
            + normal_lpdf(gamma_parent | 0, tau_parent) 
            + exponential_lpdf(tau_site | 1)
            + exponential_lpdf(tau_parent | 1)
            + exponential_lpdf(tau_epoch | 1);
  
  // Likelihood
  for (n in 1 : N) {
    target += bernoulli_logit_lpmf(v[n] | eta[n]);
  }
}
