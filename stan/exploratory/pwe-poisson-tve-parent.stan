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
  vector[N] log_exposure;
  array[N] int<lower=1> age; // age indicator
  array[N] int<lower=1> site; // site indicator
  array[N] int<lower=1> epoch; // epoch indicator
  array[N] int<lower=1> parent; // parent indicator
  matrix[J, A] a0;
  matrix[J, A] b0;
  vector[K] b_sd; // prior for design coefficient parameters
  array[J] vector[K] b_des; // time-varying design
}
parameters {
  matrix<lower=0>[J, A] lambda;
  array[J] vector[K] b_raw;
  vector[M_epoch - 1] epsilon_epoch; // epoch coefficients, first term = 0.
  real<lower=0> tau_epoch; // cohort sd
  real<lower=0> tau_site; // region-specific site sd
  vector<multiplier=tau_site>[M_site] gamma_site;
  real<lower=0> tau_parent;
  vector<multiplier=tau_parent>[M_parent] gamma_parent;
}
transformed parameters {
  array[J] vector[K] b;
  matrix[J, A] log_lambda;
  vector[M_epoch] gamma_epoch;
  
  for (j in 1 : J) {
    b[j] = b_raw[j] .* b_sd .* b_des[j];
  }
  
  log_lambda = log(lambda);

  // define random-walk(1) prior
  gamma_epoch[1] = 0.0;
  gamma_epoch[2 : M_epoch] = tau_epoch * cumulative_sum(epsilon_epoch);
}
model {
  // Linear predictor
  vector[N] eta = gamma_site[site] + gamma_epoch[epoch] + gamma_parent[parent] + log_exposure;
  // for (n in 1 : N) {
  //   eta[n] += log_lambda[interval[n], age[n]] + X[n] * b[interval[n]];
  // }
  for (n in 1 : N) {
    eta[n] += log_lambda[interval[n], 2] + X[n] * b[interval[n]];
    if (age[n] != 2) {
      eta[n] += log_lambda[interval[n], age[n]];
    }
  }
  
  // Prior
  for (j in 1 : J) {
    lambda[j] ~ gamma(a0[j], b0[j]);
    b_raw[j] ~ std_normal();
  }
  epsilon_epoch ~ std_normal();
  gamma_site ~ normal(0, tau_site);
  gamma_parent ~ normal(0, tau_parent);
  tau_site ~ exponential(1);
  tau_epoch ~ exponential(1);
  tau_parent ~ exponential(1);
  
  // Likelihood
  v ~ poisson_log(eta);
}
