data {
  int<lower=1> N; // individuals
  int<lower=0> K; // number of parameters
  int<lower=1> J; // number of intervals
  int<lower=1> A; // number of age groups
  int M_site; // total number of sites across all regions
  int M_epoch; // number of epochs
  int M_parent; // number of parents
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
}
parameters {
  // matrix<lower=0>[J, A] lambda;
  matrix<multiplier=5>[J, A] log_lambda;
  vector[K] b_raw;
  vector[M_site] epsilon_site; // site coefficients
  vector[M_epoch - 1] epsilon_epoch; // epoch coefficients, first term = 0.
  real<lower=0> tau_site; // region-specific site sd
  real<lower=0> tau_epoch; // cohort sd
  real<lower=0> tau_parent;
  vector<multiplier=tau_parent>[M_parent] gamma_parent;
}
transformed parameters {
  vector[K] b;
  // matrix[J, A] log_lambda;
  vector[M_site] gamma_site;
  vector[M_epoch] gamma_epoch;
  
  b = b_raw .* b_sd;
  // log_lambda = log(lambda);
  
  gamma_site = tau_site .* epsilon_site;
  // define random-walk(1) prior
  gamma_epoch[1] = 0.0;
  gamma_epoch[2 : M_epoch] = tau_epoch * cumulative_sum(epsilon_epoch);
}
model {
  // Linear predictor
  vector[N] eta = X * b + gamma_site[site] + gamma_epoch[epoch] + gamma_parent[parent]
                  + log_exposure;
  // for (n in 1 : N) {
  //   eta[n] += log_lambda[interval[n], age[n]];
  // }  
  for (n in 1 : N) {
    eta[n] += log_lambda[interval[n], 2];
    if (age[n] != 2) {
      eta[n] += log_lambda[interval[n], age[n]];
    }
  }
  
  // Prior
  for (a in 1 : A) {
    // lambda[ : , a] ~ gamma(a0[ : , a], b0[ : , a]);
    log_lambda[ : , a] ~ normal(0, 5);
  }
  b_raw ~ std_normal();
  epsilon_epoch ~ std_normal();
  epsilon_site ~ std_normal();
  gamma_parent ~ normal(0, tau_parent);
  tau_site ~ exponential(1);
  tau_epoch ~ exponential(1);
  tau_parent ~ exponential(1);
  
  // Likelihood
  v ~ poisson_log(eta);
}
