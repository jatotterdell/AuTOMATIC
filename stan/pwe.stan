functions {
  // find index of smallest y greater than x
  int num_gt(real x, array[] real y) {
    int n = 0;
    for (i in 1 : size(y)) 
      if (x > y[i]) 
        n = n + 1;
    return n;
  }
  
  // log hazard function of PEM model log[h(t)]
  real pem_lhaz(real y, vector log_lambda, real eta_tv, real eta,
                int interval, int trt_int) {
    return log_lambda[interval] + (trt_int <= interval) * eta_tv + eta;
  }
  
  // log survival function of PEM model (exp(-M(t)))
  real pem_lccdf(real y, vector lambda, real eta_tv, real eta,
                 array[] real s, int interval, int trt_int) {
    real out;
    if (y < s[interval]) 
      reject("y should be no greater than s[interval]");
    // eta is only applied if interval is after intervention occurred
    // i.e. time-varying intervention
    out = -lambda[interval] * (y - s[interval]) * exp((trt_int <= interval)
          * eta_tv);
    for (k in 1 : (interval - 1)) 
      out -= lambda[k] * (s[k + 1] - s[k]) * exp((trt_int <= k)
      * eta_tv);
    return out * exp(eta);
  }
  
  // log density function of PEM model
  real pem_lpdf(real y, real v, vector log_lambda, real eta_tv, real eta,
                array[] real s, int interval, int trt_int) {
    real out = 0.0;
    if (v == 1) 
      out += pem_lhaz(y, log_lambda, eta_tv, eta, interval, trt_int);
    out += pem_lccdf(y | exp(log_lambda), eta_tv, eta, s, interval, trt_int);
    return out;
  }
}
data {
  int<lower=1> N; // individuals
  int<lower=0> K; // number of parameters
  int<lower=1> J; // size of partition
  int<lower=1> A; // number of age groups
  int M_site; // total number of sites across all regions
  int M_epoch; // number of epochs
  array[N] real y; // time of event
  array[N] int v; // event indicator (1 - occurred, 0 - censored)
  array[J + 1] real s; // cut-points, s[1] = 0
  matrix[N, K] X; // design matrix
  array[N] int<lower=1> age; // age indicator
  array[N] int<lower=1> site; // site indicator
  array[N] int<lower=1> epoch; // epoch indicator
  array[N] int<lower=1> trt_int; // treatment interval
  matrix[J, A] a0;
  matrix[J, A] b0;
  vector[K] b_sd; // prior for design coefficient parameters
}
transformed data {
  array[N] int interval; // interval in which an individuals event occurred
  array[J] real slen; // length of interval in s
  
  for (n in 1 : N) 
    interval[n] = num_gt(y[n], s);
  
  for (j in 1 : J) 
    slen[j] = s[j + 1] - s[j];
}
parameters {
  matrix<lower=0>[J, A] lambda;
  vector[K] b_raw;
  vector[M_site] epsilon_site; // site coefficients
  vector[M_epoch - 1] epsilon_epoch; // epoch coefficients, first term = 0.
  real<lower=0> tau_site; // region-specific site sd
  real<lower=0> tau_epoch; // cohort sd
}
transformed parameters {
  vector[K] b;
  matrix[J, A] log_lambda;
  vector[M_site] gamma_site;
  vector[M_epoch] gamma_epoch;
  
  b = b_raw .* b_sd;
  log_lambda = log(lambda);
  
  gamma_site = tau_site .* epsilon_site;
  // define random-walk(1) prior
  gamma_epoch[1] = 0.0;
  gamma_epoch[2 : M_epoch] = tau_epoch * cumulative_sum(epsilon_epoch);
}
model {
  // Linear predictor
  vector[N] eta_tv = X * b;
  vector[N] eta = gamma_site[site] + gamma_epoch[epoch];
  
  // Prior
  for (a in 1 : A) {
    target += gamma_lpdf(lambda[ : , a] | a0[ : , a], b0[ : , a]);
  }
  target += std_normal_lpdf(b_raw) + std_normal_lpdf(epsilon_epoch)
            + std_normal_lpdf(epsilon_site)
            + student_t_lpdf(tau_site | 3, 0, 1)
            - student_t_lccdf(0 | 3, 0, 1)
            + student_t_lpdf(tau_epoch | 3, 0, 1)
            - student_t_lccdf(0 | 3, 0, 1);
  
  // Likelihood
  for (n in 1 : N) {
    target += pem_lpdf(y[n] | v[n], log_lambda[ : , age[n]], eta_tv[n], eta[n], s, interval[n], trt_int[n]);
  }
}
