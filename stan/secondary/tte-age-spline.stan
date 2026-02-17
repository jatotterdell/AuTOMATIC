data {
  int<lower=1> N;
  int<lower=1> N_clinics;
  int<lower=1> ncX;
  int<lower=1> ncM;

  array[N] real y; // event times
  array[N] int v;  // censoring indicator
  array[N] int<lower=1, upper=N_clinics> clinic;

  matrix[N, ncX] X; // design matrix
  matrix[N, ncM] mSp; // mSpline matrix
  matrix[N, ncM] iSp; // iSpline matrix

  vector[ncX] sd_trt;
  real<lower=0> sd_time;
  real<lower=0> sd_clinic;
}
parameters {
  vector[ncX] z_trt;
  vector[ncM] z_time;
  vector[N_clinics] z_clinic;
  real<lower=0> tau_clinic;
}
transformed parameters {
  vector[ncX] b_trt = sd_trt .* z_trt;
  vector[ncX] b_time = sd_time * z_time;
  vector[N_clinics] b_clinic = tau_clinic * z_clinic;
}
model {
  vector[N] eta;
  vector[N] M;
  vector[N] I;
  
  eta = X * b_trt + b_clinic[clinic];
  M = log(mSp * b_time);
  I = iSp * b_time;
  
  // prior
  target += std_normal_lpdf(z_trt) 
          + std_normal_lpdf(z_time) 
          + std_normal_lpdf(z_clinic)
          + exponential_lpdf(tau_clinic | 1);
  
  // likelihood
  for (n in 1 : N) {
     if (v[n] == 1) 
       target += eta[n] + M[n];     // log-hazard
     target += -exp(eta[n]) * I[n]; // log-survival
   }
}
