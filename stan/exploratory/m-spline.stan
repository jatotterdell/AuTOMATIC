functions {
  real log_haz(real eta, vector b_M, row_vector M) {
    return log(dot_product(M, b_M)) + eta;
  }

  real cumhaz(real eta, vector b_M, row_vector I) {
    return dot_product(I, b_M) * exp(eta);
  }

  real log_surv(real eta, vector b_M, row_vector I) {
    return -cumhaz(eta, b_M, I);
  }

  real log_lik(int e, real eta, vector b_M, row_vector M, row_vector I) {
    if(e == 0) {
      return log_surv(eta, b_M, I);
    } else {
      return log_haz(eta, b_M, M) + log_surv(eta, b_M, I);
    }
  }

}

data {
  int N;
  int M_basis;
  int N_clinic;
  int N_epoch;
  int M_X;

  // event indicator
  array[N] int e;
  // array[N] int y;

  // baseline spline design
  // these are generated in R by splines2
  matrix[N, M_basis] M;
  matrix[N, M_basis] I;
  // time-varying treatment design
  matrix[N, M_X] X;
  // other covariates
  array[N] int age;
  array[N] int clinic;
  array[N] int epoch;
}

parameters {
  array[6] simplex[M_basis] b_M;
  array[6] real b_Intercept;
  vector[M_X] b_x;
  real<lower=0> s_clinic;
  vector[N_clinic] z_clinic;
  real<lower=0> s_epoch;
  vector[N_epoch - 1] z_epoch;
}

transformed parameters {
  array[N] real eta;
  vector[N_clinic] b_clinic = s_clinic * z_clinic;
  vector[N_epoch] b_epoch;
  b_epoch[1] = 0.0;
  b_epoch[2 : N_epoch] = s_epoch * cumulative_sum(z_epoch);
  for(n in 1:N) {
    eta[n] = b_Intercept[age[n]] + dot_product(X[n], b_x) + b_clinic[clinic[n]] + b_epoch[epoch[n]];
  }
}

model {
  for(a in 1:6) {
    b_M[a] ~ dirichlet(rep_vector(inv(2.0), M_basis));
  }
  b_Intercept ~ normal(0, 5);
  b_x ~ normal(0, 5);
  z_clinic ~ std_normal();
  s_clinic ~ exponential(1);
  z_epoch ~ std_normal();
  s_epoch ~ exponential(1);
  for(i in 1:N) {
    target += log_lik(e[i], eta[i], b_M[age[i]], M[i], I[i]);
  }  
}
