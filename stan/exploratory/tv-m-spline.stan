functions {
  real log_haz(int y, int y_x, vector eta, vector b_M, matrix M) {
    // under the intervention
    if(y >= y_x) {
      return log(dot_product(M[y], b_M)) + eta[2];
    }
    // under the control
    else {
      return log(dot_product(M[y], b_M)) + eta[1];
    }
  }

  real cumhaz(int y, int y_x, vector eta, vector b_M, matrix I) {
    real out;
    real I1 = dot_product(I[y], b_M);
    if(y_x == 1) {
      return I1*exp(eta[2]);
    }
    else if (y < y_x) {
      return I1*exp(eta[1]);
    } 
    else {
      real I2 = dot_product(I[y_x - 1], b_M);
      return I2*exp(eta[1]) + (I1 - I2) * exp(eta[2]);
    }
  }

  real log_surv(int y, int y_x, vector eta, vector b_M, matrix I) {
    return -cumhaz(y, y_x, eta, b_M, I);
  }

  real mspline_lpmf(int y, int e, int y_x, vector eta, vector b_M, matrix M, matrix I) {
    if(e == 0) {
      return log_surv(y, y_x, eta, b_M, I);
    } else {
      return log_haz(y, y_x, eta, b_M, M) + log_surv(y, y_x, eta, b_M, I);
    }
  }

}

data {
  int N;
  int N_basis;
  int M_basis;
  int N_clinic;
  int M_x;
  matrix[N_basis, M_basis] M;
  matrix[N_basis, M_basis] I;

  array[N] int e;
  array[N] int y;
  array[N] int y_x;
  matrix[N, M_x] X;
  array[N] int age;
  array[N] int clinic;
}

parameters {
  array[6] simplex[M_basis] b_M;
  array[6] real b_Intercept;
  vector[M_x] b_x;
  real<lower=0> s_clinic;
  vector[N_clinic] z_clinic;
}

transformed parameters {
  array[N] vector[2] eta;
  vector[N_clinic] b_clinic = s_clinic * z_clinic;
  for(n in 1:N) {
    eta[n][1] = b_Intercept[age[n]] + b_clinic[clinic[n]];
    eta[n][2] = eta[n][1] + dot_product(X[n], b_x);
  }
}

model {
  for(a in 1:6) {
    b_M[a] ~ dirichlet(rep_vector(1, M_basis));
  }
  b_Intercept ~ normal(0, 5);
  b_x ~ normal(0, 1);
  z_clinic ~ std_normal();
  s_clinic ~ exponential(1);
  for(i in 1:N) {
    target += mspline_lpmf(y[i] | e[i], y_x[i], eta[i], b_M[age[i]], M, I);
  }  
}
