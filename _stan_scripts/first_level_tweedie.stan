
data {
  int N;
  int M;
  int<lower=0> K;   
  matrix[N, K] X;   
  array[N] real<lower=0> Y;
}

parameters {
  vector[K] beta;
  real<lower=0> phi;
  real<lower=1, upper=2> theta;
}

transformed parameters {
  vector[N] mu = exp(X * beta);
  vector[N] lambda = 1/phi*mu^(2-theta)/(2-theta);
  real alpha = (2-theta)/(theta-1);
  vector[N] beta_gamma = 1/phi*mu^(1-theta)/(theta-1);
}

model {
  phi ~ cauchy(0, 5);
  beta ~ normal(0, 5);
  

  for (n in 1:N) {
    if (Y[n] == 0) {
      target += -lambda[n];
    } else {
      vector[M] ps;
      for (m in 1:M)
        ps[m] = poisson_lpmf(m | lambda[n]) + gamma_lpdf(Y[n] | m*alpha, beta_gamma[n]);
      target += log_sum_exp(ps);
    }
  }
}
