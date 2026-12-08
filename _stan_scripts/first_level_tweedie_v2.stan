functions {
  // Custom log-probability density function for Tweedie (1 < p < 2)
  real tweedie_lpdf(real y, real mu, real phi, real p) {
    // Re-parameterization components
    real alpha = (2.0 - p) / (1.0 - p);
    real gamma_val = p - 1.0;
    
    // Log-likelihood contribution for the non-exponential component
    real log_lambda = log(mu) * (2.0 - p) - log(phi) - log(2.0 - p);
    real lambda = exp(log_lambda);
    
    if (y == 0) {
      // Zero mass is simply the probability of 0 occurrences from Poisson
      return -lambda;
    } else {
      // Semicontinuous density requires calculating the infinite series sum.
      // We truncate the series at an arbitrary precise upper bound (M = 30)
      vector[30] log_w; 
      real log_c = -y / (phi * (p - 1.0) * (mu^(p - 1.0))) - lambda;
      
      for (j in 1:30) {
        real log_W_j = j * log(y) + j * (2.0 - p) * log(phi * (p - 1.0)) 
                       - j * log(phi) - j * log(2.0 - p) 
                       - lgamma(j + 1.0) - lgamma(-j * alpha);
        log_w[j] = log_W_j;
      }
      
      return log_c + log_sum_exp(log_w);
    }
  }
}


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
  real<lower=1, upper=2> p;
}


model {
  phi ~ cauchy(0, 5);
  beta ~ normal(0, 5);
  
  vector[N] mu = exp(X * beta);
  for (n in 1:N) {
    target += tweedie_lpdf(Y[n] | mu[n], phi, p);
  }
  

}
