data {
  int<lower=0> N;                     // number of data items
  int<lower=1> K;                     // number of predictors
  array[N] real y;                    // outcome array
  array[N] row_vector[K] x;           // period-level predictor data
}

parameters {
  vector[K] gamma;                  // year-level effect coefficents
  real logit_hu;                      // Hurdle probability (logit scale)
  real<lower=0> shape;                // Gamma shape parameter

}

transformed parameters {
  
  // hurdle parameters 
  real<lower=0, upper=1> hu = inv_logit(logit_hu);
  
  // // Mu vector
  // vector[N] eta;    
  // 
  // for (n in 1:N){
  //   eta[n] = x[n] * gamma;
  // }
  // vector[N] mu = exp(eta);
    
}

model {

  // Hyperpriors
  gamma ~ normal(0, 5);

  logit_hu ~ normal(0, 2);
  shape ~ exponential(1);
  // shape ~cauchy(0,.5);

  // Likelihood
  for (n in 1:N) {

    if (y[n] == 0) {

      target += bernoulli_lpmf(1 | hu);

    } else {
      
      // Mu vector
      real eta = x[n] *gamma;
      real mu = exp(eta);
      
      target += bernoulli_lpmf(0 | hu);
      target += gamma_lpdf(y[n] | shape, shape / mu);
      // target += gamma_lpdf(y[n] | shape, shape / mu[n]);
    
    }
  }
}

