data {
  int M;
  int<lower=0> N;                     // number of data items
  int<lower=1> T;                     // number of years
  int<lower=1> S;                     // number of sites
  int<lower=1> R;                     // number of regions
  int<lower=1> K;                     // number of predictors
  int<lower=1> L;                     // number of 2nd-level predictors
  
  array[N] int<lower=1, upper=T> yr;  // year index
  array[N] int<lower=1, upper=S> st;  // site 
  array[S] int<lower=1, upper=R> rg;  // region-site bridge
  array[N] real y;                    // outcome array
  array[N] row_vector[K] x;           // period-level predictor data
  array[R] matrix[T, L] z;              // year-level predictor data, by region
}

parameters {
  matrix[L,K] gamma;                  // year-level effect coefficents
  array[R] matrix[K,T] beta_raw;      // standardized year-level deviations
  vector[S] st_raw;                 // standardized site effect deviations
  cholesky_factor_corr[K] L_omega;    // Cholesky transformed correlation matrix
  vector<lower=0>[K] tau;             // year-level effect coefficents error
  real<lower=0> tau_s;                // site random effect error
  real<lower=0> phi;
  real<lower=1, upper=2> theta;
}

transformed parameters {
  array[R] matrix[K,T] beta;          // year_region-level effect coefficents
  vector[S] st_eff;                   // site random effect

  // year-level MVN random effects - noncentered parametrization
  for (r in 1:R){
    matrix[K,T] beta_error;
    beta_error = diag_pre_multiply(tau,L_omega)*beta_raw[r];
    beta[r] = (z[r] * gamma)' + beta_error;
  }
  
  // site-level MVN random effects - noncentered parametrization
  st_eff = tau_s * st_raw;
  
// Mu vector
    vector[N] mu;                       
    
    for (n in 1:N){
      int t = yr[n];
      int s = st[n];
      int r = rg[s];
      mu[n] = exp(x[n] * beta[r][,t] + st_eff[s]);
    }
    
    
  // Tweetie parameters    
    vector[N] lambda = 1/phi*mu^(2-theta)/(2-theta);
    real alpha = (2-theta)/(theta-1);
    vector[N] beta_gamma = 1/phi*mu^(1-theta)/(theta-1);


}

model {
  
  // hyperpriors
  to_vector(gamma) ~ normal(0,5);
  for(r in 1:R) to_vector(beta_raw[r]) ~ std_normal();
  st_raw  ~ std_normal();
  L_omega ~ lkj_corr_cholesky(2);
  tau ~ normal(0,1);
  tau_s ~ normal(0,1);

  
  // 1st-level priors
  phi ~ cauchy(0, 5);
  
  // Likelihood
  for (n in 1:N){
    if (y[n] == 0) {
      target += -lambda[n];
    } else {
      vector[M] ps;
      for (m in 1:M)
        ps[m] = poisson_lpmf(m | lambda[n]) + gamma_lpdf(y[n] | m*alpha, beta_gamma[n]);
      target += log_sum_exp(ps);
    }
  } 
}

// generated quantities{
//   
//    // retrieve correlation matrix from cholesky matrix
//   corr_matrix[K] cor_mat;            // year correlation matrix
//   // corr_matrix[K] cor_mat_s;          // site correlation matrix
//   
// 
//   cor_mat = multiply_lower_tri_self_transpose(L_omega);
//   // cor_mat_s = multiply_lower_tri_self_transpose(L_omega_s);
//   
//   // Model fit and posterior checks
//   array[N] real mu;                   // Predicted values
//   array[N] real residuals;            // model residuals
//   array[N] real y_rep;                // generated data
//   vector[N] log_lik;                  // log-likelihood vector
//   int<lower = 0, upper = 1> mean_gt;  // mean "pvalue""
//   int<lower = 0, upper = 1> sd_gt;    // sd "pvalue"
//   int<lower = 0, upper = 1> max_gt;   // max "pvalue""
//   int<lower = 0, upper = 1> min_gt;   // min "pvalue"
//   int neg_rep = 0;
//   
//   for (n in 1:N){
//   
//   // Predicted values
//     // real mu;
//     int t = yr[n];
//     int s = st[n];
//     int r = rg[s];
//     // mu[n] = x[n] * (beta[r][,t] + st_eff[,s]);
//     mu[n] = x[n] * beta[r][,t] + st_eff[s];
//     
//   // residuals
//     residuals[n] = y[n]-mu[n];
//     
//   // Generated data
//     y_rep[n] = normal_rng(mu[n], sigma);
//     neg_rep += (y_rep[n] < 0);
//     
//   // Log pointwise predictive density
//     log_lik[n] = normal_lpdf(y[n]| mu[n],sigma);
//   }
//   
//   // Posteriror preditive check
//   mean_gt = mean(y_rep) > mean(y);
//   sd_gt = sd(y_rep) > sd(y);
//   max_gt = max(y_rep) > max(y);
//   min_gt = min(y_rep) > min(y);
// } 
// generated quantities {
// 
//   vector[N] log_lik;
//   vector[N] y_rep;
//   array[N] real residuals;            // model residuals
// 
//   for (n in 1:N) {
// 
//     // Log likelihood
//     if (y[n] == 0) {
// 
//       log_lik[n] = -lambda[n];
// 
//     } else {
// 
//       vector[M] lp;
// 
//       for (m in 1:M) {
// 
//         lp[m] =
//           poisson_lpmf(m | lambda[n])
//           + gamma_lpdf(
//               y[n] |
//               m * alpha,
//               beta_gamma[n]
//             );
//       }
// 
//       log_lik[n] = log_sum_exp(lp);
//     }
//    
//     // residuals
//     residuals[n] = y[n]-mu[n];
// 
//     // Posterior predictive draw
//     {
//       int m_rep;
// 
//       m_rep = poisson_rng(lambda[n]);
// 
//       if (m_rep == 0) {
// 
//         y_rep[n] = 0;
// 
//       } else {
// 
//         y_rep[n] =
//           gamma_rng(
//             m_rep * alpha,
//             beta_gamma[n]
//           );
//       }
//     }
//   }
// }
