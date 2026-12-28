// Richards growth model with normal observation noise
// beta is a shape parameter: beta = 1 gives the logistic curve
functions {
  vector richardsGrowth(real t, real r, real K, real C0, real beta) {
    vector[1] C;
    C[1] = K / pow(1 + (pow(K / C0, beta) - 1) * exp(-r * beta * t), 1 / beta);
    return C;
  }
}

data {
  int<lower=1> nT;        // number of observations
  array[nT] real ts;      // time points
  array[nT] real P;       // observed hard coral cover
}

parameters {
  real<lower=0> r;        // growth rate
  real<lower=0> K;        // carrying capacity
  real<lower=0> C0;       // initial coral cover
  real<lower=0> beta;     // shape parameter
  real<lower=0> phi_inv;  // inverse noise
}

transformed parameters {
  real phi = 1. / phi_inv;
  array[nT] vector[1] y;
  for (i in 1:nT) {
    y[i] = richardsGrowth(ts[i], r, K, C0, beta);
  }
}

model {
  // priors
  r ~ exponential(500);
  K ~ exponential(0.01);
  C0 ~ exponential(1);
  beta ~ exponential(1);
  phi_inv ~ exponential(1);

  // likelihood
  for (i in 1:nT) {
    P[i] ~ normal(y[i][1], phi);
  }
}

generated quantities {
  array[nT] real log_lik;  // used for LOO comparison
  array[nT] real P_rep;    // simulated data for posterior predictive checks
  for (i in 1:nT) {
    log_lik[i] = normal_lpdf(P[i] | y[i][1], phi);
    P_rep[i] = normal_rng(y[i][1], phi);
  }
}
