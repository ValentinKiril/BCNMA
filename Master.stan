functions {

  // contributions to the log probabliity density from the prior on between study variance
  real prior_LPDF(int sig_prior_dist, real sigma, real B) {
    real out;
    if (sig_prior_dist == 1) {
      out = uniform_lpdf(sigma | 0, B);
    } else if (sig_prior_dist == 2) {
      out = normal_lpdf(sigma | 0, B);
    } else if (sig_prior_dist == 3) {
      out = exponential_lpdf(sigma | B);
    } else if (sig_prior_dist == 4) {
      out = cauchy_lpdf(sigma | 0, B);
    }

    return(out);

  }

  // contributions to the log probabliity density from the prior on between study variance
  real beta_LPDF(int meta_cont, int meta_cat, vector beta_cont,
                 array[] vector beta_cat, matrix X, array[] matrix X_cat,
                 real mu_sd_prior, array[] int num_cats, int num_x_cat) {
    real out = 0;
    if (meta_cont==1 && meta_cat==1) {

      out = out + normal_lpdf(beta_cont | 0, mu_sd_prior);
      for (i in 1:num_x_cat) {
        out = out + normal_lpdf(beta_cat[i][1:num_cats[i]] | 0, mu_sd_prior);
      }

    } else if (meta_cont==1 && meta_cat==0) {

      out = out + normal_lpdf(beta_cont | 0, mu_sd_prior);

    } else if (meta_cont==0 && meta_cat==1) {

      for (i in 1:num_x_cat) {
        out = out + normal_lpdf(beta_cat[i][1:num_cats[i]] | 0, mu_sd_prior);
      }

    } else if (meta_cont==0 && meta_cat==0) {
      out = 0;
    }

    return(out);

  } 

}


data {
  int<lower=1> J;    // Total number of studies
  int<lower=1> c;    // Number of components
  int<lower=1> T;    // Number of treatments across all studies
  int<lower=0> obs_int;    //  Number of interactions among components
  int<lower=1> num_x;   // Number of covariates used in meta regression
  int<lower=1> ctgs;   // Max number of categories in categorical variables
  int<lower=1> AllArms;  // Total number of trt arms across all studies
  int<lower=1> num_x_cat;  // Number of categorical variables
  array[num_x_cat] int<lower=1> num_cats;  // Number of categories by categorical variable
  vector[AllArms] Y;    // The outcome variable (logodds, counts)
  vector[AllArms] Conjugate;   // Secondary variable to outcome (sample size, person years, standard error)
  int<lower=0> type;  // Type of outcome, determining the model
  matrix[AllArms, num_x] X;  // Continuous Covariate
  array[num_x_cat] matrix[AllArms, ctgs] X_cat;   // categorical Covariate
  int<lower=1> Num_Coef;    // Number of all study specific component and interaction effets
  array[J] int<lower=1> C;  // Number of study specific coefficients per study
  matrix[T, c] C_int;   // Matrix for obtaining treatment effects
  matrix[T, c] C_int_abs;   // Matrix for obtaining treatment effects
  array[J] int<lower=0> Comp_Count;  // Helps line up study specific effects with population average effects
  vector[AllArms] Indicator;    // Whether trt arm is logodds (0) or count (1)
  matrix[AllArms, Num_Coef] M;   // Matrix that picks out primary treatment
  matrix[AllArms, Num_Coef] N;   // Matrix that picks out reference treatment
  array[Num_Coef] int<lower=0> Selector;    // Helps line up study specific effects with population average effects
  real<lower=0> B;    // Hyper parameter on between study variance
  real<lower=0> mu_sd_prior;    // Hyper parameter on population average effects
  matrix[2, c] Comp_Priors;     // Hyper parameters on population average effects
  int<lower=1, upper=4> sig_prior_dist;   // prior distrubtion on between study variance
  int<lower=0, upper=1> fixed_efx;   // Fixed effects indicator (or random)
  int<lower=0, upper=1> meta_cont;    // meta regression indicator
  int<lower=0, upper=1> meta_cat;    // meta regression indicator
  int <lower=1> K;    // Number of categories for categorical data
  matrix[AllArms, K] Ord_Counts;  // Categorical Data for categorical data
  int<lower=0> base_fixed_efx;    // Whether the baseline outcome is fixed or random effect
}

parameters {

  vector[Num_Coef] theta;
  vector[c] mu;   // population average component effects
  real Lbeta;   // parameter for negative binomial
  real<lower=0, upper=B> sigma;   // between study variance
  vector[num_x] beta_cont;   // coefficients for continuous covariates
  array[num_x_cat] vector[ctgs] beta_cat;   // coefficients for categorical covariates
  ordered[K-1] cuts;   // cuts for latent variable ordinal model
  
}

transformed parameters{

  vector[Num_Coef] mu_j;
  matrix[AllArms, ctgs] Xbeta_cat = rep_matrix(0, AllArms, ctgs);

  if (fixed_efx == 0) {
    for (j in 1:J) {
      for (k in 1:C[j]) {
        if (base_fixed_efx==0 && (Selector[Comp_Count[j] + k])==1) {
          
          mu_j[Comp_Count[j] + k] = mu[1] + sigma*theta[Comp_Count[j] + k];
          
        } else if (base_fixed_efx==1 && (Selector[Comp_Count[j] + k])==1) {
          
          mu_j[Comp_Count[j] + k] = mu[1];
          
        } else {
          mu_j[Comp_Count[j] + k] = mu[Selector[Comp_Count[j] + k]] +
                                                sigma*theta[Comp_Count[j] + k];
        }
      }
    }
  } else {
    for (j in 1:J) {
      for (k in 1:C[j]) {
        if (base_fixed_efx==0 && (Selector[Comp_Count[j] + k])==1) {
          
          mu_j[Comp_Count[j] + k] = mu[1] + sigma*theta[Comp_Count[j] + k];
          
        } else if (base_fixed_efx==1 && (Selector[Comp_Count[j] + k])==1) {
          
          mu_j[Comp_Count[j] + k] = mu[1];
          
        } else {
          mu_j[Comp_Count[j] + k] = mu[Selector[Comp_Count[j] + k]];
        }
      }
    }
  }

  if (meta_cat == 1) {

    for (i in 1:num_x_cat) {
      Xbeta_cat = Xbeta_cat + diag_post_multiply(X_cat[i], beta_cat[i]);
    }

  }

}

model {

  theta ~ normal(0, 1);

  // prior distribution on population average effects
  for (i in 1:c) {
    if (Comp_Priors[2, i] == 0) {
      mu[i] ~ normal(Comp_Priors[1, i], mu_sd_prior);
    } else {
      mu[i] ~ normal(Comp_Priors[1, i], Comp_Priors[2, i]);
    }
  }

  // prior distribution on between study variance
  if (sig_prior_dist == 1) {
    sigma ~ uniform(0, B);
  } else if (sig_prior_dist == 2) {
    sigma ~ normal(0, B);
  } else if (sig_prior_dist == 3) {
    sigma ~ exponential(B);
  } else if (sig_prior_dist == 4) {
    sigma ~ cauchy(0, B);
  }

  // prior distributions on meta regression coefficients
  beta_cont ~ normal(0, mu_sd_prior);
  for (i in 1:num_x_cat) {
    for (j in 1:ctgs) {
      beta_cat[i][j] ~ normal(0, mu_sd_prior);
    }
  }

    // continuous outcome, binomial count, poisson count, negative binomial, or cloglog binomial
    if (type == 0) {

      for (i in 1:AllArms) {
        if (Indicator[i] == 0) {
          Y[i] ~ normal(M[i, ]*mu_j - N[i, ]*mu_j +
                        X[i, ]*beta_cont + sum(Xbeta_cat[i, ]), Conjugate[i]);
        } else {
          to_int(Y[i]) ~ binomial(to_int(Conjugate[i]),
                                  inv_logit( (M[i, ] - N[i, ])*mu_j +
                                      X[i, ]*beta_cont + sum(Xbeta_cat[i, ]) ));
        }
      }

    } else if (type == 1) {

      for (i in 1:AllArms) {
        to_int(Y[i]) ~ binomial(to_int(Conjugate[i]), inv_logit( (M[i, ] - N[i, ])*mu_j +
                                      X[i, ]*beta_cont + sum(Xbeta_cat[i, ]) ));
      }

    } else if (type == 2) {

      for (i in 1:AllArms) {
        to_int(Y[i]) ~ poisson(exp( (M[i, ] - N[i, ])*mu_j +
                            X[i, ]*beta_cont + sum(Xbeta_cat[i, ]) + log(to_int(Conjugate[i]))));
      }

    } else if (type == 3) {

      Lbeta ~ normal(0, mu_sd_prior);
      for (i in 1:AllArms) {
        to_int(Y[i]) ~ neg_binomial_2(exp( (M[i, ] - N[i, ])*mu_j + log(to_int(Conjugate[i])) +
                                          X[i, ]*beta_cont + sum(Xbeta_cat[i, ]) ),
                                      exp(Lbeta));
      }

    } else if (type == 4) {

      for (i in 1:AllArms) {
        to_int(Y[i]) ~ binomial(to_int(Conjugate[i]), inv_cloglog( (M[i, ] - N[i, ])*mu_j +
                                      X[i, ]*beta_cont + sum(Xbeta_cat[i, ]) ));
      }

    } else if (type == 5) {

      cuts ~ normal(0, mu_sd_prior);
      for (i in 1:AllArms) {
        for (k in 1:K) {
          target += Ord_Counts[i, k]*ordered_probit_lpmf(k |
          (M[i, ] - N[i, ])*mu_j + X[i, ]*beta_cont + sum(Xbeta_cat[i, ]),
          cuts);
        }
      }

    }

}

generated quantities {

  //vector[Num_Coef] Prob_jc = rep_vector(0, Num_Coef);
  //vector[c] Prob_c = rep_vector(0, c);
  vector[T] Trt_Effects;    // Absolute treatment effects
  vector[T] Rel_Trt_Efx;    // Relative treatment effects
  vector[AllArms] SSTrt_Effects;    // study specific treatment outcomes
  real log_lik = 0;    // log likelihood

  Trt_Effects = C_int_abs*mu;
  Rel_Trt_Efx = C_int*mu;

  for (i in 1:AllArms) {
    SSTrt_Effects[i] = M[i, ]*mu_j;
  }


  // Calculating likelihood

  // Contributions to likelihood thats the same no matter the type of outcome
  // deviation of study specific Mu_j around global average Mu with sd sigma
  if (fixed_efx == 0) {

    for (j in 1:J) {
      for (k in 1:C[j]) {
        if (base_fixed_efx==0 && Selector[Comp_Count[j] + k] == 1) {

          log_lik = log_lik + normal_lpdf(mu_j[Comp_Count[j] + k] | mu[1], sigma);

        } else if (base_fixed_efx==1 && Selector[Comp_Count[j] + k] == 1) {

          log_lik = log_lik;

        } else if (Selector[Comp_Count[j] + k] > 1) {

          log_lik = log_lik + normal_lpdf(mu_j[Comp_Count[j] + k] |
                                              mu[Selector[Comp_Count[j] + k]], sigma);

        }
      }
    }

  } else {
    for (j in 1:J) {
      for (k in 1:C[j]) {
        if (base_fixed_efx==0 && Selector[Comp_Count[j] + k] == 1) {

          log_lik = log_lik + normal_lpdf(mu_j[Comp_Count[j] + k] | mu[1], sigma);

        } else if (base_fixed_efx==1 && Selector[Comp_Count[j] + k] == 1) {

          log_lik = log_lik;

        } else if (Selector[Comp_Count[j] + k] > 1) {

          log_lik = log_lik;

        }
      }
    }
  }
  if (base_fixed_efx==0 || fixed_efx==0) {
    log_lik = log_lik + prior_LPDF(sig_prior_dist, sigma, B);
  } else {
    log_lik = log_lik;
  }

  // contributions of beta and mu priors to loglikelihood
  log_lik = log_lik +
            beta_LPDF(meta_cont, meta_cat, beta_cont, beta_cat, X,
                      X_cat, mu_sd_prior, num_cats, num_x_cat) +
            normal_lpdf(mu | 0, mu_sd_prior);

  // contributions of data model to loglikelihood
  if (type == 0) {

    for (i in 1:AllArms) {
      if (Indicator[i] == 0) {
        log_lik = log_lik + normal_lpdf(Y[i] | (M[i, ] - N[i, ])*mu_j +
                                        X[i, ]*beta_cont + sum(Xbeta_cat[i, ]), Conjugate[i]);
      } else if (Indicator[i] == 1) {
        log_lik = log_lik + binomial_lpmf(to_int(Y[i]) | to_int(Conjugate[i]),
                                          1/(1 + exp( (-M[i, ] + N[i, ])*mu_j -
                                          X[i, ]*beta_cont + sum(Xbeta_cat[i, ]) )));
      }
    }

  } else if (type == 1) {

    for (i in 1:AllArms) {
      log_lik = log_lik + binomial_lpmf(to_int(Y[i]) | to_int(Conjugate[i]),
                          inv_logit( (M[i, ] - N[i, ])*mu_j +
                                    X[i, ]*beta_cont + sum(Xbeta_cat[i, ]) ));
    }

  } else if (type == 2) {

    for (i in 1:AllArms) {
      log_lik = log_lik + poisson_lpmf(to_int(Y[i]) |
                          exp( (M[i, ] - N[i, ])*mu_j +
                                X[i, ]*beta_cont + sum(Xbeta_cat[i, ]) + log(to_int(Conjugate[i])) ));
    }

  } else if (type == 3) {

    for (i in 1:AllArms) {
      log_lik = log_lik + neg_binomial_2_lpmf(to_int(Y[i]) |
                          exp( (M[i, ] - N[i, ])*mu_j + log(to_int(Conjugate[i])) +
                                  X[i, ]*beta_cont + sum(Xbeta_cat[i, ]) ),
                                              exp(Lbeta));
    }
    log_lik = log_lik + normal_lpdf(Lbeta | 0, mu_sd_prior);

  } else if (type == 4) {

    for (i in 1:AllArms) {
      log_lik = log_lik + binomial_lpmf(to_int(Y[i]) | to_int(Conjugate[i]),
                          inv_cloglog( (M[i, ] - N[i, ])*mu_j +
                                        X[i, ]*beta_cont + sum(Xbeta_cat[i, ]) ));
    }

  } else if (type == 5) {
    
    for (i in 1:AllArms) {
      for (k in 1:K) {
        log_lik = log_lik + Ord_Counts[i, k]*ordered_probit_lpmf(k |
        (M[i, ] - N[i, ])*mu_j + X[i, ]*beta_cont + sum(Xbeta_cat[i, ]),
        cuts);
      }
    }
    log_lik = log_lik + normal_lpdf(cuts | 0, mu_sd_prior);
    
  }


}
