functions {
  real biphasic_model(real r_a, real r_s, real r_l, real A_0, real beta, real rho, real time, real tau){
    return (time >= tau) * beta * (rho * ((exp(-r_s*(time-tau))-exp(-r_a*(time-tau))) / (r_a-r_s)) + (1-rho) * ((exp(-r_l*(time-tau))-exp(-r_a*(time-tau))) / (r_a-r_l)));
  }

  real biphasic_model_TSI(real r_a, real r_s, real r_l, real A_0, real beta, real rho, real alpha, real time){
    return A_0*exp(-r_l*(time + alpha)) + beta * (rho * ((exp(-r_s*(time + alpha))-exp(-r_a*(time + alpha))) / (r_a-r_s)) + (1-rho) * ((exp(-r_l*(time + alpha))-exp(-r_a*(time + alpha))) / (r_a-r_l)));
  }

  real lognormal_mu(real obs_mean, real sigma) {
    return log(obs_mean) - pow(sigma, 2)/2;
  }

  vector vlognormal_mu(vector obs_mean, real sigma) {
    return log(obs_mean) - pow(sigma, 2)/2;
  }
}


data {
  int<lower=0> HlyE_IgG_N; // number of total data points
  int<lower=0> HlyE_IgA_N; // number of total data points
  int<lower=0> LPS_IgG_N; // number of total data points
  int<lower=0> LPS_IgA_N; // number of total data points
  int<lower=0> K; // number of individuals
  int<lower=0> N_tau; // total number of exposures
  vector<lower=0>[HlyE_IgG_N] HlyE_IgG_y; // antibody data
  vector<lower=0>[HlyE_IgA_N] HlyE_IgA_y; // antibody data
  vector<lower=0>[LPS_IgG_N] LPS_IgG_y; // antibody data
  vector<lower=0>[LPS_IgA_N] LPS_IgA_y; // antibody data
  vector<lower=0>[HlyE_IgG_N] HlyE_IgG_times; // time points
  vector<lower=0>[HlyE_IgA_N] HlyE_IgA_times; // time points
  vector<lower=0>[LPS_IgG_N] LPS_IgG_times; // time points
  vector<lower=0>[LPS_IgA_N] LPS_IgA_times; // time points
  vector<lower=0>[N_tau] taus; // all exposure times
  array[K] int<lower=0> HlyE_IgG_size_data; // number of antibody and time points for each individual
  array[K] int<lower=0> HlyE_IgA_size_data; // number of antibody and time points for each individual
  array[K] int<lower=0> LPS_IgG_size_data; // number of antibody and time points for each individual
  array[K] int<lower=0> LPS_IgA_size_data; // number of antibody and time points for each individual
  array[K] int<lower=0> size_tau; // number of exposures for each individual
  int<lower=0> LLD_size;
  vector<lower=0>[LLD_size] LLD_times;
  vector<lower=0>[LLD_size] HlyE_IgG_LLD_ab; // limited longitudinal antibody titre
  vector<lower=0>[LLD_size] HlyE_IgA_LLD_ab; // limited longitudinal antibody titre
  vector<lower=0>[LLD_size] LPS_IgG_LLD_ab; // limited longitudinal antibody titre
  vector<lower=0>[LLD_size] LPS_IgA_LLD_ab; // limited longitudinal antibody titre

  // prior information
  real HlyE_IgG_dl_mean;
  real HlyE_IgG_dl_SD;
  real LPS_IgG_dl_mean;
  real LPS_IgG_dl_SD;
  real HlyE_IgA_dl_mean;
  real HlyE_IgA_dl_SD;
  real LPS_IgA_dl_mean;
  real LPS_IgA_dl_SD;

  real HlyE_IgG_A0_mean;
  real HlyE_IgG_A0_SD;
  real LPS_IgG_A0_mean;
  real LPS_IgG_A0_SD;
  real HlyE_IgA_A0_mean;
  real HlyE_IgA_A0_SD;
  real LPS_IgA_A0_mean;
  real LPS_IgA_A0_SD;

  real HlyE_IgG_beta_mean;
  real HlyE_IgG_beta_SD;
  real LPS_IgG_beta_mean;
  real LPS_IgG_beta_SD;
  real HlyE_IgA_beta_mean;
  real HlyE_IgA_beta_SD;
  real LPS_IgA_beta_mean;
  real LPS_IgA_beta_SD;
}


parameters {
  // individual-level parameters for longitudinal cohort
  vector<lower=0>[N_tau] HlyE_IgG_beta;
  vector<lower=0,upper=1>[K] HlyE_IgG_rho;
  vector<lower=1>[K] HlyE_IgG_d_a;
  vector<lower=1>[K] HlyE_IgG_d_l;
  vector<lower=1>[K] HlyE_IgG_d_s;
  vector<lower=0>[K] HlyE_IgG_A_0;

  vector<lower=0>[N_tau] LPS_IgG_beta;
  vector<lower=0,upper=1>[K] LPS_IgG_rho;
  vector<lower=1>[K] LPS_IgG_d_a;
  vector<lower=1>[K] LPS_IgG_d_l;
  vector<lower=1>[K] LPS_IgG_d_s;
  vector<lower=0>[K] LPS_IgG_A_0;

  vector<lower=0>[N_tau] HlyE_IgA_beta;
  vector<lower=0,upper=1>[K] HlyE_IgA_rho;
  vector<lower=1>[K] HlyE_IgA_d_a;
  vector<lower=1>[K] HlyE_IgA_d_l;
  vector<lower=1>[K] HlyE_IgA_d_s;
  vector<lower=0>[K] HlyE_IgA_A_0;

  vector<lower=0>[N_tau] LPS_IgA_beta;
  vector<lower=0,upper=1>[K] LPS_IgA_rho;
  vector<lower=1>[K] LPS_IgA_d_a;
  vector<lower=1>[K] LPS_IgA_d_l;
  vector<lower=1>[K] LPS_IgA_d_s;
  vector<lower=0>[K] LPS_IgA_A_0;

  // individual-level parameters for longitudinal cohort
  real<lower=0> HlyE_IgG_beta_TSI;
  real<lower=0,upper=1> HlyE_IgG_rho_TSI;
  real<lower=1> HlyE_IgG_d_a_TSI;
  real<lower=1> HlyE_IgG_d_l_TSI;
  real<lower=1> HlyE_IgG_d_s_TSI;
  real<lower=0> HlyE_IgG_A_0_TSI;

  real<lower=0> LPS_IgG_beta_TSI;
  real<lower=0,upper=1> LPS_IgG_rho_TSI;
  real<lower=1> LPS_IgG_d_a_TSI;
  real<lower=1> LPS_IgG_d_l_TSI;
  real<lower=1> LPS_IgG_d_s_TSI;
  real<lower=0> LPS_IgG_A_0_TSI;

  real<lower=0> HlyE_IgA_beta_TSI;
  real<lower=0,upper=1> HlyE_IgA_rho_TSI;
  real<lower=1> HlyE_IgA_d_a_TSI;
  real<lower=1> HlyE_IgA_d_l_TSI;
  real<lower=1> HlyE_IgA_d_s_TSI;
  real<lower=0> HlyE_IgA_A_0_TSI;

  real<lower=0> LPS_IgA_beta_TSI;
  real<lower=0,upper=1> LPS_IgA_rho_TSI;
  real<lower=1> LPS_IgA_d_a_TSI;
  real<lower=1> LPS_IgA_d_l_TSI;
  real<lower=1> LPS_IgA_d_s_TSI;
  real<lower=0> LPS_IgA_A_0_TSI;

  // parameter for TSI
  real<lower=14,upper=730> alpha;

  // population-level parameters
  real<lower=0> HlyE_IgG_beta_mu;
  real<lower=0,upper=1> HlyE_IgG_rho_mu;
  real<lower=1> HlyE_IgG_da_mu;
  real<lower=1> HlyE_IgG_dl_mu;
  real<lower=1> HlyE_IgG_ds_mu;
  real<lower=0> HlyE_IgG_A0_mu;

  real<lower=0> HlyE_IgG_beta_sd;
  real<lower=0> HlyE_IgG_rho_sd;
  real<lower=0> HlyE_IgG_da_sd;
  real<lower=0> HlyE_IgG_dl_sd;
  real<lower=0> HlyE_IgG_ds_sd;
  real<lower=0> HlyE_IgG_A0_sd;

  real<lower=0> LPS_IgG_beta_mu;
  real<lower=0,upper=1> LPS_IgG_rho_mu;
  real<lower=1> LPS_IgG_da_mu;
  real<lower=1> LPS_IgG_dl_mu;
  real<lower=1> LPS_IgG_ds_mu;
  real<lower=0> LPS_IgG_A0_mu;

  real<lower=0> LPS_IgG_beta_sd;
  real<lower=0> LPS_IgG_rho_sd;
  real<lower=0> LPS_IgG_da_sd;
  real<lower=0> LPS_IgG_dl_sd;
  real<lower=0> LPS_IgG_ds_sd;
  real<lower=0> LPS_IgG_A0_sd;

  real<lower=0> HlyE_IgA_beta_mu;
  real<lower=0,upper=1> HlyE_IgA_rho_mu;
  real<lower=1> HlyE_IgA_da_mu;
  real<lower=1> HlyE_IgA_dl_mu;
  real<lower=1> HlyE_IgA_ds_mu;
  real<lower=0> HlyE_IgA_A0_mu;

  real<lower=0> HlyE_IgA_beta_sd;
  real<lower=0> HlyE_IgA_rho_sd;
  real<lower=0> HlyE_IgA_da_sd;
  real<lower=0> HlyE_IgA_dl_sd;
  real<lower=0> HlyE_IgA_ds_sd;
  real<lower=0> HlyE_IgA_A0_sd;

  real<lower=0> LPS_IgA_beta_mu;
  real<lower=0,upper=1> LPS_IgA_rho_mu;
  real<lower=1> LPS_IgA_da_mu;
  real<lower=1> LPS_IgA_dl_mu;
  real<lower=1> LPS_IgA_ds_mu;
  real<lower=0> LPS_IgA_A0_mu;

  real<lower=0> LPS_IgA_beta_sd;
  real<lower=0> LPS_IgA_rho_sd;
  real<lower=0> LPS_IgA_da_sd;
  real<lower=0> LPS_IgA_dl_sd;
  real<lower=0> LPS_IgA_ds_sd;
  real<lower=0> LPS_IgA_A0_sd;

  // measurement error
  real<lower=0> log_sd;
}


transformed parameters {
  vector<lower=0>[K] HlyE_IgG_r_a;
  vector<lower=0>[K] HlyE_IgG_r_l;
  vector<lower=0>[K] HlyE_IgG_r_s;

  vector<lower=0>[K] LPS_IgG_r_a;
  vector<lower=0>[K] LPS_IgG_r_l;
  vector<lower=0>[K] LPS_IgG_r_s;

  vector<lower=0>[K] HlyE_IgA_r_a;
  vector<lower=0>[K] HlyE_IgA_r_l;
  vector<lower=0>[K] HlyE_IgA_r_s;

  vector<lower=0>[K] LPS_IgA_r_a;
  vector<lower=0>[K] LPS_IgA_r_l;
  vector<lower=0>[K] LPS_IgA_r_s;

  real<lower=0> HlyE_IgG_r_a_TSI;
  real<lower=0> HlyE_IgG_r_l_TSI;
  real<lower=0> HlyE_IgG_r_s_TSI;

  real<lower=0> LPS_IgG_r_a_TSI;
  real<lower=0> LPS_IgG_r_l_TSI;
  real<lower=0> LPS_IgG_r_s_TSI;

  real<lower=0> HlyE_IgA_r_a_TSI;
  real<lower=0> HlyE_IgA_r_l_TSI;
  real<lower=0> HlyE_IgA_r_s_TSI;

  real<lower=0> LPS_IgA_r_a_TSI;
  real<lower=0> LPS_IgA_r_l_TSI;
  real<lower=0> LPS_IgA_r_s_TSI;

  HlyE_IgG_r_a = log(2)./HlyE_IgG_d_a;
  HlyE_IgG_r_s = log(2)./HlyE_IgG_d_s;
  HlyE_IgG_r_l = log(2)./HlyE_IgG_d_l;

  LPS_IgG_r_a = log(2)./LPS_IgG_d_a;
  LPS_IgG_r_s = log(2)./LPS_IgG_d_s;
  LPS_IgG_r_l = log(2)./LPS_IgG_d_l;

  HlyE_IgA_r_a = log(2)./HlyE_IgA_d_a;
  HlyE_IgA_r_s = log(2)./HlyE_IgA_d_s;
  HlyE_IgA_r_l = log(2)./HlyE_IgA_d_l;

  LPS_IgA_r_a = log(2)./LPS_IgA_d_a;
  LPS_IgA_r_s = log(2)./LPS_IgA_d_s;
  LPS_IgA_r_l = log(2)./LPS_IgA_d_l;

  HlyE_IgG_r_a_TSI = log(2)/HlyE_IgG_d_a_TSI;
  HlyE_IgG_r_s_TSI = log(2)/HlyE_IgG_d_s_TSI;
  HlyE_IgG_r_l_TSI = log(2)/HlyE_IgG_d_l_TSI;

  LPS_IgG_r_a_TSI = log(2)/LPS_IgG_d_a_TSI;
  LPS_IgG_r_s_TSI = log(2)/LPS_IgG_d_s_TSI;
  LPS_IgG_r_l_TSI = log(2)/LPS_IgG_d_l_TSI;

  HlyE_IgA_r_a_TSI = log(2)/HlyE_IgA_d_a_TSI;
  HlyE_IgA_r_s_TSI = log(2)/HlyE_IgA_d_s_TSI;
  HlyE_IgA_r_l_TSI = log(2)/HlyE_IgA_d_l_TSI;

  LPS_IgA_r_a_TSI = log(2)/LPS_IgA_d_a_TSI;
  LPS_IgA_r_s_TSI = log(2)/LPS_IgA_d_s_TSI;
  LPS_IgA_r_l_TSI = log(2)/LPS_IgA_d_l_TSI;
}


model {
  // alpha ~ normal(100, 200) T[14, 730];
  // alpha ~ gamma(2, 0.015) T[14, 730];

  // individual-level priors for longitudinal cohort
  HlyE_IgG_rho_TSI ~ lognormal(lognormal_mu(HlyE_IgG_rho_mu, HlyE_IgG_rho_sd), HlyE_IgG_rho_sd) T[0,1];
  HlyE_IgG_d_l_TSI ~ lognormal(lognormal_mu(HlyE_IgG_dl_mu, HlyE_IgG_dl_sd), HlyE_IgG_dl_sd);
  HlyE_IgG_d_a_TSI ~ lognormal(lognormal_mu(HlyE_IgG_da_mu, HlyE_IgG_da_sd), HlyE_IgG_da_sd);
  HlyE_IgG_d_s_TSI ~ lognormal(lognormal_mu(HlyE_IgG_ds_mu, HlyE_IgG_ds_sd), HlyE_IgG_ds_sd);
  HlyE_IgG_beta_TSI ~ lognormal(lognormal_mu(HlyE_IgG_beta_mu, HlyE_IgG_beta_sd), HlyE_IgG_beta_sd);
  HlyE_IgG_A_0_TSI ~ lognormal(lognormal_mu(HlyE_IgG_A0_mu, HlyE_IgG_A0_sd), HlyE_IgG_A0_sd);

  LPS_IgG_rho_TSI ~ lognormal(lognormal_mu(LPS_IgG_rho_mu, LPS_IgG_rho_sd), LPS_IgG_rho_sd) T[0,1];
  LPS_IgG_d_l_TSI ~ lognormal(lognormal_mu(LPS_IgG_dl_mu, LPS_IgG_dl_sd), LPS_IgG_dl_sd);
  LPS_IgG_d_a_TSI ~ lognormal(lognormal_mu(LPS_IgG_da_mu, LPS_IgG_da_sd), LPS_IgG_da_sd);
  LPS_IgG_d_s_TSI ~ lognormal(lognormal_mu(LPS_IgG_ds_mu, LPS_IgG_ds_sd), LPS_IgG_ds_sd);
  LPS_IgG_beta_TSI ~ lognormal(lognormal_mu(LPS_IgG_beta_mu, LPS_IgG_beta_sd), LPS_IgG_beta_sd);
  LPS_IgG_A_0_TSI ~ lognormal(lognormal_mu(LPS_IgG_A0_mu, LPS_IgG_A0_sd), LPS_IgG_A0_sd);

  HlyE_IgA_rho_TSI ~ lognormal(lognormal_mu(HlyE_IgA_rho_mu, HlyE_IgA_rho_sd), HlyE_IgA_rho_sd) T[0,1];
  HlyE_IgA_d_l_TSI ~ lognormal(lognormal_mu(HlyE_IgA_dl_mu, HlyE_IgA_dl_sd), HlyE_IgA_dl_sd);
  HlyE_IgA_d_a_TSI ~ lognormal(lognormal_mu(HlyE_IgA_da_mu, HlyE_IgA_da_sd), HlyE_IgA_da_sd);
  HlyE_IgA_d_s_TSI ~ lognormal(lognormal_mu(HlyE_IgA_ds_mu, HlyE_IgA_ds_sd), HlyE_IgA_ds_sd);
  HlyE_IgA_beta_TSI ~ lognormal(lognormal_mu(HlyE_IgA_beta_mu, HlyE_IgA_beta_sd), HlyE_IgA_beta_sd);
  HlyE_IgA_A_0_TSI ~ lognormal(lognormal_mu(HlyE_IgA_A0_mu, HlyE_IgA_A0_sd), HlyE_IgA_A0_sd);

  LPS_IgA_rho_TSI ~ lognormal(lognormal_mu(LPS_IgA_rho_mu, LPS_IgA_rho_sd), LPS_IgA_rho_sd) T[0,1];
  LPS_IgA_d_l_TSI ~ lognormal(lognormal_mu(LPS_IgA_dl_mu, LPS_IgA_dl_sd), LPS_IgA_dl_sd);
  LPS_IgA_d_a_TSI ~ lognormal(lognormal_mu(LPS_IgA_da_mu, LPS_IgA_da_sd), LPS_IgA_da_sd);
  LPS_IgA_d_s_TSI ~ lognormal(lognormal_mu(LPS_IgA_ds_mu, LPS_IgA_ds_sd), LPS_IgA_ds_sd);
  LPS_IgA_beta_TSI ~ lognormal(lognormal_mu(LPS_IgA_beta_mu, LPS_IgA_beta_sd), LPS_IgA_beta_sd);
  LPS_IgA_A_0_TSI ~ lognormal(lognormal_mu(LPS_IgA_A0_mu, LPS_IgA_A0_sd), LPS_IgA_A0_sd);

  // individual-level priors for longitudinal cohort
  HlyE_IgG_rho ~ lognormal(lognormal_mu(HlyE_IgG_rho_mu, HlyE_IgG_rho_sd), HlyE_IgG_rho_sd) T[0,1];
  HlyE_IgG_d_l ~ lognormal(lognormal_mu(HlyE_IgG_dl_mu, HlyE_IgG_dl_sd), HlyE_IgG_dl_sd);
  HlyE_IgG_d_a ~ lognormal(lognormal_mu(HlyE_IgG_da_mu, HlyE_IgG_da_sd), HlyE_IgG_da_sd);
  HlyE_IgG_d_s ~ lognormal(lognormal_mu(HlyE_IgG_ds_mu, HlyE_IgG_ds_sd), HlyE_IgG_ds_sd);
  HlyE_IgG_beta ~ lognormal(lognormal_mu(HlyE_IgG_beta_mu, HlyE_IgG_beta_sd), HlyE_IgG_beta_sd);
  HlyE_IgG_A_0 ~ lognormal(lognormal_mu(HlyE_IgG_A0_mu, HlyE_IgG_A0_sd), HlyE_IgG_A0_sd);

  LPS_IgG_rho ~ lognormal(lognormal_mu(LPS_IgG_rho_mu, LPS_IgG_rho_sd), LPS_IgG_rho_sd) T[0,1];
  LPS_IgG_d_l ~ lognormal(lognormal_mu(LPS_IgG_dl_mu, LPS_IgG_dl_sd), LPS_IgG_dl_sd);
  LPS_IgG_d_a ~ lognormal(lognormal_mu(LPS_IgG_da_mu, LPS_IgG_da_sd), LPS_IgG_da_sd);
  LPS_IgG_d_s ~ lognormal(lognormal_mu(LPS_IgG_ds_mu, LPS_IgG_ds_sd), LPS_IgG_ds_sd);
  LPS_IgG_beta ~ lognormal(lognormal_mu(LPS_IgG_beta_mu, LPS_IgG_beta_sd), LPS_IgG_beta_sd);
  LPS_IgG_A_0 ~ lognormal(lognormal_mu(LPS_IgG_A0_mu, LPS_IgG_A0_sd), LPS_IgG_A0_sd);

  HlyE_IgA_rho ~ lognormal(lognormal_mu(HlyE_IgA_rho_mu, HlyE_IgA_rho_sd), HlyE_IgA_rho_sd) T[0,1];
  HlyE_IgA_d_l ~ lognormal(lognormal_mu(HlyE_IgA_dl_mu, HlyE_IgA_dl_sd), HlyE_IgA_dl_sd);
  HlyE_IgA_d_a ~ lognormal(lognormal_mu(HlyE_IgA_da_mu, HlyE_IgA_da_sd), HlyE_IgA_da_sd);
  HlyE_IgA_d_s ~ lognormal(lognormal_mu(HlyE_IgA_ds_mu, HlyE_IgA_ds_sd), HlyE_IgA_ds_sd);
  HlyE_IgA_beta ~ lognormal(lognormal_mu(HlyE_IgA_beta_mu, HlyE_IgA_beta_sd), HlyE_IgA_beta_sd);
  HlyE_IgA_A_0 ~ lognormal(lognormal_mu(HlyE_IgA_A0_mu, HlyE_IgA_A0_sd), HlyE_IgA_A0_sd);

  LPS_IgA_rho ~ lognormal(lognormal_mu(LPS_IgA_rho_mu, LPS_IgA_rho_sd), LPS_IgA_rho_sd) T[0,1];
  LPS_IgA_d_l ~ lognormal(lognormal_mu(LPS_IgA_dl_mu, LPS_IgA_dl_sd), LPS_IgA_dl_sd);
  LPS_IgA_d_a ~ lognormal(lognormal_mu(LPS_IgA_da_mu, LPS_IgA_da_sd), LPS_IgA_da_sd);
  LPS_IgA_d_s ~ lognormal(lognormal_mu(LPS_IgA_ds_mu, LPS_IgA_ds_sd), LPS_IgA_ds_sd);
  LPS_IgA_beta ~ lognormal(lognormal_mu(LPS_IgA_beta_mu, LPS_IgA_beta_sd), LPS_IgA_beta_sd);
  LPS_IgA_A_0 ~ lognormal(lognormal_mu(LPS_IgA_A0_mu, LPS_IgA_A0_sd), LPS_IgA_A0_sd);

  // hyperpriors
  HlyE_IgG_rho_mu ~ beta(8, 2);
  HlyE_IgG_dl_mu ~ lognormal(lognormal_mu(HlyE_IgG_dl_mean, HlyE_IgG_dl_SD), HlyE_IgG_dl_SD);
  HlyE_IgG_da_mu ~ lognormal(lognormal_mu(21, 0.1), 0.1);
  HlyE_IgG_ds_mu ~ lognormal(lognormal_mu(3.5, 0.25), 0.25);
  HlyE_IgG_beta_mu ~ lognormal(lognormal_mu(HlyE_IgG_beta_mean, HlyE_IgG_beta_SD), HlyE_IgG_beta_SD);
  HlyE_IgG_A0_mu ~ lognormal(lognormal_mu(HlyE_IgG_A0_mean, HlyE_IgG_A0_SD), HlyE_IgG_A0_SD);

  HlyE_IgG_rho_sd ~ lognormal(-0.5, 0.5);
  HlyE_IgG_dl_sd ~ lognormal(-0.5, 0.5);
  HlyE_IgG_da_sd ~ lognormal(-0.5, 0.5);
  HlyE_IgG_ds_sd ~ lognormal(-0.5, 0.5);
  HlyE_IgG_beta_sd ~ lognormal(-0.5, 0.5);
  HlyE_IgG_A0_sd ~ lognormal(-0.5, 0.5);

  LPS_IgG_rho_mu ~ beta(8, 2);
  LPS_IgG_dl_mu ~ lognormal(lognormal_mu(LPS_IgG_dl_mean, LPS_IgG_dl_SD), LPS_IgG_dl_SD);
  LPS_IgG_da_mu ~ lognormal(lognormal_mu(21, 0.1), 0.1);
  LPS_IgG_ds_mu ~ lognormal(lognormal_mu(3.5, 0.25), 0.25);
  LPS_IgG_beta_mu ~ lognormal(lognormal_mu(LPS_IgG_beta_mean, LPS_IgG_beta_SD), LPS_IgG_beta_SD);
  LPS_IgG_A0_mu ~ lognormal(lognormal_mu(LPS_IgG_A0_mean, LPS_IgG_A0_SD), LPS_IgG_A0_SD);

  LPS_IgG_rho_sd ~ lognormal(-0.5, 0.5);
  LPS_IgG_dl_sd ~ lognormal(-0.5, 0.5);
  LPS_IgG_da_sd ~ lognormal(-0.5, 0.5);
  LPS_IgG_ds_sd ~ lognormal(-0.5, 0.5);
  LPS_IgG_beta_sd ~ lognormal(-0.5, 0.5);
  LPS_IgG_A0_sd ~ lognormal(-0.5, 0.5);

  HlyE_IgA_rho_mu ~ beta(8, 2);
  HlyE_IgA_dl_mu ~ lognormal(lognormal_mu(HlyE_IgA_dl_mean, HlyE_IgA_dl_SD), HlyE_IgA_dl_SD);
  HlyE_IgA_da_mu ~ lognormal(lognormal_mu(6, 0.2), 0.2);
  HlyE_IgA_ds_mu ~ lognormal(lognormal_mu(3.5, 0.25), 0.25);
  HlyE_IgA_beta_mu ~ lognormal(lognormal_mu(HlyE_IgA_beta_mean, HlyE_IgA_beta_SD), HlyE_IgA_beta_SD);
  HlyE_IgA_A0_mu ~ lognormal(lognormal_mu(HlyE_IgA_A0_mean, HlyE_IgA_A0_SD), HlyE_IgA_A0_SD);

  HlyE_IgA_rho_sd ~ lognormal(-0.5, 0.5);
  HlyE_IgA_dl_sd ~ lognormal(-0.5, 0.5);
  HlyE_IgA_da_sd ~ lognormal(-0.5, 0.5);
  HlyE_IgA_ds_sd ~ lognormal(-0.5, 0.5);
  HlyE_IgA_beta_sd ~ lognormal(-0.5, 0.5);
  HlyE_IgA_A0_sd ~ lognormal(-0.5, 0.5);

  LPS_IgA_rho_mu ~ beta(8, 2);
  LPS_IgA_dl_mu ~ lognormal(lognormal_mu(LPS_IgA_dl_mean, LPS_IgA_dl_SD), LPS_IgA_dl_SD);
  LPS_IgA_da_mu ~ lognormal(lognormal_mu(6, 0.2), 0.2);
  LPS_IgA_ds_mu ~ lognormal(lognormal_mu(3.5, 0.25), 0.25);
  LPS_IgA_beta_mu ~ lognormal(lognormal_mu(LPS_IgA_beta_mean, LPS_IgA_beta_SD), LPS_IgA_beta_SD);
  LPS_IgA_A0_mu ~ lognormal(lognormal_mu(LPS_IgA_A0_mean, LPS_IgA_A0_SD), LPS_IgA_A0_SD);

  LPS_IgA_rho_sd ~ lognormal(-0.5, 0.5);
  LPS_IgA_dl_sd ~ lognormal(-0.5, 0.5);
  LPS_IgA_da_sd ~ lognormal(-0.5, 0.5);
  LPS_IgA_ds_sd ~ lognormal(-0.5, 0.5);
  LPS_IgA_beta_sd ~ lognormal(-0.5, 0.5);
  LPS_IgA_A0_sd ~ lognormal(-0.5, 0.5);

  // measurement error
  log_sd ~ lognormal(-0.5, 0.5);

  for (i in 1:K) { // for each individual
    vector[HlyE_IgG_size_data[i]] HlyE_IgG_time_seg = segment(HlyE_IgG_times, sum(HlyE_IgG_size_data[:i-1])+1, HlyE_IgG_size_data[i]);
    vector[HlyE_IgA_size_data[i]] HlyE_IgA_time_seg = segment(HlyE_IgA_times, sum(HlyE_IgA_size_data[:i-1])+1, HlyE_IgA_size_data[i]);
    vector[LPS_IgG_size_data[i]] LPS_IgG_time_seg = segment(LPS_IgG_times, sum(LPS_IgG_size_data[:i-1])+1, LPS_IgG_size_data[i]);
    vector[LPS_IgA_size_data[i]] LPS_IgA_time_seg = segment(LPS_IgA_times, sum(LPS_IgA_size_data[:i-1])+1, LPS_IgA_size_data[i]);

    vector[HlyE_IgG_size_data[i]] HlyE_IgG_pred_ab = HlyE_IgG_A_0[i]*exp(-HlyE_IgG_r_l[i]*HlyE_IgG_time_seg);
    vector[LPS_IgG_size_data[i]] LPS_IgG_pred_ab = LPS_IgG_A_0[i]*exp(-LPS_IgG_r_l[i]*LPS_IgG_time_seg);
    vector[HlyE_IgA_size_data[i]] HlyE_IgA_pred_ab = HlyE_IgA_A_0[i]*exp(-HlyE_IgA_r_l[i]*HlyE_IgA_time_seg);
    vector[LPS_IgA_size_data[i]] LPS_IgA_pred_ab = LPS_IgA_A_0[i]*exp(-LPS_IgA_r_l[i]*LPS_IgA_time_seg);

    for (j in 1:num_elements(HlyE_IgG_time_seg)) { // loop through each time point
      HlyE_IgG_pred_ab[j] += biphasic_model(HlyE_IgG_r_a[i], HlyE_IgG_r_s[i], HlyE_IgG_r_l[i], HlyE_IgG_A_0[i], HlyE_IgG_beta[i], HlyE_IgG_rho[i], HlyE_IgG_time_seg[j], taus[i]);
    }
    for (j in 1:num_elements(HlyE_IgA_time_seg)) { // loop through each time point
      HlyE_IgA_pred_ab[j] += biphasic_model(HlyE_IgA_r_a[i], HlyE_IgA_r_s[i], HlyE_IgA_r_l[i], HlyE_IgA_A_0[i], HlyE_IgA_beta[i], HlyE_IgA_rho[i], HlyE_IgA_time_seg[j], taus[i]);
    }
    for (j in 1:num_elements(LPS_IgG_time_seg)) { // loop through each time point
      LPS_IgG_pred_ab[j] += biphasic_model(LPS_IgG_r_a[i], LPS_IgG_r_s[i], LPS_IgG_r_l[i], LPS_IgG_A_0[i], LPS_IgG_beta[i], LPS_IgG_rho[i], LPS_IgG_time_seg[j], taus[i]);
    }
    for (j in 1:num_elements(LPS_IgA_time_seg)) { // loop through each time point
      LPS_IgA_pred_ab[j] += biphasic_model(LPS_IgA_r_a[i], LPS_IgA_r_s[i], LPS_IgA_r_l[i], LPS_IgA_A_0[i], LPS_IgA_beta[i], LPS_IgA_rho[i], LPS_IgA_time_seg[j], taus[i]);
    }
    segment(HlyE_IgG_y, sum(HlyE_IgG_size_data[:i-1])+1, HlyE_IgG_size_data[i]) ~ lognormal(vlognormal_mu(HlyE_IgG_pred_ab, log_sd), log_sd);
    segment(LPS_IgG_y, sum(LPS_IgG_size_data[:i-1])+1, LPS_IgG_size_data[i]) ~ lognormal(vlognormal_mu(LPS_IgG_pred_ab, log_sd), log_sd);
    segment(HlyE_IgA_y, sum(HlyE_IgA_size_data[:i-1])+1, HlyE_IgA_size_data[i]) ~ lognormal(vlognormal_mu(HlyE_IgA_pred_ab, log_sd), log_sd);
    segment(LPS_IgA_y, sum(LPS_IgA_size_data[:i-1])+1, LPS_IgA_size_data[i]) ~ lognormal(vlognormal_mu(LPS_IgA_pred_ab, log_sd), log_sd);
  }
  vector[LLD_size] HlyE_IgG_pred_LLD;
  vector[LLD_size] HlyE_IgA_pred_LLD;
  vector[LLD_size] LPS_IgG_pred_LLD;
  vector[LLD_size] LPS_IgA_pred_LLD;

  for (n in 1:LLD_size) {
    HlyE_IgG_pred_LLD[n] = biphasic_model_TSI(HlyE_IgG_r_a_TSI, HlyE_IgG_r_s_TSI, HlyE_IgG_r_l_TSI, HlyE_IgG_A_0_TSI, HlyE_IgG_beta_TSI, HlyE_IgG_rho_TSI, alpha, LLD_times[n]);
    HlyE_IgA_pred_LLD[n] = biphasic_model_TSI(HlyE_IgA_r_a_TSI, HlyE_IgA_r_s_TSI, HlyE_IgA_r_l_TSI, HlyE_IgA_A_0_TSI, HlyE_IgA_beta_TSI, HlyE_IgA_rho_TSI, alpha, LLD_times[n]);
    LPS_IgG_pred_LLD[n] = biphasic_model_TSI(LPS_IgG_r_a_TSI, LPS_IgG_r_s_TSI, LPS_IgG_r_l_TSI, LPS_IgG_A_0_TSI, LPS_IgG_beta_TSI, LPS_IgG_rho_TSI, alpha, LLD_times[n]);
    LPS_IgA_pred_LLD[n] = biphasic_model_TSI(LPS_IgA_r_a_TSI, LPS_IgA_r_s_TSI, LPS_IgA_r_l_TSI, LPS_IgA_A_0_TSI, LPS_IgA_beta_TSI, LPS_IgA_rho_TSI, alpha, LLD_times[n]);
  }
  HlyE_IgG_LLD_ab ~ lognormal(vlognormal_mu(HlyE_IgG_pred_LLD, log_sd), log_sd);
  HlyE_IgA_LLD_ab ~ lognormal(vlognormal_mu(HlyE_IgA_pred_LLD, log_sd), log_sd);
  LPS_IgG_LLD_ab ~ lognormal(vlognormal_mu(LPS_IgG_pred_LLD, log_sd), log_sd);
  LPS_IgA_LLD_ab ~ lognormal(vlognormal_mu(LPS_IgA_pred_LLD, log_sd), log_sd);
}


generated quantities {
  vector<lower=0>[LLD_size] pred_TSI;

  pred_TSI = LLD_times + alpha;
}




