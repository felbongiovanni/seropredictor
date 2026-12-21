functions {
  real biphasic_model(real r_a, real r_s, real r_l, real A_0, real beta, real rho, real time, real tau){
    return (time >= tau) * beta * (rho * ((exp(-r_s*(time-tau))-exp(-r_a*(time-tau))) / (r_a-r_s)) + (1-rho) * ((exp(-r_l*(time-tau))-exp(-r_a*(time-tau))) / (r_a-r_l)));
  }

  real biphasic_model_TSI(real r_a, real r_s, real r_l, real A_0, real beta, real rho, real alpha, real time){
    return A_0*exp(-r_l*(time + alpha)) + beta * (rho * ((exp(-r_s*(time + alpha))-exp(-r_a*(time + alpha))) / (r_a-r_s)) + (1-rho) * ((exp(-r_l*(time + alpha))-exp(-r_a*(time + alpha))) / (r_a-r_l)));
  }

  vector vgamma_shape(vector mean_ab, real beta) {
    return mean_ab*beta;
  }

  real gamma_shape(real mean_ab, real beta) {
    return mean_ab*beta;
  }

  real lognormal_mu(real obs_mean, real sigma) {
    return log(obs_mean) - pow(sigma, 2)/2;
  }
}


data {
  int<lower=0> N; // number of total data points
  int<lower=0> K; // number of individuals
  int<lower=0> N_tau; // total number of exposures
  vector<lower=0>[N] A1_y; // antigen 1 antibody data
  vector<lower=0>[N] A2_y; // antigen 2 antibody data
  vector<lower=0>[N] A3_y; // antigen 3 antibody data
  vector<lower=0>[N] A4_y; // antigen 4 antibody data
  vector<lower=0>[N] A5_y; // antigen 5 antibody data
  vector<lower=0>[N] times; // time points
  vector<lower=0>[N_tau] taus; // all exposure times
  array[K] int<lower=0> size_data; // number of antibody and time points for each individual
  array[K] int<lower=0> size_tau; // number of exposures for each individual

  int<lower=0> LLD_N; // number of samples for all individuals to estimate TSI for
  int<lower=0> N_ind_TSI; // number of individuals to estimate TSI for
  array[N_ind_TSI] int<lower=0> LLD_size_data; // number of sample points per individual
  vector<lower=0>[LLD_N] LLD_times; // sample times used to estimate TSI
  vector<lower=0>[LLD_N] A1_LLD_ab; // antigen 1 limited longitudinal antibody titre
  vector<lower=0>[LLD_N] A2_LLD_ab; // antigen 2 limited longitudinal antibody titre
  vector<lower=0>[LLD_N] A3_LLD_ab; // antigen 3 limited longitudinal antibody titre
  vector<lower=0>[LLD_N] A4_LLD_ab; // antigen 4 limited longitudinal antibody titre
  vector<lower=0>[LLD_N] A5_LLD_ab; // antigen 5 limited longitudinal antibody titre

  // prior information
  real A1_dl_mean;
  real A1_dl_SD;
  real A2_dl_mean;
  real A2_dl_SD;
  real A3_dl_mean;
  real A3_dl_SD;
  real A4_dl_mean;
  real A4_dl_SD;
  real A5_dl_mean;
  real A5_dl_SD;

  real A1_A0_mean;
  real A1_A0_SD;
  real A2_A0_mean;
  real A2_A0_SD;
  real A3_A0_mean;
  real A3_A0_SD;
  real A4_A0_mean;
  real A4_A0_SD;
  real A5_A0_mean;
  real A5_A0_SD;

  real A1_beta_mean;
  real A1_beta_SD;
  real A2_beta_mean;
  real A2_beta_SD;
  real A3_beta_mean;
  real A3_beta_SD;
  real A4_beta_mean;
  real A4_beta_SD;
  real A5_beta_mean;
  real A5_beta_SD;
}


parameters {
  // individual-level parameters for longitudinal cohort
  // antigen 1
  vector<lower=0>[N_tau] A1_beta;
  vector<lower=0,upper=1>[K] A1_rho;
  vector<lower=1>[K] A1_d_a;
  vector<lower=1>[K] A1_d_l;
  vector<lower=1>[K] A1_d_s;
  vector<lower=0>[K] A1_A_0;

  // antigen 2
  vector<lower=0>[N_tau] A2_beta;
  vector<lower=0,upper=1>[K] A2_rho;
  vector<lower=1>[K] A2_d_a;
  vector<lower=1>[K] A2_d_l;
  vector<lower=1>[K] A2_d_s;
  vector<lower=0>[K] A2_A_0;

  // antigen 3
  vector<lower=0>[N_tau] A3_beta;
  vector<lower=0,upper=1>[K] A3_rho;
  vector<lower=1>[K] A3_d_a;
  vector<lower=1>[K] A3_d_l;
  vector<lower=1>[K] A3_d_s;
  vector<lower=0>[K] A3_A_0;

  // antigen 4
  vector<lower=0>[N_tau] A4_beta;
  vector<lower=0,upper=1>[K] A4_rho;
  vector<lower=1>[K] A4_d_a;
  vector<lower=1>[K] A4_d_l;
  vector<lower=1>[K] A4_d_s;
  vector<lower=0>[K] A4_A_0;

  // antigen 5
  vector<lower=0>[N_tau] A5_beta;
  vector<lower=0,upper=1>[K] A5_rho;
  vector<lower=1>[K] A5_d_a;
  vector<lower=1>[K] A5_d_l;
  vector<lower=1>[K] A5_d_s;
  vector<lower=0>[K] A5_A_0;

  // individual-level parameters for individual estimating TSI for
  // antigen 1
  vector<lower=0>[N_ind_TSI] A1_beta_TSI;
  vector<lower=0,upper=1>[N_ind_TSI] A1_rho_TSI;
  vector<lower=1>[N_ind_TSI] A1_d_a_TSI;
  vector<lower=1>[N_ind_TSI] A1_d_l_TSI;
  vector<lower=1>[N_ind_TSI] A1_d_s_TSI;
  vector<lower=0>[N_ind_TSI] A1_A_0_TSI;

  // antigen 2
  vector<lower=0>[N_ind_TSI] A2_beta_TSI;
  vector<lower=0,upper=1>[N_ind_TSI] A2_rho_TSI;
  vector<lower=1>[N_ind_TSI] A2_d_a_TSI;
  vector<lower=1>[N_ind_TSI] A2_d_l_TSI;
  vector<lower=1>[N_ind_TSI] A2_d_s_TSI;
  vector<lower=0>[N_ind_TSI] A2_A_0_TSI;

  // antigen 3
  vector<lower=0>[N_ind_TSI] A3_beta_TSI;
  vector<lower=0,upper=1>[N_ind_TSI] A3_rho_TSI;
  vector<lower=1>[N_ind_TSI] A3_d_a_TSI;
  vector<lower=1>[N_ind_TSI] A3_d_l_TSI;
  vector<lower=1>[N_ind_TSI] A3_d_s_TSI;
  vector<lower=0>[N_ind_TSI] A3_A_0_TSI;

  // antigen 4
  vector<lower=0>[N_ind_TSI] A4_beta_TSI;
  vector<lower=0,upper=1>[N_ind_TSI] A4_rho_TSI;
  vector<lower=1>[N_ind_TSI] A4_d_a_TSI;
  vector<lower=1>[N_ind_TSI] A4_d_l_TSI;
  vector<lower=1>[N_ind_TSI] A4_d_s_TSI;
  vector<lower=0>[N_ind_TSI] A4_A_0_TSI;

  // antigen 5
  vector<lower=0>[N_ind_TSI] A5_beta_TSI;
  vector<lower=0,upper=1>[N_ind_TSI] A5_rho_TSI;
  vector<lower=1>[N_ind_TSI] A5_d_a_TSI;
  vector<lower=1>[N_ind_TSI] A5_d_l_TSI;
  vector<lower=1>[N_ind_TSI] A5_d_s_TSI;
  vector<lower=0>[N_ind_TSI] A5_A_0_TSI;

  // parameter for TSI
  vector<lower=14,upper=730>[N_ind_TSI] alpha;

  // population-level parameters
  // antigen 1
  real<lower=0> A1_beta_mu;
  real<lower=0,upper=1> A1_rho_mu;
  real<lower=1> A1_da_mu;
  real<lower=1> A1_dl_mu;
  real<lower=1> A1_ds_mu;
  real<lower=0> A1_A0_mu;

  real<lower=0> A1_beta_sd;
  real<lower=0> A1_rho_sd;
  real<lower=0> A1_da_sd;
  real<lower=0> A1_dl_sd;
  real<lower=0> A1_ds_sd;
  real<lower=0> A1_A0_sd;

  // antigen 2
  real<lower=0> A2_beta_mu;
  real<lower=0,upper=1> A2_rho_mu;
  real<lower=1> A2_da_mu;
  real<lower=1> A2_dl_mu;
  real<lower=1> A2_ds_mu;
  real<lower=0> A2_A0_mu;

  real<lower=0> A2_beta_sd;
  real<lower=0> A2_rho_sd;
  real<lower=0> A2_da_sd;
  real<lower=0> A2_dl_sd;
  real<lower=0> A2_ds_sd;
  real<lower=0> A2_A0_sd;

  // antigen 3
  real<lower=0> A3_beta_mu;
  real<lower=0,upper=1> A3_rho_mu;
  real<lower=1> A3_da_mu;
  real<lower=1> A3_dl_mu;
  real<lower=1> A3_ds_mu;
  real<lower=0> A3_A0_mu;

  real<lower=0> A3_beta_sd;
  real<lower=0> A3_rho_sd;
  real<lower=0> A3_da_sd;
  real<lower=0> A3_dl_sd;
  real<lower=0> A3_ds_sd;
  real<lower=0> A3_A0_sd;

  // antigen 4
  real<lower=0> A4_beta_mu;
  real<lower=0,upper=1> A4_rho_mu;
  real<lower=1> A4_da_mu;
  real<lower=1> A4_dl_mu;
  real<lower=1> A4_ds_mu;
  real<lower=0> A4_A0_mu;

  real<lower=0> A4_beta_sd;
  real<lower=0> A4_rho_sd;
  real<lower=0> A4_da_sd;
  real<lower=0> A4_dl_sd;
  real<lower=0> A4_ds_sd;
  real<lower=0> A4_A0_sd;

  // antigen 5
  real<lower=0> A5_beta_mu;
  real<lower=0,upper=1> A5_rho_mu;
  real<lower=1> A5_da_mu;
  real<lower=1> A5_dl_mu;
  real<lower=1> A5_ds_mu;
  real<lower=0> A5_A0_mu;

  real<lower=0> A5_beta_sd;
  real<lower=0> A5_rho_sd;
  real<lower=0> A5_da_sd;
  real<lower=0> A5_dl_sd;
  real<lower=0> A5_ds_sd;
  real<lower=0> A5_A0_sd;

  // measurement error
  real<lower=0> rate;
}


transformed parameters {
  vector<lower=0>[K] A1_r_a;
  vector<lower=0>[K] A1_r_l;
  vector<lower=0>[K] A1_r_s;

  vector<lower=0>[K] A2_r_a;
  vector<lower=0>[K] A2_r_l;
  vector<lower=0>[K] A2_r_s;

  vector<lower=0>[K] A3_r_a;
  vector<lower=0>[K] A3_r_l;
  vector<lower=0>[K] A3_r_s;

  vector<lower=0>[K] A4_r_a;
  vector<lower=0>[K] A4_r_l;
  vector<lower=0>[K] A4_r_s;

  vector<lower=0>[K] A5_r_a;
  vector<lower=0>[K] A5_r_l;
  vector<lower=0>[K] A5_r_s;

  vector<lower=0>[N_ind_TSI] A1_r_a_TSI;
  vector<lower=0>[N_ind_TSI] A1_r_l_TSI;
  vector<lower=0>[N_ind_TSI] A1_r_s_TSI;

  vector<lower=0>[N_ind_TSI] A2_r_a_TSI;
  vector<lower=0>[N_ind_TSI] A2_r_l_TSI;
  vector<lower=0>[N_ind_TSI] A2_r_s_TSI;

  vector<lower=0>[N_ind_TSI] A3_r_a_TSI;
  vector<lower=0>[N_ind_TSI] A3_r_l_TSI;
  vector<lower=0>[N_ind_TSI] A3_r_s_TSI;

  vector<lower=0>[N_ind_TSI] A4_r_a_TSI;
  vector<lower=0>[N_ind_TSI] A4_r_l_TSI;
  vector<lower=0>[N_ind_TSI] A4_r_s_TSI;

  vector<lower=0>[N_ind_TSI] A5_r_a_TSI;
  vector<lower=0>[N_ind_TSI] A5_r_l_TSI;
  vector<lower=0>[N_ind_TSI] A5_r_s_TSI;

  A1_r_a = log(2)./A1_d_a;
  A1_r_s = log(2)./A1_d_s;
  A1_r_l = log(2)./A1_d_l;

  A2_r_a = log(2)./A2_d_a;
  A2_r_s = log(2)./A2_d_s;
  A2_r_l = log(2)./A2_d_l;

  A3_r_a = log(2)./A3_d_a;
  A3_r_s = log(2)./A3_d_s;
  A3_r_l = log(2)./A3_d_l;

  A4_r_a = log(2)./A4_d_a;
  A4_r_s = log(2)./A4_d_s;
  A4_r_l = log(2)./A4_d_l;

  A5_r_a = log(2)./A5_d_a;
  A5_r_s = log(2)./A5_d_s;
  A5_r_l = log(2)./A5_d_l;

  A1_r_a_TSI = log(2)./A1_d_a_TSI;
  A1_r_s_TSI = log(2)./A1_d_s_TSI;
  A1_r_l_TSI = log(2)./A1_d_l_TSI;

  A2_r_a_TSI = log(2)./A2_d_a_TSI;
  A2_r_s_TSI = log(2)./A2_d_s_TSI;
  A2_r_l_TSI = log(2)./A2_d_l_TSI;

  A3_r_a_TSI = log(2)./A3_d_a_TSI;
  A3_r_s_TSI = log(2)./A3_d_s_TSI;
  A3_r_l_TSI = log(2)./A3_d_l_TSI;

  A4_r_a_TSI = log(2)./A4_d_a_TSI;
  A4_r_s_TSI = log(2)./A4_d_s_TSI;
  A4_r_l_TSI = log(2)./A4_d_l_TSI;

  A5_r_a_TSI = log(2)./A5_d_a_TSI;
  A5_r_s_TSI = log(2)./A5_d_s_TSI;
  A5_r_l_TSI = log(2)./A5_d_l_TSI;
}


model {
  // priors for alpha
  // alpha ~ normal(100, 200) T[14, 730];
  // alpha ~ gamma(2, 0.015) T[14, 730];

  // individual-level priors for longitudinal cohort
  // antigen 1
  A1_rho ~ lognormal(lognormal_mu(A1_rho_mu, A1_rho_sd), A1_rho_sd) T[0,1];
  A1_d_l ~ lognormal(lognormal_mu(A1_dl_mu, A1_dl_sd), A1_dl_sd);
  A1_d_a ~ lognormal(lognormal_mu(A1_da_mu, A1_da_sd), A1_da_sd);
  A1_d_s ~ lognormal(lognormal_mu(A1_ds_mu, A1_ds_sd), A1_ds_sd);
  A1_beta ~ lognormal(lognormal_mu(A1_beta_mu, A1_beta_sd), A1_beta_sd);
  A1_A_0 ~ lognormal(lognormal_mu(A1_A0_mu, A1_A0_sd), A1_A0_sd);

  // antigen 2
  A2_rho ~ lognormal(lognormal_mu(A2_rho_mu, A2_rho_sd), A2_rho_sd) T[0,1];
  A2_d_l ~ lognormal(lognormal_mu(A2_dl_mu, A2_dl_sd), A2_dl_sd);
  A2_d_a ~ lognormal(lognormal_mu(A2_da_mu, A2_da_sd), A2_da_sd);
  A2_d_s ~ lognormal(lognormal_mu(A2_ds_mu, A2_ds_sd), A2_ds_sd);
  A2_beta ~ lognormal(lognormal_mu(A2_beta_mu, A2_beta_sd), A2_beta_sd);
  A2_A_0 ~ lognormal(lognormal_mu(A2_A0_mu, A2_A0_sd), A2_A0_sd);

  // antigen 3
  A3_rho ~ lognormal(lognormal_mu(A3_rho_mu, A3_rho_sd), A3_rho_sd) T[0,1];
  A3_d_l ~ lognormal(lognormal_mu(A3_dl_mu, A3_dl_sd), A3_dl_sd);
  A3_d_a ~ lognormal(lognormal_mu(A3_da_mu, A3_da_sd), A3_da_sd);
  A3_d_s ~ lognormal(lognormal_mu(A3_ds_mu, A3_ds_sd), A3_ds_sd);
  A3_beta ~ lognormal(lognormal_mu(A3_beta_mu, A3_beta_sd), A3_beta_sd);
  A3_A_0 ~ lognormal(lognormal_mu(A3_A0_mu, A3_A0_sd), A3_A0_sd);

  // antigen 4
  A4_rho ~ lognormal(lognormal_mu(A4_rho_mu, A4_rho_sd), A4_rho_sd) T[0,1];
  A4_d_l ~ lognormal(lognormal_mu(A4_dl_mu, A4_dl_sd), A4_dl_sd);
  A4_d_a ~ lognormal(lognormal_mu(A4_da_mu, A4_da_sd), A4_da_sd);
  A4_d_s ~ lognormal(lognormal_mu(A4_ds_mu, A4_ds_sd), A4_ds_sd);
  A4_beta ~ lognormal(lognormal_mu(A4_beta_mu, A4_beta_sd), A4_beta_sd);
  A4_A_0 ~ lognormal(lognormal_mu(A4_A0_mu, A4_A0_sd), A4_A0_sd);

  // antigen 5
  A5_rho ~ lognormal(lognormal_mu(A5_rho_mu, A5_rho_sd), A5_rho_sd) T[0,1];
  A5_d_l ~ lognormal(lognormal_mu(A5_dl_mu, A5_dl_sd), A5_dl_sd);
  A5_d_a ~ lognormal(lognormal_mu(A5_da_mu, A5_da_sd), A5_da_sd);
  A5_d_s ~ lognormal(lognormal_mu(A5_ds_mu, A5_ds_sd), A5_ds_sd);
  A5_beta ~ lognormal(lognormal_mu(A5_beta_mu, A5_beta_sd), A5_beta_sd);
  A5_A_0 ~ lognormal(lognormal_mu(A5_A0_mu, A5_A0_sd), A5_A0_sd);

  // individual-level priors for individual we estimate TSI for
  // antigen 1
  A1_rho_TSI ~ lognormal(lognormal_mu(A1_rho_mu, A1_rho_sd), A1_rho_sd) T[0,1];
  A1_d_l_TSI ~ lognormal(lognormal_mu(A1_dl_mu, A1_dl_sd), A1_dl_sd);
  A1_d_a_TSI ~ lognormal(lognormal_mu(A1_da_mu, A1_da_sd), A1_da_sd);
  A1_d_s_TSI ~ lognormal(lognormal_mu(A1_ds_mu, A1_ds_sd), A1_ds_sd);
  A1_beta_TSI ~ lognormal(lognormal_mu(A1_beta_mu, A1_beta_sd), A1_beta_sd);
  A1_A_0_TSI ~ lognormal(lognormal_mu(A1_A0_mu, A1_A0_sd), A1_A0_sd);

  // antigen 2
  A2_rho_TSI ~ lognormal(lognormal_mu(A2_rho_mu, A2_rho_sd), A2_rho_sd) T[0,1];
  A2_d_l_TSI ~ lognormal(lognormal_mu(A2_dl_mu, A2_dl_sd), A2_dl_sd);
  A2_d_a_TSI ~ lognormal(lognormal_mu(A2_da_mu, A2_da_sd), A2_da_sd);
  A2_d_s_TSI ~ lognormal(lognormal_mu(A2_ds_mu, A2_ds_sd), A2_ds_sd);
  A2_beta_TSI ~ lognormal(lognormal_mu(A2_beta_mu, A2_beta_sd), A2_beta_sd);
  A2_A_0_TSI ~ lognormal(lognormal_mu(A2_A0_mu, A2_A0_sd), A2_A0_sd);

  // antigen 3
  A3_rho_TSI ~ lognormal(lognormal_mu(A3_rho_mu, A3_rho_sd), A3_rho_sd) T[0,1];
  A3_d_l_TSI ~ lognormal(lognormal_mu(A3_dl_mu, A3_dl_sd), A3_dl_sd);
  A3_d_a_TSI ~ lognormal(lognormal_mu(A3_da_mu, A3_da_sd), A3_da_sd);
  A3_d_s_TSI ~ lognormal(lognormal_mu(A3_ds_mu, A3_ds_sd), A3_ds_sd);
  A3_beta_TSI ~ lognormal(lognormal_mu(A3_beta_mu, A3_beta_sd), A3_beta_sd);
  A3_A_0_TSI ~ lognormal(lognormal_mu(A3_A0_mu, A3_A0_sd), A3_A0_sd);

  // antigen 4
  A4_rho_TSI ~ lognormal(lognormal_mu(A4_rho_mu, A4_rho_sd), A4_rho_sd) T[0,1];
  A4_d_l_TSI ~ lognormal(lognormal_mu(A4_dl_mu, A4_dl_sd), A4_dl_sd);
  A4_d_a_TSI ~ lognormal(lognormal_mu(A4_da_mu, A4_da_sd), A4_da_sd);
  A4_d_s_TSI ~ lognormal(lognormal_mu(A4_ds_mu, A4_ds_sd), A4_ds_sd);
  A4_beta_TSI ~ lognormal(lognormal_mu(A4_beta_mu, A4_beta_sd), A4_beta_sd);
  A4_A_0_TSI ~ lognormal(lognormal_mu(A4_A0_mu, A4_A0_sd), A4_A0_sd);

  // antigen 5
  A5_rho_TSI ~ lognormal(lognormal_mu(A5_rho_mu, A5_rho_sd), A5_rho_sd) T[0,1];
  A5_d_l_TSI ~ lognormal(lognormal_mu(A5_dl_mu, A5_dl_sd), A5_dl_sd);
  A5_d_a_TSI ~ lognormal(lognormal_mu(A5_da_mu, A5_da_sd), A5_da_sd);
  A5_d_s_TSI ~ lognormal(lognormal_mu(A5_ds_mu, A5_ds_sd), A5_ds_sd);
  A5_beta_TSI ~ lognormal(lognormal_mu(A5_beta_mu, A5_beta_sd), A5_beta_sd);
  A5_A_0_TSI ~ lognormal(lognormal_mu(A5_A0_mu, A5_A0_sd), A5_A0_sd);

  // hyperpriors
  // antigen 1
  A1_rho_mu ~ beta(8, 2);
  A1_dl_mu ~ lognormal(lognormal_mu(A1_dl_mean, A1_dl_SD), A1_dl_SD);
  A1_da_mu ~ lognormal(lognormal_mu(21, 0.1), 0.1);
  A1_ds_mu ~ lognormal(lognormal_mu(3.5, 0.25), 0.25);
  A1_beta_mu ~ lognormal(lognormal_mu(A1_beta_mean, A1_beta_SD), A1_beta_SD);
  A1_A0_mu ~ lognormal(lognormal_mu(A1_A0_mean, A1_A0_SD), A1_A0_SD);

  A1_rho_sd ~ lognormal(-0.5, 0.5);
  A1_dl_sd ~ lognormal(-0.5, 0.5);
  A1_da_sd ~ lognormal(-0.5, 0.5);
  A1_ds_sd ~ lognormal(-0.5, 0.5);
  A1_beta_sd ~ lognormal(-0.5, 0.5);
  A1_A0_sd ~ lognormal(-0.5, 0.5);

  // antigen 2
  A2_rho_mu ~ beta(8, 2);
  A2_dl_mu ~ lognormal(lognormal_mu(A2_dl_mean, A2_dl_SD), A2_dl_SD);
  A2_da_mu ~ lognormal(lognormal_mu(21, 0.1), 0.1);
  A2_ds_mu ~ lognormal(lognormal_mu(3.5, 0.25), 0.25);
  A2_beta_mu ~ lognormal(lognormal_mu(A2_beta_mean, A2_beta_SD), A2_beta_SD);
  A2_A0_mu ~ lognormal(lognormal_mu(A2_A0_mean, A2_A0_SD), A2_A0_SD);

  A2_rho_sd ~ lognormal(-0.5, 0.5);
  A2_dl_sd ~ lognormal(-0.5, 0.5);
  A2_da_sd ~ lognormal(-0.5, 0.5);
  A2_ds_sd ~ lognormal(-0.5, 0.5);
  A2_beta_sd ~ lognormal(-0.5, 0.5);
  A2_A0_sd ~ lognormal(-0.5, 0.5);

  // antigen 3
  A3_rho_mu ~ beta(8, 2);
  A3_dl_mu ~ lognormal(lognormal_mu(A3_dl_mean, A3_dl_SD), A3_dl_SD);
  A3_da_mu ~ lognormal(lognormal_mu(21, 0.1), 0.1);
  A3_ds_mu ~ lognormal(lognormal_mu(3.5, 0.25), 0.25);
  A3_beta_mu ~ lognormal(lognormal_mu(A3_beta_mean, A3_beta_SD), A3_beta_SD);
  A3_A0_mu ~ lognormal(lognormal_mu(A3_A0_mean, A3_A0_SD), A3_A0_SD);

  A3_rho_sd ~ lognormal(-0.5, 0.5);
  A3_dl_sd ~ lognormal(-0.5, 0.5);
  A3_da_sd ~ lognormal(-0.5, 0.5);
  A3_ds_sd ~ lognormal(-0.5, 0.5);
  A3_beta_sd ~ lognormal(-0.5, 0.5);
  A3_A0_sd ~ lognormal(-0.5, 0.5);

  // antigen 4
  A4_rho_mu ~ beta(8, 2);
  A4_dl_mu ~ lognormal(lognormal_mu(A4_dl_mean, A4_dl_SD), A4_dl_SD);
  A4_da_mu ~ lognormal(lognormal_mu(21, 0.1), 0.1);
  A4_ds_mu ~ lognormal(lognormal_mu(3.5, 0.25), 0.25);
  A4_beta_mu ~ lognormal(lognormal_mu(A4_beta_mean, A4_beta_SD), A4_beta_SD);
  A4_A0_mu ~ lognormal(lognormal_mu(A4_A0_mean, A4_A0_SD), A4_A0_SD);

  A4_rho_sd ~ lognormal(-0.5, 0.5);
  A4_dl_sd ~ lognormal(-0.5, 0.5);
  A4_da_sd ~ lognormal(-0.5, 0.5);
  A4_ds_sd ~ lognormal(-0.5, 0.5);
  A4_beta_sd ~ lognormal(-0.5, 0.5);
  A4_A0_sd ~ lognormal(-0.5, 0.5);

  // antigen 5
  A5_rho_mu ~ beta(8, 2);
  A5_dl_mu ~ lognormal(lognormal_mu(A5_dl_mean, A5_dl_SD), A5_dl_SD);
  A5_da_mu ~ lognormal(lognormal_mu(21, 0.1), 0.1);
  A5_ds_mu ~ lognormal(lognormal_mu(3.5, 0.25), 0.25);
  A5_beta_mu ~ lognormal(lognormal_mu(A5_beta_mean, A5_beta_SD), A5_beta_SD);
  A5_A0_mu ~ lognormal(lognormal_mu(A5_A0_mean, A5_A0_SD), A5_A0_SD);

  A5_rho_sd ~ lognormal(-0.5, 0.5);
  A5_dl_sd ~ lognormal(-0.5, 0.5);
  A5_da_sd ~ lognormal(-0.5, 0.5);
  A5_ds_sd ~ lognormal(-0.5, 0.5);
  A5_beta_sd ~ lognormal(-0.5, 0.5);
  A5_A0_sd ~ lognormal(-0.5, 0.5);

  // measurement error
  rate ~ lognormal(-0.5, 0.5);

  for (i in 1:K) { // for each individual
    vector[size_data[i]] time_seg = segment(times, sum(size_data[:i-1])+1, size_data[i]);
    vector[size_tau[i]] tau_seg = segment(taus, sum(size_tau[:i-1])+1, size_tau[i]);

    vector[size_tau[i]] A1_beta_seg = segment(A1_beta, sum(size_tau[:i-1])+1, size_tau[i]);
    vector[size_tau[i]] A2_beta_seg = segment(A2_beta, sum(size_tau[:i-1])+1, size_tau[i]);
    vector[size_tau[i]] A3_beta_seg = segment(A3_beta, sum(size_tau[:i-1])+1, size_tau[i]);
    vector[size_tau[i]] A4_beta_seg = segment(A4_beta, sum(size_tau[:i-1])+1, size_tau[i]);
    vector[size_tau[i]] A5_beta_seg = segment(A5_beta, sum(size_tau[:i-1])+1, size_tau[i]);

    vector[size_data[i]] A1_pred_ab = A1_A_0[i]*exp(-A1_r_l[i]*time_seg);
    vector[size_data[i]] A2_pred_ab = A2_A_0[i]*exp(-A2_r_l[i]*time_seg);
    vector[size_data[i]] A3_pred_ab = A3_A_0[i]*exp(-A3_r_l[i]*time_seg);
    vector[size_data[i]] A4_pred_ab = A4_A_0[i]*exp(-A4_r_l[i]*time_seg);
    vector[size_data[i]] A5_pred_ab = A5_A_0[i]*exp(-A5_r_l[i]*time_seg);

    for (j in 1:num_elements(time_seg)) { // loop through each time point
      for (k in 1:num_elements(tau_seg)) {
        A1_pred_ab[j] += biphasic_model(A1_r_a[i], A1_r_s[i], A1_r_l[i], A1_A_0[i], A1_beta_seg[k], A1_rho[i], time_seg[j], tau_seg[k]);
        A2_pred_ab[j] += biphasic_model(A2_r_a[i], A2_r_s[i], A2_r_l[i], A2_A_0[i], A2_beta_seg[k], A2_rho[i], time_seg[j], tau_seg[k]);
        A3_pred_ab[j] += biphasic_model(A3_r_a[i], A3_r_s[i], A3_r_l[i], A3_A_0[i], A3_beta_seg[k], A3_rho[i], time_seg[j], tau_seg[k]);
        A4_pred_ab[j] += biphasic_model(A4_r_a[i], A4_r_s[i], A4_r_l[i], A4_A_0[i], A4_beta_seg[k], A4_rho[i], time_seg[j], tau_seg[k]);
        A5_pred_ab[j] += biphasic_model(A5_r_a[i], A5_r_s[i], A5_r_l[i], A5_A_0[i], A5_beta_seg[k], A5_rho[i], time_seg[j], tau_seg[k]);
      }
    }
    segment(A1_y, sum(size_data[:i-1])+1, size_data[i]) ~ gamma(vgamma_shape(A1_pred_ab, rate), rate);
    segment(A2_y, sum(size_data[:i-1])+1, size_data[i]) ~ gamma(vgamma_shape(A2_pred_ab, rate), rate);
    segment(A3_y, sum(size_data[:i-1])+1, size_data[i]) ~ gamma(vgamma_shape(A3_pred_ab, rate), rate);
    segment(A4_y, sum(size_data[:i-1])+1, size_data[i]) ~ gamma(vgamma_shape(A4_pred_ab, rate), rate);
    segment(A5_y, sum(size_data[:i-1])+1, size_data[i]) ~ gamma(vgamma_shape(A5_pred_ab, rate), rate);
  }

  for (n in 1:N_ind_TSI) {
    vector[LLD_size_data[n]] TSI_times = segment(LLD_times, sum(LLD_size_data[:n-1])+1, LLD_size_data[n]);
    vector[LLD_size_data[n]] A1_pred_LLD;
    vector[LLD_size_data[n]] A2_pred_LLD;
    vector[LLD_size_data[n]] A3_pred_LLD;
    vector[LLD_size_data[n]] A4_pred_LLD;
    vector[LLD_size_data[n]] A5_pred_LLD;

    for (s in 1:LLD_size_data[n]) {
      A1_pred_LLD[s] = biphasic_model_TSI(A1_r_a_TSI[n], A1_r_s_TSI[n], A1_r_l_TSI[n], A1_A_0_TSI[n], A1_beta_TSI[n], A1_rho_TSI[n], alpha[n], TSI_times[s]);
      A2_pred_LLD[s] = biphasic_model_TSI(A2_r_a_TSI[n], A2_r_s_TSI[n], A2_r_l_TSI[n], A2_A_0_TSI[n], A2_beta_TSI[n], A2_rho_TSI[n], alpha[n], TSI_times[s]);
      A3_pred_LLD[s] = biphasic_model_TSI(A3_r_a_TSI[n], A3_r_s_TSI[n], A3_r_l_TSI[n], A3_A_0_TSI[n], A3_beta_TSI[n], A3_rho_TSI[n], alpha[n], TSI_times[s]);
      A4_pred_LLD[s] = biphasic_model_TSI(A4_r_a_TSI[n], A4_r_s_TSI[n], A4_r_l_TSI[n], A4_A_0_TSI[n], A4_beta_TSI[n], A4_rho_TSI[n], alpha[n], TSI_times[s]);
      A5_pred_LLD[s] = biphasic_model_TSI(A5_r_a_TSI[n], A5_r_s_TSI[n], A5_r_l_TSI[n], A5_A_0_TSI[n], A5_beta_TSI[n], A5_rho_TSI[n], alpha[n], TSI_times[s]);
    }
    segment(A1_LLD_ab, sum(LLD_size_data[:n-1])+1, LLD_size_data[n]) ~ gamma(vgamma_shape(A1_pred_LLD, rate), rate);
    segment(A2_LLD_ab, sum(LLD_size_data[:n-1])+1, LLD_size_data[n]) ~ gamma(vgamma_shape(A2_pred_LLD, rate), rate);
    segment(A3_LLD_ab, sum(LLD_size_data[:n-1])+1, LLD_size_data[n]) ~ gamma(vgamma_shape(A3_pred_LLD, rate), rate);
    segment(A4_LLD_ab, sum(LLD_size_data[:n-1])+1, LLD_size_data[n]) ~ gamma(vgamma_shape(A4_pred_LLD, rate), rate);
    segment(A5_LLD_ab, sum(LLD_size_data[:n-1])+1, LLD_size_data[n]) ~ gamma(vgamma_shape(A5_pred_LLD, rate), rate);
  }
}


generated quantities {
  vector<lower=0>[LLD_N] pred_TSI;

  int pos = 1;
  for (k in 1:N_ind_TSI) {
    pred_TSI[pos:(pos + LLD_size_data[k] - 1)] = LLD_times[pos:(pos + LLD_size_data[k] - 1)] + alpha[k];
    pos += LLD_size_data[k];
  }
}

