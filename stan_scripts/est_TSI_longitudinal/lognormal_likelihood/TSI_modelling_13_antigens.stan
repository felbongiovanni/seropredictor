functions {
  real biphasic_model(real r_a, real r_s, real r_l, real A_0, real beta, real rho, real time, real tau){
    return (time >= tau) * beta * (rho * ((exp(-r_s*(time-tau))-exp(-r_a*(time-tau))) / (r_a-r_s)) + (1-rho) * ((exp(-r_l*(time-tau))-exp(-r_a*(time-tau))) / (r_a-r_l)));
  }

  real biphasic_model_TSI(real r_a, real r_s, real r_l, real A_0, real beta, real rho, real delta, real time){
    return A_0*exp(-r_l*(time + delta)) + beta * (rho * ((exp(-r_s*(time + delta))-exp(-r_a*(time + delta))) / (r_a-r_s)) + (1-rho) * ((exp(-r_l*(time + delta))-exp(-r_a*(time + delta))) / (r_a-r_l)));
  }

  real lognormal_mu(real obs_mean, real sigma) {
    return log(obs_mean) - pow(sigma, 2)/2;
  }

  vector vlognormal_mu(vector obs_mean, real sigma) {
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
  vector<lower=0>[N] A6_y; // antigen 6 antibody data
  vector<lower=0>[N] A7_y; // antigen 7 antibody data
  vector<lower=0>[N] A8_y; // antigen 8 antibody data
  vector<lower=0>[N] A9_y; // antigen 9 antibody data
  vector<lower=0>[N] A10_y; // antigen 10 antibody data
  vector<lower=0>[N] A11_y; // antigen 11 antibody data
  vector<lower=0>[N] A12_y; // antigen 12 antibody data
  vector<lower=0>[N] A13_y; // antigen 13 antibody data
  vector<lower=0>[N] times; // time points
  vector<lower=0>[N_tau] taus; // all exposure times
  int<lower=0> size_data[K]; // number of antibody and time points for each individual
  int<lower=0> size_tau[K]; // number of exposures for each individual

  int<lower=0> LLD_size;
  vector<lower=0>[LLD_size] LLD_times;
  vector<lower=0>[LLD_size] A1_LLD_ab; // antigen 1 limited longitudinal antibody titre
  vector<lower=0>[LLD_size] A2_LLD_ab; // antigen 2 limited longitudinal antibody titre
  vector<lower=0>[LLD_size] A3_LLD_ab; // antigen 3 limited longitudinal antibody titre
  vector<lower=0>[LLD_size] A4_LLD_ab; // antigen 4 limited longitudinal antibody titre
  vector<lower=0>[LLD_size] A5_LLD_ab; // antigen 5 limited longitudinal antibody titre
  vector<lower=0>[LLD_size] A6_LLD_ab; // antigen 6 limited longitudinal antibody titre
  vector<lower=0>[LLD_size] A7_LLD_ab; // antigen 7 limited longitudinal antibody titre
  vector<lower=0>[LLD_size] A8_LLD_ab; // antigen 8 limited longitudinal antibody titre
  vector<lower=0>[LLD_size] A9_LLD_ab; // antigen 9 limited longitudinal antibody titre
  vector<lower=0>[LLD_size] A10_LLD_ab; // antigen 10 limited longitudinal antibody titre
  vector<lower=0>[LLD_size] A11_LLD_ab; // antigen 11 limited longitudinal antibody titre
  vector<lower=0>[LLD_size] A12_LLD_ab; // antigen 12 limited longitudinal antibody titre
  vector<lower=0>[LLD_size] A13_LLD_ab; // antigen 13 limited longitudinal antibody titre

  # prior information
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
  real A6_dl_mean;
  real A6_dl_SD;
  real A7_dl_mean;
  real A7_dl_SD;
  real A8_dl_mean;
  real A8_dl_SD;
  real A9_dl_mean;
  real A9_dl_SD;
  real A10_dl_mean;
  real A10_dl_SD;
  real A11_dl_mean;
  real A11_dl_SD;
  real A12_dl_mean;
  real A12_dl_SD;
  real A13_dl_mean;
  real A13_dl_SD;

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
  real A6_A0_mean;
  real A6_A0_SD;
  real A7_A0_mean;
  real A7_A0_SD;
  real A8_A0_mean;
  real A8_A0_SD;
  real A9_A0_mean;
  real A9_A0_SD;
  real A10_A0_mean;
  real A10_A0_SD;
  real A11_A0_mean;
  real A11_A0_SD;
  real A12_A0_mean;
  real A12_A0_SD;
  real A13_A0_mean;
  real A13_A0_SD;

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
  real A6_beta_mean;
  real A6_beta_SD;
  real A7_beta_mean;
  real A7_beta_SD;
  real A8_beta_mean;
  real A8_beta_SD;
  real A9_beta_mean;
  real A9_beta_SD;
  real A10_beta_mean;
  real A10_beta_SD;
  real A11_beta_mean;
  real A11_beta_SD;
  real A12_beta_mean;
  real A12_beta_SD;
  real A13_beta_mean;
  real A13_beta_SD;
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

  // antigen 6
  vector<lower=0>[N_tau] A6_beta;
  vector<lower=0,upper=1>[K] A6_rho;
  vector<lower=1>[K] A6_d_a;
  vector<lower=1>[K] A6_d_l;
  vector<lower=1>[K] A6_d_s;
  vector<lower=0>[K] A6_A_0;

  // antigen 7
  vector<lower=0>[N_tau] A7_beta;
  vector<lower=0,upper=1>[K] A7_rho;
  vector<lower=1>[K] A7_d_a;
  vector<lower=1>[K] A7_d_l;
  vector<lower=1>[K] A7_d_s;
  vector<lower=0>[K] A7_A_0;

  // antigen 8
  vector<lower=0>[N_tau] A8_beta;
  vector<lower=0,upper=1>[K] A8_rho;
  vector<lower=1>[K] A8_d_a;
  vector<lower=1>[K] A8_d_l;
  vector<lower=1>[K] A8_d_s;
  vector<lower=0>[K] A8_A_0;

  // antigen 9
  vector<lower=0>[N_tau] A9_beta;
  vector<lower=0,upper=1>[K] A9_rho;
  vector<lower=1>[K] A9_d_a;
  vector<lower=1>[K] A9_d_l;
  vector<lower=1>[K] A9_d_s;
  vector<lower=0>[K] A9_A_0;

  // antigen 10
  vector<lower=0>[N_tau] A10_beta;
  vector<lower=0,upper=1>[K] A10_rho;
  vector<lower=1>[K] A10_d_a;
  vector<lower=1>[K] A10_d_l;
  vector<lower=1>[K] A10_d_s;
  vector<lower=0>[K] A10_A_0;

  // antigen 11
  vector<lower=0>[N_tau] A11_beta;
  vector<lower=0,upper=1>[K] A11_rho;
  vector<lower=1>[K] A11_d_a;
  vector<lower=1>[K] A11_d_l;
  vector<lower=1>[K] A11_d_s;
  vector<lower=0>[K] A11_A_0;

  // antigen 12
  vector<lower=0>[N_tau] A12_beta;
  vector<lower=0,upper=1>[K] A12_rho;
  vector<lower=1>[K] A12_d_a;
  vector<lower=1>[K] A12_d_l;
  vector<lower=1>[K] A12_d_s;
  vector<lower=0>[K] A12_A_0;

  // antigen 13
  vector<lower=0>[N_tau] A13_beta;
  vector<lower=0,upper=1>[K] A13_rho;
  vector<lower=1>[K] A13_d_a;
  vector<lower=1>[K] A13_d_l;
  vector<lower=1>[K] A13_d_s;
  vector<lower=0>[K] A13_A_0;

  // individual-level parameters for individual estimating TSI for
  // antigen 1
  real<lower=0> A1_beta_TSI;
  real<lower=0,upper=1> A1_rho_TSI;
  real<lower=1> A1_d_a_TSI;
  real<lower=1> A1_d_l_TSI;
  real<lower=1> A1_d_s_TSI;
  real<lower=0> A1_A_0_TSI;

  // antigen 2
  real<lower=0> A2_beta_TSI;
  real<lower=0,upper=1> A2_rho_TSI;
  real<lower=1> A2_d_a_TSI;
  real<lower=1> A2_d_l_TSI;
  real<lower=1> A2_d_s_TSI;
  real<lower=0> A2_A_0_TSI;

  // antigen 3
  real<lower=0> A3_beta_TSI;
  real<lower=0,upper=1> A3_rho_TSI;
  real<lower=1> A3_d_a_TSI;
  real<lower=1> A3_d_l_TSI;
  real<lower=1> A3_d_s_TSI;
  real<lower=0> A3_A_0_TSI;

  // antigen 4
  real<lower=0> A4_beta_TSI;
  real<lower=0,upper=1> A4_rho_TSI;
  real<lower=1> A4_d_a_TSI;
  real<lower=1> A4_d_l_TSI;
  real<lower=1> A4_d_s_TSI;
  real<lower=0> A4_A_0_TSI;

  // antigen 5
  real<lower=0> A5_beta_TSI;
  real<lower=0,upper=1> A5_rho_TSI;
  real<lower=1> A5_d_a_TSI;
  real<lower=1> A5_d_l_TSI;
  real<lower=1> A5_d_s_TSI;
  real<lower=0> A5_A_0_TSI;

  // antigen 6
  real<lower=0> A6_beta_TSI;
  real<lower=0,upper=1> A6_rho_TSI;
  real<lower=1> A6_d_a_TSI;
  real<lower=1> A6_d_l_TSI;
  real<lower=1> A6_d_s_TSI;
  real<lower=0> A6_A_0_TSI;

  // antigen 7
  real<lower=0> A7_beta_TSI;
  real<lower=0,upper=1> A7_rho_TSI;
  real<lower=1> A7_d_a_TSI;
  real<lower=1> A7_d_l_TSI;
  real<lower=1> A7_d_s_TSI;
  real<lower=0> A7_A_0_TSI;

  // antigen 8
  real<lower=0> A8_beta_TSI;
  real<lower=0,upper=1> A8_rho_TSI;
  real<lower=1> A8_d_a_TSI;
  real<lower=1> A8_d_l_TSI;
  real<lower=1> A8_d_s_TSI;
  real<lower=0> A8_A_0_TSI;

  // antigen 9
  real<lower=0> A9_beta_TSI;
  real<lower=0,upper=1> A9_rho_TSI;
  real<lower=1> A9_d_a_TSI;
  real<lower=1> A9_d_l_TSI;
  real<lower=1> A9_d_s_TSI;
  real<lower=0> A9_A_0_TSI;

  // antigen 10
  real<lower=0> A10_beta_TSI;
  real<lower=0,upper=1> A10_rho_TSI;
  real<lower=1> A10_d_a_TSI;
  real<lower=1> A10_d_l_TSI;
  real<lower=1> A10_d_s_TSI;
  real<lower=0> A10_A_0_TSI;

  // antigen 11
  real<lower=0> A11_beta_TSI;
  real<lower=0,upper=1> A11_rho_TSI;
  real<lower=1> A11_d_a_TSI;
  real<lower=1> A11_d_l_TSI;
  real<lower=1> A11_d_s_TSI;
  real<lower=0> A11_A_0_TSI;

  // antigen 12
  real<lower=0> A12_beta_TSI;
  real<lower=0,upper=1> A12_rho_TSI;
  real<lower=1> A12_d_a_TSI;
  real<lower=1> A12_d_l_TSI;
  real<lower=1> A12_d_s_TSI;
  real<lower=0> A12_A_0_TSI;

  // antigen 13
  real<lower=0> A13_beta_TSI;
  real<lower=0,upper=1> A13_rho_TSI;
  real<lower=1> A13_d_a_TSI;
  real<lower=1> A13_d_l_TSI;
  real<lower=1> A13_d_s_TSI;
  real<lower=0> A13_A_0_TSI;

  # parameter for TSI
  real<lower=14,upper=730> delta;

  // population-level parameters
  // antigen 1
  real<lower=0> A1_beta_mu;
  real<lower=0,upper=1> A1_rho_mu;
  real<lower=0> A1_da_mu;
  real<lower=0> A1_dl_mu;
  real<lower=0> A1_ds_mu;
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
  real<lower=0> A2_da_mu;
  real<lower=0> A2_dl_mu;
  real<lower=0> A2_ds_mu;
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
  real<lower=0> A3_da_mu;
  real<lower=0> A3_dl_mu;
  real<lower=0> A3_ds_mu;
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
  real<lower=0> A4_da_mu;
  real<lower=0> A4_dl_mu;
  real<lower=0> A4_ds_mu;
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
  real<lower=0> A5_da_mu;
  real<lower=0> A5_dl_mu;
  real<lower=0> A5_ds_mu;
  real<lower=0> A5_A0_mu;

  real<lower=0> A5_beta_sd;
  real<lower=0> A5_rho_sd;
  real<lower=0> A5_da_sd;
  real<lower=0> A5_dl_sd;
  real<lower=0> A5_ds_sd;
  real<lower=0> A5_A0_sd;

  // antigen 6
  real<lower=0> A6_beta_mu;
  real<lower=0,upper=1> A6_rho_mu;
  real<lower=0> A6_da_mu;
  real<lower=0> A6_dl_mu;
  real<lower=0> A6_ds_mu;
  real<lower=0> A6_A0_mu;

  real<lower=0> A6_beta_sd;
  real<lower=0> A6_rho_sd;
  real<lower=0> A6_da_sd;
  real<lower=0> A6_dl_sd;
  real<lower=0> A6_ds_sd;
  real<lower=0> A6_A0_sd;

  // antigen 7
  real<lower=0> A7_beta_mu;
  real<lower=0,upper=1> A7_rho_mu;
  real<lower=0> A7_da_mu;
  real<lower=0> A7_dl_mu;
  real<lower=0> A7_ds_mu;
  real<lower=0> A7_A0_mu;

  real<lower=0> A7_beta_sd;
  real<lower=0> A7_rho_sd;
  real<lower=0> A7_da_sd;
  real<lower=0> A7_dl_sd;
  real<lower=0> A7_ds_sd;
  real<lower=0> A7_A0_sd;

  // antigen 8
  real<lower=0> A8_beta_mu;
  real<lower=0,upper=1> A8_rho_mu;
  real<lower=0> A8_da_mu;
  real<lower=0> A8_dl_mu;
  real<lower=0> A8_ds_mu;
  real<lower=0> A8_A0_mu;

  real<lower=0> A8_beta_sd;
  real<lower=0> A8_rho_sd;
  real<lower=0> A8_da_sd;
  real<lower=0> A8_dl_sd;
  real<lower=0> A8_ds_sd;
  real<lower=0> A8_A0_sd;

  // antigen 9
  real<lower=0> A9_beta_mu;
  real<lower=0,upper=1> A9_rho_mu;
  real<lower=0> A9_da_mu;
  real<lower=0> A9_dl_mu;
  real<lower=0> A9_ds_mu;
  real<lower=0> A9_A0_mu;

  real<lower=0> A9_beta_sd;
  real<lower=0> A9_rho_sd;
  real<lower=0> A9_da_sd;
  real<lower=0> A9_dl_sd;
  real<lower=0> A9_ds_sd;
  real<lower=0> A9_A0_sd;

  // antigen 10
  real<lower=0> A10_beta_mu;
  real<lower=0,upper=1> A10_rho_mu;
  real<lower=0> A10_da_mu;
  real<lower=0> A10_dl_mu;
  real<lower=0> A10_ds_mu;
  real<lower=0> A10_A0_mu;

  real<lower=0> A10_beta_sd;
  real<lower=0> A10_rho_sd;
  real<lower=0> A10_da_sd;
  real<lower=0> A10_dl_sd;
  real<lower=0> A10_ds_sd;
  real<lower=0> A10_A0_sd;

  // antigen 11
  real<lower=0> A11_beta_mu;
  real<lower=0,upper=1> A11_rho_mu;
  real<lower=0> A11_da_mu;
  real<lower=0> A11_dl_mu;
  real<lower=0> A11_ds_mu;
  real<lower=0> A11_A0_mu;

  real<lower=0> A11_beta_sd;
  real<lower=0> A11_rho_sd;
  real<lower=0> A11_da_sd;
  real<lower=0> A11_dl_sd;
  real<lower=0> A11_ds_sd;
  real<lower=0> A11_A0_sd;

  // antigen 12
  real<lower=0> A12_beta_mu;
  real<lower=0,upper=1> A12_rho_mu;
  real<lower=0> A12_da_mu;
  real<lower=0> A12_dl_mu;
  real<lower=0> A12_ds_mu;
  real<lower=0> A12_A0_mu;

  real<lower=0> A12_beta_sd;
  real<lower=0> A12_rho_sd;
  real<lower=0> A12_da_sd;
  real<lower=0> A12_dl_sd;
  real<lower=0> A12_ds_sd;
  real<lower=0> A12_A0_sd;

  // antigen 13
  real<lower=0> A13_beta_mu;
  real<lower=0,upper=1> A13_rho_mu;
  real<lower=0> A13_da_mu;
  real<lower=0> A13_dl_mu;
  real<lower=0> A13_ds_mu;
  real<lower=0> A13_A0_mu;

  real<lower=0> A13_beta_sd;
  real<lower=0> A13_rho_sd;
  real<lower=0> A13_da_sd;
  real<lower=0> A13_dl_sd;
  real<lower=0> A13_ds_sd;
  real<lower=0> A13_A0_sd;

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

  vector<lower=0>[K] A6_r_a;
  vector<lower=0>[K] A6_r_l;
  vector<lower=0>[K] A6_r_s;

  vector<lower=0>[K] A7_r_a;
  vector<lower=0>[K] A7_r_l;
  vector<lower=0>[K] A7_r_s;

  vector<lower=0>[K] A8_r_a;
  vector<lower=0>[K] A8_r_l;
  vector<lower=0>[K] A8_r_s;

  vector<lower=0>[K] A9_r_a;
  vector<lower=0>[K] A9_r_l;
  vector<lower=0>[K] A9_r_s;

  vector<lower=0>[K] A10_r_a;
  vector<lower=0>[K] A10_r_l;
  vector<lower=0>[K] A10_r_s;

  vector<lower=0>[K] A11_r_a;
  vector<lower=0>[K] A11_r_l;
  vector<lower=0>[K] A11_r_s;

  vector<lower=0>[K] A12_r_a;
  vector<lower=0>[K] A12_r_l;
  vector<lower=0>[K] A12_r_s;

  vector<lower=0>[K] A13_r_a;
  vector<lower=0>[K] A13_r_l;
  vector<lower=0>[K] A13_r_s;

  real<lower=0> A1_r_a_TSI;
  real<lower=0> A1_r_l_TSI;
  real<lower=0> A1_r_s_TSI;

  real<lower=0> A2_r_a_TSI;
  real<lower=0> A2_r_l_TSI;
  real<lower=0> A2_r_s_TSI;

  real<lower=0> A3_r_a_TSI;
  real<lower=0> A3_r_l_TSI;
  real<lower=0> A3_r_s_TSI;

  real<lower=0> A4_r_a_TSI;
  real<lower=0> A4_r_l_TSI;
  real<lower=0> A4_r_s_TSI;

  real<lower=0> A5_r_a_TSI;
  real<lower=0> A5_r_l_TSI;
  real<lower=0> A5_r_s_TSI;

  real<lower=0> A6_r_a_TSI;
  real<lower=0> A6_r_l_TSI;
  real<lower=0> A6_r_s_TSI;

  real<lower=0> A7_r_a_TSI;
  real<lower=0> A7_r_l_TSI;
  real<lower=0> A7_r_s_TSI;

  real<lower=0> A8_r_a_TSI;
  real<lower=0> A8_r_l_TSI;
  real<lower=0> A8_r_s_TSI;

  real<lower=0> A9_r_a_TSI;
  real<lower=0> A9_r_l_TSI;
  real<lower=0> A9_r_s_TSI;

  real<lower=0> A10_r_a_TSI;
  real<lower=0> A10_r_l_TSI;
  real<lower=0> A10_r_s_TSI;

  real<lower=0> A11_r_a_TSI;
  real<lower=0> A11_r_l_TSI;
  real<lower=0> A11_r_s_TSI;

  real<lower=0> A12_r_a_TSI;
  real<lower=0> A12_r_l_TSI;
  real<lower=0> A12_r_s_TSI;

  real<lower=0> A13_r_a_TSI;
  real<lower=0> A13_r_l_TSI;
  real<lower=0> A13_r_s_TSI;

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

  A6_r_a = log(2)./A6_d_a;
  A6_r_s = log(2)./A6_d_s;
  A6_r_l = log(2)./A6_d_l;

  A7_r_a = log(2)./A7_d_a;
  A7_r_s = log(2)./A7_d_s;
  A7_r_l = log(2)./A7_d_l;

  A8_r_a = log(2)./A8_d_a;
  A8_r_s = log(2)./A8_d_s;
  A8_r_l = log(2)./A8_d_l;

  A9_r_a = log(2)./A9_d_a;
  A9_r_s = log(2)./A9_d_s;
  A9_r_l = log(2)./A9_d_l;

  A10_r_a = log(2)./A10_d_a;
  A10_r_s = log(2)./A10_d_s;
  A10_r_l = log(2)./A10_d_l;

  A11_r_a = log(2)./A11_d_a;
  A11_r_s = log(2)./A11_d_s;
  A11_r_l = log(2)./A11_d_l;

  A12_r_a = log(2)./A12_d_a;
  A12_r_s = log(2)./A12_d_s;
  A12_r_l = log(2)./A12_d_l;

  A13_r_a = log(2)./A13_d_a;
  A13_r_s = log(2)./A13_d_s;
  A13_r_l = log(2)./A13_d_l;

  A1_r_a_TSI = log(2)/A1_d_a_TSI;
  A1_r_s_TSI = log(2)/A1_d_s_TSI;
  A1_r_l_TSI = log(2)/A1_d_l_TSI;

  A2_r_a_TSI = log(2)/A2_d_a_TSI;
  A2_r_s_TSI = log(2)/A2_d_s_TSI;
  A2_r_l_TSI = log(2)/A2_d_l_TSI;

  A3_r_a_TSI = log(2)/A3_d_a_TSI;
  A3_r_s_TSI = log(2)/A3_d_s_TSI;
  A3_r_l_TSI = log(2)/A3_d_l_TSI;

  A4_r_a_TSI = log(2)/A4_d_a_TSI;
  A4_r_s_TSI = log(2)/A4_d_s_TSI;
  A4_r_l_TSI = log(2)/A4_d_l_TSI;

  A5_r_a_TSI = log(2)/A5_d_a_TSI;
  A5_r_s_TSI = log(2)/A5_d_s_TSI;
  A5_r_l_TSI = log(2)/A5_d_l_TSI;

  A6_r_a_TSI = log(2)/A6_d_a_TSI;
  A6_r_s_TSI = log(2)/A6_d_s_TSI;
  A6_r_l_TSI = log(2)/A6_d_l_TSI;

  A7_r_a_TSI = log(2)/A7_d_a_TSI;
  A7_r_s_TSI = log(2)/A7_d_s_TSI;
  A7_r_l_TSI = log(2)/A7_d_l_TSI;

  A8_r_a_TSI = log(2)/A8_d_a_TSI;
  A8_r_s_TSI = log(2)/A8_d_s_TSI;
  A8_r_l_TSI = log(2)/A8_d_l_TSI;

  A9_r_a_TSI = log(2)/A9_d_a_TSI;
  A9_r_s_TSI = log(2)/A9_d_s_TSI;
  A9_r_l_TSI = log(2)/A9_d_l_TSI;

  A10_r_a_TSI =  log(2)/A10_d_a_TSI;
  A10_r_s_TSI =  log(2)/A10_d_s_TSI;
  A10_r_l_TSI =  log(2)/A10_d_l_TSI;

  A11_r_a_TSI =  log(2)/A11_d_a_TSI;
  A11_r_s_TSI =  log(2)/A11_d_s_TSI;
  A11_r_l_TSI =  log(2)/A11_d_l_TSI;

  A12_r_a_TSI =  log(2)/A12_d_a_TSI;
  A12_r_s_TSI =  log(2)/A12_d_s_TSI;
  A12_r_l_TSI =  log(2)/A12_d_l_TSI;

  A13_r_a_TSI =  log(2)/A13_d_a_TSI;
  A13_r_s_TSI =  log(2)/A13_d_s_TSI;
  A13_r_l_TSI =  log(2)/A13_d_l_TSI;
}


model {
  // individual-level priors for longitudinal cohort
  // antigen 1
  A1_rho ~ lognormal(lognormal_mu(A1_rho_mu, A1_rho_sd), A1_rho_sd);
  A1_d_l ~ lognormal(lognormal_mu(A1_dl_mu, A1_dl_sd), A1_dl_sd);
  A1_d_a ~ lognormal(lognormal_mu(A1_da_mu, A1_da_sd), A1_da_sd);
  A1_d_s ~ lognormal(lognormal_mu(A1_ds_mu, A1_ds_sd), A1_ds_sd);
  A1_beta ~ lognormal(lognormal_mu(A1_beta_mu, A1_beta_sd), A1_beta_sd);
  A1_A_0 ~ lognormal(lognormal_mu(A1_A0_mu, A1_A0_sd), A1_A0_sd);

  // antigen 2
  A2_rho ~ lognormal(lognormal_mu(A2_rho_mu, A2_rho_sd), A2_rho_sd);
  A2_d_l ~ lognormal(lognormal_mu(A2_dl_mu, A2_dl_sd), A2_dl_sd);
  A2_d_a ~ lognormal(lognormal_mu(A2_da_mu, A2_da_sd), A2_da_sd);
  A2_d_s ~ lognormal(lognormal_mu(A2_ds_mu, A2_ds_sd), A2_ds_sd);
  A2_beta ~ lognormal(lognormal_mu(A2_beta_mu, A2_beta_sd), A2_beta_sd);
  A2_A_0 ~ lognormal(lognormal_mu(A2_A0_mu, A2_A0_sd), A2_A0_sd);

  // antigen 3
  A3_rho ~ lognormal(lognormal_mu(A3_rho_mu, A3_rho_sd), A3_rho_sd);
  A3_d_l ~ lognormal(lognormal_mu(A3_dl_mu, A3_dl_sd), A3_dl_sd);
  A3_d_a ~ lognormal(lognormal_mu(A3_da_mu, A3_da_sd), A3_da_sd);
  A3_d_s ~ lognormal(lognormal_mu(A3_ds_mu, A3_ds_sd), A3_ds_sd);
  A3_beta ~ lognormal(lognormal_mu(A3_beta_mu, A3_beta_sd), A3_beta_sd);
  A3_A_0 ~ lognormal(lognormal_mu(A3_A0_mu, A3_A0_sd), A3_A0_sd);

  // antigen 4
  A4_rho ~ lognormal(lognormal_mu(A4_rho_mu, A4_rho_sd), A4_rho_sd);
  A4_d_l ~ lognormal(lognormal_mu(A4_dl_mu, A4_dl_sd), A4_dl_sd);
  A4_d_a ~ lognormal(lognormal_mu(A4_da_mu, A4_da_sd), A4_da_sd);
  A4_d_s ~ lognormal(lognormal_mu(A4_ds_mu, A4_ds_sd), A4_ds_sd);
  A4_beta ~ lognormal(lognormal_mu(A4_beta_mu, A4_beta_sd), A4_beta_sd);
  A4_A_0 ~ lognormal(lognormal_mu(A4_A0_mu, A4_A0_sd), A4_A0_sd);

  // antigen 5
  A5_rho ~ lognormal(lognormal_mu(A5_rho_mu, A5_rho_sd), A5_rho_sd);
  A5_d_l ~ lognormal(lognormal_mu(A5_dl_mu, A5_dl_sd), A5_dl_sd);
  A5_d_a ~ lognormal(lognormal_mu(A5_da_mu, A5_da_sd), A5_da_sd);
  A5_d_s ~ lognormal(lognormal_mu(A5_ds_mu, A5_ds_sd), A5_ds_sd);
  A5_beta ~ lognormal(lognormal_mu(A5_beta_mu, A5_beta_sd), A5_beta_sd);
  A5_A_0 ~ lognormal(lognormal_mu(A5_A0_mu, A5_A0_sd), A5_A0_sd);

  // antigen 6
  A6_rho ~ lognormal(lognormal_mu(A6_rho_mu, A6_rho_sd), A6_rho_sd);
  A6_d_l ~ lognormal(lognormal_mu(A6_dl_mu, A6_dl_sd), A6_dl_sd);
  A6_d_a ~ lognormal(lognormal_mu(A6_da_mu, A6_da_sd), A6_da_sd);
  A6_d_s ~ lognormal(lognormal_mu(A6_ds_mu, A6_ds_sd), A6_ds_sd);
  A6_beta ~ lognormal(lognormal_mu(A6_beta_mu, A6_beta_sd), A6_beta_sd);
  A6_A_0 ~ lognormal(lognormal_mu(A6_A0_mu, A6_A0_sd), A6_A0_sd);

  // antigen 7
  A7_rho ~ lognormal(lognormal_mu(A7_rho_mu, A7_rho_sd), A7_rho_sd);
  A7_d_l ~ lognormal(lognormal_mu(A7_dl_mu, A7_dl_sd), A7_dl_sd);
  A7_d_a ~ lognormal(lognormal_mu(A7_da_mu, A7_da_sd), A7_da_sd);
  A7_d_s ~ lognormal(lognormal_mu(A7_ds_mu, A7_ds_sd), A7_ds_sd);
  A7_beta ~ lognormal(lognormal_mu(A7_beta_mu, A7_beta_sd), A7_beta_sd);
  A7_A_0 ~ lognormal(lognormal_mu(A7_A0_mu, A7_A0_sd), A7_A0_sd);

  // antigen 8
  A8_rho ~ lognormal(lognormal_mu(A8_rho_mu, A8_rho_sd), A8_rho_sd);
  A8_d_l ~ lognormal(lognormal_mu(A8_dl_mu, A8_dl_sd), A8_dl_sd);
  A8_d_a ~ lognormal(lognormal_mu(A8_da_mu, A8_da_sd), A8_da_sd);
  A8_d_s ~ lognormal(lognormal_mu(A8_ds_mu, A8_ds_sd), A8_ds_sd);
  A8_beta ~ lognormal(lognormal_mu(A8_beta_mu, A8_beta_sd), A8_beta_sd);
  A8_A_0 ~ lognormal(lognormal_mu(A8_A0_mu, A8_A0_sd), A8_A0_sd);

  // antigen 9
  A9_rho ~ lognormal(lognormal_mu(A9_rho_mu, A9_rho_sd), A9_rho_sd);
  A9_d_l ~ lognormal(lognormal_mu(A9_dl_mu, A9_dl_sd), A9_dl_sd);
  A9_d_a ~ lognormal(lognormal_mu(A9_da_mu, A9_da_sd), A9_da_sd);
  A9_d_s ~ lognormal(lognormal_mu(A9_ds_mu, A9_ds_sd), A9_ds_sd);
  A9_beta ~ lognormal(lognormal_mu(A9_beta_mu, A9_beta_sd), A9_beta_sd);
  A9_A_0 ~ lognormal(lognormal_mu(A9_A0_mu, A9_A0_sd), A9_A0_sd);

  // antigen 10
  A10_rho ~ lognormal(lognormal_mu(A10_rho_mu, A10_rho_sd), A10_rho_sd);
  A10_d_l ~ lognormal(lognormal_mu(A10_dl_mu, A10_dl_sd), A10_dl_sd);
  A10_d_a ~ lognormal(lognormal_mu(A10_da_mu, A10_da_sd), A10_da_sd);
  A10_d_s ~ lognormal(lognormal_mu(A10_ds_mu, A10_ds_sd), A10_ds_sd);
  A10_beta ~ lognormal(lognormal_mu(A10_beta_mu, A10_beta_sd), A10_beta_sd);
  A10_A_0 ~ lognormal(lognormal_mu(A10_A0_mu, A10_A0_sd), A10_A0_sd);

  // antigen 11
  A11_rho ~ lognormal(lognormal_mu(A11_rho_mu, A11_rho_sd), A11_rho_sd);
  A11_d_l ~ lognormal(lognormal_mu(A11_dl_mu, A11_dl_sd), A11_dl_sd);
  A11_d_a ~ lognormal(lognormal_mu(A11_da_mu, A11_da_sd), A11_da_sd);
  A11_d_s ~ lognormal(lognormal_mu(A11_ds_mu, A11_ds_sd), A11_ds_sd);
  A11_beta ~ lognormal(lognormal_mu(A11_beta_mu, A11_beta_sd), A11_beta_sd);
  A11_A_0 ~ lognormal(lognormal_mu(A11_A0_mu, A11_A0_sd), A11_A0_sd);

  // antigen 12
  A12_rho ~ lognormal(lognormal_mu(A12_rho_mu, A12_rho_sd), A12_rho_sd);
  A12_d_l ~ lognormal(lognormal_mu(A12_dl_mu, A12_dl_sd), A12_dl_sd);
  A12_d_a ~ lognormal(lognormal_mu(A12_da_mu, A12_da_sd), A12_da_sd);
  A12_d_s ~ lognormal(lognormal_mu(A12_ds_mu, A12_ds_sd), A12_ds_sd);
  A12_beta ~ lognormal(lognormal_mu(A12_beta_mu, A12_beta_sd), A12_beta_sd);
  A12_A_0 ~ lognormal(lognormal_mu(A12_A0_mu, A12_A0_sd), A12_A0_sd);

  // antigen 13
  A13_rho ~ lognormal(lognormal_mu(A13_rho_mu, A13_rho_sd), A13_rho_sd);
  A13_d_l ~ lognormal(lognormal_mu(A13_dl_mu, A13_dl_sd), A13_dl_sd);
  A13_d_a ~ lognormal(lognormal_mu(A13_da_mu, A13_da_sd), A13_da_sd);
  A13_d_s ~ lognormal(lognormal_mu(A13_ds_mu, A13_ds_sd), A13_ds_sd);
  A13_beta ~ lognormal(lognormal_mu(A13_beta_mu, A13_beta_sd), A13_beta_sd);
  A13_A_0 ~ lognormal(lognormal_mu(A13_A0_mu, A13_A0_sd), A13_A0_sd);

  // individual-level priors for individual we estimate TSI for
  // antigen 1
  A1_rho_TSI ~ lognormal(lognormal_mu(A1_rho_mu, A1_rho_sd), A1_rho_sd);
  A1_d_l_TSI ~ lognormal(lognormal_mu(A1_dl_mu, A1_dl_sd), A1_dl_sd);
  A1_d_a_TSI ~ lognormal(lognormal_mu(A1_da_mu, A1_da_sd), A1_da_sd);
  A1_d_s_TSI ~ lognormal(lognormal_mu(A1_ds_mu, A1_ds_sd), A1_ds_sd);
  A1_beta_TSI ~ lognormal(lognormal_mu(A1_beta_mu, A1_beta_sd), A1_beta_sd);
  A1_A_0_TSI ~ lognormal(lognormal_mu(A1_A0_mu, A1_A0_sd), A1_A0_sd);

  // antigen 2
  A2_rho_TSI ~ lognormal(lognormal_mu(A2_rho_mu, A2_rho_sd), A2_rho_sd);
  A2_d_l_TSI ~ lognormal(lognormal_mu(A2_dl_mu, A2_dl_sd), A2_dl_sd);
  A2_d_a_TSI ~ lognormal(lognormal_mu(A2_da_mu, A2_da_sd), A2_da_sd);
  A2_d_s_TSI ~ lognormal(lognormal_mu(A2_ds_mu, A2_ds_sd), A2_ds_sd);
  A2_beta_TSI ~ lognormal(lognormal_mu(A2_beta_mu, A2_beta_sd), A2_beta_sd);
  A2_A_0_TSI ~ lognormal(lognormal_mu(A2_A0_mu, A2_A0_sd), A2_A0_sd);

  // antigen 3
  A3_rho_TSI ~ lognormal(lognormal_mu(A3_rho_mu, A3_rho_sd), A3_rho_sd);
  A3_d_l_TSI ~ lognormal(lognormal_mu(A3_dl_mu, A3_dl_sd), A3_dl_sd);
  A3_d_a_TSI ~ lognormal(lognormal_mu(A3_da_mu, A3_da_sd), A3_da_sd);
  A3_d_s_TSI ~ lognormal(lognormal_mu(A3_ds_mu, A3_ds_sd), A3_ds_sd);
  A3_beta_TSI ~ lognormal(lognormal_mu(A3_beta_mu, A3_beta_sd), A3_beta_sd);
  A3_A_0_TSI ~ lognormal(lognormal_mu(A3_A0_mu, A3_A0_sd), A3_A0_sd);

  // antigen 4
  A4_rho_TSI ~ lognormal(lognormal_mu(A4_rho_mu, A4_rho_sd), A4_rho_sd);
  A4_d_l_TSI ~ lognormal(lognormal_mu(A4_dl_mu, A4_dl_sd), A4_dl_sd);
  A4_d_a_TSI ~ lognormal(lognormal_mu(A4_da_mu, A4_da_sd), A4_da_sd);
  A4_d_s_TSI ~ lognormal(lognormal_mu(A4_ds_mu, A4_ds_sd), A4_ds_sd);
  A4_beta_TSI ~ lognormal(lognormal_mu(A4_beta_mu, A4_beta_sd), A4_beta_sd);
  A4_A_0_TSI ~ lognormal(lognormal_mu(A4_A0_mu, A4_A0_sd), A4_A0_sd);

  // antigen 5
  A5_rho_TSI ~ lognormal(lognormal_mu(A5_rho_mu, A5_rho_sd), A5_rho_sd);
  A5_d_l_TSI ~ lognormal(lognormal_mu(A5_dl_mu, A5_dl_sd), A5_dl_sd);
  A5_d_a_TSI ~ lognormal(lognormal_mu(A5_da_mu, A5_da_sd), A5_da_sd);
  A5_d_s_TSI ~ lognormal(lognormal_mu(A5_ds_mu, A5_ds_sd), A5_ds_sd);
  A5_beta_TSI ~ lognormal(lognormal_mu(A5_beta_mu, A5_beta_sd), A5_beta_sd);
  A5_A_0_TSI ~ lognormal(lognormal_mu(A5_A0_mu, A5_A0_sd), A5_A0_sd);

  // antigen 6
  A6_rho_TSI ~ lognormal(lognormal_mu(A6_rho_mu, A6_rho_sd), A6_rho_sd);
  A6_d_l_TSI ~ lognormal(lognormal_mu(A6_dl_mu, A6_dl_sd), A6_dl_sd);
  A6_d_a_TSI ~ lognormal(lognormal_mu(A6_da_mu, A6_da_sd), A6_da_sd);
  A6_d_s_TSI ~ lognormal(lognormal_mu(A6_ds_mu, A6_ds_sd), A6_ds_sd);
  A6_beta_TSI ~ lognormal(lognormal_mu(A6_beta_mu, A6_beta_sd), A6_beta_sd);
  A6_A_0_TSI ~ lognormal(lognormal_mu(A6_A0_mu, A6_A0_sd), A6_A0_sd);

  // antigen 7
  A7_rho_TSI ~ lognormal(lognormal_mu(A7_rho_mu, A7_rho_sd), A7_rho_sd);
  A7_d_l_TSI ~ lognormal(lognormal_mu(A7_dl_mu, A7_dl_sd), A7_dl_sd);
  A7_d_a_TSI ~ lognormal(lognormal_mu(A7_da_mu, A7_da_sd), A7_da_sd);
  A7_d_s_TSI ~ lognormal(lognormal_mu(A7_ds_mu, A7_ds_sd), A7_ds_sd);
  A7_beta_TSI ~ lognormal(lognormal_mu(A7_beta_mu, A7_beta_sd), A7_beta_sd);
  A7_A_0_TSI ~ lognormal(lognormal_mu(A7_A0_mu, A7_A0_sd), A7_A0_sd);

  // antigen 8
  A8_rho_TSI ~ lognormal(lognormal_mu(A8_rho_mu, A8_rho_sd), A8_rho_sd);
  A8_d_l_TSI ~ lognormal(lognormal_mu(A8_dl_mu, A8_dl_sd), A8_dl_sd);
  A8_d_a_TSI ~ lognormal(lognormal_mu(A8_da_mu, A8_da_sd), A8_da_sd);
  A8_d_s_TSI ~ lognormal(lognormal_mu(A8_ds_mu, A8_ds_sd), A8_ds_sd);
  A8_beta_TSI ~ lognormal(lognormal_mu(A8_beta_mu, A8_beta_sd), A8_beta_sd);
  A8_A_0_TSI ~ lognormal(lognormal_mu(A8_A0_mu, A8_A0_sd), A8_A0_sd);

  // antigen 9
  A9_rho_TSI ~ lognormal(lognormal_mu(A9_rho_mu, A9_rho_sd), A9_rho_sd);
  A9_d_l_TSI ~ lognormal(lognormal_mu(A9_dl_mu, A9_dl_sd), A9_dl_sd);
  A9_d_a_TSI ~ lognormal(lognormal_mu(A9_da_mu, A9_da_sd), A9_da_sd);
  A9_d_s_TSI ~ lognormal(lognormal_mu(A9_ds_mu, A9_ds_sd), A9_ds_sd);
  A9_beta_TSI ~ lognormal(lognormal_mu(A9_beta_mu, A9_beta_sd), A9_beta_sd);
  A9_A_0_TSI ~ lognormal(lognormal_mu(A9_A0_mu, A9_A0_sd), A9_A0_sd);

  // antigen 10
  A10_rho_TSI ~ lognormal(lognormal_mu(A10_rho_mu, A10_rho_sd), A10_rho_sd);
  A10_d_l_TSI ~ lognormal(lognormal_mu(A10_dl_mu, A10_dl_sd), A10_dl_sd);
  A10_d_a_TSI ~ lognormal(lognormal_mu(A10_da_mu, A10_da_sd), A10_da_sd);
  A10_d_s_TSI ~ lognormal(lognormal_mu(A10_ds_mu, A10_ds_sd), A10_ds_sd);
  A10_beta_TSI ~ lognormal(lognormal_mu(A10_beta_mu, A10_beta_sd), A10_beta_sd);
  A10_A_0_TSI ~ lognormal(lognormal_mu(A10_A0_mu, A10_A0_sd), A10_A0_sd);

  // antigen 11
  A11_rho_TSI ~ lognormal(lognormal_mu(A11_rho_mu, A11_rho_sd), A11_rho_sd);
  A11_d_l_TSI ~ lognormal(lognormal_mu(A11_dl_mu, A11_dl_sd), A11_dl_sd);
  A11_d_a_TSI ~ lognormal(lognormal_mu(A11_da_mu, A11_da_sd), A11_da_sd);
  A11_d_s_TSI ~ lognormal(lognormal_mu(A11_ds_mu, A11_ds_sd), A11_ds_sd);
  A11_beta_TSI ~ lognormal(lognormal_mu(A11_beta_mu, A11_beta_sd), A11_beta_sd);
  A11_A_0_TSI ~ lognormal(lognormal_mu(A11_A0_mu, A11_A0_sd), A11_A0_sd);

  // antigen 12
  A12_rho_TSI ~ lognormal(lognormal_mu(A12_rho_mu, A12_rho_sd), A12_rho_sd);
  A12_d_l_TSI ~ lognormal(lognormal_mu(A12_dl_mu, A12_dl_sd), A12_dl_sd);
  A12_d_a_TSI ~ lognormal(lognormal_mu(A12_da_mu, A12_da_sd), A12_da_sd);
  A12_d_s_TSI ~ lognormal(lognormal_mu(A12_ds_mu, A12_ds_sd), A12_ds_sd);
  A12_beta_TSI ~ lognormal(lognormal_mu(A12_beta_mu, A12_beta_sd), A12_beta_sd);
  A12_A_0_TSI ~ lognormal(lognormal_mu(A12_A0_mu, A12_A0_sd), A12_A0_sd);

  // antigen 13
  A13_rho_TSI ~ lognormal(lognormal_mu(A13_rho_mu, A13_rho_sd), A13_rho_sd);
  A13_d_l_TSI ~ lognormal(lognormal_mu(A13_dl_mu, A13_dl_sd), A13_dl_sd);
  A13_d_a_TSI ~ lognormal(lognormal_mu(A13_da_mu, A13_da_sd), A13_da_sd);
  A13_d_s_TSI ~ lognormal(lognormal_mu(A13_ds_mu, A13_ds_sd), A13_ds_sd);
  A13_beta_TSI ~ lognormal(lognormal_mu(A13_beta_mu, A13_beta_sd), A13_beta_sd);
  A13_A_0_TSI ~ lognormal(lognormal_mu(A13_A0_mu, A13_A0_sd), A13_A0_sd);

  // hyperpriors
  // antigen 1
  A1_rho_mu ~ beta(8, 2);
  A1_dl_mu ~ lognormal(lognormal_mu(A1_dl_mean, A1_dl_SD), A1_dl_SD);
  A1_da_mu ~ lognormal(lognormal_mu(21, 0.2), 0.2);
  A1_ds_mu ~ lognormal(lognormal_mu(3.5, 0.3), 0.3);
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
  A2_da_mu ~ lognormal(lognormal_mu(21, 0.2), 0.2);
  A2_ds_mu ~ lognormal(lognormal_mu(3.5, 0.3), 0.3);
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
  A3_da_mu ~ lognormal(lognormal_mu(21, 0.2), 0.2);
  A3_ds_mu ~ lognormal(lognormal_mu(3.5, 0.3), 0.3);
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
  A4_da_mu ~ lognormal(lognormal_mu(21, 0.2), 0.2);
  A4_ds_mu ~ lognormal(lognormal_mu(3.5, 0.3), 0.3);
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
  A5_da_mu ~ lognormal(lognormal_mu(21, 0.2), 0.2);
  A5_ds_mu ~ lognormal(lognormal_mu(3.5, 0.3), 0.3);
  A5_beta_mu ~ lognormal(lognormal_mu(A5_beta_mean, A5_beta_SD), A5_beta_SD);
  A5_A0_mu ~ lognormal(lognormal_mu(A5_A0_mean, A5_A0_SD), A5_A0_SD);

  A5_rho_sd ~ lognormal(-0.5, 0.5);
  A5_dl_sd ~ lognormal(-0.5, 0.5);
  A5_da_sd ~ lognormal(-0.5, 0.5);
  A5_ds_sd ~ lognormal(-0.5, 0.5);
  A5_beta_sd ~ lognormal(-0.5, 0.5);
  A5_A0_sd ~ lognormal(-0.5, 0.5);

  // antigen 6
  A6_rho_mu ~ beta(8, 2);
  A6_dl_mu ~ lognormal(lognormal_mu(A6_dl_mean, A6_dl_SD), A6_dl_SD);
  A6_da_mu ~ lognormal(lognormal_mu(21, 0.2), 0.2);
  A6_ds_mu ~ lognormal(lognormal_mu(3.5, 0.3), 0.3);
  A6_beta_mu ~ lognormal(lognormal_mu(A6_beta_mean, A6_beta_SD), A6_beta_SD);
  A6_A0_mu ~ lognormal(lognormal_mu(A6_A0_mean, A6_A0_SD), A6_A0_SD);

  A6_rho_sd ~ lognormal(-0.5, 0.5);
  A6_dl_sd ~ lognormal(-0.5, 0.5);
  A6_da_sd ~ lognormal(-0.5, 0.5);
  A6_ds_sd ~ lognormal(-0.5, 0.5);
  A6_beta_sd ~ lognormal(-0.5, 0.5);
  A6_A0_sd ~ lognormal(-0.5, 0.5);

  // antigen 7
  A7_rho_mu ~ beta(8, 2);
  A7_dl_mu ~ lognormal(lognormal_mu(A7_dl_mean, A7_dl_SD), A7_dl_SD);
  A7_da_mu ~ lognormal(lognormal_mu(21, 0.2), 0.2);
  A7_ds_mu ~ lognormal(lognormal_mu(3.5, 0.3), 0.3);
  A7_beta_mu ~ lognormal(lognormal_mu(A7_beta_mean, A7_beta_SD), A7_beta_SD);
  A7_A0_mu ~ lognormal(lognormal_mu(A7_A0_mean, A7_A0_SD), A7_A0_SD);

  A7_rho_sd ~ lognormal(-0.5, 0.5);
  A7_dl_sd ~ lognormal(-0.5, 0.5);
  A7_da_sd ~ lognormal(-0.5, 0.5);
  A7_ds_sd ~ lognormal(-0.5, 0.5);
  A7_beta_sd ~ lognormal(-0.5, 0.5);
  A7_A0_sd ~ lognormal(-0.5, 0.5);

  // antigen 8
  A8_rho_mu ~ beta(8, 2);
  A8_dl_mu ~ lognormal(lognormal_mu(A8_dl_mean, A8_dl_SD), A8_dl_SD);
  A8_da_mu ~ lognormal(lognormal_mu(21, 0.2), 0.2);
  A8_ds_mu ~ lognormal(lognormal_mu(3.5, 0.3), 0.3);
  A8_beta_mu ~ lognormal(lognormal_mu(A8_beta_mean, A8_beta_SD), A8_beta_SD);
  A8_A0_mu ~ lognormal(lognormal_mu(A8_A0_mean, A8_A0_SD), A8_A0_SD);

  A8_rho_sd ~ lognormal(-0.5, 0.5);
  A8_dl_sd ~ lognormal(-0.5, 0.5);
  A8_da_sd ~ lognormal(-0.5, 0.5);
  A8_ds_sd ~ lognormal(-0.5, 0.5);
  A8_beta_sd ~ lognormal(-0.5, 0.5);
  A8_A0_sd ~ lognormal(-0.5, 0.5);

  // antigen 9
  A9_rho_mu ~ beta(8, 2);
  A9_dl_mu ~ lognormal(lognormal_mu(A9_dl_mean, A9_dl_SD), A9_dl_SD);
  A9_da_mu ~ lognormal(lognormal_mu(21, 0.2), 0.2);
  A9_ds_mu ~ lognormal(lognormal_mu(3.5, 0.3), 0.3);
  A9_beta_mu ~ lognormal(lognormal_mu(A9_beta_mean, A9_beta_SD), A9_beta_SD);
  A9_A0_mu ~ lognormal(lognormal_mu(A9_A0_mean, A9_A0_SD), A9_A0_SD);

  A9_rho_sd ~ lognormal(-0.5, 0.5);
  A9_dl_sd ~ lognormal(-0.5, 0.5);
  A9_da_sd ~ lognormal(-0.5, 0.5);
  A9_ds_sd ~ lognormal(-0.5, 0.5);
  A9_beta_sd ~ lognormal(-0.5, 0.5);
  A9_A0_sd ~ lognormal(-0.5, 0.5);

  // antigen 10
  A10_rho_mu ~ beta(8, 2);
  A10_dl_mu ~ lognormal(lognormal_mu(A10_dl_mean, A10_dl_SD), A10_dl_SD);
  A10_da_mu ~ lognormal(lognormal_mu(21, 0.2), 0.2);
  A10_ds_mu ~ lognormal(lognormal_mu(3.5, 0.3), 0.3);
  A10_beta_mu ~ lognormal(lognormal_mu(A10_beta_mean, A10_beta_SD), A10_beta_SD);
  A10_A0_mu ~ lognormal(lognormal_mu(A10_A0_mean, A10_A0_SD), A10_A0_SD);

  A10_rho_sd ~ lognormal(-0.5, 0.5);
  A10_dl_sd ~ lognormal(-0.5, 0.5);
  A10_da_sd ~ lognormal(-0.5, 0.5);
  A10_ds_sd ~ lognormal(-0.5, 0.5);
  A10_beta_sd ~ lognormal(-0.5, 0.5);
  A10_A0_sd ~ lognormal(-0.5, 0.5);

  // antigen 11
  A11_rho_mu ~ beta(8, 2);
  A11_dl_mu ~ lognormal(lognormal_mu(A11_dl_mean, A11_dl_SD), A11_dl_SD);
  A11_da_mu ~ lognormal(lognormal_mu(21, 0.2), 0.2);
  A11_ds_mu ~ lognormal(lognormal_mu(3.5, 0.3), 0.3);
  A11_beta_mu ~ lognormal(lognormal_mu(A11_beta_mean, A11_beta_SD), A11_beta_SD);
  A11_A0_mu ~ lognormal(lognormal_mu(A11_A0_mean, A11_A0_SD), A11_A0_SD);

  A11_rho_sd ~ lognormal(-0.5, 0.5);
  A11_dl_sd ~ lognormal(-0.5, 0.5);
  A11_da_sd ~ lognormal(-0.5, 0.5);
  A11_ds_sd ~ lognormal(-0.5, 0.5);
  A11_beta_sd ~ lognormal(-0.5, 0.5);
  A11_A0_sd ~ lognormal(-0.5, 0.5);

  // antigen 12
  A12_rho_mu ~ beta(8, 2);
  A12_dl_mu ~ lognormal(lognormal_mu(A12_dl_mean, A12_dl_SD), A12_dl_SD);
  A12_da_mu ~ lognormal(lognormal_mu(21, 0.2), 0.2);
  A12_ds_mu ~ lognormal(lognormal_mu(3.5, 0.3), 0.3);
  A12_beta_mu ~ lognormal(lognormal_mu(A12_beta_mean, A12_beta_SD), A12_beta_SD);
  A12_A0_mu ~ lognormal(lognormal_mu(A12_A0_mean, A12_A0_SD), A12_A0_SD);

  A12_rho_sd ~ lognormal(-0.5, 0.5);
  A12_dl_sd ~ lognormal(-0.5, 0.5);
  A12_da_sd ~ lognormal(-0.5, 0.5);
  A12_ds_sd ~ lognormal(-0.5, 0.5);
  A12_beta_sd ~ lognormal(-0.5, 0.5);
  A12_A0_sd ~ lognormal(-0.5, 0.5);

  // antigen 13
  A13_rho_mu ~ beta(8, 2);
  A13_dl_mu ~ lognormal(lognormal_mu(A13_dl_mean, A13_dl_SD), A13_dl_SD);
  A13_da_mu ~ lognormal(lognormal_mu(21, 0.2), 0.2);
  A13_ds_mu ~ lognormal(lognormal_mu(3.5, 0.3), 0.3);
  A13_beta_mu ~ lognormal(lognormal_mu(A13_beta_mean, A13_beta_SD), A13_beta_SD);
  A13_A0_mu ~ lognormal(lognormal_mu(A13_A0_mean, A13_A0_SD), A13_A0_SD);

  A13_rho_sd ~ lognormal(-0.5, 0.5);
  A13_dl_sd ~ lognormal(-0.5, 0.5);
  A13_da_sd ~ lognormal(-0.5, 0.5);
  A13_ds_sd ~ lognormal(-0.5, 0.5);
  A13_beta_sd ~ lognormal(-0.5, 0.5);
  A13_A0_sd ~ lognormal(-0.5, 0.5);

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
    vector[size_tau[i]] A6_beta_seg = segment(A6_beta, sum(size_tau[:i-1])+1, size_tau[i]);
    vector[size_tau[i]] A7_beta_seg = segment(A7_beta, sum(size_tau[:i-1])+1, size_tau[i]);
    vector[size_tau[i]] A8_beta_seg = segment(A8_beta, sum(size_tau[:i-1])+1, size_tau[i]);
    vector[size_tau[i]] A9_beta_seg = segment(A9_beta, sum(size_tau[:i-1])+1, size_tau[i]);
    vector[size_tau[i]] A10_beta_seg = segment(A10_beta, sum(size_tau[:i-1])+1, size_tau[i]);
    vector[size_tau[i]] A11_beta_seg = segment(A11_beta, sum(size_tau[:i-1])+1, size_tau[i]);
    vector[size_tau[i]] A12_beta_seg = segment(A12_beta, sum(size_tau[:i-1])+1, size_tau[i]);
    vector[size_tau[i]] A13_beta_seg = segment(A13_beta, sum(size_tau[:i-1])+1, size_tau[i]);

    vector[size_data[i]] A1_pred_ab = A1_A_0[i]*exp(-A1_r_l[i]*time_seg);
    vector[size_data[i]] A2_pred_ab = A2_A_0[i]*exp(-A2_r_l[i]*time_seg);
    vector[size_data[i]] A3_pred_ab = A3_A_0[i]*exp(-A3_r_l[i]*time_seg);
    vector[size_data[i]] A4_pred_ab = A4_A_0[i]*exp(-A4_r_l[i]*time_seg);
    vector[size_data[i]] A5_pred_ab = A5_A_0[i]*exp(-A5_r_l[i]*time_seg);
    vector[size_data[i]] A6_pred_ab = A6_A_0[i]*exp(-A6_r_l[i]*time_seg);
    vector[size_data[i]] A7_pred_ab = A7_A_0[i]*exp(-A7_r_l[i]*time_seg);
    vector[size_data[i]] A8_pred_ab = A8_A_0[i]*exp(-A8_r_l[i]*time_seg);
    vector[size_data[i]] A9_pred_ab = A9_A_0[i]*exp(-A9_r_l[i]*time_seg);
    vector[size_data[i]] A10_pred_ab = A10_A_0[i]*exp(-A10_r_l[i]*time_seg);
    vector[size_data[i]] A11_pred_ab = A11_A_0[i]*exp(-A11_r_l[i]*time_seg);
    vector[size_data[i]] A12_pred_ab = A12_A_0[i]*exp(-A12_r_l[i]*time_seg);
    vector[size_data[i]] A13_pred_ab = A13_A_0[i]*exp(-A13_r_l[i]*time_seg);

    for (j in 1:num_elements(time_seg)) { // loop through each time point
      for (k in 1:num_elements(tau_seg)) {
        A1_pred_ab[j] += biphasic_model(A1_r_a[i], A1_r_s[i], A1_r_l[i], A1_A_0[i], A1_beta_seg[k], A1_rho[i], time_seg[j], tau_seg[k]);
        A2_pred_ab[j] += biphasic_model(A2_r_a[i], A2_r_s[i], A2_r_l[i], A2_A_0[i], A2_beta_seg[k], A2_rho[i], time_seg[j], tau_seg[k]);
        A3_pred_ab[j] += biphasic_model(A3_r_a[i], A3_r_s[i], A3_r_l[i], A3_A_0[i], A3_beta_seg[k], A3_rho[i], time_seg[j], tau_seg[k]);
        A4_pred_ab[j] += biphasic_model(A4_r_a[i], A4_r_s[i], A4_r_l[i], A4_A_0[i], A4_beta_seg[k], A4_rho[i], time_seg[j], tau_seg[k]);
        A5_pred_ab[j] += biphasic_model(A5_r_a[i], A5_r_s[i], A5_r_l[i], A5_A_0[i], A5_beta_seg[k], A5_rho[i], time_seg[j], tau_seg[k]);
        A6_pred_ab[j] += biphasic_model(A6_r_a[i], A6_r_s[i], A6_r_l[i], A6_A_0[i], A6_beta_seg[k], A6_rho[i], time_seg[j], tau_seg[k]);
        A7_pred_ab[j] += biphasic_model(A7_r_a[i], A7_r_s[i], A7_r_l[i], A7_A_0[i], A7_beta_seg[k], A7_rho[i], time_seg[j], tau_seg[k]);
        A8_pred_ab[j] += biphasic_model(A8_r_a[i], A8_r_s[i], A8_r_l[i], A8_A_0[i], A8_beta_seg[k], A8_rho[i], time_seg[j], tau_seg[k]);
        A9_pred_ab[j] += biphasic_model(A9_r_a[i], A9_r_s[i], A9_r_l[i], A9_A_0[i], A9_beta_seg[k], A9_rho[i], time_seg[j], tau_seg[k]);
        A10_pred_ab[j] += biphasic_model(A10_r_a[i], A10_r_s[i], A10_r_l[i], A10_A_0[i], A10_beta_seg[k], A10_rho[i], time_seg[j], tau_seg[k]);
        A11_pred_ab[j] += biphasic_model(A11_r_a[i], A11_r_s[i], A11_r_l[i], A11_A_0[i], A11_beta_seg[k], A11_rho[i], time_seg[j], tau_seg[k]);
        A12_pred_ab[j] += biphasic_model(A12_r_a[i], A12_r_s[i], A12_r_l[i], A12_A_0[i], A12_beta_seg[k], A12_rho[i], time_seg[j], tau_seg[k]);
        A13_pred_ab[j] += biphasic_model(A13_r_a[i], A13_r_s[i], A13_r_l[i], A13_A_0[i], A13_beta_seg[k], A13_rho[i], time_seg[j], tau_seg[k]);
      }
    }
    segment(A1_y, sum(size_data[:i-1])+1, size_data[i]) ~ lognormal(vlognormal_mu(A1_pred_ab, rate), rate);
    segment(A2_y, sum(size_data[:i-1])+1, size_data[i]) ~ lognormal(vlognormal_mu(A2_pred_ab, rate), rate);
    segment(A3_y, sum(size_data[:i-1])+1, size_data[i]) ~ lognormal(vlognormal_mu(A3_pred_ab, rate), rate);
    segment(A4_y, sum(size_data[:i-1])+1, size_data[i]) ~ lognormal(vlognormal_mu(A4_pred_ab, rate), rate);
    segment(A5_y, sum(size_data[:i-1])+1, size_data[i]) ~ lognormal(vlognormal_mu(A5_pred_ab, rate), rate);
    segment(A6_y, sum(size_data[:i-1])+1, size_data[i]) ~ lognormal(vlognormal_mu(A6_pred_ab, rate), rate);
    segment(A7_y, sum(size_data[:i-1])+1, size_data[i]) ~ lognormal(vlognormal_mu(A7_pred_ab, rate), rate);
    segment(A8_y, sum(size_data[:i-1])+1, size_data[i]) ~ lognormal(vlognormal_mu(A8_pred_ab, rate), rate);
    segment(A9_y, sum(size_data[:i-1])+1, size_data[i]) ~ lognormal(vlognormal_mu(A9_pred_ab, rate), rate);
    segment(A10_y, sum(size_data[:i-1])+1, size_data[i]) ~ lognormal(vlognormal_mu(A10_pred_ab, rate), rate);
    segment(A11_y, sum(size_data[:i-1])+1, size_data[i]) ~ lognormal(vlognormal_mu(A11_pred_ab, rate), rate);
    segment(A12_y, sum(size_data[:i-1])+1, size_data[i]) ~ lognormal(vlognormal_mu(A12_pred_ab, rate), rate);
    segment(A13_y, sum(size_data[:i-1])+1, size_data[i]) ~ lognormal(vlognormal_mu(A13_pred_ab, rate), rate);
  }
  vector[LLD_size] A1_pred_LLD;
  vector[LLD_size] A2_pred_LLD;
  vector[LLD_size] A3_pred_LLD;
  vector[LLD_size] A4_pred_LLD;
  vector[LLD_size] A5_pred_LLD;
  vector[LLD_size] A6_pred_LLD;
  vector[LLD_size] A7_pred_LLD;
  vector[LLD_size] A8_pred_LLD;
  vector[LLD_size] A9_pred_LLD;
  vector[LLD_size] A10_pred_LLD;
  vector[LLD_size] A11_pred_LLD;
  vector[LLD_size] A12_pred_LLD;
  vector[LLD_size] A13_pred_LLD;

  for (n in 1:LLD_size) {
    A1_pred_LLD[n] = biphasic_model_TSI(A1_r_a_TSI, A1_r_s_TSI, A1_r_l_TSI, A1_A_0_TSI, A1_beta_TSI, A1_rho_TSI, delta, LLD_times[n]);
    A2_pred_LLD[n] = biphasic_model_TSI(A2_r_a_TSI, A2_r_s_TSI, A2_r_l_TSI, A2_A_0_TSI, A2_beta_TSI, A2_rho_TSI, delta, LLD_times[n]);
    A3_pred_LLD[n] = biphasic_model_TSI(A3_r_a_TSI, A3_r_s_TSI, A3_r_l_TSI, A3_A_0_TSI, A3_beta_TSI, A3_rho_TSI, delta, LLD_times[n]);
    A4_pred_LLD[n] = biphasic_model_TSI(A4_r_a_TSI, A4_r_s_TSI, A4_r_l_TSI, A4_A_0_TSI, A4_beta_TSI, A4_rho_TSI, delta, LLD_times[n]);
    A5_pred_LLD[n] = biphasic_model_TSI(A5_r_a_TSI, A5_r_s_TSI, A5_r_l_TSI, A5_A_0_TSI, A5_beta_TSI, A5_rho_TSI, delta, LLD_times[n]);
    A6_pred_LLD[n] = biphasic_model_TSI(A6_r_a_TSI, A6_r_s_TSI, A6_r_l_TSI, A6_A_0_TSI, A6_beta_TSI, A6_rho_TSI, delta, LLD_times[n]);
    A7_pred_LLD[n] = biphasic_model_TSI(A7_r_a_TSI, A7_r_s_TSI, A7_r_l_TSI, A7_A_0_TSI, A7_beta_TSI, A7_rho_TSI, delta, LLD_times[n]);
    A8_pred_LLD[n] = biphasic_model_TSI(A8_r_a_TSI, A8_r_s_TSI, A8_r_l_TSI, A8_A_0_TSI, A8_beta_TSI, A8_rho_TSI, delta, LLD_times[n]);
    A9_pred_LLD[n] = biphasic_model_TSI(A9_r_a_TSI, A9_r_s_TSI, A9_r_l_TSI, A9_A_0_TSI, A9_beta_TSI, A9_rho_TSI, delta, LLD_times[n]);
    A10_pred_LLD[n] = biphasic_model_TSI(A10_r_a_TSI, A10_r_s_TSI, A10_r_l_TSI, A10_A_0_TSI, A10_beta_TSI, A10_rho_TSI, delta, LLD_times[n]);
    A11_pred_LLD[n] = biphasic_model_TSI(A11_r_a_TSI, A11_r_s_TSI, A11_r_l_TSI, A11_A_0_TSI, A11_beta_TSI, A11_rho_TSI, delta, LLD_times[n]);
    A12_pred_LLD[n] = biphasic_model_TSI(A12_r_a_TSI, A12_r_s_TSI, A12_r_l_TSI, A12_A_0_TSI, A12_beta_TSI, A12_rho_TSI, delta, LLD_times[n]);
    A13_pred_LLD[n] = biphasic_model_TSI(A13_r_a_TSI, A13_r_s_TSI, A13_r_l_TSI, A13_A_0_TSI, A13_beta_TSI, A13_rho_TSI, delta, LLD_times[n]);
  }
  A1_LLD_ab ~ lognormal(vlognormal_mu(A1_pred_LLD, rate), rate);
  A2_LLD_ab ~ lognormal(vlognormal_mu(A2_pred_LLD, rate), rate);
  A3_LLD_ab ~ lognormal(vlognormal_mu(A3_pred_LLD, rate), rate);
  A4_LLD_ab ~ lognormal(vlognormal_mu(A4_pred_LLD, rate), rate);
  A5_LLD_ab ~ lognormal(vlognormal_mu(A5_pred_LLD, rate), rate);
  A6_LLD_ab ~ lognormal(vlognormal_mu(A6_pred_LLD, rate), rate);
  A7_LLD_ab ~ lognormal(vlognormal_mu(A7_pred_LLD, rate), rate);
  A8_LLD_ab ~ lognormal(vlognormal_mu(A8_pred_LLD, rate), rate);
  A9_LLD_ab ~ lognormal(vlognormal_mu(A9_pred_LLD, rate), rate);
  A10_LLD_ab ~ lognormal(vlognormal_mu(A10_pred_LLD, rate), rate);
  A11_LLD_ab ~ lognormal(vlognormal_mu(A11_pred_LLD, rate), rate);
  A12_LLD_ab ~ lognormal(vlognormal_mu(A12_pred_LLD, rate), rate);
  A13_LLD_ab ~ lognormal(vlognormal_mu(A13_pred_LLD, rate), rate);
}



