#### Code associated with the following manuscript:
# Freedman, Cook, and Engelstaedter, 2024, "The prevalence of secondary symbionts across scale insects"
 ### PACKAGES ####
sapply(
  c("bayesplot",
    "brms",
    "tidybayes",
    "dplyr",
    "tidyr", 
    "rstan",
    "ggplot2",
    "posterior",
    "xtable",
    "readr",
    "stringr"
  ),
  library,
  character.only = TRUE
)
 
### THEME SETS ####
 theme_set <- theme_bw() +
   theme(
     panel.grid = element_blank(),
     axis.text = element_text(size = 15),
     axis.title = element_text(size = 15),
     title = element_text(size = 22),
     strip.background = element_blank(),
     strip.text = element_text(size = 15),
     panel.spacing = unit(1, "lines")
   )

### PARAMETERS FROM LITERATURE ####
 
 # Parameters for simulations
 param_list <- list(
   arthropods = c("alpha" = 0.159, "beta" = 0.384),
   coccomorpha = c("alpha" = 0.535, "beta" = 1.454)
 )
### FUNCTIONS ####
### Simulated data creation ####

# Simulate Data for Species Sampling
#
# Generates simulated data for species sampling based on given parameters for alpha, beta, 
# the number of species, and sample size ranges.
#
# ____ ARGUMENTS ____
#
#  alpha: [Numeric]. Parameter for the beta distribution.
#  beta: [Numeric]. Parameter for the beta distribution.
#  nSpecies: [Integer]. Number of species for which to simulate data.
#  sample_range: [Numeric vector of length 2]. Specifies the minimum and maximum sample sizes for each species.
#  If `fixed_sample_size` is `TRUE`, this will be ignored.
#  fixed_sample_size: [Logical]. If `TRUE`, a fixed sample size is used for each species. Default is `FALSE`.
#
#____ RETURNS ___
#
#  A data frame containing simulated data with the following columns:
# 
#   Species: Species identifiers.
#   SampleSize: The sample size drawn for each species.
#   Infected: Simulated number of infected specimens for each species.
# 

make_sim_data <- function(alpha = alpha,
                          beta = beta,
                          nSpecies = specs,
                          sample_range = NA,
                          fixed_sample_size = FALSE #vector with minimum and maximum sample sizes for each species
){ #column name to draw from
  
  
  if(fixed_sample_size == FALSE){
    sizes <- seq(sample_range[1],
                 sample_range[2], 1)
    nSpecs <- seq(1, nSpecies, 1)
    nSpecimens <- sample(sizes,
                         length(nSpecs),
                         replace = TRUE)
  } else{
    nSpecimens <- sample_range
    nSpecs <- nSpecies
  }
  dats <- data.frame(
    Species = nSpecs,
    nSpecimens = nSpecimens,
    prob = rbeta(nSpecimens,
                 alpha,
                 beta), #the initial beta function
    nInfected = rep(NA, length(nSpecs))
  )
  #get nInfected
  dats$nInfected <- rbinom(length(nSpecs),
                           size = as.numeric(dats$nSpecimens),
                           prob = as.numeric(dats$prob))
  return(dats)
}

# Generate and Save Simulated Data
#
# This function generates a specified number of simulated datasets based on 
# input parameters and saves them to a file in RDS format.
#
#____ ARGUMENTS ____
#
#  param_set Named vector containing simulation parameters, 
#  specifically `alpha` and `beta` for the simulation.
#  nSpecies: [Integer]. Number of species to include in each simulated dataset.
#  sim_num: [Integer] Number of simulation iterations to perform.
#  filename: [Character]. Path to the file where the simulation results will be saved.
#
# ____ RETURNS ____ 
#
# This function does not return anything but saves the simulation results 
#   as an RDS file.

generate_simulations <- function(param_set, 
                                 nSpecies, 
                                 sim_num, 
                                 filename) {
    sim_details <-
      c(param_set["alpha"],
        param_set["beta"],
        sim_num = sim_num,
        max_sample_size = 500)
    sims <- lapply(1:sim_num, function(i) {
      make_sim_data(
        nSpecies = nSpecies,
        alpha = param_set["alpha"],
        beta = param_set["beta"],
        sample_range = c(1, 500)
      )
    })
    
    sim_list = list(sim_details = sim_details, dataframes = sims)
    # Save the results
    saveRDS(sim_list, file = filename)
  }


### Running bayesian statistics ####

# Create Priors for Beta-Binomial and Gamma Distributions
#
#  alphaB Numeric. The alpha parameter of the beta distribution.
#  betaB Numeric. The beta parameter of the beta distribution.
#  gamvar Numeric. The variance of the gamma distribution.
#
# ____ RETURNS ____ 
#
# A list containing:
#   A named vector of calculated parameters for the distributions.
#   A list with two components: `int_prior` (Stan variable definitions) 
#     and `brm_prior` (priors for the beta-binomial model in `brms`)

make_prior <- function(alphaB, betaB, gamvar){
  alphaB <- alphaB
  betaB <- betaB
  mu <- alphaB / (alphaB + betaB)
  phi <- alphaB + betaB
  alphaG <- mu ^ 2 / gamvar
  betaG <- mu / gamvar
  
  params <- c(alphaB = alphaB,
              betaB = betaB,
              mu = mu,
              phi = phi,
              gamvar = gamvar,
              alphaG = alphaG,
              betaG = betaG)
  
  int_prior <- brms::stanvar(x = params["alphaG"], name = "gamma_alpha")+
    brms::stanvar(x = params["betaG"], name = "gamma_beta")
  brm_prior <-  c(
    brms::prior(gamma(gamma_alpha, gamma_beta), coef = Intercept),
    brms::prior(exponential(1), class = phi)
  )
  priors <- list(int_prior = int_prior,
                 brm_prior = brm_prior)
  return(list(params = params, priors = priors))
}

#### priors made here  ####
# different variance
gam_vars <- c(wide = 0.01,
              medium = 0.001,
              narrow = 0.0001)

# make priors
arth_priors <- lapply(gam_vars,
                      function(x)
                        make_prior(
                          alphaB = param_list$arthropods[[1]],
                          betaB = param_list$arthropods[[2]],
                          gamvar = x
                        ))



scale_priors <- lapply(gam_vars, function(x)
  make_prior(
    alphaB = param_list$coccomorpha[[1]],
    betaB = param_list$coccomorpha[[2]],
    gamvar = x
  ))




# Run Bayesian Models on Symbiont Occurrence Data
#
# This function applies Bayesian models to a dataset of symbiont occurrence using specified priors.
#
#____ ARGUMENTS ____
#
#  data: [Data frame]. The dataset containing symbiont occurrence information, 
#   including columns for the number of infected specimens (`nInfected`) and 
#   the total number of specimens examined (`nSpecimens`).
#  prior: [List]. A list of prior distributions and Stan variables generated for use in the `brms` package.
#  iter: [numeric]. number of iterations for the model run
#  warmup [numeric]. how many iterations should be dedicated to the burnin
#  control named vector. Additional parameters for model run such as adapt delta
# ____ RETURNS ____
#
#   A list of brmsfit objects, one for each set of priors provided.

run_models <- function(data, 
                       priors, 
                       iteration = 5000, 
                       burnin = 2000,
                       controls = control) {
    brm(
      nInfected | trials(nSpecimens) ~ 0 + Intercept,
      data = data,
      prior = priors$brm_priors,
      stanvars = priors$int_prior,
      family = beta_binomial(link = "identity", link_phi = "identity"),
      iter = iteration,
      warmup = burnin,
      control = controls,
      cores = 8
    )
}

### Post processing ####

# Calculate the Alpha Parameter for Beta Distribution
#
#____ ARGUMENTS ____
# 
# b_int: [Numeric]. The intercept parameter (mu)
#  phi: [Numeric.] The precision parameter that controls the shape of the beta distribution.
#
# ____ RETURNS ____ 
#
# Numeric. The calculated `alpha` parameter for the beta distribution.
# 
calc_alpha <- function(b_int, phi){
  alpha <-  b_int * phi
  return(alpha)
}

# Calculate the Beta Parameter for Beta Distribution
#
#____ ARGUMENTS ____
#
#  b_int Numeric. The intercept parameter.
#  phi Numeric. The precision parameter that controls the shape of the beta distribution.
#
# ____ RETURNS ____ 
#
# Numeric. The calculated `beta` parameter for the beta distribution.

calc_beta <- function(b_int, phi){
  beta <- (1 - b_int) * phi
  return(beta)
}

# Calculate a Probability from the Incomplete Beta Distribution from Sanei et al., 
#
#____ ARGUMENTS ____
#
#  n: [integer] value representing the total number of trials or samples.
#  k: [integer] or numeric value representing the number of successes (or specific outcome).
#  alpha: [numeric] value representing the shape parameter \( \alpha \) for the beta distribution.
#  beta: [numeric] value representing the shape parameter \( \beta \) for the beta distribution.
#  thresh: [numeric] value representing the threshold (lower bound for the incomplete beta function).
#
# ____ RETURNS ____ 
#
#  A numeric estimation of infection probability of symbiont.

iBeta <- function(x, a, b) {
  pbeta(x, a, b) * beta(a, b)
}

PHD <- function(n, k, alpha, beta, thresh) {
  1 - iBeta(
    thresh, k + alpha, n - k + beta) * 
    gamma(n + alpha + beta) / (gamma(k + alpha) * gamma(n - k + beta))

}

# Function to estimate the infection proportion from hilgenbocker et al., 2015
est_infection <- function(alpha, beta, lower, upper) {
  f <- function(y) {
    gamma(alpha + beta) / (gamma(alpha) * gamma(beta)) * y^(alpha - 1) * (1 - y)^(beta - 1)
  }
  
  result <- integrate(f, lower = lower, upper = upper)
  
  return(result$value)
}

PHDExp <- function(n, k, alpha, beta, thresh) {
  a_post <- k + alpha
  b_post <- n - k + beta

  log_pb <- pbeta(thresh, a_post, b_post, log.p = TRUE)

  est <- 1 - exp(log_pb)
  return(est)
}



#### summaries ####

# Get Average Diagnostic Results for Plotting
#
# Extracts the results and diagnostic summaries (e.g., mean, median, SD) 
# for a list of `brmsfit` models for the following parameters:
# - `b_Intercept`: Intercept of the model
# - `phi`: Precision of the beta distribution.
# - `lprior`: Log prior.
# - `lp__`: Log posterior.
#
#  The following summary statistics are stored:
# - Mean, Median, Standard Deviation (SD), Mean Absolute Deviation (MAD),
# - 5th and 95th percentiles (q5, q95), R-hat, Effective Sample Size (ESS) for bulk and tail.
#
#____ ARGUMENTS ____
#
#  models List  of `brmsfit` models.
#  mod_name character. Column name for model sublist names.
# 
# ____ RETURNS ____ 
#
# A data frame containing the diagnostics for each model's variables of interest
#         (b_Intercept, phi, lprior, lp__), with rows corresponding to each model in the input list.

# Function to get results and diagnostics
get_res_and_diag <- function(models, mod_name = "prior") {
  averages <- list(
    av_b_intercept = data.frame(
      Variable = rep(NA, length(models)),
      mean = NA,
      median = NA,
      sd = NA,
      mad = NA,
      q5 = NA,
      q95 = NA,
      rhat = NA,
      ess_bulk = NA,
      ess_tail = NA
    ),
    av_phi = data.frame(
      Variable = rep(NA, length(models)),
      mean = NA,
      median = NA,
      sd = NA,
      mad = NA,
      q5 = NA,
      q95 = NA,
      rhat = NA,
      ess_bulk = NA,
      ess_tail = NA
    ),
    av_lprior = data.frame(
      Variable = rep(NA, length(models)),
      mean = NA,
      median = NA,
      sd = NA,
      mad = NA,
      q5 = NA,
      q95 = NA,
      rhat = NA,
      ess_bulk = NA,
      ess_tail = NA
    ),
    av_lp_ = data.frame(
      Variable = rep(NA, length(models)),
      mean = NA,
      median = NA,
      sd = NA,
      mad = NA,
      q5 = NA,
      q95 = NA,
      rhat = NA,
      ess_bulk = NA,
      ess_tail = NA
    )
  )
  
  for (i in seq_along(models)) {
    draw_sums <- posterior::summarise_draws(models[[i]])
    names <- names(models)[i]
    averages[["av_b_intercept"]][i, ] <- draw_sums[draw_sums$variable == "b_Intercept", ]
    averages[["av_b_intercept"]][i, mod_name] <- names
    
    averages[["av_phi"]][i, ] <- draw_sums[draw_sums$variable == "phi", ]
    averages[["av_phi"]][i, mod_name] <- names
    
    averages[["av_lprior"]][i, ] <- draw_sums[draw_sums$variable == "lprior", ]
    averages[["av_lprior"]][i, mod_name] <- names
    
    averages[["av_lp_"]][i, ] <- draw_sums[draw_sums$variable == "lp__", ]
    averages[["av_lp_"]][i, mod_name] <- names
  }
  
  av_df <- dplyr::bind_rows(averages)
  
  return(av_df)
}


# quick posterior predictive check 

# Generate and Arrange Posterior Predictive Check (PPC) Plots for Multiple Models
#
#____ ARGUMENTS ____
#
#  models A list of models, where each model is a brms object.
#
# ____ RETURNS ____ 
#
# A `ggarrange` plot object containing the PPC plots for each sublist in the 
#   specified models list.
#
plot_ppc_all_models <- function(models,dataset_name) {
  ppc_plots <- list()
  for (i in seq_along(models)) {
    prior <- names(models)[i]
    model <- models[[i]]
    ppc_plot <- pp_check(model, ndraws = 100) + 
      ggtitle(paste(prior, "\ndata:", dataset_name)) + 
      theme_minimal()
    ppc_plots[[i]] <- ppc_plot
  }
  ggpubr::ggarrange(
    plotlist = ppc_plots, 
    ncol = 1, 
    nrow = 3
  )
}





