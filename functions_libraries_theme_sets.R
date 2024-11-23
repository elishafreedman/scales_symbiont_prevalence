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

#' Simulate Data for Species Sampling
#'
#' Generates simulated data for species sampling based on given parameters for alpha, beta, 
#' the number of species, and sample size ranges.
#'
#' @param alpha Numeric. Parameter for the beta distribution.
#' @param beta Numeric. Parameter for the beta distribution.
#' @param nSpecies Integer. Number of species for which to simulate data.
#' @param sample_range Numeric vector of length 2. Specifies the minimum and maximum sample sizes for each species.
#'   If `fixed_sample_size` is `TRUE`, this will be ignored.
#' @param fixed_sample_size Logical. If `TRUE`, a fixed sample size is used for each species. Default is `FALSE`.
#'
#' @return A data frame containing simulated data with the following columns:
#' \itemize{
#'   \item \code{Species}: Species identifiers.
#'   \item \code{SampleSize}: The sample size drawn for each species.
#'   \item \code{Infected}: Simulated number of infected specimens for each species.
#' }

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

#' Generate and Save Simulated Data
#'
#' This function generates a specified number of simulated datasets based on 
#' input parameters and saves them to a file in RDS format.
#'
#' @param param_set Named vector containing simulation parameters, 
#'   specifically `alpha` and `beta` for the simulation.
#' @param nSpecies Integer. Number of species to include in each simulated dataset.
#' @param sim_num Integer. Number of simulation iterations to perform.
#' @param filename Character. Path to the file where the simulation results will be saved.
#'
#' @return This function does not return anything but saves the simulation results 
#'   as an RDS file.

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

#' Create Priors for Beta-Binomial and Gamma Distributions
#'
#' @param alphaB Numeric. The alpha parameter of the beta distribution.
#' @param betaB Numeric. The beta parameter of the beta distribution.
#' @param gamvar Numeric. The variance of the gamma distribution.
#'
#' @return A list containing:
#'   \item{params}{A named vector of calculated parameters for the distributions.}
#'   \item{priors}{A list with two components: `int_prior` (Stan variable definitions) 
#'   and `brm_prior` (priors for the beta-binomial model in `brms`).}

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




#' Run Bayesian Models on Symbiont Occurrence Data
#'
#' This function applies Bayesian models to a dataset of symbiont occurrence using specified priors.
#'
#' @param data Data frame. The dataset containing symbiont occurrence information, 
#'   including columns for the number of infected specimens (`nInfected`) and 
#'   the total number of specimens examined (`nSpecimens`).
#' @param priors List. A list of prior distributions and Stan variables generated for use in the `brms` package.
#' @param iter numeric. number of iterations for the model run
#' @param warmup numeric. how many iterations should be dedicated to the burnin
#' @param control named vector. Additional parameters for model run such as adapt delta
#' @return A list of brmsfit objects, one for each set of priors provided.

run_models <- function(data, 
                       priors, 
                       iter = 5000, 
                       warmup = 2000,
                       control = control) {
    brm(
      nInfected | trials(nSpecimens) ~ 0 + Intercept,
      data = data,
      prior = priors$brm_priors,
      stanvars = priors$int_prior,
      family = beta_binomial(link = "identity", link_phi = "identity"),
      iter = iter,
      warmup = warmup,
      control = control,
      cores = 8
    )
}

### Post processing ####

#' Calculate the Alpha Parameter for Beta Distribution
#'
#' @param b_int Numeric. The intercept parameter (mu)
#' @param phi Numeric. The precision parameter that controls the shape of the beta distribution.
#'
#' @return Numeric. The calculated `alpha` parameter for the beta distribution.
#' 
calc_alpha <- function(b_int, phi){
  alpha <-  b_int * phi
  return(alpha)
}

#' Calculate the Beta Parameter for Beta Distribution
#'
#' @param b_int Numeric. The intercept parameter.
#' @param phi Numeric. The precision parameter that controls the shape of the beta distribution.
#'
#' @return Numeric. The calculated `beta` parameter for the beta distribution.

calc_beta <- function(b_int, phi){
  beta <- (1 - b_int) * phi
  return(beta)
}

#' Estimate Infections Based on alpha and beta parameters 
#'
#' @param data Data frame. Input dataset containing at least the following columns:
#'   - `Species`: Species identifiers.
#'   - `nSpecimens`: Number of specimens sampled for each species.
#' @param a Numeric. Shape parameter alpha of the beta distribution.
#' @param b Numeric. Shape parameter beta of the beta distribution.
#'
#' @return A data frame containing the following columns:
#'   - `Species`: Species identifiers.
#'   - `nSpecimens`: Number of specimens sampled for each species.
#'   - `prob`: Simulated probabilities from a beta distribution (infection probabilities).
#'   - `nInfected`: Simulated number of infected specimens for each species.

est_infections <- function(data, a, b){
  dats <- data.frame(
    Species = data$Species,
    nSpecimens = data$nSpecimens,
    prob = rbeta(n = data$nSpecimens,
                 shape1 =a ,
                 shape2 = b), #the initial beta function
    nInfected = rep(NA, nrow(x))
  )
  Ns <- nrow(dats$Species)
  
  #get nInfected
  dats$nInfected <- rbinom(n = Ns,
                           size = as.numeric(dats$nSpecimens),
                           prob = as.numeric(dats$prob))
  return(dats)
}

est_infections <- function(data) {
  # Initialize a data frame to store results
  dats <- data.frame(
    sim_name = data$sim_name,
    prior = data$priors,
    nSpecimens = data$size,
    alpha = data$alpha,
    beta = data$beta,
    prob = rbeta(n = nrow(data), shape1 = data$alpha, shape2 = data$beta), # Beta distribution
    nInfected = rep(NA, nrow(data)) # Placeholder for the number of infected
  )
  
  # Calculate nInfected using rbinom for each row in the data frame
  dats$nInfected <- mapply(function(specimens, prob) {
    rbinom(n = 1, size = specimens, prob = prob)
  }, dats$nSpecimens, dats$prob)
  
  return(dats)
}

#### summaries ####

#' Get Average Diagnostic Results for Plotting
#'
#' Extracts the results and diagnostic summaries (e.g., mean, median, SD) 
#' for a list of `brmsfit` models for the following parameters:
#' - `b_Intercept`: Intercept of the model
#' - `phi`: Precision of the beta distribution.
#' - `lprior`: Log prior.
#' - `lp__`: Log posterior.
#'
#'  The following summary statistics are stored:
#' - Mean, Median, Standard Deviation (SD), Mean Absolute Deviation (MAD),
#' - 5th and 95th percentiles (q5, q95), R-hat, Effective Sample Size (ESS) for bulk and tail.
#'
#' @param models List  of `brmsfit` models.
#' @param mod_name character. Column name for model sublist names.
#' 
#' @return A data frame containing the diagnostics for each model's variables of interest
#'         (b_Intercept, phi, lprior, lp__), with rows corresponding to each model in the input list.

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

#' Generate and Arrange Posterior Predictive Check (PPC) Plots for Multiple Models
#'
#' @param models A list of models, where each model is a brms object.
#'
#' @return A `ggarrange` plot object containing the PPC plots for each sublist in the 
#'   specified models list.
#'
plot_ppc_all_models <- function(models) {
  ppc_plots <- list()
  for (i in seq_along(models)) {
    mod_name <- names(models)[i]
    model <- models[[i]]
    ppc_plot <- pp_check(model, ndraws = 100) + 
      ggtitle(paste(prior, "\ndata:", mod_name)) + 
      theme_minimal()
    ppc_plots[[i]] <- ppc_plot
  }
  ggpubr::ggarrange(
    plotlist = ppc_plots, 
    ncol = 1, 
    nrow = 3
  )
}





