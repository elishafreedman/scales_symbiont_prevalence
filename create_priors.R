#### Code associated with the following manuscript:
# Freedman, Cook, and Engelstaedter, 2024, "The prevalence of secondary symbionts across scale insects"

### Functions ###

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

### create priors ###

#simulate data
param_list <- list(
  arthropods = c("alpha" = 0.159,
                 "beta" = 0.384),
  insects = c("alpha" = 0.170,
              "beta" = 0.388),
  hemiptera = c("alpha" = 0.229,
                "beta" = 0.428),
  coccomorpha = c("alpha" = 0.535,
                  "beta" = 1.454)
)

gam_vars <- c(wide = 0.01,
              medium = 0.001,
              narrow = 0.0001)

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