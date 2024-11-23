#### Code associated with the following manuscript:
# Freedman, Cook, and Engelstaedter, 2024, "The prevalence of secondary symbionts across scale insects"

#### Functions ####

source("functions_libraries_theme_sets.R")

control <- list(
  adapt_engaged = TRUE,
  adapt_delta = 0.95, #increased from default of 0.8
  stepsize = 0.02, # 0.05 default
  max_treedepth = 15
)

#### Load Data ####
dir <- "data/analysis_results/simulated/simulated_data"
Rsims <- list.files(dir, pattern = "Rsim.+\\.rds$", full.names = TRUE)
Fsims <- list.files(dir, pattern = "sim_param.+\\.rds$", full.names = TRUE)

all_Rsims <- list()
all_Fsims <- list()

# Load simulation files 
for (file in Rsims) {
  all_Rsims[[basename(file)]] <- readRDS(file)
}

for (file in Fsims) {
  all_Fsims[[basename(file)]] <- readRDS(file)
}


#### Run and process models ####

##### arthropod parameter simulated data ####

brm_Fsim_sim_param_arth_10 <- mapply(
  run_models, 
  data = all_Fsims$sim_param_arth_10.rds$dataframes, 
  MoreArgs = list(
    priors = arth_priors
  ),
  SIMPLIFY = FALSE
)


brm_Fsim_sim_param_arth_100 <- lapply(
  all_Fsims$sim_param_arth_100.rds$dataframes, 
  function(df) {
    lapply(arth_priors, function(prior) {
      run_models(data = df, priors = prior)
    })
  }
)

brm_Fsim_sim_param_arth_1000 <- lapply(
  all_Fsims$sim_param_arth_1000.rds$dataframes, 
  function(df) {
    lapply(arth_priors, function(prior) {
      run_models(data = df, priors = prior)
    })
  }
)

brm_Fsim_sim_param_arth_10000 <- lapply(
  all_Fsims$sim_param_arth_10000.rds$dataframes, 
  function(df) {
    lapply(arth_priors, function(prior) {
      run_models(data = df, priors = prior)
    })
  }
)

#### scale parameter simulated data ####
brm_Fsim_sim_param_scale_10 <- mapply(
  run_models, 
  data = all_Fsims$sim_param_coccomorpha_10.rds$dataframes, 
  MoreArgs = list(
    priors = arth_priors
  ),
  SIMPLIFY = FALSE
)


brm_Fsim_sim_param_scale_100 <- lapply(
  all_Fsims$sim_param_coccomorpha_100.rds$dataframes, 
  function(df) {
    lapply(arth_priors, function(prior) {
      run_models(data = df, priors = prior)
    })
  }
)

brm_Fsim_sim_param_scale_1000 <- lapply(
  all_Fsims$sim_param_coccomorpha_1000.rds$dataframes, 
  function(df) {
    lapply(arth_priors, function(prior) {
      run_models(data = df, priors = prior)
    })
  }
)

brm_Fsim_sim_param_scale_10000 <- lapply(
  all_Fsims$sim_param_coccomorpha_10000.rds$dataframes, 
  function(df) {
    lapply(arth_priors, function(prior) {
      run_models(data = df, priors = prior)
    })
  }
)


brm_Fsim_results <- list(
  "10_arth" = brm_Fsim_sim_param_arth_10,
  "100_arth" = brm_Fsim_sim_param_arth_100,
  "1000_arth" = brm_Fsim_sim_param_arth_1000,
  "10000_arth" =brm_Fsim_sim_param_arth_10000,
  "10_scale" = brm_Fsim_sim_scale_arth_10,
  "100_scale" = brm_Fsim_sim_scale_arth_100,
  "1000_scale" = brm_Fsim_sim_scale_arth_1000,
  "10000_scale" =brm_Fsim_sim_scale_arth_10000,
)



saveRDS(
  brm_Fsim_results, 
  "data/analysis_results/simulated/brm_res/brm_Fsim_results.rds"
)

# get summaries ###

res_arth <- lapply(
  brm_Fsim_results,
  function(df){
    dfs <-  lapply(df,
                   get_res_and_diag
    )
    dfs <- dplyr::bind_rows(dfs)
  }
)

res_arth_df <- dplyr::bind_rows(res_arth, .id = "df_size") |>

write.csv(res_arth_df, "data/analysis_results/simulated/brm_res/sim_model_summaries.csv")

# Combine all averages
df_all_arth_avs <- dplyr::bind_rows(
  res_arth, .id = "sim_name"
) |>
  mutate(size = str_extract(sim_name, "\\d+"),
         dataset_params = case_when(
           str_detect(sim_name, "arth") ~ "Arthropod",
           str_detect(sim_name, "coccomorpha") ~ "Coccomorpha",
           TRUE ~ NA_character_ 
         )
      )

# check rHat's all around 1
range(df_all_arth_avs$rhat)
# 0.9998194 1.0014453




# get the spread of draws for analysis

sims_post_spread <- lapply(
  brm_Fsim_results, 
  function(models) {
    dplyr::bind_rows(lapply(
      models, 
      function(model) {
        tidybayes::spread_draws(
          model, 
          b_Intercept, 
          phi)
      }), 
      .id = "priors")
  })

# bind rows and calculate alpha and beta parameters
sims_post_df <- dplyr::bind_rows(
  sims_post_spread, .id = "sim_name"
) |>
  mutate(
    size = str_extract(sim_name, "\\d+"), 
    dataset_params = case_when(
      str_detect(sim_name, "arth") ~ "Arthropod",
      str_detect(sim_name, "coccomorpha") ~ "Coccomorpha",
      TRUE ~ NA_character_ 
    ),
    alpha = calc_alpha(b_Intercept, phi), # Calculate alpha using b_int and phi
    beta = calc_beta(b_Intercept, phi)  # Calculate beta using b_int and phi
)

##### quick posterior predictive check ####

mapply(
  plot_ppc_all_models,
  models = brm_Fsim_results,
  dataset_name = names(brm_Fsim_results),
  SIMPLIFY = FALSE
)

#### plotting ####


# prep summary data frame for plotting

df_all_arth_avs_p <- df_all_arth_avs |>
  filter(Variable %in% c("b_Intercept", "phi")) |> 
  select(dataset_params, prior, size, Variable, mean) |> 
  pivot_wider(
    names_from = Variable,
    values_from = mean
  ) |>
  mutate(
    alpha = calc_alpha(b_Intercept, phi),# Calculate alpha using b_int and phi
    beta = calc_beta(b_Intercept, phi) # Calculate beta using b_int and phi
  )

##### Arthropod priors and arthropod dataset ####


arth_dists <- data.frame(
  x_range = seq(0, 1, 0.01),
  dist = dbeta(seq(0, 1, 0.01), 
               param_list$arthropods[[1]],
               param_list$arthropods[[2]]
  )
)

all_dists_arth <- sims_post_df |>
  filter(dataset_params == "Arthropod") |>
  rowwise() |>
  mutate(
    dist = list(data.frame(
      x_range = seq(0, 1, 0.01),
      dist = dbeta(seq(0, 1, 0.01), alpha, beta)
      )
    )
  ) |>
  unnest(dist)

mean_dist_arth <- df_all_arth_avs_p |>
  filter(dataset_params == "Arthropod") |>
  mutate(
    dist = list(data.frame(
      x_range = seq(0, 1, 0.01),
      dist = dbeta(seq(0, 1, 0.01), alpha, beta)
    ))
  ) |>
  unnest(dist)
  
arth_sims_plot <- ggplot(all_dists_arth)+
  geom_line(aes(x = x_range, y = dist, 
            colour = as.character(.draw)),
            linewidth = 1)+
  facet_grid(rows = vars(size), cols = vars(priors))+
  labs(
    x = "Infection prevalence",
    y = "Probability density"
  ) +
  scale_color_viridis_d(option = "rocket",
                        begin = 0.5, 
                        end = 1)+
  theme_set+
  theme(legend.position = "none")

# add averages
arth_sims_plot <- arth_sims_plot +
  geom_line(data = arth_dists, aes(x = x_range, y = dist), color = "blue", linewidth = 0.5)

ggsave(
  "data/analysis_results/simulated/figures/arth_sims_plot.pdf", 
  plot = arth_sims_plot, 
  width = 10, 
  height = 8, 
  dpi = 300
)


##### Arthropod priors and scale insect parameter dataset ####


