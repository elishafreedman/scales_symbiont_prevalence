#### Code associated with the following manuscript:
# Freedman, Cook, and Engelstaedter, 2024, "The prevalence of secondary symbionts across scale insects"

#### Functions ####

source("functions_libraries_theme_sets.R")

control <- list(
  adapt_engaged = TRUE,
  adapt_delta = 0.95, #increased from default of 0.8
  stepsize = 0.02, # 0.05 default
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

brm_Fsim_sim_param_arth_10 <- lapply(
  all_Fsims$sim_param_arth_10.rds$dataframes, 
  function(df) {
    lapply(arth_priors, function(prior) {
      run_models(data = df, priors = prior)
    })
  }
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

brm_Fsim_results_arth <- list(
  "10" = brm_Fsim_sim_param_arth_10,
  "100" = brm_Fsim_sim_param_arth_100,
  "1000" = brm_Fsim_sim_param_arth_1000,
  "10000" =brm_Fsim_sim_param_arth_10000
)

saveRDS(
  brm_Fsim_results_arth, 
  "data/analysis_results/simulated/brm_res/brm_Fsim_results_arth.rds"
)

##### scale parameter simulated data ####
brm_Fsim_sim_param_scale_10 <- lapply(
  all_Fsims$sim_param_coccomorpha_10.rds$dataframes, 
  function(df) {
    lapply(arth_priors, function(prior) {
      run_models(data = df, priors = prior)
    })
  }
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

brm_Fsim_results_scale <- list(

  "10" = brm_Fsim_sim_param_scale_10,
  "100" = brm_Fsim_sim_param_scale_100,
  "1000" = brm_Fsim_sim_param_scale_1000,
  "10000" =brm_Fsim_sim_param_scale_10000
)

saveRDS(
  brm_Fsim_results_scale, 
  "data/analysis_results/simulated/brm_res/brm_Fsim_results_scale.rds"
)

##### get summaries ####

#Arth

res_arth <- lapply(
  brm_Fsim_results_arth,
  function(df){
    dfs <-  lapply(
      df,
      get_res_and_diag
    )
    dfs <- dplyr::bind_rows(dfs, .id = "df_num")
  }
)

res_arth_df <- dplyr::bind_rows(res_arth, .id = "df_size")

#Scale

res_scale <- lapply(
  brm_Fsim_results_scale,
  function(df){
    dfs <-  lapply(
      df,
      get_res_and_diag
    )
    dfs <- dplyr::bind_rows(dfs, .id = "df_num")
  }
)

res_scale_df <- dplyr::bind_rows(res_scale, .id = "df_size")



#### plotting ####

##### arthropod parameter simulated data ####

res_arth_plot_df <- res_arth_df |>
  filter(Variable %in% c("b_Intercept", "phi")) |> 
  select(df_size, df_num, prior, Variable, mean) |> 
  pivot_wider(
    names_from = Variable,
    values_from = mean
  ) |>
  mutate(
    alpha = calc_alpha(b_Intercept, phi),# Calculate alpha using b_int and phi
    beta = calc_beta(b_Intercept, phi) # Calculate beta using b_int and phi
  )

all_dists_arth <- res_arth_plot_df |>
  rowwise() |>
  mutate(
    dist = list(data.frame(
      x_range = seq(0, 1, 0.01),
      dist = dbeta(seq(0, 1, 0.01), alpha, beta)
    )
    )
  ) |>
  unnest(dist)


arth_dists <- data.frame(
  x_range = seq(0, 1, 0.01),
  dist = dbeta(seq(0, 1, 0.01), 
               param_list$arthropods[[1]],
               param_list$arthropods[[2]]
  )
)

arth_sims_plot <- ggplot(all_dists_arth)+
  geom_line(aes(x = x_range, y = dist, 
            colour = as.character(df_num)),
            linewidth = 0.8)+
  facet_grid(rows = vars(df_size), cols = vars(prior))+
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
  geom_line(
    data = arth_dists, 
    aes(x = x_range, y = dist), 
    color = "blue", linewidth = 0.8
  )

ggsave(
  "data/analysis_results/simulated/figures/arth_sims_plot.png", 
  plot = arth_sims_plot, 
  width = 10, 
  height = 8, 
  dpi = 300
)


##### scale parameter simulated data ####

res_scale_plot_df <- res_scale_df |>
  filter(Variable %in% c("b_Intercept", "phi")) |> 
  select(df_size, df_num, prior, Variable, mean) |> 
  pivot_wider(
    names_from = Variable,
    values_from = mean
  ) |>
  mutate(
    alpha = calc_alpha(b_Intercept, phi),# Calculate alpha using b_int and phi
    beta = calc_beta(b_Intercept, phi) # Calculate beta using b_int and phi
  )

all_dists_scale <- res_scale_plot_df |>
  rowwise() |>
  mutate(
    dist = list(data.frame(
      x_range = seq(0, 1, 0.01),
      dist = dbeta(seq(0, 1, 0.01), alpha, beta)
    )
    )
  ) |>
  unnest(dist)


scale_dists <- data.frame(
  x_range = seq(0, 1, 0.01),
  dist = dbeta(seq(0, 1, 0.01), 
               param_list$coccomorpha[[1]],
               param_list$coccomorpha[[2]]
  )
)

scale_sims_plot <- ggplot(all_dists_scale)+
  geom_line(aes(x = x_range, y = dist, 
                colour = as.character(df_num)),
            linewidth = 0.8)+
  facet_grid(rows = vars(df_size), cols = vars(prior))+
  labs(
    x = "Infection prevalence",
    y = "Probability density"
  ) +
  scale_color_viridis_d(option = "rocket",
                        begin = 0.8, 
                        end = 1)+
  theme_set+
  theme(legend.position = "none")

# add averages
scale_sims_plot <- scale_sims_plot +
  geom_line(
    data = scale_dists, 
    aes(x = x_range, y = dist), 
    color = "blue", linewidth = 0.8
  )

ggsave(
  "data/analysis_results/simulated/figures/scale_sims_plot.png", 
  plot = scale_sims_plot, 
  width = 10, 
  height = 8, 
  dpi = 300
)


