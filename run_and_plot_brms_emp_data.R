#### run models ####
incidence_dataset <- readRDS(
  "data/cleaned_symbiont_incidences.rds")

# only run model on pool size = 1 rows

id_pool_one <- lapply(
  incidence_dataset,
  function(x)
    x[x$pool_size == 1,]
  )

##### Arthropods ####
emp_models_arth <- mapply(
  run_models, 
  data = id_pool_one, 
  MoreArgs = list(
    priors = arth_priors$wide
  ),
  SIMPLIFY = FALSE
)


sims_post_spread_arth <- lapply(
  emp_models, 
      function(model) {
        tidybayes::spread_draws(
          model, 
          b_Intercept, 
          phi,
          ndraws = 500)
      }) 

# bind rows and calculate alpha and beta parameters
sims_post_df_arth <- dplyr::bind_rows(
  sims_post_spread_arth, .id = "sim_name"
) |>
  mutate(
    size = str_extract(sim_name, "\\d+"), 
    dataset_params = case_when(
      str_detect(sim_name, "H") ~ "Hamiltonella",
      str_detect(sim_name, "C") ~ "Cardinium",
      str_detect(sim_name, "W") ~ "Wolbachia",
      str_detect(sim_name, "R") ~ "Rickettsia",
      str_detect(sim_name, "S") ~ "Spiroplasma",
      TRUE ~ NA_character_ 
    ),
    alpha = calc_alpha(b_Intercept, phi), # Calculate alpha using b_int and phi
    beta = calc_beta(b_Intercept, phi) ,
    tax_rank = "Phylum Arthropoda" # Calculate beta using b_int and phi
  ) 

##### class insecta #####

id_pool_one_ins <- lapply(
  id_pool_one,
  function(x)
    x[x$Class == "Insecta" | x$Class == "insecta",]
  )

emp_models_ins <- mapply(
  run_models, 
  data = id_pool_one_ins, 
  MoreArgs = list(
    priors = arth_priors$wide
  ),
  SIMPLIFY = FALSE
)

sims_post_spread_ins <- lapply(
  emp_models_ins, 
  function(model) {
    tidybayes::spread_draws(
      model, 
      b_Intercept, 
      phi, 
      ndraws = 500)
  }) 

# bind rows and calculate alpha and beta parameters
sims_post_df_ins <- dplyr::bind_rows(
  sims_post_spread_ins, .id = "sim_name"
) |>
  mutate(
    size = str_extract(sim_name, "\\d+"), 
    dataset_params = case_when(
      str_detect(sim_name, "H") ~ "Hamiltonella",
      str_detect(sim_name, "C") ~ "Cardinium",
      str_detect(sim_name, "W") ~ "Wolbachia",
      str_detect(sim_name, "R") ~ "Rickettsia",
      str_detect(sim_name, "S") ~ "Spiroplasma",
      TRUE ~ NA_character_ 
    ),
    alpha = calc_alpha(b_Intercept, phi), # Calculate alpha using b_int and phi
    beta = calc_beta(b_Intercept, phi) ,
    tax_rank = "Class Insecta" # Calculate beta using b_int and phi
  ) 
##### Order Hemiptera ####
id_pool_one_hem <- lapply(
  id_pool_one,
  function(x)
    x[x$Order == "Hemiptera" | x$Order == "hemiptera",]
)

emp_models_hem <- mapply(
  run_models, 
  data = id_pool_one_hem, 
  MoreArgs = list(
    priors = arth_priors$wide
  ),
  SIMPLIFY = FALSE
)

sims_post_spread_hem <- lapply(
  emp_models_hem, 
  function(model) {
    tidybayes::spread_draws(
      model, 
      b_Intercept, 
      phi,
      ndraws = 500)
  }) 

# bind rows and calculate alpha and beta parameters
sims_post_df_hem <- dplyr::bind_rows(
  sims_post_spread_hem, .id = "sim_name"
) |>
  mutate(
    size = str_extract(sim_name, "\\d+"), 
    dataset_params = case_when(
      str_detect(sim_name, "H") ~ "Hamiltonella",
      str_detect(sim_name, "C") ~ "Cardinium",
      str_detect(sim_name, "W") ~ "Wolbachia",
      str_detect(sim_name, "R") ~ "Rickettsia",
      str_detect(sim_name, "S") ~ "Spiroplasma",
      TRUE ~ NA_character_ 
    ),
    alpha = calc_alpha(b_Intercept, phi), # Calculate alpha using b_int and phi
    beta = calc_beta(b_Intercept, phi) ,
    tax_rank = "Order Hemiptera" # Calculate beta using b_int and phi
  ) 

##### Infraorder Coccomorpha ####

id_pool_one_scale <- lapply(
  id_pool_one,
  function(x)
    x[x$type == "Scaleinsect",]
)

emp_models_scale <- mapply(
  run_models, 
  data = id_pool_one_scale, 
  MoreArgs = list(
    priors = arth_priors$wide,
    iter = 10000,
    warmup = 5000
  ),
  SIMPLIFY = FALSE
)

sims_post_spread_scale <- lapply(
  emp_models_scale, 
  function(model) {
    tidybayes::spread_draws(
      model, 
      b_Intercept, 
      phi, 
      ndraws = 500)
  }) 

# bind rows and calculate alpha and beta parameters
sims_post_df_scale <- dplyr::bind_rows(
  sims_post_spread_scale, .id = "sim_name"
) |>
  mutate(
    size = str_extract(sim_name, "\\d+"), 
    dataset_params = case_when(
      str_detect(sim_name, "H") ~ "Hamiltonella",
      str_detect(sim_name, "C") ~ "Cardinium",
      str_detect(sim_name, "W") ~ "Wolbachia",
      str_detect(sim_name, "R") ~ "Rickettsia",
      str_detect(sim_name, "S") ~ "Spiroplasma",
      TRUE ~ NA_character_ 
    ),
    alpha = calc_alpha(b_Intercept, phi), # Calculate alpha using b_int and phi
    beta = calc_beta(b_Intercept, phi) ,
    tax_rank = "Infraorder Coccomorpha" # Calculate beta using b_int and phi
  ) 

emp_models_results <- list(
  Arthropods = emp_models_arth,
  Insecta = emp_models_ins,
  Hemiptera = emp_models_hem,
  Coccomorpha = emp_models_scale
)

saveRDS(emp_models_results, "data/analysis_results/empirical/emp_model_results.rds")

all_spreads_df <- dplyr::bind_rows(
  list(sims_post_df_arth,
       sims_post_df_ins,
       sims_post_df_hem,
       sims_post_df_scale)
)

write.csv(all_spreads_df, file  = "data/analysis_results/empirical/all_spreads.csv")

##### quick posterior predictive check ####

mapply(
  plot_ppc_all_models,
  models = emp_models_results,
  dataset_name = names(emp_model_results),
  SIMPLIFY = FALSE
)

# check rhats

res_all <- lapply(
  emp_models_results, 
  function(x) {
  get_res_and_diag(x, "df")
})


res_all_df <- dplyr::bind_rows(
  res_all, .id = "tax_rank"
)

range(res_all_df$rhat)
#0.9999692 1.7659170
#(including hamiltonella scale insect model, where no samples were found in scales)

# without hamiltonella model results

res_all_df |> 
  filter(df != "Incidence_H") |> 
  pull(rhat) |> 
  range()

# 0.9999692 1.0087498 
    
#### plot posterior ####

all_spreads_dists <- all_spreads_df |>
  rowwise() |>
  mutate(
    dist = list(data.frame(
      x_range = seq(0, 1, 0.01),
      dist = dbeta(seq(0, 1, 0.01), alpha, beta)
    )
    )
  ) |>
  unnest(dist)

res_sums <- res_all_df |>
  filter(Variable %in% c("b_Intercept", "phi")) |> 
  pivot_wider(
    names_from = Variable,
    values_from = mean
  ) |>
  mutate(
    size = str_extract(df, "\\d+"), 
    dataset_params = case_when(
      str_detect(df, "H") ~ "Hamiltonella",
      str_detect(df, "C") ~ "Cardinium",
      str_detect(df, "W") ~ "Wolbachia",
      str_detect(df, "R") ~ "Rickettsia",
      str_detect(df, "S") ~ "Spiroplasma",
      TRUE ~ NA_character_ 
    ),
    alpha = calc_alpha(b_Intercept, phi), # Calculate alpha using b_int and phi
    beta = calc_beta(b_Intercept, phi)# Calculate beta using b_int and phi
  ) 
write.csv(res_sums, file  = "data/analysis_results/empirical/empiracal_model_summaries.csv")

res_dists <- res_sums |>
  rowwise() |>
  mutate(
    dist = list(data.frame(
      x_range = seq(0, 1, 0.01),
      dist = dbeta(seq(0, 1, 0.01), alpha, beta)
    )
    )
  ) |>
  unnest(dist) |>
  


emp_dists <- ggplot(all_spreads_dists)+
  geom_line(aes(x = x_range, y = dist), 
                colour = "skyblue",
            linewidth = 1)+
  facet_grid(rows = vars(tax_rank), cols = vars(dataset_params))+
  labs(
    x = "Infection prevalence",
    y = "Probability density"
  )+
  theme_set+
  theme(legend.position = "none")
  
  emp_dists <- emp_dists +
    geom_line(
      data = res_dists, 
      aes(x = x_range, y = dist), 
      color = "darkred"
    )
    
  ggsave(
    "data/analysis_results/empirical/figures/emp_dists.png", 
    plot = emp_dists, 
    width = 10, 
    height = 15, 
    dpi = 300
  )
  

