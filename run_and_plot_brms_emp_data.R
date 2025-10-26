#### Code associated with the following manuscript:
# Freedman, Cook, and Engelstaedter, 2024, "The prevalence of secondary symbionts across scale insects"

source("functions_libraries_theme_sets.R")

seed <- 100

control <- list(
  adapt_engaged = TRUE,
  adapt_delta = 0.95,#increased from default of 0.8
  stepsize = 0.02# 0.05 default
)

#### run models ####
incidence_dataset <- readRDS("data/cleaned_symbiont_incidences.rds")

# only run model on pool size = 1 rows

id_pool_one <- lapply(incidence_dataset, function(x)
  x |>
    filter(pool_size == 1) |>
    group_by(Species) |>
    summarise(
      nSpecimens = sum(nSpecimens),
      nInfected = sum(nInfected)
    ))

##### Arthropods (whole dataset) ####
set.seed(seed)
emp_models_arth <- mapply(
  run_models,
  data = id_pool_one,
  MoreArgs = list(priors = arth_priors$wide),
  SIMPLIFY = FALSE
)

emp_data_arth <- emp_models_arth |>
  lapply(function(x) x$data) |>
  bind_rows(
    .id = 'sim_name'
  ) |> 
  group_by(sim_name) |>
  summarize(nSpecies = n(),
            nSpecimens = sum(nSpecimens),
            nInfected = sum(nInfected), 
            infectedPercent = round(
              sum(nInfected)/sum(nSpecimens)*100, digits = 2)
  )

sims_post_spread_arth <- lapply(emp_models_arth, function(model) {
  tidybayes::spread_draws(model, b_Intercept, phi, ndraws = 500)
})

# bind rows and calculate alpha and beta parameters
sims_post_df_arth <- dplyr::bind_rows(sims_post_spread_arth, .id = "sim_name") |>
  mutate(
    symbiont = case_when(
      str_detect(sim_name, "H") ~ "Hamiltonella",
      str_detect(sim_name, "C") ~ "Cardinium",
      str_detect(sim_name, "W") ~ "Wolbachia",
      str_detect(sim_name, "R") ~ "Rickettsia",
      str_detect(sim_name, "S") ~ "Spiroplasma",
      TRUE ~ NA_character_
    ),
    alpha = calc_alpha(b_Intercept, phi),
    # Calculate alpha using b_int and phi
    beta = calc_beta(b_Intercept, phi) ,
    tax_rank = "Phylum Arthropoda" # Calculate beta using b_int and phi
  )

##### class insecta #####

id_pool_one_ins <- lapply(incidence_dataset, function(x)
  x |>
    filter(pool_size == 1) |>
    filter(Class == "insecta" | Class == "Insecta") |>
    group_by(Species) |>
    summarise(
      nSpecimens = sum(nSpecimens),
      nInfected = sum(nInfected)
    ))

set.seed(seed)
emp_models_ins <- mapply(
  run_models,
  data = id_pool_one_ins,
  MoreArgs = list(priors = arth_priors$wide),
  SIMPLIFY = FALSE
)

emp_data_ins <- emp_models_ins |>
  lapply(function(x) x$data) |>
  bind_rows(
    .id = 'sim_name'
  ) |> 
  group_by(sim_name) |>
  summarize(nSpecies = n(),
            nSpecimens = sum(nSpecimens),
            nInfected = sum(nInfected), 
            infectedPercent = round(
              sum(nInfected)/sum(nSpecimens)*100, digits = 2)
  )

sims_post_spread_ins <- lapply(emp_models_ins, function(model) {
  tidybayes::spread_draws(model, b_Intercept, phi, ndraws = 500)
})

# bind rows and calculate alpha and beta parameters
sims_post_df_ins <- dplyr::bind_rows(sims_post_spread_ins, .id = "sim_name") |>
  mutate(
    symbiont = case_when(
      str_detect(sim_name, "H") ~ "Hamiltonella",
      str_detect(sim_name, "C") ~ "Cardinium",
      str_detect(sim_name, "W") ~ "Wolbachia",
      str_detect(sim_name, "R") ~ "Rickettsia",
      str_detect(sim_name, "S") ~ "Spiroplasma",
      TRUE ~ NA_character_
    ),
    alpha = calc_alpha(b_Intercept, phi),
    # Calculate alpha using b_int and phi
    beta = calc_beta(b_Intercept, phi) ,
    tax_rank = "Class Insecta" # Calculate beta using b_int and phi
  )
##### Order Hemiptera ####
id_pool_one_hem <- lapply(incidence_dataset, function(x)
  x |>
    filter(pool_size == 1) |>
    filter(Order == "Hemiptera" | Order == "hemiptera") |>
    group_by(Species) |>
    summarise(
      nSpecimens = sum(nSpecimens),
      nInfected = sum(nInfected)
    ))

set.seed(seed)
emp_models_hem <- mapply(
  run_models,
  data = id_pool_one_hem,
  MoreArgs = list(priors = arth_priors$wide),
  SIMPLIFY = FALSE
)

emp_data_hem <- emp_models_hem |>
  lapply(function(x) x$data) |>
  bind_rows(
    .id = 'sim_name'
  ) |> 
  group_by(sim_name) |>
  summarize(nSpecies = n(),
            nSpecimens = sum(nSpecimens),
            nInfected = sum(nInfected), 
            infectedPercent = round(
              sum(nInfected)/sum(nSpecimens)*100, digits = 2)
  )

sims_post_spread_hem <- lapply(emp_models_hem, function(model) {
  tidybayes::spread_draws(model, b_Intercept, phi, ndraws = 500)
})

# bind rows and calculate alpha and beta parameters
sims_post_df_hem <- dplyr::bind_rows(sims_post_spread_hem, .id = "sim_name") |>
  mutate(
    symbiont = case_when(
      str_detect(sim_name, "H") ~ "Hamiltonella",
      str_detect(sim_name, "C") ~ "Cardinium",
      str_detect(sim_name, "W") ~ "Wolbachia",
      str_detect(sim_name, "R") ~ "Rickettsia",
      str_detect(sim_name, "S") ~ "Spiroplasma",
      TRUE ~ NA_character_
    ),
    alpha = calc_alpha(b_Intercept, phi),
    # Calculate alpha using b_int and phi
    beta = calc_beta(b_Intercept, phi) ,
    tax_rank = "Order Hemiptera" # Calculate beta using b_int and phi
  )

##### Infraorder Coccomorpha ####

id_pool_one_scale <- lapply(incidence_dataset, function(x)
  x |>
    filter(pool_size == 1) |>
    filter(type == "Scaleinsect") |>
    group_by(Species) |>
    summarise(
      nSpecimens = sum(nSpecimens),
      nInfected = sum(nInfected)
    ))

set.seed(seed)
emp_models_scale <- mapply(
  run_models,
  data = id_pool_one_scale,
  MoreArgs = list(priors = arth_priors$wide),
  SIMPLIFY = FALSE
)

sims_post_spread_scale <- lapply(emp_models_scale, function(model) {
  tidybayes::spread_draws(model, b_Intercept, phi, ndraws = 500)
})

emp_data_scales <- emp_models_scale |>
  lapply(function(x) x$data) |>
  bind_rows(
    .id = 'sim_name'
  ) |> 
  group_by(sim_name) |>
  summarize(nSpecies = n(),
         nSpecimens = sum(nSpecimens),
         nInfected = sum(nInfected), 
         infectedPercent = round(
           sum(nInfected)/sum(nSpecimens)*100, digits = 2)
  )

# bind rows and calculate alpha and beta parameters
sims_post_df_scale <- dplyr::bind_rows(sims_post_spread_scale, .id = "sim_name") |>
  mutate(
    symbiont = case_when(
      str_detect(sim_name, "H") ~ "Hamiltonella",
      str_detect(sim_name, "C") ~ "Cardinium",
      str_detect(sim_name, "W") ~ "Wolbachia",
      str_detect(sim_name, "R") ~ "Rickettsia",
      str_detect(sim_name, "S") ~ "Spiroplasma",
      TRUE ~ NA_character_
    ),
    alpha = calc_alpha(b_Intercept, phi),
    # Calculate alpha using b_int and phi
    beta = calc_beta(b_Intercept, phi) ,
    tax_rank = "Infraorder Coccomorpha" # Calculate beta using b_int and phi
  )

emp_models_results <- list(
  "Phylum Arthropoda" = emp_models_arth,
  "Class Insecta" = emp_models_ins,
  "Order Hemiptera" = emp_models_hem,
  "Infraorder Coccomorpha" = emp_models_scale
)

saveRDS(emp_models_results,
        "data/analysis_results/empirical/emp_models_results.rds")

all_spreads_df <- dplyr::bind_rows(list(
  sims_post_df_arth,
  sims_post_df_ins,
  sims_post_df_hem,
  sims_post_df_scale
))

write.csv(all_spreads_df, file  = "data/analysis_results/empirical/all_spreads.csv")

##### quick posterior predictive check ####

mapply(
  plot_ppc_all_models,
  models = emp_models_results,
  dataset_name = names(emp_models_results),
  SIMPLIFY = FALSE
)

# check rhats

res_all <- lapply(emp_models_results, function(x) {
  get_res_and_diag(x, "df")
})


res_all_df <- dplyr::bind_rows(res_all, .id = "tax_rank")

range(res_all_df$rhat)
#0.9998548 1.3964452
#(including hamiltonella scale insect model, where no samples were found in scales)

# without hamiltonella model results

res_all_df |>
  filter(df != "Incidence_H") |>
  pull(rhat) |>
  range()
#0.9998548 1.0018763

#### plot posterior ####

all_spreads_dists <- all_spreads_df |>
  rowwise() |>
  mutate(dist = list(data.frame(
    x_range = seq(0, 1, 0.01),
    dist = dbeta(seq(0, 1, 0.01), alpha, beta)
  ))) |>
  unnest(dist)

#### Export summary table ####

all_dataset_details <- dplyr::bind_rows(
  emp_data_arth,
  emp_data_ins,
  emp_data_hem,
  emp_data_scales,
  .id = 'Taxonomic_rank'
  )|>
  mutate(
    'Taxonomic_rank' = case_when(
      str_detect(Taxonomic_rank, "1") ~ "Phylum Arthropoda",
      str_detect(Taxonomic_rank, "2") ~ "Class Insecta",
      str_detect(Taxonomic_rank, "3") ~ "Order Hemiptera",
      str_detect(Taxonomic_rank, "4") ~ "Infraorder Coccomorpha"
    )
  )|>
  mutate(
    'sim_name' = 
    case_when(
      str_detect(sim_name, "H") ~ "Hamiltonella",
      str_detect(sim_name, "C") ~ "Cardinium",
      str_detect(sim_name, "W") ~ "Wolbachia",
      str_detect(sim_name, "R") ~ "Rickettsia",
      str_detect(sim_name, "S") ~ "Spiroplasma",
      TRUE ~ NA_character_
    )
  )

res_sums <- res_all_df |>
  filter(Variable %in% c("b_Intercept", "phi")) |>
  select(c(tax_rank, df, Variable, mean, sd)) |>
  pivot_wider(names_from = Variable,
              values_from = c(mean, sd),
              names_prefix = "") |>
  mutate(
    symbiont = case_when(
      str_detect(df, "H") ~ "Hamiltonella",
      str_detect(df, "C") ~ "Cardinium",
      str_detect(df, "W") ~ "Wolbachia",
      str_detect(df, "R") ~ "Rickettsia",
      str_detect(df, "S") ~ "Spiroplasma",
      TRUE ~ NA_character_
    ),
    mean_alpha = calc_alpha(mean_b_Intercept, mean_phi),
    # Calculate alpha using b_int and phi
    mean_beta = calc_beta(mean_b_Intercept, mean_phi)# Calculate beta using b_int and phi
  ) |>
    left_join(all_dataset_details, by = c("df" = "sim_name"))
  


#### estimate infection rates across clades #####

res_sums <- res_sums |>
  mutate(
    infection_ests = PHD(
      n = res_sums$nSpecimens,
      k = res_sums$nInfected,
      alpha = res_sums$mean_alpha,
      beta = res_sums$mean_beta,
      thresh = 0.001
    )
  )

write.csv(
  res_sums, 
  file  = "data/analysis_results/empirical/empiracal_model_summaries.csv"
)


res_dists <- res_sums |>
  rowwise() |>
  mutate(dist = list(data.frame(
    x_range = seq(0, 1, 0.01),
    dist = dbeta(seq(0, 1, 0.01), alpha, beta)
  ))) |>
  unnest(dist)

all_spreads_dists$tax_rank <- factor(
  all_spreads_dists$tax_rank,
  levels = c(
    "Phylum Arthropoda", 
    "Class Insecta", "Order Hemiptera", 
    "Infraorder Coccomorpha")
)

res_dists$tax_rank <- factor(
  res_dists$tax_rank,
  levels = c(
    "Phylum Arthropoda", 
    "Class Insecta", "Order Hemiptera", 
    "Infraorder Coccomorpha")
)

emp_dists <- ggplot(all_spreads_dists) +
  geom_line(
    aes(
      x = x_range,
      y = dist,
      group = as.character(.draw)
    ),
    colour = "skyblue",
    linewidth = 0.8
  ) +
  facet_grid(rows = vars(tax_rank), cols = vars(symbiont)) +
  labs(x = "Infection prevalence", y = "Probability density") +
  theme_set +
  theme(legend.position = "none")

emp_dists <- emp_dists +
  geom_line(data = res_dists,
            aes(x = x_range, y = dist),
            color = "red",
            linewidth = 0.8) +
  facet_grid(rows = vars(tax_rank), cols = vars(symbiont))



ggsave(
  "data/analysis_results/empirical/figures/emp_dists.png",
  plot = emp_dists,
  width = 15,
  height = 12,
  dpi = 300
)

### plot parameter distributions ####
scales_param_post <- all_spreads_dists |>
  pivot_longer(all_of(c(
    "alpha", 
    "beta", 
    "b_Intercept",
    "phi"
  ))) |>
  
  mutate(name = case_when(
    name == "alpha" ~ "α",
    name == "beta" ~ "β",
    name == "b_Intercept" ~ "μ",  # Keep as text
    name == "phi" ~ "φ",
    TRUE ~ name
  ))

# Update ggplot
scales_post <- ggplot(scales_param_post, aes(y = symbiont, x = value)) +
  theme_set +
  stat_boxplot(fill = "skyblue", point_size = 1) +
  facet_grid(
    cols = vars(name),
    rows = vars(tax_rank),
    scales = "free_x",
  ) +
  theme(
    axis.text.y = element_text(face = "italic"),
    panel.grid.major.y = element_line(linewidth = 0.5, color = "grey")
  )

# Save the plot
ggsave(
  filename = "data/analysis_results/empirical/figures/scales_param_plot.png",
  plot = scales_post,
  width = 15, 
  height = 12, 
  dpi = 300
)




##### plot ####



#### estimate infection rates within scales ####

##### plot ####
