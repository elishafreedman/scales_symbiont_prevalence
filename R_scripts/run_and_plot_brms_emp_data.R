#### Code associated with the following manuscript:
# Freedman, Cook, and Engelstaedter, 2024, "The prevalence of secondary symbionts across scale insects"

source("functions_libraries_theme_sets.R")

seed <- 5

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
  tidybayes::spread_draws(model, b_Intercept, phi, ndraws = 200)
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
  tidybayes::spread_draws(model, b_Intercept, phi, ndraws = 200)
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
  tidybayes::spread_draws(model, b_Intercept, phi, ndraws = 200)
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
    group_by(Family, Species) |>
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
  tidybayes::spread_draws(model, b_Intercept, phi, ndraws = 200)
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

write.csv(
  all_spreads_df, 
  file  = "data/analysis_results/empirical/all_spreads.csv"
)

##### quick posterior predictive check ####

pdf(file = "data/analysis_results/empirical/figures/ppc_results.pdf")
mapply(
  plot_ppc_all_models,
  models = emp_models_results,
  dataset_name = names(emp_models_results),
  SIMPLIFY = FALSE
)
dev.off()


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
      thresh = 0.001,
      alpha = res_sums$mean_alpha,
      beta = res_sums$mean_beta,
      # lower = 0.01,
      # upper = 1

    )
  )

res_sums$infection_ests <- mapply(
  est_infection,
  alpha = res_sums$mean_alpha,
  beta = res_sums$mean_beta,
  MoreArgs = list(lower = 0.01, upper = 1)
)


res_sums$infection_ests <- mapply(
  PHD,
  n = res_sums$nSpecimens,
  k = res_sums$nInfected,
  alpha = res_sums$mean_alpha,
  beta = res_sums$mean_beta,
  MoreArgs = list(thresh = 0.01)
)



write.csv(res_sums, 
  file = "data/analysis_results/empirical/empiracal_model_summaries.csv")


res_dists <- res_sums |>
  rowwise() |>
  mutate(dist = list(data.frame(
    x_range = seq(0, 1, 0.01),
    dist = dbeta(seq(0, 1, 0.01), mean_alpha, mean_beta)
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
    name == "b_Intercept" ~ "μ",  
    name == "phi" ~ "φ",
    TRUE ~ name
  ))

# Update ggplot
scales_post <- ggplot(scales_param_post, aes(y = symbiont, x = value)) +
  theme_set +
  stat_halfeye(fill = "skyblue", point_size = 1) +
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

##### estimate for 500 Bayesian draws ####

all_spreads_df['infection_estimate'] <- 
  apply(all_spreads_df, 1, function(row) {
    alpha <- as.numeric(
      row[which(names(all_spreads_df) == 'alpha')])
    beta <- as.numeric(
      row[which(names(all_spreads_df) == 'beta')])
    
    est <- est_infection(
      alpha = alpha, beta = beta, lower = 0.01, upper = 1)

    return(est)
  })

  ###### plot ####

tax_rank_cols <- c(
    "Phylum Arthropoda" = "#D81B60",
    "Class Insecta" = "#23CEB1",
    "Order Hemiptera" = "#FFC107",
    "Infraorder Coccomorpha" = "#1E88E5"
  )

all_spreads_df$tax_rank <- factor(
  all_spreads_df$tax_rank, levels = c(
      "Phylum Arthropoda",
      "Class Insecta",
      "Order Hemiptera",
      "Infraorder Coccomorpha"
    ))


emp_ests <- ggplot(all_spreads_df)+
  geom_boxplot(aes(
    x = tax_rank,
    y = infection_estimate,
    fill = tax_rank))+
  facet_grid(cols = vars(symbiont))+
  scale_fill_manual(values = tax_rank_cols)+
  theme_set+
  theme(axis.title.x=element_blank(),
      axis.text.x=element_blank(),
      axis.ticks.x=element_blank(),
      legend.position="bottom",
      strip.text = element_text(face = "italic"),
      legend.title = element_text(size = 15),
      legend.text = element_text(size = 10))+
  ylim(0, 1)+
  labs(fill = 'Taxonomic rank')+
  ylab("Infection probability")

ggsave(
  "data/analysis_results/empirical/figures/emp_ests.png",
  plot = emp_ests,
  width = 10,
  height = 8,
  dpi = 300
)


#### scale insect families estimation ####

res_sum_scale <- res_sums |>
  filter(res_sums$tax_rank == "Infraorder Coccomorpha") |>
    distinct(df, tax_rank, .keep_all = TRUE) |>
    select(
      tax_rank, 
      symbiont, 
      mean_alpha, 
      mean_beta
    )

scales_infection_ests <- id_pool_one_scale |>
  bind_rows(.id = 'Symbiont') |>
    mutate(Symbiont = case_when(
    Symbiont == "Incidence_H" ~ "Hamiltonella",
    Symbiont == "Incidence_C" ~ "Cardinium",
    Symbiont == "Incidence_R" ~ "Rickettsia",
    Symbiont == "Incidence_W" ~ "Wolbachia",
    Symbiont == "Incidence_S" ~ "Spiroplasma", 
    TRUE ~ Symbiont
  ))|> 
    group_by(Family, Species, Symbiont)|>
      summarise(nSpecimens = sum(nSpecimens),
      nInfected = sum(nInfected)) |>
      left_join(res_sum_scale, join_by(
      Symbiont == symbiont)) |>
        mutate(
        infection_ests = PHD(
          n = nInfected,
          k = nSpecimens,
          alpha = mean_alpha,
          beta = mean_beta,
          thresh = 0.01
        )
      )


write.csv(
  scales_infection_ests, 
  file = "data/analysis_results/empirical/scales_infection_ests.csv")

symb_cols <- c(
    "Hamiltonella" = "#f9be28",
    "Cardinium" = "#96db1e",
    "Rickettsia" = "#6480d1",
    "Wolbachia" = "#8e81e2",
    "Spiroplasma" = "#de7630"
  )

# Filter out families with too low numbers
filtered_data <- scales_infection_ests |>
  filter(Family %in% c("Coccidae", "Eriococcidae", "Pseudococcidae"))

emp_dists_scales <- ggplot(filtered_data)+
  geom_boxplot(aes(
    x = tax_rank,
    y = infection_ests,
    fill = Symbiont))+
  facet_grid(cols = vars(Family))+
  scale_fill_manual(values = symb_cols)+
  theme_set+
  theme(axis.title.x=element_blank(),
      axis.text.x=element_blank(),
      axis.ticks.x=element_blank(),
      legend.position="right",
      legend.title= element_text(size = 15))+
  ylim(0, 1)+
  labs(fill = 'Symbiont')+
  ylab("Infection probability")

ggsave(
  "data/analysis_results/empirical/figures/scales_emp_ests.png",
  plot = emp_dists_scales,
  width = 10,
  height = 7,
  dpi = 300
)