#### Code associated with the following manuscript:
# Freedman, Cook, and Engelstaedter, 2024, "The prevalence of secondary symbionts across scale insects"

# Parameters for simulations
param_list <- list(
  arthropods = c("alpha" = 0.159, "beta" = 0.384),
  coccomorpha = c("alpha" = 0.535, "beta" = 1.454)
)

# Define simulation configurations
species_list <- c(1 %o% 10 ^ (1:4))  # 1, 10, 100, 1000, 10000
resim <- 25  # Number of resamples

# Generate simulations for different sizes
set.seed(123)
for (i in seq_along(species_list)) {
  
  nSpecies <- species_list[i]
  
  # Arthropod simulations
  generate_simulations(
    param_list$arthropods,
    nSpecies,
    resim,
    paste0(
      "data/analysis_results/simulated/simulated_data/sim_param_arth_",
      nSpecies,
      ".rds"
    )
  )
  
  # Coccomorpha simulations
  generate_simulations(
    param_list$coccomorpha,
    nSpecies,
    resim,
    paste0(
      "data/analysis_results/simulated/simulated_data/sim_param_coccomorpha_",
      nSpecies,
      ".rds"
    )
  )
}

# Generate simulations using real data for each incidence dataset
real_species_names <- c("H", "R", "S", "C", "W")
for (name in real_species_names) {   
  for (type in c("arth", "scale")) {     
    if (type == "arth") {       
      param_set <- param_list$arthropods     
    } else {       
      param_set <- param_list$coccomorpha     
    }          
    
    sim_data <- make_sim_data(       
      alpha = param_set["alpha"],       
      beta = param_set["beta"],       
      nSpecies = incidence_dataset[[paste0("Incidence_", name)]][, "Species"],       
      sample_range = incidence_dataset[[paste0("Incidence_", name)]][, "nSpecimens"],       
      fixed_sample_size = TRUE     
    )          
    
    saveRDS(       
      sim_data,  # Directly save the sim_data object
      file = paste0(         
        "data/analysis_results/simulated/simulated_data/Rsim_",         
        name,         
        "_",         
        type,         
        ".rds"
      )     
    )   
  } 
}
