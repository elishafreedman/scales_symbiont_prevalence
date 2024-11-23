#### Code associated with the following manuscript:
# Freedman, Cook, and Engelstaedter, 2024, "The prevalence of secondary symbionts across scale insects"

####  Process PCR diagnostics data  ####
symbiont_screening <- read_csv("data/symbiont_screening.csv")

symbiont_screening <- symbiont_screening |>
  filter(!is.na(family) & !is.na(genus) & !is.na(species))

Species_count <-
  symbiont_screening |> 
  dplyr::group_by(family) |> 
  count(species)

number_Species_per_family <-
  Species_count |> 
  dplyr::group_by(family) |> 
  count()

# Remove false negatives in Hamiltonella
symbiont_screening["Hamiltonella"][
  symbiont_screening["Hamiltonella"] == 1] <- 2

cols <-
  c("Wolbachia",
    "Hamiltonella",
    "Rickettsia",
    "Cardinium",
    "Spiroplasma")

cols_sans_wol <- cols[-1]

raw_screen_res <- symbiont_screening |>
  tidyr::pivot_longer(all_of(cols_sans_wol),
                      names_to = "symbiont",
                      values_to = "inf") |>
  dplyr::group_by(family, species, symbiont) |> 
  summarise(number_infected = sum(inf))

### family level

family_syms <-
  subset(raw_screen_res, raw_screen_res$number_infected >= 1)
family_syms_sum <-
  family_syms |> dplyr::group_by(family, symbiont) |> count() |>
  tidyr::pivot_wider(
    names_from = symbiont,
    values_from = n,
    values_fill = list(values = 0)
  )

number_sym_per_family <- raw_screen_res |>
  dplyr::group_by(family, symbiont) |> count() |> 
  tidyr::pivot_wider(names_from = symbiont, values_from = n)


### generate table in latex form ####

xtable(family_syms_sum, 
       caption = "Number of species sampled per Scale insect family")

#### Process literature incidences ####
sheet_names <- c("Incidence_H",
                 "Incidence_S",
                 "Incidence_C",
                 "Incidence_R",
                 "Incidence_W")
sheets <-
  readxl::excel_sheets("data/symbiont_incidences.xlsx") #gets the names of each sheet
sheets <- sheets[sheets %in% sheet_names]


incidence_dataset <- lapply(sheets, function(x) {
  
  
  df <-as.data.frame(
    readxl::read_excel(
      "data/symbiont_incidences.xlsx",
      sheet = x,
    )
  )
  df <- df |>
    filter(!is.na(Family) & !is.na(Genus) & !is.na(Species))
})
names(incidence_dataset) <- sheet_names


# Apply integer conversion to specific columns across all data frames in the list
incidence_dataset <- lapply(incidence_dataset, function(df) {
  if ("nSpecimens" %in% names(df)) {
    df$nSpecimens <- as.integer(df$nSpecimens)
  }
  if ("nInfected" %in% names(df)) {
    df$nInfected <- as.integer(df$nInfected)
  }
  if ("pool_size" %in% names(df)) {
    df$pool_size <- as.integer(df$pool_size)
  }
  
  return(df)  
})




saveRDS(incidence_dataset, file = "data/cleaned_symbiont_incidences.rds")

# check for any coinfections within individuals

symbionts <- c(
  "Wolbachia", 
  "Cardinium", 
  "Hamiltonella",
  "Spiroplasma",
  "Rickettsia"
)


symbiont_screening$count <- 
  apply(
    symbiont_screening[, symbionts], 
    1, function(x) {
      sum(as.numeric(x))
    })


