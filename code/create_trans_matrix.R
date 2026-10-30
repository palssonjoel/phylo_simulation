# ==============================================================================
# Pig movement matrix construction
# ==============================================================================
#
# PURPOSE
# -------
# Construct a country-to-country pig movement structure matrix for use in
# a swIAV simulation in Nosoi, focusing on Denmark and its five largest
# export destinations.
#
# APPROACH
# --------
# 1. Convert reported live-swine trade from metric tonnes to estimated numbers
#    of pigs using assumed mean live weights for each trade category.
# 2. Aggregate trade over the available three-year period.
# 3. Convert three-year trade totals to average daily trade by dividing by
#    3 * 365.
# 4. Divide daily trade from exporter i to importer j by the total pig
#    population in exporter i to obtain a per-pig daily movement rate.
# 5. Within each exporter, normalize movement rates so that they sum to one.
#    These relative probabilities represent the destination of a pig
#    conditional on an international movement occurring.
# 6. Construct the resulting destination-probability matrix for use as the
#    Nosoi structure.matrix.
#
# IMPORTANT DISTINCTION
# ---------------------
# The structure matrix does NOT represent the absolute probability that a
# pig moves between countries. Rows represent the probability of destination
# conditional on a movement occurring and therefore sum to one.
#
# The absolute movement rate is retained separately in `complete_data` as
# `rate_exp_to_imp`.
#
# KEY ASSUMPTIONS
# ---------------
# - Denmark is used as the reference country because the study concerns
#   asymmetric trade and potential sampling bias associated with Denmark's
#   substantially greater exports than imports.
# - The simulation includes Denmark and its five largest export destinations.
# - Trade outside this selected network is excluded from the simulation.
# - Trade reported in metric tonnes is converted to numbers of pigs using
#   assumed mean weights:
#       breeding pigs:       250 kg
#       non-breeding >=50kg: 120 kg
#       non-breeding <50kg:   30 kg
# - The three-year trade total is assumed to represent a constant average
#   daily movement rate.
# - The November–December 2024 "Live swine, domestic species" population is
#   used as the denominator for each country's movement rate.
# - "Live swine, domestic species" is assumed to represent the total domestic
#   pig population, avoiding double-counting of its component categories.
#
# OUTPUTS
# -------
# trade_matrix_destination_probabilities.csv
#   Destination probabilities for the Nosoi structure.matrix.
#
# trade_movement_rates.csv
#   Underlying daily trade and per-pig movement rates used to construct
#   the matrix.
#
# SOURCES
# ------- 
# https://ec.europa.eu/eurostat/databrowser/view/apro_mt_lspig/default/table?lang=en
#
# ============================================================================== 

library(tidyverse)

trade_data <- read.csv("output/pig_stats_filtered.csv")
herd_data <- read.csv("config/herd_sizes_eu.csv")

# Convert trade data from metric tonnes to no. of heads
# For now, use some values found online:
#   Breeding sows = 250 kg/pig
#   Non-breeding pigs > 50kg = 120 kg
#   Non-breeding pigs < 50kg = 30 kg

weight_breeding <- 250
weight_large    <- 120
weight_small    <- 30

trade_data <- trade_data |>
  mutate(
    quantity_kg = quantity * 1000,
    quantity_heads = case_when(
      description ==
        "Swine: live, other than pure-bred breeding animals, weighing 50kg or more" ~
        quantity_kg / weight_large,
      
      description ==
        "Swine: live, other than pure-bred breeding animals, weighing less than 50kg" ~
        quantity_kg / weight_small,
      
      description ==
        "Swine: live, pure-bred breeding animals" ~
        quantity_kg / weight_breeding,
      
      TRUE ~ NA_real_
    )
  )

trade_data |>
  filter(is.na(quantity_heads)) |>
  count(description, sort = TRUE)

# Extract top 5 countries Denmark exports to. All three years added.
#dk_top_exports <- trade_data |> 
#  filter(exporter == "Denmark") |> 
#  group_by(importer) |> 
#  summarise(imp_sum = sum(quantity_heads)) |> 
#  arrange(desc(imp_sum)) |> 
#  slice(1:5)

#countries <- c(
#  "Denmark",
#  dk_top_exports$importer
#)

# Keep only relevant countries and clean dataframe
#trade_data_eu <- trade_data |> 
#  filter(exporter %in% countries,
#         importer %in% countries) |> 
#  select(-product, -value, -year, -description, -quantity_kg, -quantity, -X) |> 
#  group_by(exporter, importer) |> 
#  summarise(
#    quantity_heads = sum(quantity_heads, na.rm = TRUE),
#    .groups = "drop"
#  )

# Instead of using top 5 importers of Denmark, use only imports/exports in EU
# anything else is considered "other"

# EU countries
countries_eu <- c(
  "Albania",
  "Andorra",
  "Armenia",
  "Austria",
  "Azerbaijan",
  "Belarus",
  "Belgium",
  "Bosnia and Herzegovina",
  "Bulgaria",
  "Croatia",
  "Cyprus",
  "Czechia",
  "Denmark",
  "Estonia",
  "Finland",
  "France",
  "Georgia",
  "Germany",
  "Greece",
  "Hungary",
  "Iceland",
  "Ireland",
  "Italy",
  "Kazakhstan",
  "Kosovo",
  "Latvia",
  "Liechtenstein",
  "Lithuania",
  "Luxembourg",
  "Malta",
  "Moldova",
  "Monaco",
  "Montenegro",
  "Netherlands",
  "North Macedonia",
  "Norway",
  "Poland",
  "Portugal",
  "Romania",
  "Russia",
  "San Marino",
  "Serbia",
  "Slovakia",
  "Slovenia",
  "Spain",
  "Sweden",
  "Switzerland",
  "Turkey",
  "Ukraine",
  "United Kingdom",
  "Vatican City",
  "Other"
)

# Top 10 and 5 countries by pig population (hardcoded - forgive me lord) 
top_10_countries <- c("Hungary", 
                      "Romania",
                      "Belgium",
                      "Italy", 
                      "Poland",
                      "Netherlands",
                      "Denmark",
                      "France",
                      "Germany",
                      "Spain")

top_5_countries <- c("Netherlands",
                     "Denmark",
                     "France",
                     "Germany",
                     "Spain")

filter_countries <- function(data, countries) {
  filtered <- data |> 
    mutate(
      importer = case_when(
        importer %in% countries ~ importer,
        TRUE ~ "Other"
      ),
      exporter = case_when(
        exporter %in% countries ~ exporter,
        TRUE ~ "Other"
      )
    ) |> 
    select(-product, -value, -year, -description, -quantity_kg, -quantity, -X) |> 
    group_by(exporter, importer) |> 
    summarise(
      quantity_heads = sum(quantity_heads, na.rm = TRUE),
      .groups = "drop"
    )
  
  return(filtered)
}

merge_data <- function(trade_data, herd_data) {
  # Merge trade and herd data. Output filtered to the countries
  # in the trade_data.
  
  # Remove "Other" 
  trade_data <- trade_data |> 
    filter(!exporter == "Other",
           !importer == "Other")
  
  complete_data <- trade_data |> 
    left_join(
      herd_data,
      by = join_by(exporter == geo)
    ) |> 
    rename(
      exporter_herd_size = herd_size,
      no_exported_animals = quantity_heads
    ) |> 
    drop_na(exporter_herd_size)
  
  return(complete_data)
}

create_matrix <- function(complete_data, countries) {
  
  # Create empty matrix
  trade_matrix <- matrix(0,
                         nrow = length(countries),
                         ncol = length(countries),
                         dimnames = list(countries, countries))
  
  # Populate the matrix
  trade_matrix[
    cbind(
      complete_data$exporter,
      complete_data$importer
    )
  ] <- complete_data$no_exported_animals
  
  # Keep countries with at least some outgoing trade (only for EU)
  active_countries <- countries[rowSums(trade_matrix) > 0]
  
  # Remove countries with no outgoing trade
  trade_matrix <- trade_matrix[
    active_countries,
    active_countries,
    drop = FALSE
  ]
  
  # Normalize
  trade_matrix <- trade_matrix / rowSums(trade_matrix)
  
  # Check matrix requirements.
  if (!is.matrix(trade_matrix)) {
    stop("`trade_matrix` must be a matrix.", call. = FALSE)
  }
  
  if (!is.numeric(trade_matrix)) {
    stop("`trade_matrix` must be numeric.", call. = FALSE)
  }
  
  if (nrow(trade_matrix) != ncol(trade_matrix)) {
    stop("`trade_matrix` must be square.", call. = FALSE)
  }
  
  if (!identical(rownames(trade_matrix), colnames(trade_matrix))) {
    stop("Row names and column names of `trade_matrix` must be identical.",
         call. = FALSE)
  }
  
  if (anyNA(trade_matrix)) {
    stop("`trade_matrix` contains missing values.", call. = FALSE)
  }
  
  if (any(trade_matrix < 0)) {
    stop("`trade_matrix` contains negative values.", call. = FALSE)
  }
  
  if (any(abs(rowSums(trade_matrix) - 1) > 1e-8)) {
    stop("Row sums of `trade_matrix` must all equal 1.", call. = FALSE)
  }
  
  return(trade_matrix)
}

trade_data_eu <- filter_countries(trade_data, countries_eu)
trade_data_10 <- filter_countries(trade_data, top_10_countries)  
trade_data_5  <- filter_countries(trade_data, top_5_countries)

# Prepare relevant herd data. I'm doing some assumptions in the filtering here:
#   - Only 2024 data is used, and only the end-of-year values. Assumption is that
#     individual animals exist in both time periods, so using both would inflate
#     the numbers.
#   - Only "Live swine, domestic species" is used, assuming that this contains
#     a complete sum of all animals in the population. 

herd_data_filtered <- herd_data |> 
  filter(
    Geopolitical.entity..reporting. %in% countries_eu,
    TIME_PERIOD == 2024,
    Month == "November - December",
    Live.animals == "Live swine, domestic species") |> 
  select(Geopolitical.entity..reporting., OBS_VALUE, unit, Live.animals) |> 
  group_by(Geopolitical.entity..reporting.) |> 
  summarize(herd_size = sum(OBS_VALUE) * 1000) |> # Numbers are in 1000s of heads
  ungroup() |> 
  rename(geo = Geopolitical.entity..reporting.)

complete_data_eu <- merge_data(trade_data_eu, herd_data_filtered)
complete_data_10 <- merge_data(trade_data_10, herd_data_filtered)
complete_data_5  <- merge_data(trade_data_5,  herd_data_filtered)

trade_matrix_eu <- create_matrix(complete_data_eu, countries_eu)
trade_matrix_10 <- create_matrix(complete_data_10, top_10_countries)
trade_matrix_5  <- create_matrix(complete_data_5,  top_5_countries)

# calulate daily movement probabilities (pMove) based on yearly trade / 365.25
move_probs_eu <- complete_data_eu |> 
  summarize(.by = exporter,
            yearly_export = sum(no_exported_animals),
            daily_export = yearly_export / 365.25, 
            exporter_herd_size = unique(exporter_herd_size),
            individual_exp_odds = daily_export / exporter_herd_size) 

move_probs_10 <- complete_data_10 |> 
  summarize(.by = exporter,
            yearly_export = sum(no_exported_animals),
            daily_export = yearly_export / 365.25, 
            exporter_herd_size = unique(exporter_herd_size),
            individual_exp_odds = daily_export / exporter_herd_size) 

move_probs_5 <- complete_data_5 |> 
  summarize(.by = exporter,
            yearly_export = sum(no_exported_animals),
            daily_export = yearly_export / 365.25, 
            exporter_herd_size = unique(exporter_herd_size),
            individual_exp_odds = daily_export / exporter_herd_size) 

# Calculate the difference in movement probabilities when calculated on whole EU,
# top 10, and top 5
diff <- move_probs_eu |>
  select(exporter, individual_exp_odds) |>
  left_join(
    move_probs_10 |> select(exporter, p_exp_internal_10 = individual_exp_odds),
    by = "exporter"
  ) |>
  left_join(
    move_probs_5 |> select(exporter, p_exp_internal_5 = individual_exp_odds),
    by = "exporter"
  ) |> 
  rename(exp_odds_eu = individual_exp_odds) |> 
  mutate(
    p_external_10 = exp_odds_eu - p_exp_internal_10,
    p_external_5 = exp_odds_eu - p_exp_internal_5,
  ) |> 
  filter(!is.na(p_exp_internal_10))


# Save
# EU
write.csv(trade_matrix_eu, "output/trade_matrix_eu.csv", row.names = TRUE)
write.csv(complete_data_eu, "output/trade_movement_rates_eu.csv", row.names = FALSE)

# Top 10
write.csv(trade_matrix_10, "output/trade_matrix_top10.csv", row.names = TRUE)
write.csv(complete_data_10, "output/trade_movement_rates_top10.csv", row.names = FALSE)

# Top 5
write.csv(trade_matrix_5, "output/trade_matrix_top5.csv", row.names = TRUE)
write.csv(complete_data_5, "output/trade_movement_rates_top5.csv",row.names = FALSE)

# Internal vs external movement rates
write.csv(diff, "output/move_odds.csv")
