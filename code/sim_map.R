library(dplyr)
library(ggplot2)
library(readr)
library(sf)
library(rnaturalearth)
library(nosoi)
library(patchwork)

calc_moves <- function(state_table) {
  moves <- state_table |>
    dplyr::arrange(hosts.ID, time.from) |>
    dplyr::group_by(hosts.ID) |>
    dplyr::mutate(from = state, to = dplyr::lead(state)) |>
    dplyr::ungroup() |>
    dplyr::filter(!is.na(to), from != to) |>
    dplyr::count(from, to, name = "n_moves")
  
  return(moves)
}

create_plot <- function(moves, dyn_table_full, sim_size) {
  
  if(sim_size == 10) {
    coords <- tibble::tribble(
      ~country,      ~lon,  ~lat,
      "Belgium",      4.5,  50.6,
      "Denmark",      9.5,  56.0,
      "France",       2.5,  46.6,
      "Germany",     10.4,  51.1,
      "Hungary",     19.5,  47.2,
      "Italy",       12.5,  42.8,
      "Netherlands",  5.3,  52.2,
      "Poland",      19.1,  52.1,
      "Romania",     24.9,  45.9,
      "Spain",       -3.7,  40.2
    ) 
  } 
  if(sim_size == 5) {
    coords <- tibble::tribble(
      ~country,      ~lon,  ~lat,
      "Denmark",      9.5,  56.0,
      "France",       2.5,  46.6,
      "Germany",     10.4,  51.1,
      "Netherlands",  5.3,  52.2,
      "Spain",       -3.7,  40.2
    )
  }
  
  arrows <- moves |>
    dplyr::left_join(coords, by = c("from" = "country")) |>
    dplyr::rename(x = lon, y = lat) |>
    dplyr::left_join(coords, by = c("to" = "country")) |>
    dplyr::rename(xend = lon, yend = lat) |> 
    mutate(
      tot_moves = sum(n_moves),
      rel_moves = n_moves / tot_moves
    ) |> 
    group_by(from) |>
    mutate(total_moves = sum(n_moves)) |> 
    dplyr::ungroup() #|> 
  #mutate(
  #  from = forcats::fct_reorder(from, total_moves, .fun = first)
  #) uncomment to order by total number of moves for each country, otherwise alphabetic
  
  arrows_to_dk <- arrows |> 
    filter(to == "Denmark")
  
  arrows_from_dk <- arrows |> 
    filter(from == "Denmark")
  
  europe <- rnaturalearth::ne_countries(scale = "medium", returnclass = "sf") |>
    dplyr::mutate(simulated = name %in% coords$country)
  
  # Get absolute range so faceted plot shares one scale
  move_limits <- range(arrows$n_moves, na.rm = TRUE)
  
  p_map <- ggplot() +
    geom_sf(data = europe, aes(fill = simulated),
            colour = "grey60", linewidth = 0.2) +
    scale_fill_manual(values = c(`TRUE` = "grey88", `FALSE` = "grey98"),
                      guide = "none") +
    geom_curve(
      data = arrows,
      aes(
        x = x, y = y,
        xend = xend, yend = yend,
        colour = n_moves,
        linewidth = n_moves
      ),
      curvature = 0.15,
      angle = 90,
      ncp = 20,
      arrow = arrow(
        length = unit(0.12, "cm"),
        type = "closed"
      ),
      lineend = "butt",
      linejoin = "mitre"
    ) +
    geom_point(data = coords, aes(lon, lat), size = 1.5) +
    facet_wrap(~from,
               nrow = 2) +
    scale_colour_gradientn(
      name = "Movements",
      colours = c(
        "#313695",
        "#4575B4",
        "#74ADD1",
        "#FDAE61",
        "#D73027",
        "#7F0000"
      ),
      limits = move_limits
    ) +
    scale_linewidth_continuous(
      name = "Moevements",
      range = c(0.15, 1.2),
      trans = "sqrt",
      limits = move_limits
    ) +
    coord_sf(xlim = c(-10, 30), ylim = c(35, 60)) +
    theme_minimal() +
    labs(title = "A: Movement of infected pigs",
         x = NULL, y = NULL) +
    theme(axis.text.x = element_text(size = 10))
  
  p_dyn <- dyn_table_full |>
    ggplot(aes(t, Count, colour = state)) +
    geom_line(linewidth = 0.8, alpha = 0.9) +
    scale_colour_manual(
      values = c(
        "#0072B2",
        "#E69F00",
        "#009E73",
        "#D55E00",
        "#CC79A7",
        "#56B4E9",
        "#F0E442",
        "#333333",
        "#999999",
        "#000000"
      )
    ) +
    scale_x_continuous(
      limits = c(0, 1500),
      expand = expansion(mult = c(0, 0.01))
    ) +
    theme_minimal() +
    labs(
      title = "B: Active hosts per country",
      x = "Time in days",
      y = "Active hosts",
      colour = "Country"
    ) +
    theme(
      legend.position = "right",
      panel.grid.minor = element_blank(),
      panel.grid.major = element_line(
        colour = "grey90",
        linewidth = 0.3
      ),
      plot.title = element_text(
        size = 12
      )
    )
  figure <- p_map / p_dyn
}

# Load data
state_table_10 <- read_csv("output/simulation/sim_10y_10s/1/sim_data/state_table_full.csv")
state_table_5  <- read_csv("output/simulation/sim_10y_5s/1/sim_data/state_table_full.csv")

dyn_table_full_10 <- read_csv("output/simulation/sim_10y_10s/1/sim_data/dyn_table_full.csv")
dyn_table_full_5  <- read_csv("output/simulation/sim_10y_5s/1/sim_data/dyn_table_full.csv")

# Test the reduced simulation
sim_5_red <- readRDS("output/simulation/sim_10y_5s/1/reduced_nosoi_sim.rds")
dyn_table_5_red <- nosoi::getDynamic(sim_5_red)
state_table_5_red <-  nosoi::getTableState(sim_5_red)

sim_10_red <- readRDS("output/simulation/sim_10y_10s/1/reduced_nosoi_sim.rds")
dyn_table_10_red <- nosoi::getDynamic(sim_10_red)
state_table_10_red <-  nosoi::getTableState(sim_10_red)

# Calculate movement between states
moves_10 <- calc_moves(state_table_10)
moves_5 <- calc_moves(state_table_5)

moves_10_red <- calc_moves(state_table_10_red)
moves_5_red <- calc_moves(state_table_5_red)

# Remove unnecessary data to save memory
rm(state_table_10)
rm(state_table_5)

# Generate plots
p_10 <- create_plot(moves_10, dyn_table_full_10,  sim_size = 10)
p_10

p_5 <- create_plot(moves_5, dyn_table_full_5,  sim_size = 5)
p_5

# Reduced sims
p_10_red <- create_plot(moves_10_red, dyn_table_10_red, sim_size = 10)
p_10_red

p_5_red <- create_plot(moves_5_red, dyn_table_5_red, sim_size = 5)
p_5_red

# Save
ggsave("output/figures/sim_dynamics_10.psd",
       plot = p_10)

ggsave("output/figures/sim_dynamics_5.psd",
       plot = p_5)

ggsave("output/figures/sim_dynamics_10_reduced.psd",
       plot = p_10_red)

ggsave("output/figures/sim_dynamics_5_reduced.psd",
       plot = p_5_red)

#rm(p_10)