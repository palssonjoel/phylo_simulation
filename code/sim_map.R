library(dplyr)
library(ggplot2)
library(readr)
library(sf)
library(rnaturalearth)
library(nosoi)
library(patchwork)
library(purrr)

calc_moves <- function(state_table) {
  state_table |>
    dplyr::arrange(hosts.ID, time.from) |>
    dplyr::group_by(hosts.ID) |>
    dplyr::mutate(from = state, to = dplyr::lead(state)) |>
    dplyr::ungroup() |>
    dplyr::filter(!is.na(to), from != to) |>
    dplyr::count(from, to, name = "n_moves") |>
    dplyr::mutate(
      n_total    = sum(n_moves),                  # N, for the caption
      pct_moves  = 100 * n_moves / n_total        # share of all movements
    ) |>
    dplyr::group_by(from) |>
    dplyr::mutate(pct_origin = 100 * n_moves / sum(n_moves)) |>  # share within origin
    dplyr::ungroup()
}

create_plot <- function(moves, dyn_table_full, sim_size, normalise = c("total", "origin")) {
    
  # normalise = total -> each routes percentage is relative to the total movements
  # normalise = origin -> each routes percentage is relative to the movements from its origin country
  normalise <- match.arg(normalise)
  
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
    dplyr::mutate(pct = if (normalise == "total") pct_moves else pct_origin)
  
  n_total <- unique(arrows$n_total)
  
  europe <- rnaturalearth::ne_countries(scale = "medium", returnclass = "sf") |>
    dplyr::mutate(simulated = name %in% coords$country)
  
  # Shared scale across facets, now in percent
  pct_limits <- range(arrows$pct, na.rm = TRUE)
  
  legend_name <- if (normalise == "total") "% of all\nmovements" else "% of origin's\nmovements"
  caption_txt <- sprintf("Total movements = %s", format(n_total, big.mark = ","))
  
  p_map <- ggplot() +
    geom_sf(data = europe, aes(fill = simulated),
            colour = "grey60", linewidth = 0.2) +
    scale_fill_manual(values = c(`TRUE` = "grey88", `FALSE` = "grey98"),
                      guide = "none") +
    geom_curve(
      data = arrows,
      aes(x = x, y = y, xend = xend, yend = yend,
          colour = pct, linewidth = pct),
      curvature = 0.15,
      angle = 90,
      ncp = 20,
      arrow = arrow(length = unit(0.12, "cm"), type = "closed"),
      lineend = "butt",
      linejoin = "mitre"
    ) +
    geom_point(data = coords, aes(lon, lat), size = 0.5) +
    facet_wrap(~from, nrow = 2) +
    scale_colour_gradientn(
      name = legend_name,
      colours = c("#313695", "#4575B4", "#74ADD1", "#FDAE61", "#D73027", "#7F0000"),
      limits = pct_limits,
      labels = function(x) paste0(x, "%")
    ) +
    scale_linewidth_continuous(
      name = legend_name,
      range = c(0.15, 1.2),
      trans = "sqrt",
      limits = pct_limits,
      labels = function(x) paste0(x, "%")
    ) +
    scale_x_continuous(breaks = c(-10, 10, 30)) + 
    scale_y_continuous(breaks = c(40, 50, 60)) +
    coord_sf(xlim = c(-10, 30), ylim = c(35, 60)) +
    theme_minimal() +
    labs(title = "A: Movement of infected pigs",
         caption = caption_txt,
         x = NULL, y = NULL) +
    theme(
      axis.text.x = element_blank(),
      axis.text.y = element_blank())
  
  p_dyn <- dyn_table_full |>
    ggplot(aes(t, Count, colour = state)) +
    geom_line(linewidth = 0.8, alpha = 0.75) +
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
      axis.text.x = element_text(size = 10),
      axis.text.y = element_text(size = 10),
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
#p_10

p_5 <- create_plot(moves_5, dyn_table_full_5,  sim_size = 5)
#p_5

# Reduced sims
p_10_red <- create_plot(moves_10_red, dyn_table_10_red, sim_size = 10)
#p_10_red

p_5_red <- create_plot(moves_5_red, dyn_table_5_red, sim_size = 5)
#p_5_red

# Save
ggsave("output/figures/sim_dynamics_10.pdf",
       plot = p_10)

ggsave("output/figures/sim_dynamics_5.pdf",
       plot = p_5)

ggsave("output/figures/sim_dynamics_10_reduced.pdf",
       plot = p_10_red)

ggsave("output/figures/sim_dynamics_5_reduced.pdf",
       plot = p_5_red)

# Comparatison between the full simulation and the reduced simulation - illustrative plot
cmp <- full_join(
  moves_10     |> select(from, to, n_full = n_moves, full_total = pct_moves, full_origin = pct_origin),
  moves_10_red |> select(from, to, n_red = n_moves,  red_total = pct_moves,  red_origin = pct_origin),
  by = c("from", "to")
) |>
  mutate(across(where(is.numeric), ~ replace_na(.x, 0)))   # routes absent in reduced = 0

r2_diag <- function(x, y) 1 - sum((y - x)^2) / sum((y - mean(y))^2)

mk <- function(x, y, ttl) {
  lim <- max(cmp[[x]], cmp[[y]])
  r2  <- r2_diag(cmp[[x]], cmp[[y]])
  rho <- cor(cmp[[x]], cmp[[y]], method = "spearman")
  
  ggplot(cmp, aes(.data[[x]], .data[[y]])) +
    geom_abline(linetype = "dashed", colour = "grey50") +
    geom_point(alpha = 0.7) +
    annotate("text", x = 0, y = lim, hjust = 0, vjust = 1,
             label = sprintf("R² = %.3f\nSpearman ρ = %.3f", r2, rho)) +
    coord_equal(xlim = c(0, lim), ylim = c(0, lim)) +
    labs(title = ttl, x = "Full simulation (%)", y = "Reduced simulation (%)") +
    theme_minimal()
}

p_10_full_vs_red <- mk("full_total", "red_total", "A: Share of all movements, 10 states") |
  mk("full_origin", "red_origin", "B: Share of state origin movements, 10 states")

# Quick numbers
cor(cmp$full_total, cmp$red_total, method = "spearman")
sum(cmp$n_full > 0 & cmp$n_red == 0)   # routes lost in the reduced simulation

# Same but for 5 states
cmp <- full_join(
  moves_5     |> select(from, to, n_full = n_moves, full_total = pct_moves, full_origin = pct_origin),
  moves_5_red |> select(from, to, n_red = n_moves,  red_total = pct_moves,  red_origin = pct_origin),
  by = c("from", "to")
) |>
  mutate(across(where(is.numeric), ~ replace_na(.x, 0)))   # routes absent in reduced = 0

p_5_full_vs_red <- mk("full_total", "red_total", "C: Share of all movements, 5 states") |
  mk("full_origin", "red_origin", "D: Share of state origin movements, 5 states")

# Quick numbers
cor(cmp$full_total, cmp$red_total, method = "spearman")
sum(cmp$n_full > 0 & cmp$n_red == 0)   # routes lost in the reduced simulation

p <- p_10_full_vs_red / p_5_full_vs_red

ggsave("output/figures/full_vs_reduced_movements.pdf",
       plot = p)

################################################################################
# SYSTEMATIC COMPARISON OF MOVEMENT PERCENTAGES ACROSS ALL SIMULATIONS  
################################################################################
# Do the same as above: Calculate movement percentages for each state for the 
# complete and reduced simulations. Then compare the differences within each sim.
# No between simulation comparison. Also check the time of peak active hosts for 
# each. 

agreement <- function(moves_full, moves_red) {
  # Take outputs from calc_moves (reduced and full) and join by route. NA -> 0.
  # Return summary table with reduced and full sims combined.
  
  cmp <- full_join(
    moves_full |> select(from, to, n_full = n_moves, full_total = pct_moves, full_origin = pct_origin),
    moves_red  |> select(from, to, n_red = n_moves,  red_total = pct_moves,  red_origin = pct_origin),
    by = c("from", "to")
  ) |> mutate(across(where(is.numeric), ~ replace_na(.x, 0)))   # routes absent in one = 0
  
  # 1:1 R² (agreement with the diagonal, not the best-fit line)
  r2 <- function(x, y) 1 - sum((y - x)^2) / sum((y - mean(y))^2)
  
  # For the origin panel, drop routes with very few movements in the reduced sim
  big <- cmp |> filter(n_red >= 30)
  
  tibble(
    n_full        = sum(cmp$n_full),
    n_red         = sum(cmp$n_red),
    routes_lost   = sum(cmp$n_full > 0 & cmp$n_red == 0),
    rho_total     = cor(cmp$full_total,  cmp$red_total,  method = "spearman"),
    r2_total      = r2(cmp$full_total,  cmp$red_total),
    rho_origin    = cor(cmp$full_origin, cmp$red_origin, method = "spearman"),
    r2_origin     = r2(cmp$full_origin, cmp$red_origin),
    r2_origin_n30 = r2(big$full_origin, big$red_origin)
  )
}

# Loop over every simulation and run the functions above.
sim_roots <- c("10 states" = "output/simulation/sim_10y_10s",
               "5 states"  = "output/simulation/sim_10y_5s")

moves_for_run <- function(run_dir) {
  full <- read_csv(file.path(run_dir, "sim_data/state_table_full.csv"),
                   show_col_types = FALSE) |> calc_moves()
  
  sim_red <- readRDS(file.path(run_dir, "reduced_nosoi_sim.rds"))
  red <- nosoi::getTableState(sim_red) |> calc_moves()
  
  rm(sim_red); gc()
  list(full = full, red = red)
}

agree_tab <- imap_dfr(sim_roots, function(root, setup) {
  dirs <- list.dirs(root, recursive = FALSE)
  dirs <- dirs[grepl("^[0-9]+$", basename(dirs))]     # numeric run folders only
  names(dirs) <- basename(dirs)
  
  map_dfr(dirs, function(d) {
    m <- moves_for_run(d)
    agreement(m$full, m$red)
  }, .id = "run") |>
    mutate(setup = setup, .before = 1)
})

agree_tab

# Summarize
agree_tab |>
  group_by(setup) |>
  summarise(across(where(is.numeric), list(mean = mean, min = min, max = max)),
            n_runs = n())

write.csv(agree_tab, "output/summary_stats/sims_dynamic_comp.csv")

