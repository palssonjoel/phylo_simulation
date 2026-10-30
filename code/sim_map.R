library(dplyr)
library(ggplot2)
library(sf)
library(rnaturalearth)

state_table <- getTableState(sim)

moves <- state_table |>
  dplyr::arrange(hosts.ID, time.from) |>
  dplyr::group_by(hosts.ID) |>
  dplyr::mutate(from = state, to = dplyr::lead(state)) |>
  dplyr::ungroup() |>
  dplyr::filter(!is.na(to), from != to) |>
  dplyr::count(from, to, name = "n_moves")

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

arrows <- moves |>
  dplyr::left_join(coords, by = c("from" = "country")) |>
  dplyr::rename(x = lon, y = lat) |>
  dplyr::left_join(coords, by = c("to" = "country")) |>
  dplyr::rename(xend = lon, yend = lat)

arrows <- arrows |> 
  filter(from == "Denmark")

europe <- rnaturalearth::ne_countries(scale = "medium", returnclass = "sf") |>
  dplyr::mutate(simulated = name %in% coords$country)

ggplot() +
  geom_sf(data = europe, aes(fill = simulated),
          colour = "grey60", linewidth = 0.2) +
  scale_fill_manual(values = c(`TRUE` = "grey88", `FALSE` = "grey98"),
                    guide = "none") +
  geom_curve(
    data = arrows,
    aes(x = x, y = y, xend = xend, yend = yend,
        colour = n_moves, linewidth = n_moves,
        alpha = 0.5),
    curvature = 0.2,
    arrow = arrow(length = unit(0.2, "cm"), type = "closed"),
    lineend = "round"
  ) +
  geom_point(data = coords, aes(lon, lat), size = 1.5) +
  scale_colour_viridis_c(name = "Moves", option = "plasma",
                         trans = "log10", end = 0.9) +
  scale_linewidth_continuous(name = "Moves", range = c(0.3, 3),
                             trans = "log10") +
  coord_sf(xlim = c(-10, 30), ylim = c(35, 60)) +
  theme_minimal() +
  labs(title = "Movement of infected pigs between countries",
       x = NULL, y = NULL)
