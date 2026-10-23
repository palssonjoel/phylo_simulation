trade_data <- read.csv("output/pig_stats_filtered.csv")

pop_stats <- read.csv("output/trade_movement_rates_eu.csv") |> 
  select(exporter, exporter_herd_size) |> 
  distinct()

top_10 <- pop_stats |> 
  group_by(exporter_herd_size) |>  
  slice_max(exporter_herd_size, n=10)

top_10 |> print(n=100)

Hungary                2802400
Romania                3257500
Belgium                5375200
Italy                  7820490
Poland                 9078250
Netherlands           10192000
Denmark               11583000
France                11714940
Germany               21292300
Spain                 34565280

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

transition_matrix <- as.matrix(
  read.csv("output/trade_matrix_daily_probabilities_eu.csv",
           row.names = 1,
           check.names = FALSE))

matrix_10 <- transition_matrix[
  rownames(transition_matrix) %in% top_10_countries,
  colnames(transition_matrix) %in% top_10_countries,
  drop = FALSE
]

matrix_5 <- transition_matrix[
  rownames(transition_matrix) %in% top_5_countries,
  colnames(transition_matrix) %in% top_5_countries,
  drop = FALSE
]

write.csv(
  matrix_10,
  "output/trade_matrix_top10.csv",
  row.names = TRUE) 

write.csv(
  matrix_5,
  "output/trade_matrix_top5.csv",
  row.names = TRUE)  
