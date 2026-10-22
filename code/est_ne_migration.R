




library(data.table)
library(nosoi)

sim <- readRDS("output/simulation/1/nosoi_sim.rds")
hosts <- as.data.table(getTableHosts(sim))
dyn   <- as.data.table(getDynamic(sim))        # t, state, Count (active hosts)
state_hist <- as.data.table(getTableState(sim))

trade <- fread("output/trade_matrix_top10.csv")

transition_matrix <- as.matrix(trade[, -1])
rownames(transition_matrix) <- trade[[1]]

transition_matrix <- transition_matrix / rowSums(transition_matrix)

for (i in seq_len(nrow(transition_matrix))) {
  j <- which.max(transition_matrix[i, ])
  transition_matrix[i, j] <-
    transition_matrix[i, j] +
    (1 - sum(transition_matrix[i, ]))
}

stopifnot(all(abs(rowSums(transition_matrix) - 1) < 1e-10))


dyn[, yr := floor(t / 365.25)]
I_yr   <- dyn[, .(I = mean(Count)), by = .(state, yr)]
inc_yr <- hosts[, .(inc = .N), by = .(state = inf.in, yr = floor(inf.time / 365.25))]

ne <- merge(I_yr, inc_yr, by = c("state", "yr"))
ne[, Ne := I^2 / (2 * inc)]          # years, per state, per year of the run
ne

# Get backwards migration 
library(data.table)

# --------------------------------------------------
# 1. Average Ne over simulation years 1-9
# --------------------------------------------------

Ne_mean <- ne[
  yr >= 1 & yr <= 9 & is.finite(Ne) & Ne > 0,
  .(Ne = mean(Ne)),
  by = state
]

# --------------------------------------------------
# 2. Forward host movement probabilities
# --------------------------------------------------

# Mean of Beta(1, 99)
p_move_mean <- 1 / 100

# States must match the transition matrix
states <- rownames(transition_matrix)

stopifnot(
  all(states %in% Ne_mean$state),
  all(states %in% colnames(transition_matrix))
)

Ne_vec <- setNames(Ne_mean$Ne, Ne_mean$state)[states]

# Reorder matrix to match Ne
P <- transition_matrix[states, states, drop = FALSE]

# Expected probability of movement from i to j per day
P_move <- p_move_mean * P

# Convert discrete-time transition probabilities to
# equivalent continuous-time rates, per year
Q_forward <- -log1p(-P_move) * 365.25

diag(Q_forward) <- 0

# --------------------------------------------------
# 3. Candidate backward lineage migration rates
# --------------------------------------------------

# Backward rate from current state j to ancestral state i:
# b[j, i] = (Ne[i] / Ne[j]) * q_forward[i, j]

Q_backward <- matrix(
  0,
  nrow = length(states),
  ncol = length(states),
  dimnames = list(from = states, to = states)
)

for (i in states) {
  for (j in states) {
    if (i != j) {
      Q_backward[j, i] <-
        (Ne_vec[i] / Ne_vec[j]) * Q_forward[i, j]
    }
  }
}

# Inspect the candidate backward migration matrix
round(Q_backward, 6)

# Export for inspection
write.csv(
  Q_backward,
  "output/candidate_backward_migration_rates_per_year.csv"
)
