# ==============================================================================
# 02_sim_preseason.R
# Inputs:  data/prior_grid_2027.parquet
# Method:  Vectorized Monte Carlo engine (100k seasons) with Constructor + Driver
#          variance decomposition (rho = 0.5), off-season R&D shock, and 10 Sprints
# Outputs: output/preseason_2027_odds.csv and output/history_odds_2027.csv (round 0)
# ==============================================================================

library(dplyr)
library(arrow)

dir.create("output", showWarnings = FALSE)
set.seed(2027)

grid_2027 <- read_parquet("data/prior_grid_2027.parquet")

n_drivers    <- nrow(grid_2027) # 22 drivers
n_races      <- 24              # 24 Grands Prix on the 2027 calendar
n_sims       <- 100000
total_events <- n_drivers * n_races * n_sims

team_idx <- as.integer(factor(grid_2027$team))
n_teams  <- length(unique(team_idx)) # 11 constructors

# ------------------------------------------------------------------------------
# 1. STOCHASTIC PERFORMANCE SHOCKS (OFF-SEASON R&D + CONSTRUCTOR + DRIVER)
# ------------------------------------------------------------------------------
# Epistemic pre-season uncertainty (relative winter R&D gains across constructors)
winter_dev_shock  <- array(rnorm(n_teams * n_sims, mean = 0, sd = 0.25), dim = c(n_teams, 1, n_sims))
winter_dev_driver <- winter_dev_shock[team_idx, rep(1, n_races), ]

# Variance decomposition: 50% shared constructor shock (rho), 50% driver execution
rho         <- 0.5
team_sd_vec <- as.numeric(tapply(grid_2027$base_sd, team_idx, mean)) # as.numeric strips 1D dim attribute

team_shock <- array(
  rnorm(n_teams * n_races * n_sims, mean = 0, sd = team_sd_vec * sqrt(rho)),
  dim = c(n_teams, n_races, n_sims)
)[team_idx, , ]

driver_shock <- array(
  rnorm(total_events, mean = 0, sd = grid_2027$base_sd * sqrt(1 - rho)),
  dim = c(n_drivers, n_races, n_sims)
)

perf <- array(grid_2027$base_pace, dim = c(n_drivers, n_races, n_sims)) +
  winter_dev_driver +
  team_shock +
  driver_shock

# ------------------------------------------------------------------------------
# 2. RETIREMENTS / DNFs (20% SYSTEMIC CONSTRUCTOR FAILURE + 80% DRIVER/INCIDENT)
# ------------------------------------------------------------------------------
team_dnf_rate   <- as.numeric(tapply(grid_2027$prior_dnf_rate, team_idx, mean)) * 0.20
driver_dnf_rate <- pmax(0, grid_2027$prior_dnf_rate - team_dnf_rate[team_idx])

is_team_dnf <- array(
  runif(n_teams * n_races * n_sims) < team_dnf_rate,
  dim = c(n_teams, n_races, n_sims)
)[team_idx, , ]

is_driver_dnf <- array(
  runif(total_events) < driver_dnf_rate,
  dim = c(n_drivers, n_races, n_sims)
)

perf[is_team_dnf | is_driver_dnf] <- -Inf

# ------------------------------------------------------------------------------
# 3. GRAND PRIX & SPRINT RACE SCORING (10 SPRINT WEEKENDS IN 2027)
# ------------------------------------------------------------------------------
perf_mat <- matrix(perf, nrow = n_drivers, ncol = n_races * n_sims)
ranks    <- apply(-perf_mat, 2, rank, ties.method = "random")

# Official FIA points scale (25-18-15-12-10-8-6-4-2-1, no fastest-lap bonus point)
gp_points_table <- c(25, 18, 15, 12, 10, 8, 6, 4, 2, 1, rep(0, n_drivers - 10))
pts_mat         <- matrix(gp_points_table[ranks], nrow = n_drivers)

# Confirmed 2027 Sprint rounds (8-7-6-5-4-3-2-1 scoring)
sprint_races_2027 <- c(1, 3, 4, 7, 8, 10, 14, 21, 23, 24)
sprint_pts_table  <- c(8, 7, 6, 5, 4, 3, 2, 1, rep(0, n_drivers - 8))

for (r in sprint_races_2027) {
  sp_team_shock <- array(
    rnorm(n_teams * n_sims, mean = 0, sd = team_sd_vec * sqrt(rho) * 0.8),
    dim = c(n_teams, n_sims)
  )[team_idx, ]
  
  sp_driver_shock <- matrix(
    rnorm(n_drivers * n_sims, mean = 0, sd = grid_2027$base_sd * sqrt(1 - rho) * 0.8),
    nrow = n_drivers
  )
  
  sp_perf <- matrix(grid_2027$base_pace, nrow = n_drivers, ncol = n_sims) +
    winter_dev_shock[team_idx, 1, ] +
    sp_team_shock +
    sp_driver_shock
  
  sp_dnf <- matrix(runif(n_drivers * n_sims) < (grid_2027$prior_dnf_rate * 0.5), nrow = n_drivers)
  sp_perf[sp_dnf] <- -Inf
  
  sp_ranks <- apply(-sp_perf, 2, rank, ties.method = "random")
  sp_pts   <- matrix(sprint_pts_table[sp_ranks], nrow = n_drivers)
  
  cols_r <- seq(r, n_races * n_sims, by = n_races)
  pts_mat[, cols_r] <- pts_mat[, cols_r] + sp_pts
}

# ------------------------------------------------------------------------------
# 4. CHAMPIONSHIP AGGREGATION & BASELINE EXPORT
# ------------------------------------------------------------------------------
dim(pts_mat) <- c(n_drivers, n_races, n_sims)
dim(ranks)   <- c(n_drivers, n_races, n_sims)

season_pts  <- apply(pts_mat, c(1, 3), sum)
season_wins <- apply(ranks == 1, c(1, 3), sum)

# FIA countback tiebreaker based on total race wins
tiebreak_score <- season_pts + (season_wins * 0.01)
champions      <- max.col(t(tiebreak_score))

preseason_forecast <- data.frame(
  Round          = 0,
  Driver         = coalesce(paste(grid_2027$given_name, grid_2027$family_name), grid_2027$driver),
  Code           = grid_2027$driver,
  Constructor    = grid_2027$team,
  Actual_Pts     = 0,
  Updated_Pace   = round(grid_2027$base_pace, 2),
  DNF_Pct        = round(grid_2027$prior_dnf_rate * 100, 1),
  Titles_100k    = tabulate(champions, nbins = n_drivers),
  Title_Prob_Pct = round(tabulate(champions, nbins = n_drivers) / n_sims * 100, 2),
  Proj_Final_Pts = round(rowMeans(season_pts), 1),
  Avg_Wins       = round(rowMeans(season_wins), 2)
) %>%
  arrange(desc(Titles_100k), desc(Proj_Final_Pts))

print(preseason_forecast, row.names = FALSE)

write.csv(preseason_forecast, "output/preseason_2027_odds.csv", row.names = FALSE)
write.csv(preseason_forecast, "output/history_odds_2027.csv", row.names = FALSE)