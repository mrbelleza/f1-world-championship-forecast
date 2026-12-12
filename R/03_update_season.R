# ==============================================================================
# 03_update_season.R
# Inputs:  data/prior_grid_2027.parquet + realized 2027 race results and telemetry
# Method:  Sequential Bayesian updating (locks completed rounds 1:t, updates
#          posterior pace and reliability distributions for remaining rounds t+1:24)
# Outputs: Appends/updates round t snapshot in output/history_odds_2027.csv
# ==============================================================================

library(f1dataR)
library(dplyr)
library(tidyr)
library(purrr)
library(arrow)

# ------------------------------------------------------------------------------
# OPERATIONAL PARAMETER: UPDATE THIS VALUE AFTER EACH 2027 GRAND PRIX
# ------------------------------------------------------------------------------
current_round <- 1 # <-- Set to 1 after Round 1, 2 after Round 2, ..., 24 at season finale

dir.create("f1_cache_2027", showWarnings = FALSE)
change_cache("f1_cache_2027")

grid_prior <- read_parquet("data/prior_grid_2027.parquet")
n_drivers  <- nrow(grid_prior)
n_races    <- 24
n_sims     <- 100000

drivers_map_2027 <- load_drivers(season = 2027) %>%
  select(driver_id, code)

# ------------------------------------------------------------------------------
# 1. INGEST REALIZED 2027 RESULTS (ROUNDS 1 THROUGH current_round)
# ------------------------------------------------------------------------------
res_gp_2027 <- map_dfr(seq_len(current_round), function(r) {
  Sys.sleep(1)
  tryCatch({
    df <- load_results(season = 2027, round = r) %>%
      select(any_of(c("driver_id", "position", "points", "status")))
    df$round <- r
    return(df)
  }, error = function(e) NULL)
})

sprint_races_2027 <- c(1, 3, 4, 7, 8, 10, 14, 21, 23, 24)
completed_sprints <- intersect(sprint_races_2027, seq_len(current_round))

res_sprint_2027 <- if (length(completed_sprints) > 0) {
  map_dfr(completed_sprints, function(r) {
    Sys.sleep(1)
    tryCatch({
      df <- load_sprint(season = 2027, round = r) %>%
        select(any_of(c("driver_id", "points")))
      df$round <- r
      return(df)
    }, error = function(e) NULL)
  })
} else {
  tibble(driver_id = character(), points = numeric())
}

actual_gp <- res_gp_2027 %>%
  inner_join(drivers_map_2027, by = "driver_id") %>%
  group_by(driver = code) %>%
  summarise(
    gp_pts    = sum(as.numeric(points), na.rm = TRUE),
    wins      = sum(as.character(position) == "1", na.rm = TRUE),
    gps_2027  = n(),
    dnfs_2027 = sum(!grepl("^Finished$|^\\+\\d+ Lap|^Lapped$", status)),
    .groups   = "drop"
  )

actual_sp <- if (nrow(res_sprint_2027) > 0) {
  res_sprint_2027 %>%
    inner_join(drivers_map_2027, by = "driver_id") %>%
    group_by(driver = code) %>%
    summarise(sp_pts = sum(as.numeric(points), na.rm = TRUE), .groups = "drop")
} else {
  tibble(driver = character(), sp_pts = numeric())
}

actual_standings <- grid_prior %>%
  select(driver, team, given_name, family_name, base_pace, base_sd, prior_dnf_rate) %>%
  left_join(actual_gp, by = "driver") %>%
  left_join(actual_sp, by = "driver") %>%
  mutate(
    current_pts  = coalesce(gp_pts, 0) + coalesce(sp_pts, 0),
    current_wins = coalesce(wins, 0),
    gps_2027     = coalesce(gps_2027, 0),
    dnfs_2027    = coalesce(dnfs_2027, 0)
  )

# ------------------------------------------------------------------------------
# 2. BAYESIAN UPDATING OF PACE & RELIABILITY WITH 2027 TELEMETRY
# ------------------------------------------------------------------------------
laps_2027 <- map_dfr(seq_len(current_round), function(r) {
  Sys.sleep(1.5)
  tryCatch({
    load_session_laps(season = 2027, round = r, session = "R") %>%
      select(any_of(c("driver", "lap_time", "track_status", "is_accurate", "pit_in_time", "pit_out_time"))) %>%
      mutate(round = r)
  }, error = function(e) NULL)
})

pace_obs_2027 <- laps_2027 %>%
  filter(
    track_status == "1", is_accurate == TRUE,
    is.na(pit_in_time), is.na(pit_out_time), !is.na(lap_time),
    driver %in% grid_prior$driver
  ) %>%
  group_by(round, driver) %>%
  summarise(mean_lap = mean(lap_time), sd_lap = sd(lap_time), .groups = "drop") %>%
  group_by(round) %>%
  mutate(
    pace_idx = 100 * (min(mean_lap) / mean_lap),
    sd_idx   = 100 * (sd_lap / mean_lap)
  ) %>%
  group_by(driver) %>%
  summarise(
    n_obs     = n(),
    pace_2027 = mean(pace_idx, na.rm = TRUE),
    sd_2027   = mean(sd_idx, na.rm = TRUE),
    .groups   = "drop"
  )

# Combine pre-season prior (6-race equivalent weight) with observed 2027 evidence
grid_posterior <- actual_standings %>%
  left_join(pace_obs_2027, by = "driver") %>%
  mutate(
    n_obs           = coalesce(n_obs, 0),
    evidence_weight = n_obs / (n_obs + 6),
    post_pace       = (1 - evidence_weight) * base_pace + evidence_weight * coalesce(pace_2027, base_pace),
    post_sd         = (1 - evidence_weight) * base_sd   + evidence_weight * coalesce(sd_2027, base_sd),
    post_dnf_rate   = (prior_dnf_rate * 10 + dnfs_2027) / (10 + gps_2027)
  )

# ------------------------------------------------------------------------------
# 3. SIMULATE REMAINING RACES ((current_round + 1) THROUGH 24)
# ------------------------------------------------------------------------------
races_rem <- n_races - current_round

if (races_rem > 0) {
  set.seed(2027 + current_round)
  team_idx <- as.integer(factor(grid_posterior$team))
  n_teams  <- length(unique(team_idx))
  
  # Off-season development uncertainty decays linearly as real 2027 car pace is observed
  dev_sd     <- 0.25 * (races_rem / n_races)
  dev_shock  <- array(rnorm(n_teams * n_sims, 0, dev_sd), dim = c(n_teams, 1, n_sims))
  dev_driver <- dev_shock[team_idx, rep(1, races_rem), , drop = FALSE] # drop = FALSE guards races_rem == 1
  
  rho         <- 0.5
  team_sd_vec <- as.numeric(tapply(grid_posterior$post_sd, team_idx, mean))
  
  team_shock <- array(
    rnorm(n_teams * races_rem * n_sims, 0, team_sd_vec * sqrt(rho)),
    dim = c(n_teams, races_rem, n_sims)
  )[team_idx, , , drop = FALSE]
  
  driver_shock <- array(
    rnorm(n_drivers * races_rem * n_sims, 0, grid_posterior$post_sd * sqrt(1 - rho)),
    dim = c(n_drivers, races_rem, n_sims)
  )
  
  perf <- array(grid_posterior$post_pace, dim = c(n_drivers, races_rem, n_sims)) +
    dev_driver + team_shock + driver_shock
  
  team_dnf_rate   <- as.numeric(tapply(grid_posterior$post_dnf_rate, team_idx, mean)) * 0.20
  driver_dnf_rate <- pmax(0, grid_posterior$post_dnf_rate - team_dnf_rate[team_idx])
  
  is_team_dnf <- array(runif(n_teams * races_rem * n_sims) < team_dnf_rate,
                       dim = c(n_teams, races_rem, n_sims))[team_idx, , , drop = FALSE]
  is_driver_dnf <- array(runif(n_drivers * races_rem * n_sims) < driver_dnf_rate,
                         dim = c(n_drivers, races_rem, n_sims))
  
  perf[is_team_dnf | is_driver_dnf] <- -Inf
  
  perf_mat <- matrix(perf, nrow = n_drivers, ncol = races_rem * n_sims)
  ranks    <- apply(-perf_mat, 2, rank, ties.method = "random")
  
  gp_points_table <- c(25, 18, 15, 12, 10, 8, 6, 4, 2, 1, rep(0, n_drivers - 10))
  pts_mat         <- matrix(gp_points_table[ranks], nrow = n_drivers)
  
  remaining_sprints <- sprint_races_2027[sprint_races_2027 > current_round]
  sprint_pts_table  <- c(8, 7, 6, 5, 4, 3, 2, 1, rep(0, n_drivers - 8))
  
  for (r in remaining_sprints) {
    sp_team <- array(rnorm(n_teams * n_sims, 0, team_sd_vec * sqrt(rho) * 0.8),
                     dim = c(n_teams, n_sims))[team_idx, ]
    sp_drv  <- matrix(rnorm(n_drivers * n_sims, 0, grid_posterior$post_sd * sqrt(1 - rho) * 0.8),
                      nrow = n_drivers)
    sp_perf <- matrix(grid_posterior$post_pace, nrow = n_drivers, ncol = n_sims) +
      dev_shock[team_idx, 1, ] + sp_team + sp_drv
    
    sp_dnf <- matrix(runif(n_drivers * n_sims) < (grid_posterior$post_dnf_rate * 0.5), nrow = n_drivers)
    sp_perf[sp_dnf] <- -Inf
    
    sp_ranks <- apply(-sp_perf, 2, rank, ties.method = "random")
    sp_pts   <- matrix(sprint_pts_table[sp_ranks], nrow = n_drivers)
    
    idx_rel <- r - current_round
    cols_r  <- seq(idx_rel, races_rem * n_sims, by = races_rem)
    pts_mat[, cols_r] <- pts_mat[, cols_r] + sp_pts
  }
  
  dim(pts_mat) <- c(n_drivers, races_rem, n_sims)
  dim(ranks)   <- c(n_drivers, races_rem, n_sims)
  
  fut_pts  <- apply(pts_mat, c(1, 3), sum)
  fut_wins <- apply(ranks == 1, c(1, 3), sum)
} else {
  fut_pts  <- matrix(0, nrow = n_drivers, ncol = n_sims)
  fut_wins <- matrix(0, nrow = n_drivers, ncol = n_sims)
}

# ------------------------------------------------------------------------------
# 4. MERGE REALIZED + SIMULATED STANDINGS & UPDATE REPOSITORY HISTORY
# ------------------------------------------------------------------------------
total_pts  <- grid_posterior$current_pts + fut_pts
total_wins <- grid_posterior$current_wins + fut_wins

tiebreak_score <- total_pts + (total_wins * 0.01)
champions      <- max.col(t(tiebreak_score))

round_snapshot <- data.frame(
  Round          = current_round,
  Driver         = coalesce(paste(grid_posterior$given_name, grid_posterior$family_name), grid_posterior$driver),
  Code           = grid_posterior$driver,
  Constructor    = grid_posterior$team,
  Actual_Pts     = grid_posterior$current_pts,
  Updated_Pace   = round(grid_posterior$post_pace, 2),
  DNF_Pct        = round(grid_posterior$post_dnf_rate * 100, 1),
  Titles_100k    = tabulate(champions, nbins = n_drivers),
  Title_Prob_Pct = round(tabulate(champions, nbins = n_drivers) / n_sims * 100, 2),
  Proj_Final_Pts = round(rowMeans(total_pts), 1),
  Avg_Wins       = round(rowMeans(total_wins), 2)
) %>%
  arrange(desc(Titles_100k), desc(Proj_Final_Pts))

print(round_snapshot, row.names = FALSE)

# Overwrite round snapshot if re-run for the same round, then append to history
if (file.exists("output/historico_odds_2027.csv")) {
  prev_history <- read.csv("output/historico_odds_2027.csv") %>%
    filter(Round != current_round)
  updated_history <- bind_rows(prev_history, round_snapshot)
} else {
  updated_history <- round_snapshot
}

write.csv(updated_history, "output/history_odds_2027.csv", row.names = FALSE)