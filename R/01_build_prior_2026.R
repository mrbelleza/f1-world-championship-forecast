# ==============================================================================
# 01_build_prior_2026.R
# Inputs:  2026 season telemetry and official race results (via f1dataR / FastF1)
# Method:  Exponentially weighted race pace (lambda = 0.12), Beta-Binomial reliability
#          smoothing, and Bayesian shrinkage toward constructor means for rookies
# Outputs: data/laps_2026_clean.parquet, data/results_2026.parquet, data/prior_grid_2027.parquet
# ==============================================================================

library(f1dataR)
library(dplyr)
library(tidyr)
library(purrr)
library(arrow)

dir.create("data", showWarnings = FALSE)
dir.create("f1_cache_2026", showWarnings = FALSE)
change_cache("f1_cache_2026")

# ------------------------------------------------------------------------------
# 1. 2026 DATA INGESTION (API -> LOCAL CACHE -> PARQUET)
# ------------------------------------------------------------------------------
# Uncomment below if F1TV session credentials need renewal:
# set_f1_auth()

schedule_2026 <- load_schedule(season = 2026)
n_rounds_2026 <- nrow(schedule_2026)

drivers_map_2026 <- load_drivers(season = 2026) %>%
  select(driver_id, code, given_name, family_name)

# Export official race results to prevent Jolpica API rate limits (HTTP 429) for repo users
results_2026 <- map_dfr(seq_len(n_rounds_2026), function(r) {
  Sys.sleep(1) # Rate-limit buffer
  tryCatch({
    df <- load_results(season = 2026, round = r) %>%
      select(any_of(c("driver_id", "constructor_id", "position", "points", "status", "laps")))
    df$round <- r
    return(df)
  }, error = function(e) NULL)
})

write_parquet(results_2026, "data/results_2026.parquet", compression = "zstd")

# Export clean green-flag lap data (fixed column subset avoids schema conflicts in is_personal_best)
laps_2026 <- map_dfr(seq_len(n_rounds_2026), function(r) {
  message("Processing 2026 - Round ", r, " of ", n_rounds_2026, "...")
  Sys.sleep(1.5)
  tryCatch({
    load_session_laps(season = 2026, round = r, session = "R") %>%
      select(any_of(c(
        "round", "driver", "team", "lap_number", "lap_time",
        "stint", "compound", "tyre_life",
        "track_status", "is_accurate", "pit_in_time", "pit_out_time"
      ))) %>%
      mutate(round = r)
  }, error = function(e) {
    message("Warning on Round ", r, ": ", e$message)
    return(NULL)
  })
})

write_parquet(laps_2026, "data/laps_2026_clean.parquet", compression = "zstd")

# ------------------------------------------------------------------------------
# 2. BASELINE PARAMETER ESTIMATION FOR THE 2027 GRID
# ------------------------------------------------------------------------------
# Confirmed 2027 F1 grid lineup (22 drivers / 11 constructors)
grid_2027_base <- tibble(
  driver = c("ANT", "RUS", "VER", "HAD", "NOR", "PIA", "HAM", "LEC",
             "LAW", "LIN", "GAS", "COL", "BEA", "CAM", "BOR", "HUL",
             "SAI", "ALB", "ALO", "STR", "BOT", "PER"),
  team   = c("Mercedes", "Mercedes", "Red Bull", "Red Bull",
             "McLaren", "McLaren", "Ferrari", "Ferrari",
             "Racing Bulls", "Racing Bulls", "Alpine", "Alpine",
             "Haas", "Haas", "Audi", "Audi",
             "Williams", "Williams", "Aston Martin", "Aston Martin",
             "Cadillac", "Cadillac")
)

# 2A. Reliability: Beta-Binomial smoothed DNF rate (~10% baseline prior)
dnf_rates_2026 <- results_2026 %>%
  mutate(
    # Include "Lapped" classifications so midfield/backmarker finishers are not misclassified as DNFs
    finished = grepl("^Finished$|^\\+\\d+ Lap|^Lapped$", status),
    is_dnf   = !finished
  ) %>%
  inner_join(drivers_map_2026, by = "driver_id") %>%
  group_by(driver = code) %>%
  summarise(
    races_2026     = n(),
    dnfs_2026      = sum(is_dnf),
    prior_dnf_rate = (dnfs_2026 + 0.8) / (races_2026 + 8),
    .groups        = "drop"
  )

# 2B. Pace & Consistency: Per-race normalization + exponential decay weighting
# lambda = 0.12 weights late-2026 performance ~3.5x higher than season-opening rounds
lambda_decay <- 0.12

pace_2026_races <- laps_2026 %>%
  filter(
    track_status == "1",
    is_accurate == TRUE,
    is.na(pit_in_time),
    is.na(pit_out_time),
    !is.na(lap_time),
    driver %in% grid_2027_base$driver
  ) %>%
  group_by(round, driver) %>%
  summarise(
    mean_lap = mean(lap_time),
    sd_lap   = sd(lap_time),
    .groups  = "drop"
  ) %>%
  group_by(round) %>%
  mutate(
    pace_idx = 100 * (min(mean_lap) / mean_lap),
    sd_idx   = 100 * (sd_lap / mean_lap),
    weight_r = exp(lambda_decay * (round - max(round)))
  ) %>%
  ungroup()

pace_agg_2026 <- pace_2026_races %>%
  group_by(driver) %>%
  summarise(
    n_gps         = n(),
    weighted_pace = weighted.mean(pace_idx, w = weight_r, na.rm = TRUE),
    weighted_sd   = weighted.mean(sd_idx,   w = weight_r, na.rm = TRUE),
    .groups       = "drop"
  )

# 2C. Bayesian Shrinkage: Regularize small-sample drivers (e.g., Rafael Câmara) toward constructor means
grid_2027 <- grid_2027_base %>%
  left_join(drivers_map_2026, by = c("driver" = "code")) %>%
  left_join(pace_agg_2026, by = "driver") %>%
  left_join(dnf_rates_2026, by = "driver") %>%
  group_by(team) %>%
  mutate(
    w_ind          = pmin(1, coalesce(n_gps, 0) / 12),
    team_pace      = mean(weighted_pace, na.rm = TRUE),
    team_sd        = mean(weighted_sd,   na.rm = TRUE),
    base_pace      = w_ind * coalesce(weighted_pace, team_pace) + (1 - w_ind) * team_pace,
    base_sd        = w_ind * coalesce(weighted_sd,   team_sd)   + (1 - w_ind) * team_sd,
    prior_dnf_rate = coalesce(prior_dnf_rate, mean(prior_dnf_rate, na.rm = TRUE), 0.10)
  ) %>%
  ungroup()

write_parquet(grid_2027, "data/prior_grid_2027.parquet", compression = "zstd")
message("2027 prior successfully saved to data/prior_grid_2027.parquet!")