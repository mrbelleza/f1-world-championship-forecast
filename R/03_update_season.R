# ==============================================================================
# 03_update_season.R
# Inputs:  data/prior_grid_2027.parquet + resultados/telemetria realizados em 2027
# Método:  Atualização Bayesiana sequencial (trava passado 1:t, recalibra futuro t+1:24)
# Outputs: Atualiza output/historico_odds_2027.csv com a fotografia da rodada atual
# ==============================================================================

library(f1dataR)
library(dplyr)
library(tidyr)
library(purrr)
library(arrow)

# ------------------------------------------------------------------------------
# PARÂMETRO OPERACIONAL: ALTERE APENAS ESTE NÚMERO APÓS CADA GP DE 2027
# ------------------------------------------------------------------------------
round_atual <- 1 # <-- Ex: 1 após abertura, 2 após segundo GP, ..., 24 no encerramento

dir.create("f1_cache_2027", showWarnings = FALSE)
change_cache("f1_cache_2027")

grid_prior <- read_parquet("data/prior_grid_2027.parquet")
n_drivers  <- nrow(grid_prior)
n_races    <- 24
n_sims     <- 100000

mapa_pilotos_2027 <- load_drivers(season = 2027) %>%
  select(driver_id, code)

# ------------------------------------------------------------------------------
# 1. INGESTÃO DOS RESULTADOS REAIS ACUMULADOS EM 2027 (1 ATÉ round_atual)
# ------------------------------------------------------------------------------
res_gp_2027 <- map_dfr(seq_len(round_atual), function(r) {
  Sys.sleep(1)
  tryCatch({
    df <- load_results(season = 2027, round = r) %>%
      select(any_of(c("driver_id", "position", "points", "status")))
    df$round <- r
    return(df)
  }, error = function(e) NULL)
})

sprint_races_2027  <- c(1, 3, 4, 7, 8, 10, 14, 21, 23, 24)
sprints_realizadas <- intersect(sprint_races_2027, seq_len(round_atual))

res_sprint_2027 <- if (length(sprints_realizadas) > 0) {
  map_dfr(sprints_realizadas, function(r) {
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

reais_gp <- res_gp_2027 %>%
  inner_join(mapa_pilotos_2027, by = "driver_id") %>%
  group_by(driver = code) %>%
  summarise(
    pts_gp    = sum(as.numeric(points), na.rm = TRUE),
    vitorias  = sum(as.character(position) == "1", na.rm = TRUE),
    gps_2027  = n(),
    dnfs_2027 = sum(!grepl("^Finished$|^\\+\\d+ Lap|^Lapped$", status)),
    .groups   = "drop"
  )

reais_sp <- if (nrow(res_sprint_2027) > 0) {
  res_sprint_2027 %>%
    inner_join(mapa_pilotos_2027, by = "driver_id") %>%
    group_by(driver = code) %>%
    summarise(pts_sp = sum(as.numeric(points), na.rm = TRUE), .groups = "drop")
} else {
  tibble(driver = character(), pts_sp = numeric())
}

acumulado_real <- grid_prior %>%
  select(driver, team, given_name, family_name, pace_base, sd_base, taxa_dnf_prior) %>%
  left_join(reais_gp, by = "driver") %>%
  left_join(reais_sp, by = "driver") %>%
  mutate(
    pts_atuais      = coalesce(pts_gp, 0) + coalesce(pts_sp, 0),
    vitorias_atuais = coalesce(vitorias, 0),
    gps_2027        = coalesce(gps_2027, 0),
    dnfs_2027       = coalesce(dnfs_2027, 0)
  )

# ------------------------------------------------------------------------------
# 2. ATUALIZAÇÃO BAYESIANA DE RITMO E CONFIABILIDADE COM EVIDÊNCIA DE 2027
# ------------------------------------------------------------------------------
voltas_2027 <- map_dfr(seq_len(round_atual), function(r) {
  Sys.sleep(1.5)
  tryCatch({
    load_session_laps(season = 2027, round = r, session = "R") %>%
      select(any_of(c("driver", "lap_time", "track_status", "is_accurate", "pit_in_time", "pit_out_time"))) %>%
      mutate(round = r)
  }, error = function(e) NULL)
})

pace_obs_2027 <- voltas_2027 %>%
  filter(
    track_status == "1", is_accurate == TRUE,
    is.na(pit_in_time), is.na(pit_out_time), !is.na(lap_time),
    driver %in% grid_prior$driver
  ) %>%
  group_by(round, driver) %>%
  summarise(tempo_medio = mean(lap_time), tempo_sd = sd(lap_time), .groups = "drop") %>%
  group_by(round) %>%
  mutate(
    pace_idx = 100 * (min(tempo_medio) / tempo_medio),
    sd_idx   = 100 * (tempo_sd / tempo_medio)
  ) %>%
  group_by(driver) %>%
  summarise(
    n_obs     = n(),
    pace_2027 = mean(pace_idx, na.rm = TRUE),
    sd_2027   = mean(sd_idx, na.rm = TRUE),
    .groups   = "drop"
  )

# Combina Prior (peso equivalente a 6 corridas) + Evidência observada em 2027
grid_posterior <- acumulado_real %>%
  left_join(pace_obs_2027, by = "driver") %>%
  mutate(
    n_obs          = coalesce(n_obs, 0),
    peso_evidencia = n_obs / (n_obs + 6),
    pace_post      = (1 - peso_evidencia) * pace_base + peso_evidencia * coalesce(pace_2027, pace_base),
    sd_post        = (1 - peso_evidencia) * sd_base   + peso_evidencia * coalesce(sd_2027, sd_base),
    dnf_post       = (taxa_dnf_prior * 10 + dnfs_2027) / (10 + gps_2027)
  )

# ------------------------------------------------------------------------------
# 3. SIMULAÇÃO DAS CORRIDAS RESTANTES ((round_atual + 1) ATÉ 24)
# ------------------------------------------------------------------------------
races_rem <- n_races - round_atual

if (races_rem > 0) {
  set.seed(2027 + round_atual)
  team_idx <- as.integer(factor(grid_posterior$team))
  n_teams  <- length(unique(team_idx))
  
  # Incerteza de desenvolvimento decai linearmente conforme o campeonato avança
  dev_sd     <- 0.25 * (races_rem / n_races)
  dev_shock  <- array(rnorm(n_teams * n_sims, 0, dev_sd), dim = c(n_teams, 1, n_sims))
  dev_driver <- dev_shock[team_idx, rep(1, races_rem), , drop = FALSE] # drop = FALSE protege races_rem == 1
  
  rho         <- 0.5
  team_sd_vec <- as.numeric(tapply(grid_posterior$sd_post, team_idx, mean))
  
  team_shock <- array(
    rnorm(n_teams * races_rem * n_sims, 0, team_sd_vec * sqrt(rho)),
    dim = c(n_teams, races_rem, n_sims)
  )[team_idx, , , drop = FALSE]
  
  driver_shock <- array(
    rnorm(n_drivers * races_rem * n_sims, 0, grid_posterior$sd_post * sqrt(1 - rho)),
    dim = c(n_drivers, races_rem, n_sims)
  )
  
  perf <- array(grid_posterior$pace_post, dim = c(n_drivers, races_rem, n_sims)) +
    dev_driver + team_shock + driver_shock
  
  team_dnf_rate   <- as.numeric(tapply(grid_posterior$dnf_post, team_idx, mean)) * 0.20
  driver_dnf_rate <- pmax(0, grid_posterior$dnf_post - team_dnf_rate[team_idx])
  
  is_team_dnf <- array(runif(n_teams * races_rem * n_sims) < team_dnf_rate,
                       dim = c(n_teams, races_rem, n_sims))[team_idx, , , drop = FALSE]
  is_driver_dnf <- array(runif(n_drivers * races_rem * n_sims) < driver_dnf_rate,
                         dim = c(n_drivers, races_rem, n_sims))
  
  perf[is_team_dnf | is_driver_dnf] <- -Inf
  
  perf_mat <- matrix(perf, nrow = n_drivers, ncol = races_rem * n_sims)
  ranks    <- apply(-perf_mat, 2, rank, ties.method = "random")
  
  gp_points_table <- c(25, 18, 15, 12, 10, 8, 6, 4, 2, 1, rep(0, n_drivers - 10))
  pts_mat         <- matrix(gp_points_table[ranks], nrow = n_drivers)
  
  sprints_restantes <- sprint_races_2027[sprint_races_2027 > round_atual]
  sprint_pts_table  <- c(8, 7, 6, 5, 4, 3, 2, 1, rep(0, n_drivers - 8))
  
  for (r in sprints_restantes) {
    sp_team <- array(rnorm(n_teams * n_sims, 0, team_sd_vec * sqrt(rho) * 0.8),
                     dim = c(n_teams, n_sims))[team_idx, ]
    sp_drv  <- matrix(rnorm(n_drivers * n_sims, 0, grid_posterior$sd_post * sqrt(1 - rho) * 0.8),
                      nrow = n_drivers)
    sp_perf <- matrix(grid_posterior$pace_post, nrow = n_drivers, ncol = n_sims) +
      dev_shock[team_idx, 1, ] + sp_team + sp_drv
    
    sp_dnf <- matrix(runif(n_drivers * n_sims) < (grid_posterior$dnf_post * 0.5), nrow = n_drivers)
    sp_perf[sp_dnf] <- -Inf
    
    sp_ranks <- apply(-sp_perf, 2, rank, ties.method = "random")
    sp_pts   <- matrix(sprint_pts_table[sp_ranks], nrow = n_drivers)
    
    idx_rel <- r - round_atual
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
# 4. CONSOLIDAÇÃO (REAL + FUTURO) E ATUALIZAÇÃO DO HISTÓRICO NO REPOSITÓRIO
# ------------------------------------------------------------------------------
total_pts  <- grid_posterior$pts_atuais + fut_pts
total_wins <- grid_posterior$vitorias_atuais + fut_wins

tiebreak_score <- total_pts + (total_wins * 0.01)
champions      <- max.col(t(tiebreak_score))

tabela_rodada <- data.frame(
  Round           = round_atual,
  Piloto          = coalesce(paste(grid_posterior$given_name, grid_posterior$family_name), grid_posterior$driver),
  Codigo          = grid_posterior$driver,
  Equipe          = grid_posterior$team,
  Pts_Reais       = grid_posterior$pts_atuais,
  Pace_Atualizado = round(grid_posterior$pace_post, 2),
  DNF_Pct         = round(grid_posterior$dnf_post * 100, 1),
  Titulos_100k    = tabulate(champions, nbins = n_drivers),
  Prob_Titulo_Pct = round(tabulate(champions, nbins = n_drivers) / n_sims * 100, 2),
  Proj_Pts_Final  = round(rowMeans(total_pts), 1),
  Media_Vitorias  = round(rowMeans(total_wins), 2)
) %>%
  arrange(desc(Titulos_100k), desc(Proj_Pts_Final))

print(tabela_rodada, row.names = FALSE)

# Atualiza output/historico_odds_2027.csv substituindo a rodada caso você re-execute o script
if (file.exists("output/historico_odds_2027.csv")) {
  hist_anterior <- read.csv("output/historico_odds_2027.csv") %>%
    filter(Round != round_atual)
  hist_atualizado <- bind_rows(hist_anterior, tabela_rodada)
} else {
  hist_atualizado <- tabela_rodada
}

write.csv(hist_atualizado, "output/historico_odds_2027.csv", row.names = FALSE)