# ==============================================================================
# 02_sim_preseason.R
# Inputs:  data/prior_grid_2027.parquet
# Método:  Monte Carlo vetorizado (100k temporadas) com decomposição de variância
#          Carro + Piloto (rho = 0.5), choque de P&D de inverno e 10 Sprints
# Outputs: output/preseason_2027_odds.csv e output/historico_odds_2027.csv (round 0)
# ==============================================================================

library(dplyr)
library(arrow)

dir.create("output", showWarnings = FALSE)
set.seed(2027)

grid_2027 <- read_parquet("data/prior_grid_2027.parquet")

n_drivers    <- nrow(grid_2027) # 22 pilotos
n_races      <- 24              # 24 etapas no calendário 2027
n_sims       <- 100000
total_events <- n_drivers * n_races * n_sims

team_idx <- as.integer(factor(grid_2027$team))
n_teams  <- length(unique(team_idx)) # 11 construtores

# ------------------------------------------------------------------------------
# 1. GERAÇÃO DOS CHOQUES ESTOCÁSTICOS (INVERNO + EQUIPE + PILOTO)
# ------------------------------------------------------------------------------
# Incerteza epistêmica de pré-temporada (evolução relativa dos carros no inverno)
winter_dev_shock  <- array(rnorm(n_teams * n_sims, mean = 0, sd = 0.25), dim = c(n_teams, 1, n_sims))
winter_dev_driver <- winter_dev_shock[team_idx, rep(1, n_races), ]

# Decomposição de variância: 50% choque compartilhado do carro (rho), 50% execução do piloto
rho         <- 0.5
team_sd_vec <- as.numeric(tapply(grid_2027$sd_base, team_idx, mean)) # as.numeric remove dim=11 do tapply

team_shock <- array(
  rnorm(n_teams * n_races * n_sims, mean = 0, sd = team_sd_vec * sqrt(rho)),
  dim = c(n_teams, n_races, n_sims)
)[team_idx, , ]

driver_shock <- array(
  rnorm(total_events, mean = 0, sd = grid_2027$sd_base * sqrt(1 - rho)),
  dim = c(n_drivers, n_races, n_sims)
)

perf <- array(grid_2027$pace_base, dim = c(n_drivers, n_races, n_sims)) +
  winter_dev_driver +
  team_shock +
  driver_shock

# ------------------------------------------------------------------------------
# 2. ABANDONOS (20% FALHA SISTÊMICA DE CARRO + 80% INCIDENTE INDIVIDUAL)
# ------------------------------------------------------------------------------
team_dnf_rate   <- as.numeric(tapply(grid_2027$taxa_dnf_prior, team_idx, mean)) * 0.20
driver_dnf_rate <- pmax(0, grid_2027$taxa_dnf_prior - team_dnf_rate[team_idx])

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
# 3. PONTUAÇÃO DE GPs E DAS 10 CORRIDAS SPRINT DE 2027
# ------------------------------------------------------------------------------
perf_mat <- matrix(perf, nrow = n_drivers, ncol = n_races * n_sims)
ranks    <- apply(-perf_mat, 2, rank, ties.method = "random")

# Regra vigente: Top 10 pontua (25-18-15-12-10-8-6-4-2-1), sem ponto extra de volta mais rápida
gp_points_table <- c(25, 18, 15, 12, 10, 8, 6, 4, 2, 1, rep(0, n_drivers - 10))
pts_mat         <- matrix(gp_points_table[ranks], nrow = n_drivers)

# Etapas Sprint confirmadas para 2027 (pontuação 8-7-6-5-4-3-2-1)
sprint_races_2027 <- c(1, 3, 4, 7, 8, 10, 14, 21, 23, 24)
sprint_pts_table  <- c(8, 7, 6, 5, 4, 3, 2, 1, rep(0, n_drivers - 8))

for (r in sprint_races_2027) {
  sp_team_shock <- array(
    rnorm(n_teams * n_sims, mean = 0, sd = team_sd_vec * sqrt(rho) * 0.8),
    dim = c(n_teams, n_sims)
  )[team_idx, ]
  
  sp_driver_shock <- matrix(
    rnorm(n_drivers * n_sims, mean = 0, sd = grid_2027$sd_base * sqrt(1 - rho) * 0.8),
    nrow = n_drivers
  )
  
  sp_perf <- matrix(grid_2027$pace_base, nrow = n_drivers, ncol = n_sims) +
    winter_dev_shock[team_idx, 1, ] +
    sp_team_shock +
    sp_driver_shock
  
  sp_dnf <- matrix(runif(n_drivers * n_sims) < (grid_2027$taxa_dnf_prior * 0.5), nrow = n_drivers)
  sp_perf[sp_dnf] <- -Inf
  
  sp_ranks <- apply(-sp_perf, 2, rank, ties.method = "random")
  sp_pts   <- matrix(sprint_pts_table[sp_ranks], nrow = n_drivers)
  
  cols_r <- seq(r, n_races * n_sims, by = n_races)
  pts_mat[, cols_r] <- pts_mat[, cols_r] + sp_pts
}

# ------------------------------------------------------------------------------
# 4. AGREGAÇÃO DO CAMPEONATO E EXPORTAÇÃO DA LINHA DE BASE
# ------------------------------------------------------------------------------
dim(pts_mat) <- c(n_drivers, n_races, n_sims)
dim(ranks)   <- c(n_drivers, n_races, n_sims)

season_pts  <- apply(pts_mat, c(1, 3), sum)
season_wins <- apply(ranks == 1, c(1, 3), sum)

# Desempate oficial da FIA por número de vitórias
tiebreak_score <- season_pts + (season_wins * 0.01)
champions      <- max.col(t(tiebreak_score))

projecao_2027 <- data.frame(
  Round           = 0,
  Piloto          = coalesce(paste(grid_2027$given_name, grid_2027$family_name), grid_2027$driver),
  Codigo          = grid_2027$driver,
  Equipe          = grid_2027$team,
  Pts_Reais       = 0,
  Pace_Atualizado = round(grid_2027$pace_base, 2),
  DNF_Pct         = round(grid_2027$taxa_dnf_prior * 100, 1),
  Titulos_100k    = tabulate(champions, nbins = n_drivers),
  Prob_Titulo_Pct = round(tabulate(champions, nbins = n_drivers) / n_sims * 100, 2),
  Proj_Pts_Final  = round(rowMeans(season_pts), 1),
  Media_Vitorias  = round(rowMeans(season_wins), 2)
) %>%
  arrange(desc(Titulos_100k), desc(Proj_Pts_Final))

print(projecao_2027, row.names = FALSE)

write.csv(projecao_2027, "output/preseason_2027_odds.csv", row.names = FALSE)
write.csv(projecao_2027, "output/historico_odds_2027.csv", row.names = FALSE)