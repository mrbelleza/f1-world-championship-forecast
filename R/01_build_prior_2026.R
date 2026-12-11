# ==============================================================================
# 01_build_prior_2026.R
# Inputs:  Telemetria e resultados oficiais da temporada 2026 (via f1dataR ou Parquet local)
# Método:  Decaimento exponencial de ritmo (lambda = 0.12), suavização Beta-Binomial
#          de confiabilidade e encolhimento Bayesiano (shrinkage) para rookies/amostra curta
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
# 1. INGESTÃO DOS DADOS DE 2026 (API -> CACHE -> PARQUET)
# ------------------------------------------------------------------------------
# Descomente a linha abaixo caso o token da F1TV precise ser renovado na sessão:
# set_f1_auth()

calendario_2026 <- load_schedule(season = 2026)
n_rounds_2026   <- nrow(calendario_2026)

mapa_pilotos_2026 <- load_drivers(season = 2026) %>%
  select(driver_id, code, given_name, family_name)

# Exporta resultados oficiais (evita rate limit HTTP 429 da Jolpica para quem clonar o repo)
results_2026 <- map_dfr(seq_len(n_rounds_2026), function(r) {
  Sys.sleep(1) # Pausa preventiva contra rate limit da API
  tryCatch({
    df <- load_results(season = 2026, round = r) %>%
      select(any_of(c("driver_id", "constructor_id", "position", "points", "status", "laps")))
    df$round <- r
    return(df)
  }, error = function(e) NULL)
})

write_parquet(results_2026, "data/results_2026.parquet", compression = "zstd")

# Exporta voltas limpas via FastF1 (seleciona colunas fixas para evitar conflito de tipos em is_personal_best)
laps_2026 <- map_dfr(seq_len(n_rounds_2026), function(r) {
  message("Processando 2026 - Round ", r, " de ", n_rounds_2026, "...")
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
    message("Aviso no Round ", r, ": ", e$message)
    return(NULL)
  })
})

write_parquet(laps_2026, "data/laps_2026_clean.parquet", compression = "zstd")

# ------------------------------------------------------------------------------
# 2. ESTIMAÇÃO DOS PARÂMETROS BASE PARA O GRID DE 2027
# ------------------------------------------------------------------------------
# Lineup oficial confirmado para 2027 (22 pilotos / 11 construtores)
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

# 2A. Confiabilidade: Taxa de DNF suavizada via prior Beta-Binomial (~10% DNF base)
taxa_dnf_2026 <- results_2026 %>%
  mutate(
    # Inclui "Lapped" para não penalizar carros de meio/fim de pelotão que completam a prova
    terminou = grepl("^Finished$|^\\+\\d+ Lap|^Lapped$", status),
    is_dnf   = !terminou
  ) %>%
  inner_join(mapa_pilotos_2026, by = "driver_id") %>%
  group_by(driver = code) %>%
  summarise(
    corridas_2026  = n(),
    abandonos_2026 = sum(is_dnf),
    taxa_dnf_prior = (abandonos_2026 + 0.8) / (corridas_2026 + 8),
    .groups        = "drop"
  )

# 2B. Ritmo e Consistência: Normalização por corrida + decaimento exponencial
# lambda = 0.12 atribui ~3.5x mais peso ao encerramento de 2026 vs. abertura do regulamento
lambda_decay <- 0.12

pace_2026_corridas <- laps_2026 %>%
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
    tempo_medio = mean(lap_time),
    tempo_sd    = sd(lap_time),
    .groups     = "drop"
  ) %>%
  group_by(round) %>%
  mutate(
    pace_idx = 100 * (min(tempo_medio) / tempo_medio),
    sd_idx   = 100 * (tempo_sd / tempo_medio),
    peso_r   = exp(lambda_decay * (round - max(round)))
  ) %>%
  ungroup()

pace_agregado_2026 <- pace_2026_corridas %>%
  group_by(driver) %>%
  summarise(
    n_gps          = n(),
    pace_ponderado = weighted.mean(pace_idx, w = peso_r, na.rm = TRUE),
    sd_ponderado   = weighted.mean(sd_idx,   w = peso_r, na.rm = TRUE),
    .groups        = "drop"
  )

# 2C. Regularização Bayesiana (Shrinkage): puxa amostras curtas (ex: Rafael Câmara) para a média do carro
grid_2027 <- grid_2027_base %>%
  left_join(mapa_pilotos_2026, by = c("driver" = "code")) %>%
  left_join(pace_agregado_2026, by = "driver") %>%
  left_join(taxa_dnf_2026, by = "driver") %>%
  group_by(team) %>%
  mutate(
    w_ind          = pmin(1, coalesce(n_gps, 0) / 12),
    team_pace      = mean(pace_ponderado, na.rm = TRUE),
    team_sd        = mean(sd_ponderado,   na.rm = TRUE),
    pace_base      = w_ind * coalesce(pace_ponderado, team_pace) + (1 - w_ind) * team_pace,
    sd_base        = w_ind * coalesce(sd_ponderado,   team_sd)   + (1 - w_ind) * team_sd,
    taxa_dnf_prior = coalesce(taxa_dnf_prior, mean(taxa_dnf_prior, na.rm = TRUE), 0.10)
  ) %>%
  ungroup()

write_parquet(grid_2027, "data/prior_grid_2027.parquet", compression = "zstd")
message("Prior de 2027 gerado com sucesso em data/prior_grid_2027.parquet!")