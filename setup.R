


rm(list = ls()) ; cat("\014")
if (length(dev.list()) > 0) graphics.off()

message("\n1\uFE0F\u20E3 CONFIGURATION DU PIPELINE")

actif <- "GOOG"
start <- "2010-01-01"
end <- "2026-12-13"
alpha <- 0.05
window <- 250          # fenêtre des VaR historique, normale et RiskMetrics (≈ 1 an)
window_garch <- 1000   # fenêtre d'estimation glissante du GARCH (≈ 4 ans)


message("\n\U0001F6E0\uFE0F️ Paramètres")
message("   \U0001F4B9 Action            : ", actif)
message("   \U0001F5D3\uFE0F Date de début     : ", start)
message("   \U0001F5D3\uFE0F Date de fin       : ", end)
message("   \U0001F9BA Value at Risk     : α = ", alpha*100, " % (niveau de confiance ", 100*(1-alpha), " %)")
message("   \U0001FA9F Fenêtre glissante : ", window, " jours (GARCH : ", window_garch, " jours)")

cat("\n\U0001F5C3\uFE0F️ Chargement des packages \n")

if (!require("pacman")) install.packages("pacman")
pacman::p_load(
  quantmod, ggplot2, tseries, 
  psych, tidyr, stringr, 
  forecast, FinTS, lmtest, 
  moments, rugarch, zoo, 
  dplyr, tibble, patchwork
)
# TSA n'est pas chargé (il masque stats::acf et stats::arima) : on appelle
# seulement TSA::eacf() dans ARMA.R.
if (!requireNamespace("TSA", quietly = TRUE)) install.packages("TSA")

cat("\n\U0001F4BE Configuration sauvegardée dans ", "setup.RDS\n")

saveRDS(list(
  ticker = actif,
  start_date = start,
  end_date = end,
  alpha_level = alpha,
  window_size = window,
  window_garch = window_garch
), 
file = "setup.RDS")

cat("\n\U0001F680 Lancement automatique du pipeline \n")

source("Data.R")
source("ARMA.R")
source("GARCH.R")
source("Value-at-Risk.R")
