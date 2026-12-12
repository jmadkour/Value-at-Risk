
message("\n1\uFE0F\u20E3 CONFIGURATION DU PIPELINE")

actif <- "AAPL"
start <- "2015-01-01"
end <- "2026-11-30"
alpha <- 0.05
window <- 500


message("\n\U0001F6E0\uFE0F️ Paramètres")
message("   \u251C\u2500 Action            : ", actif)
message("   \u251C\u2500 Date de début     : ", start)
message("   \u251C\u2500 Date de fin       : ", end)
message("   \u251C\u2500 Value at Risk     : VaR(", alpha*100, "%)")
message("   \u2514\u2500 Fenêtre glissante : ", window, " jours")

cat("\n\U0001F5C3\uFE0F️ Chargement des packages \n")

if (!require("pacman")) install.packages("pacman")
pacman::p_load(
  quantmod, ggplot2, tseries, 
  psych, tidyr, stringr, TSA, 
  forecast, FinTS, lmtest, 
  moments, rugarch, zoo, 
  dplyr, reshape2, tibble, 
  PerformanceAnalytics, patchwork
)

cat("\n\U0001F4BE Configuration sauvegardée dans ", "setup.RDS\n")

saveRDS(list(
  ticker = actif,
  start_date = start,
  end_date = end,
  alpha_level = alpha,
  window_size = window
), 
file = "setup.RDS")

cat("\n\U0001F680 Lancement automatique du pipeline \n")

source("Data.r")
source("ARMA.r")
source("GARCH.r")
source("Value-at-Risk.r")
