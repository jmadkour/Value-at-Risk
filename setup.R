


rm(list = ls()) ; cat("\014")
if (length(dev.list()) > 0) graphics.off()

message("\n1\uFE0F\u20E3 CONFIGURATION DU PIPELINE")

actif <- "NFLX"
start <- "2010-01-01"
end <- "2026-11-30"
alpha <- 0.05
window <- 500


message("\n\U0001F6E0\uFE0F️ Paramètres")
message("   \U0001F4B9 Action            : ", actif)
message("   \U0001F5D3\uFE0F Date de début     : ", start)
message("   \U0001F5D3\uFE0F Date de fin       : ", end)
message("   \U0001F9BA Value at Risk     : α = ", alpha*100, " % (niveau de confiance ", 100*(1-alpha), " %)")
message("   \U0001FA9F Fenêtre glissante : ", window, " jours")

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

source("Data.R")
source("ARMA.R")
source("GARCH.R")
source("Value-at-Risk.R")
