
message("\n2\uFE0F\u20E3 TELECHARGEMENT ET ANALYSE EXPLORATOIRE DES DONNEES")

if (!file.exists("setup.RDS")) stop("\u26A0 setup.RDS manquant. Exécutez Setup.R d'abord.")
setup_obj <- readRDS("setup.RDS")

ticker <- setup_obj$ticker
start_date <- setup_obj$start_date
end_date <- setup_obj$end_date

message("\n\U0001F6E0\uFE0F️ Paramètres")
message("   \U0001F4B9 Action            : ", ticker)
message("   \U0001F4C5 Date de début     : ", start_date)
message("   \U0001F5D3\uFE0F Date de fin       : ", end_date)


cat("\n\U0001F4E5 Téléchargement des données ", ticker, " à partir de Yahoo Finance: \n")

data <- tryCatch(
  getSymbols(ticker,
             src = "yahoo",
             from = start_date,
             to = end_date,
             auto.assign = FALSE),
  error = function(e) {
    stop("\u274C Echec du téléchargement : ", e$message, call. = FALSE)
  })

cat(" \n ")
print(head(data))

prices <- na.omit(Ad(data)) 
log_returns <- na.omit(diff(log(prices)))
colnames(log_returns) <- "r"

cat("\n\u2705 Données récupérées : ", nrow(log_returns), " rendements quotidiens, du ",
    format(start(log_returns)), " au ", format(end(log_returns)), "\n")
if (as.Date(start(prices)) > as.Date(start_date) + 30)
  message("\u26A0 Les données commencent le ", format(start(prices)),
          ", bien après la date demandée (", start_date, ") : cotation plus récente.")

message("\n\U0001F4C8 Evolution du cours et des rendements")

df_prices <- data.frame(date = index(prices), price = as.numeric(prices))
df_ret    <- data.frame(date = index(log_returns), r = as.numeric(log_returns))

p1 <- ggplot(df_prices, aes(x = date, y = price)) +
  geom_line(color = "darkblue") +
  labs(title = paste("Cours de l'action", ticker), y = expression(P[t]), x = "Date") +
  theme_minimal()

p2 <- ggplot(df_ret, aes(x = date, y = r)) +
  geom_line(color = "darkblue") +
  labs(title = paste("Rendements de l'action", ticker), y = expression(r[t]), x = "Date") +
  theme_minimal()

cat("\n\U0001F447 Voir les graphiques dans Plots \n")

print(p1 / p2)

message("\n\U0001F4CA Distribution empirique des rendements")

cat("\n\U0001F447 Voir le graphique dans Plots \n")

p3 <- ggplot(df_ret, aes(x = r)) +
  geom_histogram(aes(y = after_stat(density)), bins = 30,
                 fill = "lightblue", color = "white") +
  geom_density(color = "red", linewidth = 1) +
  labs(title = "Distribution empirique des rendements",
       x = "Rendements", y = "Densité") +
  theme_minimal()
print(p3)

message("\n\U0001F4CA Boxplot des rendements")

cat("\n\U0001F447 Voir le graphique dans Plots\n ")

p4 <- ggplot(df_ret, aes(x = r)) +
  geom_boxplot(fill = "skyblue") +
  labs(title = "Boxplot des rendements", x = "Rendements") +
  theme_minimal()
print(p4)

message("\n\U0001F4CA Fonction d'autocorrelation des rendements")

cat("\n\U0001F447 Voir le graphique dans Plots\n")

a <- acf(log_returns, lag.max = 20, plot = FALSE)
df_acf <- data.frame(lag = as.numeric(a$lag), acf = as.numeric(a$acf))

if (!any(df_acf$lag == 0)) {
  df_acf <- rbind(data.frame(lag = 0, acf = 1), df_acf)
}
df_acf <- df_acf[order(df_acf$lag), ]

ci <- 1.96 / sqrt(NROW(log_returns))

p_acf <- ggplot(df_acf, aes(x = lag, y = acf)) +
  geom_hline(yintercept = 0, color = "black") +
  geom_segment(aes(xend = lag, yend = 0), color = "darkblue", linewidth = 0.8) +
  geom_hline(yintercept = c(-ci, ci), linetype = "dashed", color = "blue") +
  annotate("text", x = 0, y = 1, label = "1", vjust = -0.6, size = 3.5) +
  scale_x_continuous(breaks = df_acf$lag) +
  labs(title = "ACF des rendements", x = "Lag", y = "ACF") +
  theme_minimal()
print(p_acf)

message("\n\U0001F4CA Statistiques descriptives des rendements\n")

desc_stats <- psych::describe(log_returns)

## Tests utilisés pour interpréter le tableau (H0 : moyenne nulle, asymétrie nulle,
## kurtosis égale à 3, normalité)
r_num     <- as.numeric(log_returns)
mean_test <- t.test(r_num)
skew_test <- agostino.test(r_num)
kurt_test <- anscombe.test(r_num)
jb_test   <- jarque.bera.test(r_num)

tableau_stats <- as.data.frame(desc_stats) %>%
  transmute(
    Moyenne       = mean,
    `Ecart-type`  = sd,
    Asymetrie     = skew,
    Aplatissement = kurtosis + 3
  ) %>%
  pivot_longer(
    cols      = everything(),
    names_to  = "Statistique",
    values_to = "Valeur"
  ) %>%
  mutate(
    p_value = case_when(
      Statistique == "Moyenne"       ~ mean_test$p.value,
      Statistique == "Asymetrie"     ~ skew_test$p.value,
      Statistique == "Aplatissement" ~ kurt_test$p.value,
      TRUE ~ NA_real_
    ),
    Interpretation = case_when(
      Statistique == "Moyenne" & p_value >= 0.05 ~ "Rendement moyen non significativement différent de 0",
      Statistique == "Moyenne" & Valeur > 0      ~ "Rendement moyen significativement positif",
      Statistique == "Moyenne" & Valeur < 0      ~ "Rendement moyen significativement négatif",

      Statistique == "Ecart-type" ~ sprintf("Volatilité de %.2f%% par jour, %.1f%% par an", Valeur * 100, Valeur * 100 * sqrt(252)),

      Statistique == "Asymetrie" & p_value >= 0.05 ~ "Asymétrie non significative (distribution symétrique)",
      Statistique == "Asymetrie" & Valeur < 0      ~ "Asymétrie à gauche (pertes extrêmes plus fréquentes)",
      Statistique == "Asymetrie" & Valeur > 0      ~ "Asymétrie à droite (gains extrêmes plus fréquents)",

      Statistique == "Aplatissement" & p_value >= 0.05 ~ "Kurtosis non significativement différente de 3 (mésokurtique)",
      Statistique == "Aplatissement" & Valeur > 3      ~ "Leptokurtique (> 3 : queues épaisses, chocs extrêmes fréquents)",
      Statistique == "Aplatissement" & Valeur < 3      ~ "Platykurtique (< 3 : queues fines, chocs extrêmes rares)"
    ),
    Valeur  = round(Valeur, 4),
    p_value = round(p_value, 4)
  )

print(tableau_stats, width = Inf)

message("\n\U0001F9EA Test d'asymétrie d'Agostino (H0: Skewness = 0)")
print(skew_test)

message("\U0001F9EA Test d'aplatissement d'Anscombe-Glynn (H0: Kurtosis = 3)")
print(kurt_test)

message("\U0001F9EA Test de normalité de Jarque-Bera (H0: Normalité)")
print(jb_test)

message("\U0001F9EA TESTS DE STATIONNARITE")
## ADF et PP (tseries) incluent une tendance linéaire : pour comparer ce qui est
## comparable, KPSS teste la stationnarité autour d'une tendance (null = "Trend")
## pour les log-prix, et autour d'une constante (null = "Level") pour les rendements.
stationarity_tests <- function(x, name = "Série", kpss_null = "Level") {
  cat("\n\u27A1\uFE0F Tests de stationnarité des ", name,  ": ")
  x <- as.numeric(x)
  ## suppressWarnings : tseries signale seulement que la p-value est bornée par sa table
  cat("\n     ADF  (H0: non-stationnarité) : p-value = ", round(suppressWarnings(adf.test(x)$p.value), 4))
  cat("\n     PP   (H0: non-stationnarité) : p-value = ", round(suppressWarnings(pp.test(x)$p.value), 4))
  cat("\n     KPSS (H0: stationnarité", ifelse(kpss_null == "Trend", "autour d'une tendance", "en niveau"),
      ") : p-value = ", round(suppressWarnings(kpss.test(x, null = kpss_null)$p.value), 4), '\n')
}
stationarity_tests(log(prices), "log-prix", kpss_null = "Trend")
stationarity_tests(log_returns, "rendements")

message("\n\U0001F4BE Données sauvegardées dans ", "data.RDS\n")

saveRDS(list(
  log_returns = log_returns,
  ticker = ticker,
  start_date = start_date,
  end_date = end_date,
  desc_stats = desc_stats,
  jb_pvalue = jb_test$p.value
), file = "data.RDS")