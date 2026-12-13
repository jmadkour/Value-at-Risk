
message("\n3\uFE0F\u20E3 MODELISATION ARMA (Box & Jenkins)\n")

if (!file.exists("data.RDS")) stop("\u26A0 data.RDS manquant. Exécutez Data.R d'abord.")

data_obj <- readRDS("data.RDS")
log_returns <- data_obj$log_returns

message("\n\U0001F6E0\uFE0F️ Paramètres")
message("   \U0001F4B9 Action                 : ", ticker)
message("   \U0001F4C5 Date de début          : ", start_date)
message("   \U0001F5D3\uFE0F Date de fin            : ", end_date)
message("   \U0001F4CA Nombre d'observations  : ", nrow(log_returns))


cat("\n\u2705 IDENTIFICATION\n")

message("\n\U0001F4CA Fonction d'autocorrelation\n")

cat("\n\U0001F447 Voir l'autocorrelogramme dans Plots.\n")

a <- acf(log_returns, lag.max = 5, plot = FALSE)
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

message("\n\U0001F4CA Fonction d'autocorrelation partielle\n")

cat("\n\U0001F447 Voir l'autocorrelogramme partiel dans Plots.\n")

pa <- pacf(log_returns, lag.max = 5, plot = FALSE)
df_pacf <- data.frame(lag = as.numeric(pa$lag), acf = as.numeric(pa$acf))

if (!any(df_pacf$lag == 0)) {
  df_pacf <- rbind(data.frame(lag = 0, acf = 1), df_pacf)
}
df_pacf <- df_pacf[order(df_pacf$lag), ]

ci <- 1.96 / sqrt(NROW(log_returns))

p_pacf <- ggplot(df_pacf, aes(x = lag, y = acf)) +
  geom_hline(yintercept = 0, color = "black") +
  geom_segment(aes(xend = lag, yend = 0), color = "darkblue", linewidth = 0.8) +
  geom_hline(yintercept = c(-ci, ci), linetype = "dashed", color = "blue") +
  annotate("text", x = 0, y = 1, label = "1", vjust = -0.6, size = 3.5) +
  scale_x_continuous(breaks = df_pacf$lag) +
  labs(title = "PACF des rendements", x = "Lag", y = "PACF") +
  theme_minimal()
print(p_pacf)

message("\n\U0001F4CA️ Fonction d'autocorrelation étendue\n")

eacf(log_returns, ar.max = 5, ma.max = 5)

message("\n\U0001F4CA Critères d'information\n")

auto_models <- list(
  AIC  = auto.arima(log_returns, ic = "aic",  max.p = 5, max.q = 5, stepwise = FALSE),
  AICc = auto.arima(log_returns, ic = "aicc", max.p = 5, max.q = 5, stepwise = FALSE),
  BIC  = auto.arima(log_returns, ic = "bic",  max.p = 5, max.q = 5, stepwise = FALSE)
)

orders <- sapply(auto_models, function(m) paste(m$arma[1], m$arma[2], sep = ","))
print(data.frame(Critère = names(orders), ARMA = orders), row.names = FALSE)
best_auto <- auto_models[["BIC"]]
p <- best_auto$arma[1]
q <- best_auto$arma[2]

message("\n\U0001F3C6 Modèle retenu par le BIC : ARMA(", p, ",", q, ")\n")

cat("\n\u2705 ESTIMATION\n")

## --- Estimation robuste : repli si TSA::arma échoue (cas limite ARMA(0,0) inclus) ---
fit <- tryCatch(
  arma(log_returns, order = c(p, 0, q)),
  error = function(e) {
    message("\u26A0\uFE0F TSA::arma a échoué (", conditionMessage(e),
            ") : repli sur forecast::Arima.")
    forecast::Arima(as.numeric(log_returns), order = c(p, 0, q), include.mean = TRUE)
  }
)
print(fit)

cat("\n\u2705 VALIDATION\n")

resid <- residuals(fit)

message("\n\U0001F9EA Tests sur les résidus")

cat("\n\u27A1\uFE0F Test de Ljung-Box (H0: Indépendance)\n")
for (lags in (p + q + 1):(p + q + 5)) {
  lbtest <- Box.test(resid, lag = lags, type = "Ljung-Box", fitdf = p + q)
  cat("     Ljung-Box(", lags, ") : p-value = ", round(lbtest$p.value, 4), "\n")
}
cat("\n\u27A1\uFE0F Test de Box-Pierce (H0: Indépendance)\n")
for (lags in (p + q + 1):(p + q + 5)) {
  bptest <- Box.test(resid, lag = lags, type = "Box-Pierce", fitdf = p + q)
  cat("     Box-Pierce(", lags, ") : p-value = ", round(bptest$p.value, 4), "\n")
}

cat("\n\u27A1\uFE0F Test ARCH (H0: Homoscédasticité)\n")
for (lags in 1:5){
  cat("     ARCH(",lags,") : p-value = ",
      round(ArchTest(resid, lags = lags)$p.value, 4), "\n")}

message("\n\U0001F4BE Résultats ARMA sauvegardés dans ", "arma.RDS" , "\n")

saveRDS(list(
  fit = fit,
  p = p, q = q,
  residuals = resid,
  log_returns = log_returns,
  aic_model = best_auto,
  ticker = data_obj$ticker
), file = "arma.RDS")