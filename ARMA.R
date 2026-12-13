
message("\n3️⃣ MODELISATION ARMA (Box & Jenkins)\n")

if (!file.exists("setup.RDS")) stop("⚠ setup.RDS manquant. Exécutez Setup.R d'abord.")
if (!file.exists("data.RDS"))  stop("⚠ data.RDS manquant. Exécutez Data.R d'abord.")

setup_obj  <- readRDS("setup.RDS")
ticker     <- setup_obj$ticker
start_date <- setup_obj$start_date
end_date   <- setup_obj$end_date

data_obj <- readRDS("data.RDS")
log_returns <- data_obj$log_returns
r <- as.numeric(log_returns)

message("\n\U0001F6E0️️ Paramètres")
message("   \U0001F4B9 Action                 : ", ticker)
message("   \U0001F4C5 Date de début          : ", start_date)
message("   \U0001F5D3️ Date de fin            : ", end_date)
message("   \U0001F4CA Nombre d'observations  : ", nrow(log_returns))


cat("\n✅ IDENTIFICATION\n")

message("\n\U0001F4CA Fonction d'autocorrelation\n")

cat("\n\U0001F447 Voir l'autocorrelogramme dans Plots.\n")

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

message("\n\U0001F4CA Fonction d'autocorrelation partielle\n")

cat("\n\U0001F447 Voir l'autocorrelogramme partiel dans Plots.\n")

pa <- pacf(log_returns, lag.max = 20, plot = FALSE)
df_pacf <- data.frame(lag = as.numeric(pa$lag), acf = as.numeric(pa$acf))

## La PACF n'est définie qu'à partir du retard 1 ; on ajoute phi_00 = 1 par
## convention, pour une présentation identique à celle de l'ACF.
if (!any(df_pacf$lag == 0)) {
  df_pacf <- rbind(data.frame(lag = 0, acf = 1), df_pacf)
}
df_pacf <- df_pacf[order(df_pacf$lag), ]

p_pacf <- ggplot(df_pacf, aes(x = lag, y = acf)) +
  geom_hline(yintercept = 0, color = "black") +
  geom_segment(aes(xend = lag, yend = 0), color = "darkblue", linewidth = 0.8) +
  geom_hline(yintercept = c(-ci, ci), linetype = "dashed", color = "blue") +
  annotate("text", x = 0, y = 1, label = "1", vjust = -0.6, size = 3.5) +
  scale_x_continuous(breaks = df_pacf$lag) +
  labs(title = "PACF des rendements", subtitle = "Retard 0 : valeur 1 par convention",
       x = "Lag", y = "PACF") +
  theme_minimal()
print(p_pacf)

message("\n\U0001F4CA️ Fonction d'autocorrelation étendue\n")

TSA::eacf(r, ar.max = 5, ma.max = 5)

message("\n\U0001F4CA Critères d'information\n")

## Chaque ARMA(p,q), p et q de 0 à 5, avec et sans constante, est estimé une
## seule fois par maximum de vraisemblance exact ; on lit ensuite AIC, AICc et
## BIC sur la même estimation. Les rendements sont stationnaires : d = 0.
grid <- expand.grid(p = 0:5, q = 0:5, mean = c(TRUE, FALSE))

fit_arma <- function(p, q, mean) {
  tryCatch(forecast::Arima(r, order = c(p, 0, q), include.mean = mean, method = "ML"),
           error = function(e) NULL)
}

fits <- Map(fit_arma, grid$p, grid$q, grid$mean)
ok   <- !vapply(fits, is.null, logical(1))
fits <- fits[ok]

ic_table <- cbind(
  grid[ok, ],
  do.call(rbind, lapply(fits, function(f) c(AIC = f$aic, AICc = f$aicc, BIC = f$bic)))
)
rownames(ic_table) <- NULL

orders <- sapply(c("AIC", "AICc", "BIC"), function(k) {
  b <- ic_table[which.min(ic_table[[k]]), ]
  sprintf("(%d,%d)%s", b$p, b$q, ifelse(b$mean, " + constante", ""))
})
print(data.frame(Critère = names(orders), ARMA = orders), row.names = FALSE)

i_best       <- which.min(ic_table$BIC)
p            <- ic_table$p[i_best]
q            <- ic_table$q[i_best]
include_mean <- ic_table$mean[i_best]

message("\n\U0001F3C6 Modèle retenu par le BIC : ARMA(", p, ",", q, ")",
        ifelse(include_mean, " avec constante", " sans constante"), "\n")

cat("\n✅ ESTIMATION\n")

fit <- fits[[i_best]]
print(fit)

if (length(coef(fit)) > 0) {
  cat("\n➡️ Significativité des coefficients\n")
  print(lmtest::coeftest(fit))
}

cat("\n✅ VALIDATION\n")

resid <- as.numeric(residuals(fit))

message("\n\U0001F9EA Tests sur les résidus")

cat("\n➡️ Test de Ljung-Box (H0: Indépendance)\n")
for (lags in (p + q + 1):(p + q + 5)) {
  lbtest <- Box.test(resid, lag = lags, type = "Ljung-Box", fitdf = p + q)
  cat("     Ljung-Box(", lags, ") : p-value = ", round(lbtest$p.value, 4), "\n")
}
cat("\n➡️ Test de Box-Pierce (H0: Indépendance)\n")
for (lags in (p + q + 1):(p + q + 5)) {
  bptest <- Box.test(resid, lag = lags, type = "Box-Pierce", fitdf = p + q)
  cat("     Box-Pierce(", lags, ") : p-value = ", round(bptest$p.value, 4), "\n")
}

cat("\n➡️ Test ARCH (H0: Homoscédasticité)\n")
for (lags in 1:5){
  cat("     ARCH(",lags,") : p-value = ",
      round(ArchTest(resid, lags = lags)$p.value, 4), "\n")}

message("\n\U0001F4BE Résultats ARMA sauvegardés dans ", "arma.RDS" , "\n")

saveRDS(list(
  fit = fit,
  p = p, q = q,
  include_mean = include_mean,
  residuals = resid,
  log_returns = log_returns,
  ic_table = ic_table,
  ticker = data_obj$ticker
), file = "arma.RDS")
