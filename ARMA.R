
message("\n3️⃣ MODELISATION ARMA (Box-Jenkins) sur ", nrow(log_returns), " observations.")


# Chargement des données pré-traitées
if (!file.exists("data.RDS")) stop("⚠ data.RDS manquant. Exécutez Data.R d'abord.")

data_obj <- readRDS("data.RDS")

log_returns <- data_obj$log_returns

message("\n✅ IDENTIFICATION")

par(mfrow = c(1, 2))

message("\n🔍 Fonction d'autocorrelation")

writeLines("\n L'autocorrelogramme est dans Plots.")

acf(log_returns, lag.max = 5, main = "ACF")

message("\n🔍 Fonction d'autocorrelation partielle")

writeLines("\n L'autocorrelogramme partiel est dans Plots.")

pacf(log_returns, lag.max = 5, main = "PACF")

par(mfrow = c(1, 1))

message("\n🔍 Fonction d'autocorrelation étendue")

eacf(log_returns, ar.max = 5, ma.max = 5)

message("\n🔍 Sélection automatique (Critères d'information)")

auto_models <- list(
  AIC  = auto.arima(log_returns, ic = "aic",  max.p = 5, max.q = 5, stepwise = FALSE),
  AICc = auto.arima(log_returns, ic = "aicc", max.p = 5, max.q = 5, stepwise = FALSE),
  BIC  = auto.arima(log_returns, ic = "bic",  max.p = 5, max.q = 5, stepwise = FALSE)
)

# Comparaison des ordres
orders <- sapply(auto_models, function(m) paste(m$arma[1], m$arma[2], sep = ","))



print(data.frame(Critère = names(orders), ARMA = orders), row.names = FALSE)

best_auto <- auto_models[["BIC"]]

p <- best_auto$arma[1]

q <- best_auto$arma[2]

cat("\n Modèle retenu par le BIC : ARMA(", p, ",", q, ")\n")

message("\n ✅ ESTIMATION")

fit <- arma(log_returns, order = c(p, 0, q))#, include.mean = TRUE)

print(summary(fit))

message("\n✅  VALIDATION")

#checkresiduals(fit) 

resid <- residuals(fit)

message("\n Tests sur les résidus")

message("\n🔍Test de Ljung-Box (H0: Independance)")

for (lags in 1:5) {
  lbtest = Box.test(resid, lag = lags, type = "Ljung-Box")
  cat("Ljung-Box(",lags,") : p-value = " , 
      round(lbtest$p.value, 4), "\n")
}

message("\n Test de Box-Pierce (H0: Indépendance)")

for (lags in 1:5) {
  bptest = Box.test(resid, lag = lags, type = "Box-Pierce")
  cat("Box-Pierce(",lags,"): p-value = " , 
      round(bptest$p.value, 4), "\n")
}

message("\n Test ARCH (H0: Homoscédasticité)")
for (lags in 1:5){
  cat("ARCH(",lags,") : p-value = ", 
      round(ArchTest(resid, lags = lags)$p.value, 4), "\n")
}

message("\n💾 Résultats ARMA sauvegardés dans ", "arma.RDS" , "\n")

saveRDS(list(
  fit = fit,
  p = p, q = q,
  residuals = resid,
  log_returns = log_returns,
  aic_model = best_auto
), file = "arma.RDS")



