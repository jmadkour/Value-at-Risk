
library(quantmod)           # Pour le téléchargement des données
library(TSA)                # contient la fonction eacf()
library(forecast)           # contient la fonction auto.arima()
library(tseries)            # contient la fonction arma()  
library(FinTS)              # contient la fonction arma() 

# TELECHARGEMENT

data = getSymbols(Symbols = "GOOG",src = "yahoo", from = "2020-01-01", 
                  to = "2026-09-24", auto.assign = FALSE)

head(data)                                # Aperçu des données

## Cours ajusté à la clôture

adjclose_prices <- Ad(data)               

adf_prices <- adf.test(adjclose_prices)  # Test ADF

print(adf_prices)

pp_prices <- pp.test(adjclose_prices)    # Test PP

print(pp_prices)

kpss_prices <- kpss.test(adjclose_prices, null = "Level") # Test KPSS

print(kpss_prices)

## Log-rentabilités

log_returns <- diff(log(adjclose_prices)) 

log_returns <- na.omit(log_returns)       # Supprimer les valeurs manquantes

head(log_returns)                         # Aperçu des log-rentabilités

adf_returns <- adf.test(log_returns)      # Test ADF

print(adf_returns)

pp_returns <- pp.test(log_returns)        # Test PP

print(pp_returns)

kpss_returns <- kpss.test(log_returns, null = "Level") # Test KPSS

print(kpss_returns)

y = log_returns                           # Renommer le processus

# IDENTIFICATION (Fonctions d'autocorrection)

acf(y, lag.max = 10)              # ACF

pacf(y, lag.max = 10)             # PACF

eacf(y, ar.max = 10, ma.max = 10) # EACF

# IDENTIFICATION (Critères d'information)

## AIC
fit_aic = auto.arima(y, d = 0, max.p = 5, max.q = 5, ic = "aic", stepwise = FALSE)
p <- fit_aic$arma[1]
q <- fit_aic$arma[2]
cat("Modèle sélectionné par AIC : ARMA(", p, ",", q, ")\n", sep = "")

## AICc
fit_aicc = auto.arima(y, d = 0, max.p = 5, max.q = 5, ic = "aicc", stepwise = FALSE)
p <- fit_aicc$arma[1]
q <- fit_aicc$arma[2]
cat("Modèle sélectionné par AICc: ARMA(", p, ",", q, ")\n", sep = "")

## BIC
fit_bic = auto.arima(y, d = 0, max.p = 5, max.q = 5, ic = "bic", stepwise = FALSE)
p <- fit_bic$arma[1]
q <- fit_bic$arma[2]
cat("Modèle sélectionné par BIC: ARMA(", p, ",", q, ")\n", sep = "")

# ESTIMATION

## Fonction auto.arima()

fit1 = auto.arima(y, d = 0, max.p = 5, max.q = 5, ic = "bic", stepwise = FALSE)

print(fit1)

## Fonction arima() 

fit2 <- arima(y, order = c(p, 0, q))

print(fit2)

## Fonction arma() (plus riche)

fit3 <- arma(y, order = c(p, q))

summary(fit3)

# VALIDATION (Tests sur les résidus)

fit = fit2

checkresiduals(fit)                           # Résidus

Box.test(residuals(fit), type = "Ljung-Box")  # Test d'indépendance des résidus

Box.test(residuals(fit), type = "Box-Pierce") # Test d'indépendance des résidus

test_arch = ArchTest(residuals(fit), lags = 12)

print(test_arch)                          # Test d'homoscédasticité des résidus




