
message("\n2️⃣ TELECHARGEMENT ET ANALYSE EXPLORATOIRE DES DONNEES")

ticker <- "GOOGL" #   "TSLA", "AAPL", "GOOGL"

start_date <- "2015-01-01"

end_date <- "2026-11-30" #Sys.Date()

message("\n Téléchargement des données ", ticker, " sur Yahoo Finance.")

data <- tryCatch(
  getSymbols(ticker, 
             src = "yahoo", 
             from = start_date, 
             to = end_date, 
             auto.assign = FALSE),
  
  error = function(e) {
    stop("❌ Échec du téléchargement : ", e$message, call. = FALSE)
  }
)

print(data)

prices <- na.omit(Ad(data))

log_returns <- na.omit(diff(log(prices)))

colnames(log_returns) <- "r"

cat("\n✅ Données récupérées : ", nrow(log_returns), " rentabilités quotidiennes\n" )

dev.off()

par(mfrow = c(2, 1))

message("\n📈 Evolution des séries temporelles")

writeLines("\nVoir le graphique des prix dans Plots")

plot(prices, type = "l", col = "darkblue", main = "Prix", ylab = "P_t")  

writeLines("\nVoir le graphique des rentabilités dans Plots")

plot(log_returns, type = "l", col = "darkblue", main = "Rentabilités", ylab = "r_t")  

par(mfrow = c(1, 1))

message("\n📉 TESTS DE STATIONNARITE")

stationarity_tests <- function(x, name = "Série") {
  message("\n🔍 Tests de stationnarité des ", name, ":")
  cat("ADF  (H0: non-stationnarité): p-value =", round(adf.test(x)$p.value, 4), "\n")
  cat("KPSS (H0: stationnarité): p-value =", round(kpss.test(x)$p.value, 4), "\n")
  cat("PP   (H0: non-stationnarité): p-value =", round(pp.test(x)$p.value, 4), "\n")
}

stationarity_tests(prices, "prix")

stationarity_tests(log_returns, "log-rentabilités")

# ANALYSE EXPLORATOIRE DES DONNEES

d <- density(log_returns)

p1 <- hist(log_returns, 
           prob = TRUE, 
           main = "Distribution des log-rentabilités",
           xlab = "Rentabilités", 
           col = "lightblue", 
           border = "white",
           ylim = c(0, max(d$y) * 1.1))

lines(density(log_returns), 
      col = "red", 
      lwd = 2)

boxplot(log_returns, 
        main = "Boxplot des log-rentabilités",
        ylab = "Rentabilités", 
        col = "skyblue", 
        horizontal = TRUE)

acf(log_returns, 
    lag.max = 5, 
    main = "ACF des log-rentabilités")

message("\n📊 Statistiques descriptives :")

desc_stats <- psych::describe(log_returns)

print(desc_stats)

message("\n📊 Test d'asymétrie d'Agostino (H0: skewness = 0)")

skew_test <- agostino.test(log_returns)

print(skew_test)

message("\n📊 Test d'aplatissement d'Anscombe-Glynn (H0: kurtosis = 3)")

kurt_test <- anscombe.test(log_returns)

print(kurt_test)

message("\n📊 Test de normalité de Jarque-Bera (H0: Normalité)")

jb_test <- jarque.bera.test(log_returns)

print(jb_test)

message("\n💾 Données sauvegardées dans ", "data.RDS")

saveRDS(list(
  log_returns = log_returns,
  ticker = ticker,
  start_date = start_date,
  end_date = end_date,
  desc_stats = desc_stats,
  jb_pvalue = jb_test$p.value
), file = "data.RDS")


