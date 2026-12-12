
message("\n4\uFE0F\u20E3 MODELISATION GARCH")

if (!file.exists("arma.RDS")) stop("\u26A0 arma.RDS manquant. Exécutez ARMA.R d'abord.")

arma_obj <- readRDS("arma.RDS")
log_returns <- arma_obj$log_returns
p <- arma_obj$p
q <- arma_obj$q

grid <- expand.grid(
  vm = c("sGARCH", "gjrGARCH", "eGARCH"),
  dist = c("norm", "std", "sstd"),
  stringsAsFactors = FALSE
)

cat("\n\u2705 IDENTIFICATION\n")

fit_garch <- function(vm, dist, data, p, q, fixed_mean_coefs = NULL) {
  spec <- tryCatch({
    ugarchspec(
      variance.model = list(model = vm, garchOrder = c(1, 1)),
      mean.model = list(armaOrder = c(p, q), include.mean = TRUE),
      distribution.model = dist
    )
  }, error = function(e) {
    message("\u26A0 Spécification échouée (", vm, " + ", dist, ") : ", conditionMessage(e))
    return(NULL)
  })
  if (is.null(spec)) return(NULL)
  fit <- tryCatch({
    ugarchfit(spec, data = data, solver = "hybrid", fit.control = list(scale = 1))
  }, error = function(e) {
    message("\u274C Ajustement échoué (", vm, " + ", dist, ")")
    return(NULL)
  })
  return(fit)}

results <- list()

cat("\n\u2699\uFE0F Comparaison de ", nrow(grid), " modèles de variance conditionnelle...\n")

pb <- txtProgressBar(min = 1, max = nrow(grid), style = 3)

for (i in seq_len(nrow(grid))) {
  vm <- grid$vm[i]; dist <- grid$dist[i]
  key <- paste(vm, dist, sep = "_")
  fit <- fit_garch(vm, dist, log_returns, p, q)
  if (!is.null(fit)) {
    ic <- infocriteria(fit)
    results[[key]] <- list(
      fit = fit,
      AIC = ic["Akaike", 1],
      BIC = ic["Bayes", 1]
    )
  }
  setTxtProgressBar(pb, i)
}

close(pb)

if (length(results) == 0) stop("\u274C Aucun modèle n'a convergé.")

message("\n\U0001F4CA Critères d'information (classés par BIC)\n")

comp_df <- do.call(rbind, lapply(names(results), function(k) {
  data.frame(
    Modèle = k,
    AIC    = round(results[[k]]$AIC, 6),
    BIC    = round(results[[k]]$BIC, 6),
    stringsAsFactors = FALSE
  )
}))

comp_df <- tidyr::separate(comp_df, Modèle, 
                           into = c("Modele", "Distribution"), 
                           sep = "_")
comp_df <- comp_df[order(comp_df$BIC), ]

rownames(comp_df) <- NULL

print(comp_df, row.names = FALSE)

if (best_vm == "sGARCH") {
  interp_vm <- "Volatilité symétrique (pas d'effet de levier)."
} else if (best_vm == "gjrGARCH") {
  interp_vm <- "Volatilité asymétrique (capture l'effet de levier via GJR)."
} else {
  interp_vm <- "Volatilité asymétrique (capture l'effet de levier via exponentielle)."
}

if (best_dist == "norm") {
  interp_dist <- "Queues de distribution fines (loi Normale)."
} else if (best_dist == "std") {
  interp_dist <- "Queues de distribution épaisses (loi de Student)."
} else {
  interp_dist <- "Queues épaisses et asymétriques (loi Skewed Student)."
}

message("\n\U0001F3C6 Modèle retenu par le BIC : ", best_vm, " + ", best_dist)
message("\n\U0001F4A1 Interprétation : ")
message("     ", interp_vm)
message("     ", interp_dist)

cat("\n\u2705 ESTIMATION\n")

print(best_fit)


cat("\n\u2705 VALIDATION\n")

message("\n\U0001F9EA Tests ARCH sur résidus standardisés (H0 : Homoscédasticité)")

std_res <- residuals(best_fit, standardize = TRUE)

for (lags in 1:5) {
  cat("   ARCH(", lags, ") : p-value = ",
      round(ArchTest(std_res, lags = lags)$p.value, 4), "\n")
}

message("\n\U0001F4C8 Evolution des rendements et de la volatilité conditionnelle")

df_plot <- data.frame(
  date  = index(log_returns),
  r     = as.numeric(log_returns),
  sigma = as.numeric(sigma(best_fit))
)

p1 <- ggplot(df_plot, aes(x = date, y = r)) +
  geom_line(color = "darkblue") +
  labs(title = "Rendements", y = expression(r[t]), x = "") +
  theme_minimal()

p2 <- ggplot(df_plot, aes(x = date, y = sigma)) +
  geom_line(color = "red") +
  geom_hline(yintercept = mean(df_plot$sigma), linetype = "dashed", color = "gray") +
  labs(title = paste("Volatilité conditionnelle (", best_vm,"-" ,best_dist , ")"),
       y = expression(sigma[t]), x = "") +
  theme_minimal()

print(p1 / p2)

cat("\n\U0001F447 Voir les graphiques dans Plots \n")


message("\n\U0001F4BE Résultats GARCH sauvegardés dans ", "garch.RDS" , "\n")

saveRDS(list(
  best_fit = best_fit,
  best_key = best_key,
  best_vm = best_vm,
  best_dist = best_dist,
  p = p, q = q,
  ticker = arma_obj$ticker,
  comparison = comp_df,
  log_returns = log_returns
), file = "garch.RDS")
