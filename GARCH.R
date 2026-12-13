
message("\n4\uFE0F\u20E3 MODELISATION GARCH")

if (!file.exists("arma.RDS")) stop("\u26A0 arma.RDS manquant. Exécutez ARMA.R d'abord.")

arma_obj <- readRDS("arma.RDS")
log_returns <- arma_obj$log_returns
p <- arma_obj$p
q <- arma_obj$q

message("\n\U0001F6E0\uFE0F️ Paramètres")
message("   \U0001F4B9 Action                             : ", ticker)
message("   \U0001F4C5 Date de début                      : ", start_date)
message("   \U0001F5D3\uFE0F Date de fin                        : ", end_date)
message("   \U0001F4CA Nombre d'observations              : ", nrow(log_returns))
message("   \U0001F4C8 Modèle d'espérance conditionnelle  : ARMA(",p , ",",q,")" )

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

## --- Sélection du meilleur modèle par BIC (ligne 1 = BIC minimal, df déjà trié) ---
best_vm   <- comp_df$Modele[1]
best_dist <- comp_df$Distribution[1]
best_key  <- paste(best_vm, best_dist, sep = "_")
best_fit  <- results[[best_key]]$fit

## Ceinture de sécurité : cohérence des longueurs
stopifnot(length(sigma(best_fit)) == NROW(log_returns))

## --- Interprétation conditionnée au signe du coefficient de levier gamma1 ---
cf     <- coef(best_fit)
gamma1 <- if ("gamma1" %in% names(cf)) as.numeric(cf[["gamma1"]]) else NA_real_

if (best_vm == "sGARCH") {
  interp_vm <- "Volatilité symétrique (pas d'effet de levier)."
} else if (is.na(gamma1)) {
  interp_vm <- paste0("Volatilité asymétrique (", best_vm,
                      ") : coefficient de levier non disponible.")
} else if (gamma1 < 0) {
  interp_vm <- paste0("Volatilité asymétrique (", best_vm,
                      ") : effet de levier classique (gamma1 = ", round(gamma1, 4),
                      " < 0 : les chocs négatifs augmentent davantage la volatilité).")
} else {
  interp_vm <- paste0("Volatilité asymétrique (", best_vm,
                      ") : levier inverse (gamma1 = ", round(gamma1, 4),
                      " > 0 : les chocs positifs augmentent davantage la volatilité).")
}

if (best_dist == "norm") {
  interp_dist <- "Loi normale, les queues de la distribution sont fines."
} else if (best_dist == "std") {
  interp_dist <- "Loi de Student, les queues de la distribution sont épaisses."
} else {
  interp_dist <- "Loi Skewed Student, la distribution est asymétrique et à queues épaisses."
}

message("\n\U0001F3C6 Modèle retenu par le BIC : ", best_vm, " + ", best_dist)

cat("\n\u2705 ESTIMATION\n")

print(best_fit)

message("\n\U0001F4A1 ", interp_vm)

message("\n\U0001F4A1 ", interp_dist)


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
