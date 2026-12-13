
message("\n4\uFE0F\u20E3 MODELISATION GARCH")

if (!file.exists("setup.RDS")) stop("\u26A0 setup.RDS manquant. Exécutez Setup.R d'abord.")
if (!file.exists("arma.RDS"))  stop("\u26A0 arma.RDS manquant. Exécutez ARMA.R d'abord.")

setup_obj  <- readRDS("setup.RDS")
ticker     <- setup_obj$ticker
start_date <- setup_obj$start_date
end_date   <- setup_obj$end_date

arma_obj <- readRDS("arma.RDS")
log_returns <- arma_obj$log_returns
p <- arma_obj$p
q <- arma_obj$q
include_mean <- arma_obj$include_mean
if (is.null(include_mean)) include_mean <- TRUE

message("\n\U0001F6E0\uFE0F️ Paramètres")
message("   \U0001F4B9 Action                             : ", ticker)
message("   \U0001F4C5 Date de début                      : ", start_date)
message("   \U0001F5D3\uFE0F Date de fin                        : ", end_date)
message("   \U0001F4CA Nombre d'observations              : ", nrow(log_returns))
message("   \U0001F4C8 Modèle d'espérance conditionnelle  : ARMA(",p , ",",q,")",
        ifelse(include_mean, " avec constante", " sans constante"))

grid <- expand.grid(
  vm = c("sGARCH", "gjrGARCH", "eGARCH"),
  dist = c("norm", "std", "sstd"),
  stringsAsFactors = FALSE
)

cat("\n\u2705 IDENTIFICATION\n")

fit_garch <- function(vm, dist, data, p, q, include_mean = TRUE) {
  spec <- tryCatch({
    ugarchspec(
      variance.model = list(model = vm, garchOrder = c(1, 1)),
      mean.model = list(armaOrder = c(p, q), include.mean = include_mean),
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
  ## ugarchfit ne déclenche pas d'erreur quand l'optimisation échoue : il faut
  ## tester la convergence, sinon infocriteria() plante plus loin.
  if (is.null(fit) || fit@fit$convergence != 0 || is.null(fit@fit$coef)) {
    if (!is.null(fit)) message("\u274C Non-convergence (", vm, " + ", dist, ")")
    return(NULL)
  }
  return(fit)}

results <- list()

cat("\n\u2699\uFE0F Comparaison de ", nrow(grid), " modèles de variance conditionnelle...\n")

pb <- txtProgressBar(min = 1, max = nrow(grid), style = 3)

for (i in seq_len(nrow(grid))) {
  vm <- grid$vm[i]; dist <- grid$dist[i]
  key <- paste(vm, dist, sep = "_")
  fit <- fit_garch(vm, dist, log_returns, p, q, include_mean)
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

## --- Interprétation de l'asymétrie (effet de levier) ---
## Le coefficient qui porte l'asymétrie dépend du modèle dans rugarch :
##   gjrGARCH : sigma2_t = omega + (alpha1 + gamma1 * 1{eps_{t-1} < 0}) eps2_{t-1} + beta1 sigma2_{t-1}
##              gamma1 > 0 : les chocs négatifs augmentent davantage la volatilité (levier classique)
##   eGARCH   : ln sigma2_t = omega + alpha1 z_{t-1} + gamma1 (|z_{t-1}| - E|z_{t-1}|) + beta1 ln sigma2_{t-1}
##              alpha1 < 0 : levier classique ; gamma1 mesure l'effet de taille, pas l'asymétrie
## On juge la significativité avec les écarts-types robustes (Bollerslev-Wooldridge).
rmc <- best_fit@fit$robust.matcoef
lev_name <- switch(best_vm, gjrGARCH = "gamma1", eGARCH = "alpha1", NA_character_)

if (best_vm == "sGARCH") {
  interp_vm <- "Volatilité symétrique : le sGARCH ne modélise pas d'effet de levier."
} else if (is.na(lev_name) || !lev_name %in% rownames(rmc)) {
  interp_vm <- paste0("Volatilité asymétrique (", best_vm, ") : coefficient de levier non disponible.")
} else {
  lev   <- rmc[lev_name, 1]
  lev_p <- rmc[lev_name, 4]
  classique <- if (best_vm == "gjrGARCH") lev > 0 else lev < 0
  sens <- if (classique) {
    "effet de levier classique : les chocs négatifs augmentent davantage la volatilité"
  } else {
    "levier inverse : les chocs positifs augmentent davantage la volatilité"
  }
  interp_vm <- paste0("Volatilité asymétrique (", best_vm, ") : ", lev_name, " = ", round(lev, 4),
                      " (p robuste = ", round(lev_p, 4), "), ", sens,
                      if (lev_p >= 0.05) " ; asymétrie non significative à 5 %." else ".")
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

std_res <- as.numeric(residuals(best_fit, standardize = TRUE))
k_var <- sum(grepl("^(alpha|beta|gamma)", names(coef(best_fit))))   # paramètres de la variance

message("\n\U0001F9EA Ljung-Box sur résidus standardisés z (H0 : Indépendance)")
for (lags in c(5, 10, 15, 20)[c(5, 10, 15, 20) > p + q]) {
  cat("   Ljung-Box(", lags, ") : p-value = ",
      round(Box.test(std_res, lag = lags, type = "Ljung-Box", fitdf = p + q)$p.value, 4), "\n")
}

message("\n\U0001F9EA Ljung-Box sur z² (H0 : pas d'effet ARCH résiduel, Li-Mak)")
for (lags in c(5, 10, 15, 20)) {
  cat("   Ljung-Box(", lags, ") : p-value = ",
      round(Box.test(std_res^2, lag = lags, type = "Ljung-Box", fitdf = k_var)$p.value, 4), "\n")
}

message("\n\U0001F9EA Tests ARCH sur résidus standardisés (H0 : Homoscédasticité)")
for (lags in 1:5) {
  cat("   ARCH(", lags, ") : p-value = ",
      round(ArchTest(std_res, lags = lags)$p.value, 4), "\n")
}

message("\n\U0001F9EA Sign bias test d'Engle et Ng (H0 : pas d'asymétrie non captée)")
print(signbias(best_fit))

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
  include_mean = include_mean,
  ticker = arma_obj$ticker,
  comparison = comp_df,
  log_returns = log_returns
), file = "garch.RDS")
