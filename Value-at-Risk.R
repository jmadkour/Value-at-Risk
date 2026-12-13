
message("\n5\uFE0F\u20E3 VALUE-AT-RISK")


if (!file.exists("setup.RDS")) stop("\u26A0 setup.RDS manquant. Exécutez setup.R d'abord.")

setup_obj <- readRDS("setup.RDS")

if (!file.exists("garch.RDS")) stop("\U0001F4E6 garch.RDS manquant. Exécutez GARCH.R d'abord.")

garch_obj <- readRDS("garch.RDS")
log_returns <- garch_obj$log_returns

best_vm   <- garch_obj$best_vm
best_dist <- garch_obj$best_dist

if (is.null(best_vm))   best_vm   <- garch_obj$best_fit@model$modeldesc$vmodel
if (is.null(best_dist)) best_dist <- garch_obj$best_fit@model$modeldesc$distribution

p_mean <- garch_obj$p; if (is.null(p_mean)) p_mean <- 0
q_mean <- garch_obj$q; if (is.null(q_mean)) q_mean <- 0
include_mean <- garch_obj$include_mean; if (is.null(include_mean)) include_mean <- TRUE

ticker     <- setup_obj$ticker
start_date <- setup_obj$start_date
end_date   <- setup_obj$end_date

ticker_lab <- garch_obj$ticker
if (is.null(ticker_lab)) ticker_lab <- "Actif"

dates_all <- as.Date(index(log_returns))
r <- as.numeric(log_returns$r)
alpha_level  <- setup_obj$alpha_level
window_size  <- setup_obj$window_size
window_garch <- setup_obj$window_garch
if (is.null(window_garch)) window_garch <- 1000

## La fenêtre GARCH doit laisser au moins 250 jours d'évaluation
if (window_garch > length(r) - 250) {
  window_garch <- max(window_size, length(r) - 250)
  message("\u26A0 Série courte : fenêtre GARCH ramenée à ", window_garch, " jours.")
}

message("\n\U0001F6E0\uFE0F️ Paramètres")
message("   \U0001F4B9 Action                             : ", ticker_lab)
message("   \U0001F4C5 Date de début                      : ", start_date)
message("   \U0001F5D3\uFE0F Date de fin                        : ", end_date)
message("   \U0001F4CA Nombre d'observations              : ", nrow(log_returns))
message("   \U0001F4C8 Modèle d'espérance conditionnelle  : ARMA(", p_mean, ",", q_mean, ")",
        ifelse(include_mean, " avec constante", " sans constante"))
message("   \U0001F4C8 Modèle de variance conditionnelle  : ", best_vm )
message("   \U0001F4C8 Distribution des erreurs           : ", best_dist)
message("   \U0001F6E1\uFE0F Mesure de risque                   : VaR(α = ", alpha_level*100, "%)")
message("   \U0001FA9F Fenêtre glissante                  : ", window_size, " jours (GARCH : ", window_garch, " jours)")


spec_garch <- ugarchspec(
  variance.model     = list(model = best_vm, garchOrder = c(1, 1)),
  mean.model         = list(armaOrder = c(p_mean, q_mean), include.mean = include_mean),
  distribution.model = best_dist
)

roll_garch <- tryCatch({
  ugarchroll(spec_garch, data = log_returns, n.ahead = 1,
             n.start = window_garch, refit.every = 25, refit.window = "moving",
             window.size = window_garch,
             solver = "hybrid", calculate.VaR = TRUE, VaR.alpha = alpha_level)
}, error = function(e) stop("\u274C Echec ugarchroll : ", conditionMessage(e)))

essai <- 0
while (convergence(roll_garch) > 0 && essai < 3) {
  essai <- essai + 1
  message("\U0001F501 Reprise des fenêtres non convergées (essai ", essai, "/3)...")
  roll_garch <- resume(roll_garch, solver = "gosolnp", solver.control = list(n.restarts = 10))
}
if (convergence(roll_garch) > 0) stop("\u274C Des fenêtres GARCH ne convergent toujours pas.")

df_garch <- as.data.frame(roll_garch, which = "VaR")

v_col <- grep(paste0("alpha\\(", 100 * alpha_level, "%\\)"), names(df_garch), value = TRUE)

if (length(v_col) == 0) v_col <- grep("^alpha\\(", names(df_garch), value = TRUE)

if (length(v_col) == 0) v_col <- grep("VaR", names(df_garch), value = TRUE)

if (length(v_col) == 0) v_col <- setdiff(names(df_garch), "realized")

if (length(v_col) == 0) {
  stop("\u274C Impossible d'extraire la colonne VaR GARCH. Colonnes disponibles : ",
       paste(names(df_garch), collapse = ", "))
}

VaR_garch <- as.numeric(df_garch[[v_col[1]]])

realized <- as.numeric(df_garch$realized)

dates_garch <- as.Date(rownames(df_garch))

keep_idx <- is.finite(VaR_garch) & is.finite(realized)

df_garch_clean <- data.frame(date = dates_garch[keep_idx],
                             VaR_GARCH = VaR_garch[keep_idx],
                             realized = realized[keep_idx])

message("\n\U0001F501 Calcul des VaR alternatives (rolling, fenêtre = ", window_size, " jours)...")

compute_rolling_var <- function(r, window, alpha) {
  n <- length(r)
  VaR_hist <- VaR_norm <- VaR_rm <- rep(NA, n)
  sigma_rm_sq <- var(r[1:window], na.rm = TRUE)
  lambda <- 0.94
  for (i in (window + 1):n) {
    win <- r[(i - window):(i - 1)]
    VaR_hist[i] <- quantile(win, probs = alpha, type = 8)
    mu <- mean(win); sig <- sd(win)
    VaR_norm[i] <- mu + sig * qnorm(alpha)
    if (i > window + 1) {
      sigma_rm_sq <- lambda * sigma_rm_sq + (1 - lambda) * r[i - 1]^2
    }
    VaR_rm[i] <- sqrt(sigma_rm_sq) * qnorm(alpha)
  }
  list(VaR_hist = VaR_hist, VaR_norm = VaR_norm, VaR_rm = VaR_rm)
}

roll_vars <- compute_rolling_var(r, window_size, alpha_level)

idx_match <- match(as.Date(df_garch_clean$date), dates_all)

n_ok <- sum(!is.na(idx_match))

if (n_ok == 0) stop("\u274C Aucun appariement de dates : vérifiez les classes (Date vs POSIXct).")

df_comp <- data.frame(
  date = df_garch_clean$date,
  realized = df_garch_clean$realized,
  VaR_GARCH = df_garch_clean$VaR_GARCH,
  VaR_Hist = roll_vars$VaR_hist[idx_match],
  VaR_Norm = roll_vars$VaR_norm[idx_match],
  VaR_RM = roll_vars$VaR_rm[idx_match]
) %>%
  filter(complete.cases(.))

message("\u2705 Comparaison finale sur ", nrow(df_comp), " jours")

message("\n\U0001F4C8 Visualisation des VaR")

df_long <- df_comp |>
  pivot_longer(cols = starts_with("VaR_"), names_to = "Méthode", values_to = "VaR") |>
  mutate(Méthode = case_match(
    Méthode,
    "VaR_GARCH" ~ "GARCH",
    "VaR_Hist"  ~ "Historique",
    "VaR_Norm"  ~ "Normale",
    "VaR_RM"    ~ "RiskMetrics"
  ))

cols <- c("GARCH" = "#F8766D", "Historique" = "#7CAE00",
          "Normale" = "#00BFC4", "RiskMetrics" = "#C77CFF")

methodes <- c("GARCH", "Historique", "Normale", "RiskMetrics")

stopifnot(
  !anyNA(df_long$Méthode),
  all(unique(df_long$Méthode) %in% names(cols)),
  all(methodes %in% names(cols))
)

for (m in methodes) {
  df_m <- df_long[df_long$Méthode == m, ]
  p_m <- ggplot(df_m, aes(x = date)) +
    geom_line(aes(y = realized), color = "gray60", linewidth = 0.5, alpha = 0.7) +
    geom_line(aes(y = VaR), color = cols[[m]], linewidth = 1) +
    labs(title = paste("VaR —", m),
         subtitle = paste("Actif :", ticker_lab),
         y = "Rendements", x = "") +
    theme_minimal()
  print(p_m)
}

p_all <- ggplot(df_long, aes(x = date)) +
  geom_line(aes(y = realized), color = "gray60", linewidth = 0.5, alpha = 0.7) +
  geom_line(aes(y = VaR, color = Méthode), linewidth = 1) +
  scale_color_manual(values = cols) +
  labs(title = paste("Comparaison des VaR (α =", 100 * alpha_level, "%)"),
       subtitle = paste("Actif :", ticker_lab),
       y = "Rendements", x = "") +
  theme_minimal() +
  theme(legend.position = "top")

print(p_all)

message("\n\U0001F9EA Backtesting des VaR (couverture inconditionnelle et conditionnelle)")

backtest_pvalues <- function(alpha, actual, VaR) {
  exc <- as.integer(actual < VaR)
  n <- length(exc); N <- sum(exc); p <- N / n
  if (N == 0 || N == n) return(list(p_UC = NA_real_, p_CC = NA_real_))
  lr_uc <- -2 * ((n - N) * log(1 - p) + N * log(p) -
                   (n - N) * log(1 - alpha) - N * log(alpha))
  prev <- exc[-n]; curr <- exc[-1]
  n00 <- sum(prev == 0 & curr == 0); n01 <- sum(prev == 0 & curr == 1)
  n10 <- sum(prev == 1 & curr == 0); n11 <- sum(prev == 1 & curr == 1)
  eps <- .Machine$double.eps
  p_hat <- (n01 + n11) / max(n00 + n01 + n10 + n11, 1)
  pi01  <- n01 / max(n00 + n01, eps)
  pi11  <- n11 / max(n10 + n11, eps)
  lr_ind <- -2 * (n00 * log(max(1 - p_hat, eps)) + n01 * log(max(p_hat, eps)) +
                    n10 * log(max(1 - p_hat, eps)) + n11 * log(max(p_hat, eps)) -
                    n00 * log(max(1 - pi01, eps)) - n01 * log(max(pi01, eps)) -
                    n10 * log(max(1 - pi11, eps)) - n11 * log(max(pi11, eps)))
  list(p_UC = pchisq(max(lr_uc, 0), df = 1, lower.tail = FALSE),
       p_CC = pchisq(max(lr_uc, 0) + max(lr_ind, 0), df = 2, lower.tail = FALSE))
}

backtest_one <- function(name, VaR_vec, realized, alpha) {
  keep <- is.finite(VaR_vec) & is.finite(realized)
  VaR_vec <- VaR_vec[keep]
  realized <- realized[keep]
  if (length(realized) < 50) {
    return(data.frame(
      Méthode = name, Violations = NA_integer_, Taux_viol = NA_real_,
      p_UC = NA_real_, p_CC = NA_real_, stringsAsFactors = FALSE
    ))
  }
  vt <- tryCatch(
    rugarch::VaRTest(alpha, actual = realized, VaR = VaR_vec),
    error = function(e) {
      warning("\u26A0\uFE0F rugarch::VaRTest échoué pour ", name, ": ", conditionMessage(e))
      return(NULL)
    }
  )
  if (is.null(vt)) {
    return(data.frame(
      Méthode = name, Violations = NA_integer_, Taux_viol = NA_real_,
      p_UC = NA_real_, p_CC = NA_real_, stringsAsFactors = FALSE
    ))
  }
  viol <- as.integer(vt$actual.exceed)
  rate <- viol / length(realized)
  pv   <- backtest_pvalues(alpha, realized, VaR_vec)
  p_uc <- if (!is.null(vt$uc.LRp) && is.finite(vt$uc.LRp)) vt$uc.LRp else pv$p_UC
  p_cc <- if (!is.null(vt$cc.LRp) && is.finite(vt$cc.LRp)) vt$cc.LRp else pv$p_CC
  if (isTRUE(is.nan(vt$uc.LRp)) || isTRUE(is.nan(vt$cc.LRp))) {
    message("\u21AA\uFE0F Repli Kupiec/Christoffersen manuel pour : ", name)
  }
  data.frame(
    Méthode = name, Violations = viol, Taux_viol = rate,
    p_UC = round(p_uc, 4), p_CC = round(p_cc, 4), stringsAsFactors = FALSE
  )
}

back_df <- bind_rows(
  backtest_one("GARCH",                 df_comp$VaR_GARCH, df_comp$realized, alpha_level),
  backtest_one("Simulation Historique", df_comp$VaR_Hist,  df_comp$realized, alpha_level),
  backtest_one("Paramétrique Normale",  df_comp$VaR_Norm,  df_comp$realized, alpha_level),
  backtest_one("RiskMetrics",           df_comp$VaR_RM,    df_comp$realized, alpha_level)
)

## Affichage en un seul bloc (pas de scission des colonnes en console)
back_show <- back_df
back_show$Taux_viol <- round(back_show$Taux_viol, 4)
back_show$p_UC      <- round(back_show$p_UC, 4)
back_show$p_CC      <- round(back_show$p_CC, 4)
print(tibble::as_tibble(back_show), width = Inf)

message("\n\u2696\uFE0F  Fonction de perte quantile (González-Rivera, Lee & Mishra, 2004)")

## Perte quantile (« tick loss ») : L = (alpha - 1{r < VaR}) (r - VaR) >= 0
loss_fn <- function(alpha, actual, VaR) {
  ifelse(actual < VaR,
         (1 - alpha) * (VaR - actual),   # violation
         alpha * (actual - VaR))         # non-violation
}

df_comp <- df_comp |>
  mutate(
    Loss_GARCH = loss_fn(alpha_level, realized, VaR_GARCH),
    Loss_Hist  = loss_fn(alpha_level, realized, VaR_Hist),
    Loss_Norm  = loss_fn(alpha_level, realized, VaR_Norm),
    Loss_RM    = loss_fn(alpha_level, realized, VaR_RM)
  )

## Test de Diebold-Mariano (1995) contre le GARCH : H0, même perte moyenne.
## Avec power = 1 et des pertes positives, dm.test compare directement les pertes.
dm_p <- function(l1, l2) {
  tryCatch(forecast::dm.test(l1, l2, h = 1, power = 1)$p.value, error = function(e) NA_real_)
}

loss_summary <- df_comp |>
  select(starts_with("Loss_")) |>
  summarise(across(everything(), ~ mean(., na.rm = TRUE))) |>
  pivot_longer(everything(), names_to = "Méthode", values_to = "Moyenne_perte") |>
  mutate(Méthode = str_remove(Méthode, "Loss_"),
         p_DM_vs_GARCH = sapply(Méthode, function(m)
           if (m == "GARCH") NA_real_ else round(dm_p(df_comp[[paste0("Loss_", m)]], df_comp$Loss_GARCH), 4))) |>
  arrange(Moyenne_perte)

print(loss_summary, width = Inf)


lab <- c(GARCH = "GARCH", Hist = "Historique", Norm = "Normale", RM = "RiskMetrics")
best_raw <- loss_summary$Méthode[1]
best_var <- unname(lab[best_raw]); if (is.na(best_var)) best_var <- best_raw
message("\U0001F947 Méthode VaR la plus performante (perte minimale) : ", best_var)

## L'écart est-il significatif ? Comparaison du meilleur avec le GARCH
if (best_raw != "GARCH") {
  p_best <- loss_summary$p_DM_vs_GARCH[1]
  message("   Diebold-Mariano contre le GARCH : p-value = ", p_best,
          if (isTRUE(p_best >= 0.05)) " (écart non significatif à 5 %)" else " (écart significatif à 5 %)")
} else {
  autres <- loss_summary$p_DM_vs_GARCH[-1]
  message("   Diebold-Mariano : écart significatif à 5 % avec ", sum(autres < 0.05, na.rm = TRUE),
          " méthode(s) sur ", length(autres))
}

message("\n\U0001F4BE Résultats Value at Risk sauvegardés dans ", "VaR.RDS" , "\n")

saveRDS(list(
  data = df_comp,
  backtest = back_df,
  losses = loss_summary,
  garch_model = garch_obj$best_fit,
  metadata = list(
    alpha = alpha_level,
    window_size = window_size,
    date_run = Sys.time(),
    ticker = ticker_lab,
    vm = best_vm,
    dist = best_dist
  )
), file = "VaR.RDS")

message("\U0001F389 PIPELINE TERMINÉ AVEC SUCCÈS !")


