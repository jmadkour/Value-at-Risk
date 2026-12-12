
message("\n5\uFE0F\u20E3 VALUE-AT-RISK")


if (!file.exists("setup.RDS")) stop("⚠ setup.RDS manquant. Exécutez setup.R d'abord.")
setup_obj <- readRDS("setup.RDS")

if (!file.exists("garch.RDS")) stop("📦 garch.RDS manquant. Exécutez GARCH.R d'abord.")
garch_obj <- readRDS("garch.RDS")
log_returns <- garch_obj$log_returns

best_vm   <- garch_obj$best_vm
best_dist <- garch_obj$best_dist

if (is.null(best_vm))   best_vm   <- garch_obj$best_fit@model$modeldesc$vmodel
if (is.null(best_dist)) best_dist <- garch_obj$best_fit@model$modeldesc$distribution

ticker_lab <- garch_obj$ticker
if (is.null(ticker_lab)) ticker_lab <- "Actif"

message("   ✅ ", nrow(log_returns), " observations chargées")
message("   ├─ Actif         : ", ticker_lab)
message("   ├─ Famille GARCH : ", best_vm)
message("   └─ Distribution  : ", best_dist)

dates_all <- index(log_returns)
r <- as.numeric(log_returns$r)
alpha_level <- setup_obj$alpha_level
window_size <- setup_obj$window_size
message("   ├─ Niveau VaR    : ", 100 * (1 - alpha_level), "%")
message("   └─ Fenêtre       : ", window_size, " jours")

message("\n📉 Estimation rolling GARCH (VaR ", 100 * (1 - alpha_level), "%)...")

message("   🔁 Modèle récupéré automatiquement : ", best_vm, " + ", best_dist)
spec_garch <- ugarchspec(
  variance.model = list(model = best_vm, garchOrder = c(1, 1)),
  mean.model = list(armaOrder = c(0, 0), include.mean = TRUE),
  distribution.model = best_dist
)

roll_garch <- tryCatch({
  ugarchroll(spec_garch, data = log_returns, n.ahead = 1,
             n.start = window_size, refit.every = 25, refit.window = "moving",
             solver = "hybrid", calculate.VaR = TRUE, VaR.alpha = alpha_level)
}, error = function(e) stop("❌ Échec ugarchroll : ", conditionMessage(e)))

if (convergence(roll_garch) > 0) {
  message("   🔁 Reprise des fenêtres non convergées...")
  roll_garch <- resume(roll_garch, solver = "gosolnp", solver.control = list(n.restarts = 1))
}

df_garch <- as.data.frame(roll_garch, which = "VaR")

v_col <- grep(paste0("alpha\\(", 100 * alpha_level, "%\\)"), names(df_garch), value = TRUE)

if (length(v_col) == 0) v_col <- grep("^alpha\\(", names(df_garch), value = TRUE)

if (length(v_col) == 0) v_col <- grep("VaR", names(df_garch), value = TRUE)

if (length(v_col) == 0) v_col <- setdiff(names(df_garch), "realized")

if (length(v_col) == 0) {
  stop("❌ Impossible d'extraire la colonne VaR GARCH. Colonnes disponibles : ",
       paste(names(df_garch), collapse = ", "))
}

message("   🔎 Colonne VaR détectée : ", v_col[1])

VaR_garch <- as.numeric(df_garch[[v_col[1]]])

realized <- as.numeric(df_garch$realized)

dates_garch <- as.Date(rownames(df_garch))

keep_idx <- is.finite(VaR_garch) & is.finite(realized)

df_garch_clean <- data.frame(date = dates_garch[keep_idx],
                             VaR_GARCH = VaR_garch[keep_idx],
                             realized = realized[keep_idx])

message("   ✅ VaR GARCH extraite (", nrow(df_garch_clean), " jours valides)")


message("\n🔄 Calcul des VaR alternatives (rolling, fenêtre = ", window_size, " jours)...")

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

idx_match <- match(df_garch_clean$date, dates_all)

df_comp <- data.frame(
  date = df_garch_clean$date,
  realized = df_garch_clean$realized,
  VaR_GARCH = df_garch_clean$VaR_GARCH,
  VaR_Hist = roll_vars$VaR_hist[idx_match],
  VaR_Norm = roll_vars$VaR_norm[idx_match],
  VaR_RM = roll_vars$VaR_rm[idx_match]
) %>%
  filter(complete.cases(.))

message("   ✅ Comparaison finale sur ", nrow(df_comp), " jours")

message("\n📈 Visualisation des VaR")

message("   → Un graphique par méthode, puis comparaison globale")

df_long <- df_comp |>
  pivot_longer(cols = starts_with("VaR_"), names_to = "Méthode", values_to = "VaR") |>
  mutate(Méthode = case_match(
    Méthode,
    "VaR_GARCH" ~ "GARCH-t",
    "VaR_Hist"  ~ "Historique",
    "VaR_Norm"  ~ "Normale",
    "VaR_RM"    ~ "RiskMetrics"
  ))

cols <- c("GARCH-t" = "#F8766D", "Historique" = "#7CAE00",
          "Normale" = "#00BFC4", "RiskMetrics" = "#C77CFF")

methodes <- c("GARCH-t", "Historique", "Normale", "RiskMetrics")

for (m in methodes) {
  message("   📊 ", m)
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

message("   📊 Comparaison toutes méthodes")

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

message("\n🧪 Backtesting des VaR (couverture inconditionnelle et conditionnelle)")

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
      warning("⚠ rugarch::VaRTest échoué pour ", name, ": ", conditionMessage(e))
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
  p_uc <- if (!is.null(vt$uc.LRp)) vt$uc.LRp else NA_real_
  p_cc <- if (!is.null(vt$cc.LRp)) vt$cc.LRp else NA_real_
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

print(back_df, digits = 4)

message("\n⚖️  Fonction de perte (Christoffersen & Pelletier, 2004)")

loss_fn <- function(alpha, actual, VaR) {
  ifelse(actual < VaR, -alpha * actual, (1 - alpha) * actual)
}

df_comp <- df_comp |>
  mutate(
    Loss_GARCH = loss_fn(alpha_level, realized, VaR_GARCH),
    Loss_Hist  = loss_fn(alpha_level, realized, VaR_Hist),
    Loss_Norm  = loss_fn(alpha_level, realized, VaR_Norm),
    Loss_RM    = loss_fn(alpha_level, realized, VaR_RM)
  )

loss_summary <- df_comp |>
  select(starts_with("Loss_")) |>
  summarise(across(everything(), ~ mean(., na.rm = TRUE))) |>
  pivot_longer(everything(), names_to = "Méthode", values_to = "Moyenne_perte") |>
  mutate(Méthode = str_remove(Méthode, "Loss_"))

print(loss_summary)

message("\n\U0001F4BE Sauvegarde des résultats → VaR.RDS")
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

message("   ✅ Résultats, backtests et pertes sauvegardés")

lab <- c(GARCH = "GARCH-t", Hist = "Historique", Norm = "Normale", RM = "RiskMetrics")
best_raw <- loss_summary$Méthode[which.min(loss_summary$Moyenne_perte)]
best_var <- unname(lab[best_raw]); if (is.na(best_var)) best_var <- best_raw

message("🎉 PIPELINE TERMINÉ AVEC SUCCÈS !")

message("   🥇 Méthode VaR la plus performante (perte minimale) : ", best_var)
