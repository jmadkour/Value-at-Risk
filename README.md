# Value at Risk — modélisation ARMA-GARCH et backtesting sous R

Code de la séance du **Master Finance, Actuariat et Data Science (FADS)**, Faculté d'Économie et de Gestion de Tétouan — Pr Jaouad Madkour.

On modélise les rendements logarithmiques quotidiens d'une action (choisie dans `setup.R`, par exemple Alphabet, `GOOG`, depuis 2010), puis on estime et on valide sa **Value at Risk à 5 %**.

## Exécution

Ouvrir le projet `VaR.Rproj` dans RStudio, puis lancer :

```r
source("setup.R")
```

`setup.R` fixe les paramètres, charge les paquets et exécute automatiquement les quatre autres scripts dans l'ordre. Chaque étape enregistre ses résultats dans un fichier `.RDS` du dossier du projet (`setup.RDS`, `data.RDS`, `arma.RDS`, `garch.RDS`, `VaR.RDS`) : une fois le pipeline lancé, on peut réexécuter un script seul. Ces fichiers ne sont pas versionnés (voir `.gitignore`).

| Script | Contenu |
|---|---|
| `setup.R` | paramètres (action, période, niveau α, fenêtres glissantes), chargement des paquets, lancement du pipeline |
| `Data.R` | téléchargement Yahoo Finance (cours ajustés), rendements logarithmiques, graphiques, statistiques descriptives interprétées à l'aide de tests (Student pour la moyenne, D'Agostino, Anscombe-Glynn, Jarque-Bera), stationnarité des log-prix et des rendements (ADF, PP, KPSS) |
| `ARMA.R` | identification (ACF, PACF, EACF) ; estimation par maximum de vraisemblance de tous les ARMA(p,q), p, q ≤ 5, avec et sans constante, et choix par AIC, AICc et BIC ; validation des résidus (Ljung-Box, Box-Pierce, ARCH) |
| `GARCH.R` | grille sGARCH / gjrGARCH / eGARCH × lois normale / Student / Student asymétrique, choix par BIC ; interprétation de l'effet de levier ; validation (Ljung-Box sur z et z², ARCH, sign bias d'Engle et Ng) ; volatilité conditionnelle |
| `Value-at-Risk.R` | VaR hors échantillon : GARCH glissant (`ugarchroll`, fenêtre de 1 000 jours, ré-estimation tous les 25 jours), simulation historique, normale et RiskMetrics (fenêtre de 250 jours) ; backtesting (Kupiec, Christoffersen) ; perte quantile et test de Diebold-Mariano |

Pour changer d'action, de période, de niveau de risque ou de fenêtre, modifier les paramètres au début de `setup.R` (`actif`, `start`, `end`, `alpha`, `window`, `window_garch`).

## Paquets

`quantmod`, `ggplot2`, `patchwork`, `tseries`, `psych`, `tidyr`, `stringr`, `forecast`, `FinTS`, `lmtest`, `moments`, `rugarch`, `zoo`, `dplyr`, `tibble`, et `TSA` (pour l'EACF). Ils sont installés au besoin par `pacman`.

## Vidéo

La séance complète est disponible sur la chaîne YouTube [@JaouadMadkour](https://www.youtube.com/@JaouadMadkour), playlist « Value at Risk ».

Cours : <https://jmadkour.org/cours/value-at-risk/>
