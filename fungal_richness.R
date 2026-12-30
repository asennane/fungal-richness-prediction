# Predicting fungal richness (Chao1F) from environmental covariates
# Author: Imad Asennane
#
# English version of the R code in the appendix of the original French report.
# The statistical steps are unchanged; names, comments and figure labels were translated.
#
# Input : devoir2026.csv (50 samples, 40 columns; course data, not distributed here)
#         municipality_climate.csv (1991-2020 climate means, provided)
# Output: figures/*.pdf, rmse_results.csv, selection_frequencies.csv, results.RData
#
# Usage : Rscript fungal_richness.R

library(glmnet)    # ridge and lasso
library(pls)       # PCR and PLS
library(corrplot)  # correlation map

# 1. Data ----------------------------------------------------------------------

d <- read.csv2("devoir2026.csv", dec = ".")
dir.create("figures", showWarnings = FALSE)
set.seed(2026)

dim(d)
sum(is.na(d))
length(unique(d$Municipality))

# 2. Climate variables ---------------------------------------------------------
# Source: Open-Meteo Historical Weather API, ERA5 reanalysis (ECMWF), 0.25 degree
# grid, 1991-2020, taken at the centre of each municipality.
#   T_mean  : mean of daily temperatures (deg C)
#   P_annual: mean annual precipitation (mm/year) = daily mean x 365.25

clim <- read.csv("municipality_climate.csv", sep = ";")

# Set to TRUE to download the values again (needs internet, takes a few minutes)
download_climate <- FALSE
if (download_climate) {
  library(jsonlite)
  for (i in seq_len(nrow(clim))) {
    url <- paste0("https://archive-api.open-meteo.com/v1/archive?",
                  "latitude=", clim$lat[i], "&longitude=", clim$lon[i],
                  "&start_date=1991-01-01&end_date=2020-12-31",
                  "&daily=temperature_2m_mean,precipitation_sum",
                  "&models=era5&timezone=Europe%2FParis")
    z <- fromJSON(url)$daily
    clim$T_mean[i]   <- mean(z$temperature_2m_mean, na.rm = TRUE)
    clim$P_annual[i] <- mean(z$precipitation_sum, na.rm = TRUE) * 365.25
    cat(clim$Municipality[i], ":", length(z$time), "days\n")  # 10958 days expected
    Sys.sleep(10)  # the free API limits the number of requests per minute
  }
}

d <- merge(d, clim[, c("Municipality", "T_mean", "P_annual")], by = "Municipality")
summary(d[, c("T_mean", "P_annual")])

# Neighbouring municipalities can fall in the same ERA5 grid cell
clim[order(clim$T_mean), c("Municipality", "T_mean", "P_annual")]
length(unique(clim$P_annual))

# Do the climate variables add information to the existing covariates?
env_vars <- c("AER_AI_mean", "HCHO_mean", "LS_PC1", "LS_PC2", "NO2_mean",
              "SO2_mean", "SOC_0_5cm_pct", "asp_cos", "asp_sin", "built",
              "crops", "curv", "curv_plan", "curv_prof", "dist_river_m",
              "dist_sea", "dist_urban", "elevation_m", "flow_acc_log",
              "flow_dir_cos", "flow_dir_sin", "flow_len", "pH_0_5cm",
              "slope_pct", "trees", "wind_speed_10m")
r_clim <- cor(d[, c("T_mean", "P_annual")], d[, env_vars])
round(t(r_clim), 2)
cor(d$T_mean, d$P_annual)

# 3. Transformation of the response --------------------------------------------
# Compare Chao1F and log(Chao1F): skewness, normality and variance of the
# residuals of the reference model Chao1F ~ Water.

y_raw <- d$Chao1F
y_log <- log(d$Chao1F)
summary(y_raw)
tapply(y_raw, d$Water, median)  # 0 = terrestrial, 1 = aquatic

skewness <- function(v) mean((v - mean(v))^3) / sd(v)^3
c(raw = skewness(y_raw), log = skewness(y_log))

m_raw <- lm(y_raw ~ Water, data = d)
m_log <- lm(y_log ~ Water, data = d)
c(raw = shapiro.test(resid(m_raw))$p.value,
  log = shapiro.test(resid(m_log))$p.value)
tapply(resid(m_raw), d$Water, sd)
tapply(resid(m_log), d$Water, sd)

habitats <- c("Terrestrial", "Aquatic")

pdf("figures/fig1_response.pdf", width = 9, height = 6)
par(mfrow = c(2, 3))
hist(y_raw, main = "Chao1F", xlab = "Chao1F", col = "grey80")
boxplot(y_raw ~ d$Water, names = habitats, main = "Chao1F by habitat",
        xlab = "", ylab = "Chao1F")
qqnorm(resid(m_raw), main = "Residual QQ plot (raw)"); qqline(resid(m_raw))
hist(y_log, main = "log(Chao1F)", xlab = "log(Chao1F)", col = "grey80")
boxplot(y_log ~ d$Water, names = habitats, main = "log(Chao1F) by habitat",
        xlab = "", ylab = "log(Chao1F)")
qqnorm(resid(m_log), main = "Residual QQ plot (log)"); qqline(resid(m_log))
dev.off()

# The log reduces skewness and gives similar residual variance in both habitats
d$y <- y_log

# 4. Descriptive analysis ------------------------------------------------------

table(d$Water)
vars_x <- c(env_vars, "T_mean", "P_annual")  # the 28 quantitative variables
X_all <- as.matrix(d[, vars_x])
length(vars_x)
nrow(unique(d[, env_vars]))  # number of distinct sites (identical covariates)

r_y <- sort(cor(X_all, d$y)[, 1])
round(r_y, 2)

pdf("figures/fig2_water.pdf", width = 4, height = 4)
barplot(table(factor(d$Water, labels = habitats)),
        col = c("tan", "steelblue"), main = "Samples per habitat")
dev.off()

pdf("figures/fig3_scatter.pdf", width = 10, height = 6)
par(mfrow = c(2, 4))
top8 <- names(sort(abs(r_y), decreasing = TRUE))[1:8]
for (v in top8) {
  plot(d[[v]], d$y, col = ifelse(d$Water == 1, "steelblue", "tan"), pch = 19,
       xlab = v, ylab = "log(Chao1F)", main = v)
}
dev.off()

pdf("figures/fig4_correlations.pdf", width = 9, height = 9)
corrplot(cor(X_all), method = "color", order = "hclust", tl.cex = 0.7,
         tl.col = "black")
dev.off()

# Strongly correlated pairs of predictors
R <- cor(X_all)
R[upper.tri(R, diag = TRUE)] <- NA
strong <- which(abs(R) > 0.8, arr.ind = TRUE)
data.frame(v1 = rownames(R)[strong[, 1]], v2 = colnames(R)[strong[, 2]],
           r = round(R[strong], 2))

# Most skewed predictors, and the samples behind the largest values
round(sort(apply(X_all, 2, skewness), decreasing = TRUE)[1:8], 1)
for (v in c("elevation_m", "dist_urban", "wind_speed_10m", "crops")) {
  print(head(d[order(-d[[v]]), c("Municipality", "Water", v)], 4))
}

# 5. Fit every method on one training/test split -------------------------------
# Water is forced into every model:
#   - stepwise: Water is in the starting model and in the smallest allowed model
#   - ridge and lasso: Water is not penalised (penalty.factor = 0)
#   - PCR and PLS: the effect of Water is removed from y and from each X, the
#     method runs on the residuals, and the Water effect is added back
# Everything is estimated on the training set only. Tuning uses 5-fold
# cross-validation with the same folds for all methods.
# "Selected" variables: non-zero coefficients for stepwise and lasso, the k_top
# largest standardised coefficients for ridge, PCR and PLS.

k_top <- 5

fit_all <- function(train, test) {
  n <- nrow(train)
  folds <- sample(rep(1:5, length.out = n))
  Xtr <- as.matrix(train[, vars_x]); Xte <- as.matrix(test[, vars_x])
  pred <- list(); sel <- list()

  # Null model and Water-only model
  pred$Null  <- rep(mean(train$y), nrow(test))
  m_w <- lm(y ~ Water, data = train)
  pred$Water <- predict(m_w, test)

  # Forward stepwise selection (BIC)
  upper <- as.formula(paste("y ~ Water +", paste(vars_x, collapse = " + ")))
  m_step <- step(m_w, scope = list(lower = ~Water, upper = upper),
                 direction = "forward", k = log(n), trace = 0)
  pred$Stepwise <- predict(m_step, test)
  sel$Stepwise <- setdiff(attr(terms(m_step), "term.labels"), "Water")

  # Ridge (alpha = 0) and lasso (alpha = 1), Water not penalised
  Ztr <- cbind(Water = train$Water, Xtr); Zte <- cbind(Water = test$Water, Xte)
  pf <- c(0, rep(1, length(vars_x)))
  sd_x <- apply(Xtr, 2, sd)
  for (a in c(0, 1)) {
    cv <- cv.glmnet(Ztr, train$y, alpha = a, penalty.factor = pf, foldid = folds)
    name <- ifelse(a == 0, "Ridge", "Lasso")
    for (s in c("lambda.min", "lambda.1se")) {
      lab <- paste0(name, ifelse(s == "lambda.min", "_min", "_1se"))
      pred[[lab]] <- as.numeric(predict(cv, Zte, s = s))
      b <- coef(cv, s = s)[vars_x, 1]
      if (a == 1) {
        sel[[lab]] <- names(b)[b != 0]
      } else {
        sel[[lab]] <- names(sort(abs(b * sd_x), decreasing = TRUE))[1:k_top]
      }
    }
  }

  # PCR and PLS on the residuals after removing the effect of Water
  ry   <- resid(m_w)
  mX   <- lm(Xtr ~ train$Water)  # one regression per column
  rX   <- resid(mX)
  rXte <- Xte - cbind(1, test$Water) %*% coef(mX)
  mu <- colMeans(rX); s_r <- apply(rX, 2, sd)  # training-set standardisation
  rX   <- scale(rX, mu, s_r)
  rXte <- scale(rXte, mu, s_r)
  dat <- data.frame(ry = ry); dat$rX <- rX
  segs <- split(1:n, folds)
  for (meth in c("PCR", "PLS")) {
    f <- if (meth == "PCR") pcr else plsr
    m <- f(ry ~ rX, data = dat, ncomp = 10, validation = "CV", segments = segs)
    nc <- which.min(RMSEP(m, estimate = "CV")$val[1, 1, ]) - 1  # 0 is possible
    if (nc == 0) {
      pred[[meth]] <- pred$Water
      sel[[meth]] <- character(0)
    } else {
      p_res <- predict(m, newdata = data.frame(rX = I(rXte)), ncomp = nc)
      pred[[meth]] <- pred$Water + as.numeric(p_res)
      b <- coef(m, ncomp = nc)[, 1, 1]
      names(b) <- vars_x
      sel[[meth]] <- names(sort(abs(b), decreasing = TRUE))[1:k_top]
    }
  }
  list(pred = pred, sel = sel)
}

# 6. Validation over 200 random splits -----------------------------------------
# Each split holds out one aquatic and one terrestrial sample; the other 48 are
# used for training. Several samples share a site (same covariates), so a test
# sample can have its twin in the training set and the RMSE is optimistic for
# sites that have never been seen.

B <- 200
id_aq <- which(d$Water == 1); id_te <- which(d$Water == 0)
methods <- c("Null", "Water", "Stepwise", "Ridge_min", "Ridge_1se",
             "Lasso_min", "Lasso_1se", "PCR", "PLS")
rmse     <- matrix(NA, B, length(methods), dimnames = list(NULL, methods))
rmse_raw <- rmse
freq <- matrix(0, length(vars_x), 7, dimnames = list(vars_x, methods[-(1:2)]))

for (b in 1:B) {
  test_id <- c(sample(id_aq, 1), sample(id_te, 1))
  res <- fit_all(d[-test_id, ], d[test_id, ])
  yt <- d$y[test_id]
  for (m in methods) {
    rmse[b, m]     <- sqrt(mean((yt - res$pred[[m]])^2))
    rmse_raw[b, m] <- sqrt(mean((exp(yt) - exp(res$pred[[m]]))^2))
  }
  for (m in colnames(freq)) freq[res$sel[[m]], m] <- freq[res$sel[[m]], m] + 1
}
freq <- freq / B

# 7. Predictive accuracy -------------------------------------------------------

tab <- data.frame(
  RMSE_mean_log           = colMeans(rmse),
  RMSE_median_log         = apply(rmse, 2, median),
  RMSE_mean_raw           = colMeans(rmse_raw),
  Gain_vs_Water           = colMeans(rmse[, "Water"] - rmse),  # > 0: better than Water
  Share_better_than_Water = colMeans(rmse < rmse[, "Water"]))
round(tab, 3)
write.csv(round(tab, 3), "rmse_results.csv")

# Paired comparison with Water alone. The 200 splits reuse the same 50 samples
# and are not independent, so these p-values are only indicative.
p_val <- sapply(methods[-(1:2)], function(m)
  wilcox.test(rmse[, m], rmse[, "Water"], paired = TRUE)$p.value)
signif(p_val, 3)

quantile(rmse[, "Lasso_min"], c(0.1, 0.9))
cor(rmse[, "Water"], rmse[, "Lasso_min"])

pdf("figures/fig5_rmse.pdf", width = 6, height = 5)
par(mar = c(8, 4, 2, 1))
boxplot(rmse, las = 2, col = "grey85", ylab = "RMSE (log scale)",
        main = "RMSE over 200 splits")
points(colMeans(rmse), pch = 18, col = "red", cex = 1.5)
dev.off()

pdf("figures/fig6_rmse_diff.pdf", width = 6, height = 5)
par(mar = c(8, 4, 2, 1))
boxplot(rmse[, -(1:2)] - rmse[, "Water"], las = 2, col = "grey85",
        ylab = "RMSE(method) - RMSE(Water)", main = "Difference with Water alone")
abline(h = 0, col = "red", lty = 2)
dev.off()

# 8. Selection stability -------------------------------------------------------

round(freq[order(-rowMeans(freq)), ], 2)
write.csv(round(freq, 3), "selection_frequencies.csv")
round(colSums(freq), 1)  # mean number of selected variables per method
freq[c("T_mean", "P_annual"), ]

pdf("figures/fig7_frequencies.pdf", width = 8, height = 9)
ord <- order(rowMeans(freq))
par(mar = c(8, 9, 2, 5))
image(t(freq[ord, ]), axes = FALSE, col = hcl.colors(20, "Blues", rev = TRUE),
      main = "Selection frequency (200 splits)")
axis(1, at = seq(0, 1, length.out = ncol(freq)), labels = colnames(freq),
     las = 2, cex.axis = 0.8)
axis(2, at = seq(0, 1, length.out = nrow(freq)), labels = rownames(freq)[ord],
     las = 1, cex.axis = 0.7)
dev.off()

# 9. Important variables and partial effects -----------------------------------
# Lasso (1se rule) on all the data, then a linear model with Water and the three
# variables chosen most often by stepwise and lasso. The variables were chosen on
# the same data, so the p-values of the final model are optimistic.

Z <- cbind(Water = d$Water, X_all)
cv_all <- cv.glmnet(Z, d$y, alpha = 1, penalty.factor = c(0, rep(1, 28)), nfolds = 5)
b_all <- coef(cv_all, s = "lambda.1se")[, 1]
round(b_all[b_all != 0], 4)

key_vars <- names(sort(rowMeans(freq[, c("Stepwise", "Lasso_min", "Lasso_1se")]),
                       decreasing = TRUE))[1:3]
key_vars
m_final <- lm(as.formula(paste("y ~ Water +", paste(key_vars, collapse = " + "))),
              data = d)
summary(m_final)

# Multiplicative effects on Chao1F. The report used slope_pct, LS_PC2 and NO2_mean;
# only variables present in the final model are shown.
b <- coef(m_final)
steps <- c(Water = 1, slope_pct = 10, LS_PC2 = 0.1, NO2_mean = 1e-6)
steps <- steps[names(steps) %in% names(b)]
round(exp(steps * b[names(steps)]), 2)

# Sites with the steepest slopes
head(d[order(-d$slope_pct), c("Municipality", "Water", "slope_pct", "Chao1F")], 8)

# Partial effects: one variable moves, the others stay at their median
pdf("figures/fig8_effects.pdf", width = 10, height = 4)
par(mfrow = c(1, 3))
for (v in key_vars) {
  grid_v <- seq(min(d[[v]]), max(d[[v]]), length.out = 50)
  plot(d[[v]], d$Chao1F, pch = 19, col = ifelse(d$Water == 1, "steelblue", "tan"),
       xlab = v, ylab = "Chao1F", main = paste("Partial effect of", v))
  for (w in 0:1) {
    nd <- as.data.frame(lapply(d[, key_vars], function(z) rep(median(z), 50)))
    nd[[v]] <- grid_v; nd$Water <- w
    lines(grid_v, exp(predict(m_final, nd)), lwd = 2,
          col = ifelse(w == 1, "steelblue", "tan"))
  }
  legend("topright", habitats, col = c("tan", "steelblue"), lwd = 2, bty = "n")
}
dev.off()
save(rmse, rmse_raw, freq, tab, clim, file = "results.RData")

# 10. Regularisation paths -----------------------------------------------------
# Coefficients as the penalty lambda decreases (-log(lambda) increases),
# multiplied by the standard deviation of each variable to be comparable. Water
# is not penalised: it is always in the model and is not drawn.

fit_lasso <- cv_all$glmnet.fit
cv_ridge  <- cv.glmnet(Z, d$y, alpha = 0, penalty.factor = c(0, rep(1, 28)), nfolds = 5)
fit_ridge <- cv_ridge$glmnet.fit
sd_all <- apply(X_all, 2, sd)
B_lasso <- as.matrix(fit_lasso$beta[vars_x, ]) * sd_all
B_ridge <- as.matrix(fit_ridge$beta[vars_x, ]) * sd_all

# Order of entry in the lasso: first -log(lambda) with a non-zero coefficient
entry <- apply(B_lasso, 1, function(b) {
  k <- which(b != 0)
  if (length(k) == 0) NA else -log(fit_lasso$lambda[min(k)])
})
round(sort(entry), 2)

c(lasso_min = -log(cv_all$lambda.min), lasso_1se = -log(cv_all$lambda.1se))
c(ridge_min = -log(cv_ridge$lambda.min), ridge_1se = -log(cv_ridge$lambda.1se))

b_min <- coef(cv_all, s = "lambda.min")[vars_x, 1]
b_1se <- coef(cv_all, s = "lambda.1se")[vars_x, 1]
names(b_min)[b_min != 0]
names(b_1se)[b_1se != 0]

# Largest ridge coefficients (lambda.min) next to the lasso (lambda.1se)
k_r <- which.min(abs(fit_ridge$lambda - cv_ridge$lambda.min))
k_l <- which.min(abs(fit_lasso$lambda - cv_all$lambda.1se))
top_ridge <- names(sort(abs(B_ridge[, k_r]), decreasing = TRUE))[1:5]
round(cbind(ridge_min = B_ridge[top_ridge, k_r], lasso_1se = B_lasso[top_ridge, k_l]), 3)

plot_path <- function(B, fit, cv, highlight, title, x_max = Inf) {
  x <- -log(fit$lambda)
  keep <- x <= x_max  # drop the part where the penalty is almost zero
  x <- x[keep]; B <- B[, keep]
  matplot(x, t(B), type = "l", lty = 1, col = "grey75",
          xlim = c(min(x), max(x) + 0.25 * diff(range(x))),
          xlab = expression(-log(lambda)), ylab = "Standardised coefficient",
          main = title)
  colours <- c("red", "blue", "darkgreen", "orange", "purple", "brown")
  # Spread the labels so that they do not overlap
  y_lab <- B[highlight, ncol(B)]
  gap <- 0.06 * diff(range(B))
  o <- order(y_lab)
  for (k in 2:length(o)) {
    y_lab[o[k]] <- max(y_lab[o[k]], y_lab[o[k - 1]] + gap)
  }
  for (j in seq_along(highlight)) {
    lines(x, B[highlight[j], ], col = colours[j], lwd = 2)
    text(max(x), y_lab[j], highlight[j], pos = 4, cex = 0.7, col = colours[j])
  }
  abline(h = 0, col = "grey40")
  abline(v = -log(c(cv$lambda.min, cv$lambda.1se)), lty = 2)
  mtext(c("min", "1se"), side = 3, at = -log(c(cv$lambda.min, cv$lambda.1se)), cex = 0.7)
}

plot_cv <- function(cv, title) {
  x <- -log(cv$lambda)
  plot(x, cv$cvm, pch = 19, cex = 0.6, col = "red", ylim = range(cv$cvlo, cv$cvup),
       xlab = expression(-log(lambda)), ylab = "Squared error (CV)", main = title)
  segments(x, cv$cvlo, x, cv$cvup, col = "grey60")
  abline(v = -log(c(cv$lambda.min, cv$lambda.1se)), lty = 2)
  mtext(c("min", "1se"), side = 3, at = -log(c(cv$lambda.min, cv$lambda.1se)), cex = 0.7)
}

k_lmin <- which.min(abs(fit_lasso$lambda - cv_all$lambda.min))
top_lasso <- names(sort(abs(B_lasso[, k_lmin]), decreasing = TRUE))[1:5]

pdf("figures/fig9_paths.pdf", width = 10, height = 8)
par(mfrow = c(2, 2), mar = c(4.5, 4.5, 3, 1))
plot_path(B_lasso, fit_lasso, cv_all, top_lasso, "Lasso: coefficient path",
          x_max = -log(cv_all$lambda.min) + 2)
plot_cv(cv_all, "Lasso: cross-validation error")
plot_path(B_ridge, fit_ridge, cv_ridge, top_ridge, "Ridge: coefficient path")
plot_cv(cv_ridge, "Ridge: cross-validation error")
dev.off()

sessionInfo()
