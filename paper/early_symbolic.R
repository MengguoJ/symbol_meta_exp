library(metafor)
library(ggplot2)
library(readxl)
library(dplyr)

rm(list=ls())

setwd("/Users/symbol_meta_exp")
df<-read.csvl("raw_data.csv")

# clean data
df <- df[!is.na(df$study), ]

names(df)[names(df) == 'd_Cox'] <- 'es'
names(df)[names(df) == 'Var_d_Cox'] <- 'e_es'
names(df)[names(df) == '...21'] <- 'ratio_'

df$id<-1:dim(df)[1]

df$es <- as.numeric(df$es)
df$e_es <- as.numeric(df$e_es)
df$ratio_ <- as.numeric(df$ratio_)
df$ratio_ <- 1/df$ratio_

# descriptives: N, mean age
## Deduplicate by study + sub-sample, then sum
df %>%
  group_by(study, cluster) %>%
  slice(1) %>%
  ungroup() %>%
  summarise(total_n = sum(pmax(n...28, n...28)))

df %>%
  group_by(study, cluster) %>%
  slice(1) %>%
  ungroup() %>%
  summarise(
    mean_age = mean(`age (mo)`),
    sd_age = sd(`age (mo)`),
    min_age = min(`age (mo)`),
    max_age = max(`age (mo)`)
  )

# main model, omnibus analysis, overall ES
fit <- rma.mv(yi=es,V=e_es,random=~1|study/cluster/id,slab=study,data=df)
summary(fit)
robust(fit, cluster=df$study) 

# moderator = scale
fit1<-rma.mv(yi=es,V=e_es^2,mods=~ratio_,random=~1|study/cluster/id,data=df) 
summary(fit1)
robust(fit1,cluster = df$study)

fit2<-rma.mv(yi=es,V=e_es^2,mods=~log(ratio_),random=~1|study/cluster/id,data=df) 
summary(fit2)
robust(fit2,cluster = df$study)

fit3<-rma.mv(yi=es,V=e_es^2,mods=~ratio_ + I(ratio_^2),random=~1|study/cluster/id,data=df) 
summary(fit3)
robust(fit3,cluster = df$study)

AIC(fit1)
AIC(fit2)
AIC(fit3)

BIC(fit1) 
BIC(fit2)
BIC(fit3)

# variance
fit0 <- rma.mv(yi = es, V = e_es^2, random = ~ 1 | study/cluster/id, data = df)
#(total_null - total_log) / total_null
(sum(fit0$sigma2) - sum(fit2$sigma2)) / sum(fit0$sigma2)

## plot

# Generate a smooth sequence of ratio values for the prediction curve
ratio_seq <- seq(min(df$ratio_), max(df$ratio_), length.out = 100)
# Get predicted values
preds <- predict(fit2, newmods = log(ratio_seq))
# Build prediction data frame
pred_df <- data.frame(
  ratio = ratio_seq,
  yi = preds$pred,
  ci_lb = preds$ci.lb,
  ci_ub = preds$ci.ub
)
# Plot
ggplot() +
  geom_point(data = df, aes(x = ratio_, y = es), alpha = 0.5, size=3) +
  geom_line(data = pred_df, aes(x = ratio, y = yi)) +
  geom_ribbon(data = pred_df, aes(x = ratio, ymin = ci_lb, ymax = ci_ub),
              alpha = 0.2) +
  labs(x = "Scale Similarity (1 / Scale Ratio)", y = "Effect Size", size=2) +
  theme_minimal()

ggplot() +
  geom_point(data = df, aes(x = ratio_, y = es, size = 1 / e_es^2),
             alpha = 0.5, color = "grey30") +
  geom_ribbon(data = pred_df, aes(x = ratio, ymin = ci_lb, ymax = ci_ub),
              alpha = 0.2, fill = "grey70") +
  geom_line(data = pred_df, aes(x = ratio, y = yi),
            linewidth = 0.8) +
  scale_size_continuous(guide = "none", range = c(2,6)) +
  labs(x = "Scale Similarity", y = "Effect Size") +
  theme_minimal(base_size = 12) +
  theme(panel.grid.minor = element_blank())


# moderator = age
df$`age (mo)` <- as.numeric(df$`age (mo)`)

fit1<-rma.mv(yi=es,V=e_es^2,mods=~`age (mo)`,random=~1|study/cluster/id,data=df) 
summary(fit1)
robust(fit1,cluster = df$study)

fit2<-rma.mv(yi=es,V=e_es^2,mods=~log(`age (mo)`),random=~1|study/cluster/id,data=df) 
summary(fit2)
robust(fit2,cluster = df$study)

fit3<-rma.mv(yi=es,V=e_es^2,mods=~`age (mo)` + I(`age (mo)`^2),random=~1|study/cluster/id,data=df) 
summary(fit3)
robust(fit3,cluster = df$study)

AIC(fit1) 
AIC(fit2) 
AIC(fit3)

BIC(fit1) 
BIC(fit2)
BIC(fit3)

# variance
fit0 <- rma.mv(yi = es, V = e_es^2, random = ~ 1 | study/cluster/id, data = df)
#(total_null - total_log) / total_null
(sum(fit0$sigma2) - sum(fit2$sigma2)) / sum(fit0$sigma2)

# ratio + age
fit <- rma.mv(yi = es, V = e_es^2,
                  mods = ~ log(ratio_)  + `age (mo)`,
                  random = ~ 1 | study/cluster/id,
                  data = df)
summary(fit)
robust(fit,cluster = df$study)

# variance
fit0 <- rma.mv(yi = es, V = e_es^2, random = ~ 1 | study/cluster/id, data = df)
#(total_null - total_log) / total_null
(sum(fit0$sigma2) - sum(fit$sigma2)) / sum(fit0$sigma2)

# ratio x age
fit_int <- rma.mv(yi = es, V = e_es^2,
                  mods = ~ log(ratio_) * `age (mo)`,
                  #mods = ~ ratio_ * `age (mo)`,
                  random = ~ 1 | study/cluster/id,
                  data = df)
summary(fit_int)
robust(fit_int,cluster = df$study)

# variance
fit0 <- rma.mv(yi = es, V = e_es^2, random = ~ 1 | study/cluster/id, data = df)
#(total_null - total_log) / total_null
(sum(fit0$sigma2) - sum(fit_int$sigma2)) / sum(fit0$sigma2)

## plot
# Create age group and scale similarity for plotting
df <- df %>%
  mutate(
    age_group = cut(`age (mo)`,
                    breaks = c(-Inf, 33.9, 37, Inf),
                    labels = c("Under 34 months",
                               "34–37 months",
                               "Over 37 months")),
    scale_sim = ratio_
  )
# Fit the full interaction model
fit_int <- rma.mv(yi = es, V = e_es^2,
                  mods = ~ log(ratio_) * `age (mo)`,
                  random = ~ 1 | study/cluster/id,
                  data = df)
# Generate predicted lines per age group using the full model
pred_lines <- lapply(split(df, df$age_group), function(d) {
  rep_age <- median(d$`age (mo)`, na.rm = TRUE)
  new_ratio <- seq(min(df$ratio_, na.rm = TRUE),
                   max(df$ratio_, na.rm = TRUE),
                   length.out = 100)
  newmods <- cbind(log(new_ratio), rep_age, log(new_ratio) * rep_age)
  preds <- predict(fit_int, newmods = newmods)
  
  data.frame(
    scale_sim = new_ratio,
    pred = preds$pred,
    ci_lb = preds$ci.lb,
    ci_ub = preds$ci.ub,
    age_group = unique(d$age_group)
  )
}) %>% bind_rows()
# Plot
ggplot(df, aes(x = scale_sim, y = es)) +
  geom_point(aes(size = 1 / e_es^2), alpha = 0.5, color = "grey30") +
  geom_ribbon(data = pred_lines,
              aes(x = scale_sim, y = pred, ymin = ci_lb, ymax = ci_ub),
              fill = "grey70", alpha = 0.3, inherit.aes = FALSE) +
  geom_line(data = pred_lines,
            aes(x = scale_sim, y = pred),
            linewidth = 0.8, inherit.aes = FALSE) +
  facet_wrap(~ age_group, nrow = 1) +
  scale_size_continuous(guide = "none") +
  labs(
    x = "Scale Similarity",
    y = "Effect Size"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    strip.text = element_text(face = "bold", size = 11),
    panel.grid.minor = element_blank()
  )


# Define three age groups based on DeLoache's 34-36 month transition
df$age_group <- cut(df$`age (mo)`, 
                    breaks = c(-Inf, 33.9, 37, Inf),
                    labels = c("pre", "transitional", "post"))

# Check how many effect sizes fall in each group
table(df$age_group)

# Run the model for each age group separately
fit_pre <- rma.mv(yi = es, V = e_es^2,
                  mods = ~ log(ratio_),
                  #mods = ~ ratio_,
                  random = ~ 1 | study/cluster/id,
                  data = subset(df, age_group == "pre"))

fit_trans <- rma.mv(yi = es, V = e_es^2,
                    mods = ~ log(ratio_),
                    #mods = ~ ratio_,
                    random = ~ 1 | study/cluster/id,
                    data = subset(df, age_group == "transitional"))

fit_post <- rma.mv(yi = es, V = e_es^2,
                   mods = ~ log(ratio_),
                   #mods = ~ ratio_,
                   random = ~ 1 | study/cluster/id,
                   data = subset(df, age_group == "post"))

# Check results with robust SEs
robust(fit_pre, cluster = subset(df, age_group == "pre")$study)
robust(fit_trans, cluster = subset(df, age_group == "transitional")$study)
robust(fit_post, cluster = subset(df, age_group == "post")$study)


# ============================================================
# PUBLICATION BIAS TESTS FOR THREE-LEVEL rma.mv MODEL
# ============================================================

# --- 1. FUNNEL PLOT ---
# Use the rma.mv residuals directly
funnel(fit, main = "Funnel Plot", xlab = expression("Effect Size (" * italic(d) * ")"))

# --- 2. EGGER'S REGRESSION TEST ---
# Egger's test isn't built-in for rma.mv
# Workaround: add SE (or precision) as a moderator
# SE = sqrt(variance)
df$se <- sqrt(df$e_es)

fit_egger <- rma.mv(yi = es, V = e_es,
                    mods = ~ se,
                    random = ~ 1 | study/cluster/id,
                    data = df)
robust(fit_egger, cluster = df$study)
# If the slope for SE is significant, that suggests asymmetry

# Alternative: use precision (1/SE) as moderator
df$precision <- 1/df$se

fit_egger2 <- rma.mv(yi = es, V = e_es,
                     mods = ~ precision,
                     random = ~ 1 | study/cluster/id,
                     data = df)
robust(fit_egger2, cluster = df$study)

# --- 3. TRIM-AND-FILL ---
# Trim-and-fill requires a standard rma object
# Fit a simple random-effects model for this purpose
fit_simple <- rma(yi = es, vi = e_es, data = df, method = "REML")

# Run trim-and-fill
tf <- trimfill(fit_simple)
summary(tf)
funnel(tf, main = "Trim-and-Fill Funnel Plot", xlab = expression("Effect Size (" * italic(d) * ")"))

# --- 4. FAIL-SAFE N (Rosenthal's method) ---
fsn(x = df$es, vi = df$e_es, type = "Rosenthal")

# --- 5. P-CURVE OR P-UNIFORM (optional, more advanced)
# These are less standard but increasingly requested
# If needed, can implement separately

# Leave-one-out for rma.mv
results <- data.frame(i = 1:nrow(df), estimate = NA, ci.lb = NA, ci.ub = NA, pval = NA)

for (i in 1:nrow(df)) {
  fit_i <- rma.mv(yi = es, V = e_es,
                  random = ~1 | study/cluster/id,
                  data = df[-i, ])
  results$estimate[i] <- coef(fit_i)
  results$ci.lb[i] <- fit_i$ci.lb
  results$ci.ub[i] <- fit_i$ci.ub
  results$pval[i] <- fit_i$pval
}

# Check range of estimates
range(results$estimate)
# All should remain significant
all(results$pval < .05)

# ============================================================
# FOREST FPLOT
# ============================================================

# --- Option 1: Basic forest plot from metafor ---
# This works directly with rma.mv objects
png("forest_plot.png", width = 10, height = 14, units = "in", res = 600)

# no colored outliers 
forest(fit,
       slab = df$study,
       xlab = "Effect Size (d)",
       header = "Study",
       cex = 0.7,
       order = df$study,
       addfit = FALSE,
       ylim = c(-2, nrow(df) + 3))   # extra space at bottom
abline(h = 0.2)
addpoly(-1.14, ci.lb = -1.37, ci.ub = -0.92,
        row = -1, cex = 0.7,
        mlab = "Random-Effects Model")

# colored outliers
# Create color vector
cols <- rep("black", nrow(df))
outlier_idx <- c(43, 44)  # your outlier row numbers
cols[outlier_idx] <- "red"

forest(fit,
       slab = df$study,
       xlab = "Effect Size (d)",
       header = "Study",
       cex = 0.7,
       order = df$study,
       addfit = FALSE,
       colout = cols,
       ylim = c(-2, nrow(df) + 3))
abline(h = 0.2)
addpoly(-1.14, ci.lb = -1.37, ci.ub = -0.92,
        row = -1, cex = 0.7,
        mlab = "Random-Effects Model")

dev.off()

# =============================================================================
# 2. OUTLIER DETECTION
# =============================================================================

# --- 2a. Studentized residuals (manual for rma.mv) ---
# rma.mv doesn't support rstudent() directly, so we compute manually

res_raw   <- residuals(fit)                  # raw residuals
fit_vals  <- fitted(fit)                     # fitted values
hat_vals  <- hatvalues(fit)                  # leverage (hat) values

# Externally studentized residuals
sigma_res <- sqrt(sum(res_raw^2) / (length(res_raw) - fit$p))
z_resid   <- res_raw / (sigma_res * sqrt(1 - hat_vals))

df$z_resid <- as.numeric(z_resid)

# Flag outliers
df$outlier_2 <- abs(df$z_resid) > 2
df$outlier_3 <- abs(df$z_resid) > 3

cat("\n--- Flagged Outliers (|z| > 2) ---\n")
print(df %>% filter(outlier_2) %>% select(study, cluster, id, es, z_resid))

cat("\n--- Flagged Outliers (|z| > 3) ---\n")
print(df %>% filter(outlier_3) %>% select(study, cluster, id, es, z_resid))

# --- 2b. Cook's distance (manual for rma.mv) ---
# Approximate Cook's D via leave-one-out refitting
cat("\n--- Computing Cook's D (leave-one-out, may take a moment) ---\n")

cooksd <- numeric(nrow(df))
beta_full <- as.numeric(coef(fit))
vcov_full <- vcov(fit)

for (i in seq_len(nrow(df))) {
  tryCatch({
    fit_i <- rma.mv(yi = es, V = e_es,
                    random = ~ 1 | study/cluster/id,
                    data = df[-i, ])
    beta_i <- as.numeric(coef(fit_i))
    diff   <- beta_full - beta_i
    cooksd[i] <- as.numeric(t(diff) %*% solve(vcov_full) %*% diff) / fit$p
  }, error = function(e) {
    cooksd[i] <<- NA
    message(paste("  Skipping row", i, "- model did not converge"))
  })
}

df$cooks_d <- cooksd

# Common threshold: 4/n or visual inspection
cooks_thresh <- 4 / nrow(df)
df$influential_cook <- df$cooks_d > cooks_thresh

cat("\n--- Most Influential Studies (Cook's D) ---\n")
print(
  df %>%
    filter(!is.na(cooks_d)) %>%
    arrange(desc(cooks_d)) %>%
    slice_head(n = 10) %>%
    select(study, cluster, id, es, cooks_d, influential_cook)
)


# =============================================================================
# 3. OUTLIER HANDLING STRATEGIES
# =============================================================================

# --- 3a. Sensitivity: refit without outliers (|z| > 3) ---
df_no_outliers <- df %>% filter(!outlier_3)

fit_clean <- rma.mv(yi = es, V = e_es,
                    random = ~ 1 | study/cluster/id,
                    slab = study, data = df_no_outliers)

cat("\n--- Full Model ---\n")
print(coef(summary(fit)))
cat("k =", fit$k, "\n")

cat("\n--- Without Outliers (|z| > 3) ---\n")
print(coef(summary(fit_clean)))
cat("k =", fit_clean$k, " (removed", fit$k - fit_clean$k, "effect sizes)\n")

# Also with robust SEs
cat("\n--- Without Outliers + Robust SEs ---\n")
print(coef(summary(robust(fit_clean, cluster = df_no_outliers$study))))

# --- 3b. Sensitivity: refit without outliers (|z| > 2) ---
df_no_outliers2 <- df %>% filter(!outlier_2)

fit_clean2 <- rma.mv(yi = es, V = e_es,
                     random = ~ 1 | study/cluster/id,
                     slab = study, data = df_no_outliers2)

cat("\n--- Without Outliers (|z| > 2) ---\n")
print(coef(summary(fit_clean2)))
cat("k =", fit_clean2$k, " (removed", fit$k - fit_clean2$k, "effect sizes)\n")

# --- 3c. Winsorizing effect sizes ---
winsorize_es <- function(x, lower = 0.05, upper = 0.95) {
  bounds <- quantile(x, probs = c(lower, upper), na.rm = TRUE)
  pmin(pmax(x, bounds[1]), bounds[2])
}

df$es_winsor <- winsorize_es(df$es)

fit_winsor <- rma.mv(yi = es_winsor, V = e_es,
                     random = ~ 1 | study/cluster/id,
                     slab = study, data = df)

cat("\n--- Winsorized Model (5th/95th percentile) ---\n")
print(coef(summary(fit_winsor)))

# --- 3d. Excluding entire influential studies (study-level removal) ---
# Sometimes you want to remove at the study level, not individual ES level
influential_studies <- df %>%
  filter(influential_cook) %>%
  pull(study) %>%
  unique()

cat("\nInfluential studies (Cook's D):", influential_studies, "\n")

if (length(influential_studies) > 0) {
  df_no_inf_studies <- df %>% filter(!(study %in% influential_studies))
  fit_no_inf <- rma.mv(yi = es, V = e_es,
                       random = ~ 1 | study/cluster/id,
                       slab = study, data = df_no_inf_studies)
  cat("\n--- Without Influential Studies ---\n")
  print(coef(summary(fit_no_inf)))
  cat("Removed studies:", influential_studies, "\n")
}


# ============================================================
# SENSITIVITY CHEKC
# ============================================================

# remove outliers
df <- df[-c(43, 44), ]