library(DHARMa)
library(performance)
library(glmmTMB)
library(dplyr)
library(robustlmm)
library(ggplot2)
#now let's compare the best fitting option so far (t-family vs the robust model)
rm(list=c("model_gaussian","model_gaussian_ar1","model_gaussian_ar1_glmm","model_gaussian_glmm","model_gaussian_robust",
          "model_gaussian_robust", "model_gaussian_robust", "model_t_glmm_full","model_gaussian_glmm_full","model_t_ar1_glmm",
          "simulationOutput","simulationOutput_t","simulationOutput_t_ar1","tbl_beta","vc","fe_best", "fe_ref","compareModels", "display_tbl",
          "model_gaussian_robust","model_t_glmm_full","ref_model","resid_df"))

# 1st fit the t-family no AR vs robust-------------------------------------------------

model_t_glmm_full <- tryCatch(
  glmmTMB(
    EarlyAda ~ Reactive * group * visit + Contextual * group * visit +
      (1 + Reactive + Contextual  | subject),
    data   = dat,
    family = t_family(link = "identity"),
    REML   = TRUE
  ),
  error = function(e) { warning("glmmTMB t failed for ", m, ": ", e$message); NULL }
)
vc <- VarCorr(model_t_glmm_full)
print(vc$cond) #look at cov of random effect
#no issue with convergence

model_gaussian_robust <- tryCatch(
  rlmer(
    EarlyAda ~ Reactive * group * visit + Contextual * group * visit +
      (1 + Reactive + Contextual | subject),
    data   = dat
  ),
  error = function(e) { warning("rlmer failed for ", m, ": ", e$message); NULL }
)
#converged
#display the fit and the cov structure 
summary(model_gaussian_robust)

# Check who are downweighted ----------------------------------------------

## Step 4. APPROACH 2: model_t_glmm_full comparison: Does the robust model substantially down-weight observations
ref_model <- model_t_glmm_full
resid_comp   <- residuals(ref_model)
irls_w <- getME(model_gaussian_robust, "w_e")

resid_df <- tibble(
  fitted_y   = fitted(ref_model),
  resid_comp    = as.numeric(resid_comp),
  irls_weight = as.numeric(irls_w),
  reactive          = dat$Reactive,   
  contextual          = dat$Contextual,
  y           = dat$EarlyAda     
)

## Proportion of observations heavily down-weighted by robust model
n_downweighted <- sum(irls_w < 0.5)
cat("Observations with IRLS weight < 0.5:", n_downweighted,
    "(", round(100 * n_downweighted / nrow(dat), 1), "%)\n")

## Shared colour scale so all three plots are visually comparable
colour_scale <- scale_colour_gradient2(
  low      = "red",
  mid      = "orange",
  high     = "steelblue",
  midpoint = 0.75,
  name     = "IRLS weight\n(red = down-weighted)"
)

## Plot 1: model_t_glmm_fulls vs fitted, coloured by IRLS weight
p1 <- ggplot(resid_df, aes(x = fitted_y, y = resid_comp, colour = irls_weight)) +
  geom_point(alpha = 0.6, size = 1.5) +
  geom_hline(yintercept = 0, colour = "black", linewidth = 0.7) +
  colour_scale +
  labs(
    title    = paste("model_t_glmm_fulls coloured by robust IRLS weights —", m),
    subtitle = "Red points are observations the robust model down-weights",
    x        = "Fitted (robust)",
    y        = paste("redisual of model_t_glmm_full")
  ) +
  theme_bw()

## Plot 2: y vs reactive, coloured by IRLS weight 
p2 <- ggplot(resid_df, aes(x = reactive, y = y, colour = irls_weight)) +
  geom_point(alpha = 0.6, size = 1.5) +
  colour_scale +
  labs(
    x        = "reactive",
    y        = "y"
  ) +
  theme_bw()

## Plot 3: y vs contextual, coloured by IRLS weight
p3 <- ggplot(resid_df, aes(x = contextual, y = y, colour = irls_weight)) +
  geom_point(alpha = 0.6, size = 1.5) +
  colour_scale +
  labs(
    x        = "contextual",
    y        = "y"
  ) +
  theme_bw()
print(p1)
print(p2)
print(p3)
# group figure errored out just show one by one
## Combine into one figure (3 panels side by side)
# combined_plot <- p1 + p2 + p3 +
#   plot_layout(ncol = 3, guides = "collect") &   # requires {patchwork}
#   theme(legend.position = "bottom")
# 
# print(combined_plot)
# ggsave(
#   file.path(resDir, paste0(m, "tmodel_vs_robustgaussian_weights_", ".png")),
#   plot   = combined_plot,
#   width  = 18,   # wider to accommodate 3 panels
#   height = 5
# )

#conclusion: as expected points outside of the linear range is down-weighted, showing the robustalgorithm is working

# check model_t_glmm_fulls and acf -------------------------------------------------
check_model(model_t_glmm_full)
check_model(model_gaussian_robust)

acf(residuals(model_t_glmm_full))
acf(residuals(model_gaussian_robust))

r2(model_t_glmm_full)
r2(model_gaussian_robust)

BIC(model_t_glmm_full)
BIC(model_gaussian_robust)

#conclusion: homoscedasticity see no difference, the robsut model didn't help with residual normality, didn't help with the ACF
#R2 was not fully computable for robust, but marginal R2 was much higher than t-family. BIC not available for robust model.

# check simulated model_t_glmm_full, more fitting for t distribution -------------------------------------------------
# what to look for: checks if a GLM/GLMM model's model_t_glmm_fulls show more (over) or less (under) variance than expected, 
# indicating incorrect distributional assumptions. Look for a p-value < 0.05 (indicating significant 
# dispersion issues) and a ratio of variance/mean > 1 (overdispersion) or < 1 (underdispersion).
# figure looks for the redline should be in the middle ish.
# simulationOutput_t <- simulateResiduals(fittedModel = model_t_glmm_full, plot = F)
# simulation_robust <- simulateResiduals(fittedModel = model_gaussian_robust, plot = F) #cannot be simulated
# testDispersion(simulationOutput_t)
# testDispersion(simulation_robust)
# plot(simulationOutput_t)
# plot(simulation_robust)

#this was not supported for Robust model

# compare coefficient change between t vs gaussian ------------------------
# Extract fixed effects for both models 

get_fe <- function(nm) {
  obj <- model_list[[nm]]
  fe  <- get_fixef(obj$mod, engine = obj$engine)
  if (!is.null(fe)) fe$model <- nm
  fe
}

fe_best <- get_fixef(model_t_glmm_full, engine = "glmmTMB") |>
  mutate(term = gsub("_w\\b", "", term))  # strip _w suffix, e.g. Reactive_w -> Reactive

fe_ref  <- get_fixef(model_gaussian_robust,  engine = "rlmer")

if (is.null(fe_best) || is.null(fe_ref)) {
  warning("Could not extract fixed effects for one or both models.")
} else {
  
  # --- Join on term, compute comparisons ---
  tbl_beta <- fe_best |>
    rename(
      est_best = estimate,
      se_best  = se,
      p_best   = p_value
    ) |>
    left_join(
      fe_ref |> select(term, est_ref = estimate, se_ref = se, p_ref = p_value),
      by = "term"
    ) |>
    mutate(
      pct_change = round((est_best - est_ref) / abs(est_ref) * 100, 2),
      
      sig_ref   = ifelse(!is.na(p_ref),  ifelse(p_ref  < 0.05, "sig", "ns"), NA),
      sig_best  = ifelse(!is.na(p_best), ifelse(p_best < 0.05, "sig", "ns"), NA),
      
      # Only flag rows where significance STATUS changed
      sig_shift = case_when(
        sig_ref == "sig" & sig_best == "ns"  ~ "sig → ns  ⚠",
        sig_ref == "ns"  & sig_best == "sig" ~ "ns → sig  ✓",
        TRUE ~ ""   # stayed sig or stayed ns: leave blank
      ),
      
      # Round for display
      est_ref  = round(est_ref,  4),
      se_ref   = round(se_ref,   4),
      p_ref    = signif(p_ref,   3),
      est_best = round(est_best, 4),
      se_best  = round(se_best,  4),
      p_best   = signif(p_best,  3)
    ) |>
    select(
      term,
      est_ref, se_ref, p_ref,
      est_best, se_best, p_best,
      pct_change, sig_shift
    ) |>
    arrange(term)
  
  # --- Pretty column names for printing ---
  display_tbl <- tbl_beta
  colnames(display_tbl) <- c(
    "Term",
    paste0("Beta (", "model_gaussian_robust",  ")"),
    paste0("SE (",   "model_gaussian_robust",  ")"),
    paste0("p (",    "model_gaussian_robust",  ")"),
    paste0("Beta (", "model_t_glmm_full", ")"),
    paste0("SE (",   "model_t_glmm_full", ")"),
    paste0("p (",    "model_t_glmm_full", ")"),
    "% Change",
    "Sig Shift"
  )
  
  cat("\n", strrep("=", 70), "\n")
  cat(sprintf("  BETA COMPARISON  |   %s  vs  %s\n", "model_gaussian_robust", "model_t_glmm_full"))
  cat(strrep("=", 70), "\n")
  print(display_tbl, row.names = FALSE)
  cat(strrep("-", 70), "\n")
  cat("  Sig Shift legend:  sig → ns  ⚠  = lost significance\n")
  cat("                     ns → sig  ✓  = gained significance\n")
  cat("                     (blank)       = no change in significance\n")
  cat(strrep("=", 70), "\n")
}

n_diverge <- sum(abs(tbl_beta$pct_change) > 10, na.rm = TRUE)
if (n_diverge > 0) {
  cat("  WARNING:", n_diverge,
      "coefficient(s) differ by > 10% — outliers may be influential\n")
} else {
  cat("  Coefficients agree within 10% — Gaussian model likely reliable\n")
}

n_diverge <- sum((tbl_beta$pct_change) <0, na.rm = TRUE)
if (n_diverge > 0) {
  cat("  WARNING:", n_diverge,
      "coefficient(s) sign changed — outliers may be influential\n")
} else {
  cat("  Coefficients had no sign chang\n")
}

## Overall Conclusion: No need to run robust, doesn't seem to help.
#robust showed no change in diagnostics, no AIC, and higher R2 (though this might be R2 is not correct for t-family)
# the coefficient change between t-family and gaussian was >10% in 7/12 coefficients, 5 changed signs, 2 changed pvalues from significant to ns.
#The two models cannot be treated as equals, and t-family may be slightly better.
