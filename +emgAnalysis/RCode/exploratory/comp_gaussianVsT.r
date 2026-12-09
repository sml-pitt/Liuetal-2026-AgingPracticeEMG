library(DHARMa)
library(performance)
library(glmmTMB)
library(dplyr)
rm(list=c("model_gaussian","model_gaussian_ar1","model_gaussian_ar1_glmm","model_gaussian_glmm","model_gaussian_glmm_full"))

# 1st fit the gaussian vs t family model without AR1 -------------------------------------------------
model_gaussian_glmm_full <- tryCatch(
  glmmTMB(
    EarlyAda ~ Reactive * group * visit + Contextual * group * visit +
      (1 + Reactive + Contextual  | subject),
    data   = dat,
    family = gaussian(link = "identity"),
    REML   = TRUE
  ),
  error = function(e) { warning("glmmTMB t failed for ", m, ": ", e$message); NULL }
)
vc <- VarCorr(model_gaussian_glmm_full)
print(vc$cond) #look at cov of random effect
#this did converge and yes the | vs || gives diagonal vs full covaraince matrix
#this leads to the same results as model_gaussian fitted with lme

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
vc <- VarCorr(model_gaussian_glmm_full)
print(vc$cond) #look at cov of random effect
#no issue with convergence

model_t_ar1_glmm <- tryCatch(
  glmmTMB(
    EarlyAda ~ Reactive * group * visit + Contextual * group * visit +
      (1 + Reactive + Contextual  || subject) +
      ar1(time_point + 0 | subject/visit),
    data   = dat,
    family = t_family(link = "identity"),
    REML   = TRUE
  ),
  error = function(e) { warning("glmmTMB t failed for ", m, ": ", e$message); NULL }
)
vc <- VarCorr(model_t_ar1_glmm)
print(vc$cond) #look at cov of random effect
#this will fail to converge, but if simplify the random effect to || (diagnnal only, it converges)

# check residuals and acf -------------------------------------------------
check_model(model_gaussian_glmm_full)
check_model(model_t_glmm_full)
check_model(model_t_ar1_glmm)

acf(residuals(model_gaussian_glmm_full))
acf(residuals(model_t_glmm_full))
acf(residuals(model_t_ar1_glmm))

r2(model_gaussian_glmm_full)
r2(model_t_glmm_full)
r2(model_t_ar1_glmm)

BIC(model_gaussian_glmm_full)
BIC(model_t_glmm_full)
BIC(model_t_ar1_glmm)

#conclusion: t family had lower AIC and BIC (2 folder lower), R2 is much worse in the t family (0.43 vs 0.73)
#no difference in ACF. Fitted vs actual showed similar performance, ok ish in both.
#homoscedasticity no difference, was ok in both. random effect normality is good in both
#t with AR1 also didn't improve ACF, diagnostic very similar to the t-model; aic/bic not available, R2 not available --> didn't converge
#t with AR1 but diagonal random cov only will converge and shows improved BIC. R2 remains not available, 
#this model did have improved ACF, lag1 ACF decreased by ~half. similar plots in check_model.

# check simulated residual, more fitting for t distribution -------------------------------------------------
# what to look for: checks if a GLM/GLMM model's residuals show more (over) or less (under) variance than expected, 
# indicating incorrect distributional assumptions. Look for a p-value < 0.05 (indicating significant 
# dispersion issues) and a ratio of variance/mean > 1 (overdispersion) or < 1 (underdispersion).
# figure looks for the redline should be in the middle ish.
simulationOutput <- simulateResiduals(fittedModel = model_gaussian_glmm_full, plot = F)
simulationOutput_t <- simulateResiduals(fittedModel = model_t_glmm_full, plot = F)
simulationOutput_t_ar1 <- simulateResiduals(fittedModel = model_t_ar1_glmm, plot = F)

testDispersion(simulationOutput)
testDispersion(simulationOutput_t)
testDispersion(simulationOutput_t_ar1)
#dispersion p: t_ar > t_ar diagonal only > t > gaussian (situation better in the t family but both are not significant)

plot(simulationOutput)
plot(simulationOutput_t)
plot(simulationOutput_t_ar1)
#In the t family, KS test still show deviation, but the dots follow the line much better. 
#The residual vs predicted now detects no significant problem using the t family
#t with AR1 showed deviation and residual vs predicted problems (caveat again, model didn't converge)
#t with AR1 but diagonal cov in random effect would converge, but showed deviation KS test, outlier signifciant, residual vs predicted had issues again.

#Overall conclusion, the t-family may help with the residual normality issue, no change in autocorrelation or homoscedasticity
#t-family had lower AIC but also lower R2 though not sure if R2 is valid when using t-family
#t-family with AR1 might help with ACF but created other issues about residuals, and risk convergence problems, so not sure if it's worth it.
# t-family with no AR1 might be wroth trying compared to gaussian.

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

fe_ref  <- get_fixef(model_gaussian_glmm_full,  engine = "glmmTMB")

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
    paste0("Beta (", "model_gaussian_glmm_full",  ")"),
    paste0("SE (",   "model_gaussian_glmm_full",  ")"),
    paste0("p (",    "model_gaussian_glmm_full",  ")"),
    paste0("Beta (", "model_t_glmm_full", ")"),
    paste0("SE (",   "model_t_glmm_full", ")"),
    paste0("p (",    "model_t_glmm_full", ")"),
    "% Change",
    "Sig Shift"
  )
  
  cat("\n", strrep("=", 70), "\n")
  cat(sprintf("  BETA COMPARISON  |   %s  vs  %s\n", "model_gaussian_glmm_full", "model_t_glmm_full"))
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

## Overall Conclusion: t-family made residual normality better, no change in homoscedasticity and ACF.
# t-family had lower Rsquared bu better AIC and BIC.
# the coefficient change between t-family and gaussian was >10% in 10/12 coefficients, 4 changed signs, 2changed pvalues from significant to ns.
#The two models cannot be treated as equals, and t-family may be slightly better.
