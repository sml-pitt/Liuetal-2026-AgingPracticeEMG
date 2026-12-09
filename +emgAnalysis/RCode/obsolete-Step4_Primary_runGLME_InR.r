## ============================================================
# Step 1: LOAD AND PREPARE FULL DATA
## ============================================================

library(tidyverse)
library(nlme)
library(robustlmm)
library(glmmTMB)
library(DHARMa)
library(emmeans)
library(MVN)
# library(ggplot2)
library(patchwork)
library(Matrix)
# library(lmerTest)
library(MuMIn)       # r.squaredGLMM()
library(performance) # r2() for glmmTMB
library(dplyr)
library(tidyr)
library(tibble)
library(heavy)
library(lmtest)
library(car)
## load helper functions
source("exploratory/utils.r")
source("obsolete_robustlmehelper.r")
source("obsolete_make_pdp_combined.r")

resDir <- "/Volumes/Research/Shuqi/YANirsAutomaticityStudy/OAvsYAResults/Group_21YA_21OA/EMGV2_byMuscle/Group0_Ind1/ROutput/"   # <-- change this
dat_all <- read_csv("/Volumes/Research/Shuqi/YANirsAutomaticityStudy/OAvsYAResults/Group_21YA_21OA/EMGV2_byMuscle/Group0_Ind1/ResultData/prepostonly_commonmuscles_data.csv") |>
  mutate(
    subject    = factor(SubID),
    group      = factor(group, levels = c("YA","OA")),
    visit      = factor(visitFormatted, levels = c("Pre","Post")),
    time_point = factor(idxInStride),
    muscle     = factor(muscleNameOnly)
  ) |>
  arrange(muscle, subject, visit, time_point)

muscle_labels <- levels(dat_all$muscle)
cat("Muscles found:", paste(muscle_labels, collapse = ", "), "\n")

# Step1.1 NaN report before removal ---
nan_counts <- dat_all |>
  summarise(across(everything(), ~ sum(is.na(.)))) |>
  pivot_longer(everything(), names_to = "column", values_to = "n_missing") |>
  filter(n_missing > 0)

if (nrow(nan_counts) > 0) {
  cat("Missing values detected:\n")
  print(nan_counts)
} else {
  cat("No missing values found.\n")
}

## --- Flag incomplete subject:visit blocks (AR(1) requires all 12 time points) ---
incomplete_blocks <- dat_all |>
  group_by(muscle, subject, visit) |>
  summarise(
    n_obs          = n(),
    n_miss_EarlyAda   = sum(is.na(EarlyAda)),
    n_miss_Reactive   = sum(is.na(Reactive)),
    n_miss_Contextual = sum(is.na(Contextual)),
    .groups        = "drop"
  ) |>
  filter(n_obs < 12 | n_miss_EarlyAda > 0 | n_miss_Reactive > 0 | n_miss_Contextual > 0)

if (nrow(incomplete_blocks) > 0) {
  cat("\nIncomplete subject:visit blocks (will be removed):\n")
  print(incomplete_blocks)
  cat("Total blocks removed:", nrow(incomplete_blocks), "\n")
}

cat("\nRows before NaN removal:", nrow(dat_all), "\n")
dat_all <- dat_all |>
  anti_join(
    incomplete_blocks |> select(muscle, subject, visit),
    by = c("muscle", "subject", "visit")
  )
cat("\nRows remaining after NaN removal:", nrow(dat_all), "\n")

m <- muscle_labels[c(13)] #9 for vl
cat("Hard code to focus on a single muscle only:", paste(m, collapse = ", "), "\n")

## ============================================================
# Step 2: OUTPUT STORAGE
## ============================================================

results <- setNames(vector("list", length(muscle_labels)), muscle_labels)

## ============================================================
# Step 3: MAIN LOOP — ONE ITERATION PER MUSCLE, fit all the models
## ============================================================

# for (m in muscle_labels) {
  
  # - check data
  cat("\n", strrep("=", 60), "\n")
  cat("  Processing muscle:", m, "\n")
  cat(strrep("=", 60), "\n")
  
  dat <- dat_all |> filter(muscle == m) |> droplevels()
  
  n_obs <- nrow(dat)
  n_sub <- n_distinct(dat$subject)
  cat("  Observations:", n_obs, "| Subjects:", n_sub, "\n")
  
  if (n_obs < 50 || n_sub < 10) {
    warning("Muscle ", m, " has too few observations — skipping.")
    next
  }
  
  # ---- Step 3.x Fitting other simplified models to check if my specification too complex ----
  cat("Fitting with no random effect")
  model_simp_norandom <- glmmTMB(
    EarlyAda ~ Reactive * group * visit + Contextual * group * visit,
    data   = dat,
    family = gaussian(link = "identity"),
    REML   = FALSE
  )
  
  cat("Fitting with diagonal only variance in random effect")
  model_simp_diag <- glmmTMB(
    EarlyAda ~ Reactive * group * visit + Contextual * group * visit + 
      (1 + Reactive + Contextual || subject),
    data   = dat,
    family = gaussian(link = "identity"),
    REML   = FALSE
  )
  
  cat("Fitting with reactive only")
  model_simp_reactOnly <- glmmTMB(
    EarlyAda ~ Reactive * group * visit +
      (1 + Reactive | subject),
    data   = dat,
    family = gaussian(link = "identity"),
    REML   = FALSE
  )
  
  cat("Fitting with no intercept")
  model_simp_nointercept <- glmmTMB(
    EarlyAda ~ -1 + Reactive * group * visit + Contextual * group * visit +
      (-1+Reactive + Contextual | subject),
    data   = dat,
    family = gaussian(link = "identity"),
    REML   = FALSE
  )
  
  #now compare with a complex model
  cat("fitting sinusoidal waveform")
  library(mgcv)
  # Create a combined group_visit factor first
  dat$group_visit <- interaction(dat$group, dat$visit)
  dat$time_point_num <- as.numeric(as.character(dat$time_point))
  print(class(dat$time_point_num)) #check if number format now
  fit_gamm <- bam(
    EarlyAda ~ Reactive*group*visit + Contextual*group*visit +
      s(time_point_num, bs = "cc", k = 12) +  # cyclic spline for sinusoidal structure
      s(time_point_num, by = group_visit, bs = "cc", k = 12) +  # allow waveform to differ
      s(subject, bs = "re") +
      s(subject, Reactive, bs = "re") +
      s(subject, Contextual, bs = "re"),
    data = dat,
    method = "fREML",
    discrete = TRUE
  )

  #fit a complex model with AR
  cat("fitting sinusoidal waveform model with AR1")
  dat$start_of_series <- dat$time_point_num == min(dat$time_point_num)
  fit_gamm_ar <- bam(
    EarlyAda ~ Reactive*group*visit + Contextual*group*visit +
      s(time_point_num, bs = "cc", k = 12) +  # cyclic spline for sinusoidal structure
      s(time_point_num, by = group_visit, bs = "cc", k = 12) +  # allow waveform to differ
      s(subject, bs = "re") +
      s(subject, Reactive, bs = "re") +
      s(subject, Contextual, bs = "re"),
    data = dat,
    method = "fREML",
    discrete = TRUE,
    rho = 0.5,        # starting AR(1) value
    AR.start = dat$start_of_series  # logical TRUE at first timepoint of each series
  )
  #both didn't improve ACF of residual, homoscedasticity show small improvements, but no change in normality of residuals.
  
  # #complex model 2, fit functional forms, this didn't work, need to do more data manipulation to make it work, and 
  # #a simpler version showed no change in residual ACF or normality distribution
  # cat("fitting functional data analyis")
  # library(fda)
  # library(refund)
  # 
  # # Model the waveform as a functional outcome
  # # pffr fits a function-on-scalar regression
  # fit_fda <- pffr(
  #   EarlyAda ~ Reactive*group*visit + Contextual*group*visit,
  #   yind = time_point,
  #   data = dat
  # )
  
  # ---- Step 3.1  Gaussian LME base model via nlme ----
  cat("  Fitting a constant model for F-test later (does any model fitting fits better than just a line)...\n")
  # nlme null — for model_baseLME, model_ar1, model_t_robust
  null_nlme <- glmmTMB(
    EarlyAda ~ 1 + (1 | subject),
    data    = dat,
    REML   = FALSE
  )
  
  cat("  Fitting nlme base model using glmm for easier comparisons...\n")
  model_baseLME_glmm <- glmmTMB(
    EarlyAda ~ Reactive * group * visit + Contextual * group * visit +
      (1 + Reactive + Contextual | subject),
    data   = dat,
    family = gaussian(link = "identity"),
    REML   = FALSE
  )
  #changing the random structure to be diagonal only (1 + Reactive + Contextual || subject) make the anova test sig worse,
  #though the AIC and R2 values are very close.
  
  # # ---- Step 3.2  Gaussian LME + AR(1) via nlme ----
  # cat("  Fitting nlme AR(1)...\n")
  model_ar1 <- tryCatch(
    lme(
      EarlyAda ~ Reactive * group * visit + Contextual * group * visit,
      random      = ~ 1 + Reactive + Contextual | subject,
      correlation = corAR1(form = ~ 1 | subject/visit),
      data        = dat,
      method      = "REML",
      control     = lmeControl(opt = "optim", maxIter = 200, msMaxIter = 200)
    ),
    error = function(e) { warning("nlme failed for ", m, ": ", e$message); NULL }
  )
  #using sLG as an example: this one converges, ACF is worse, ANOVA for model_baseLME was actually better, 
  #homo and normality diagnosis showed no difference. Had lower R2 than model_baseLME_glmm
   
  # #TODO: convergence is harder on this model.
  # model_ar1_gaussian <- glmmTMB(
  #   EarlyAda ~ Reactive * group * visit + Contextual * group * visit +
  #     (1 + Reactive + Contextual | subject) +
  #     ar1(time_point + 0 | subject/visit),
  #   data   = dat,
  #   family = gaussian(link = "identity"),
  #   REML   = TRUE
  # )
  # 
  # # ---- Step 3.3  Robust LME + AR(1) via pre-whitening + rlmer ----
  # #The robust model cannot be directly compared with the other models because AIC cannot be computed.
  # # rlmer null — for model_robust_ar1 Wald F approximation
  cat("  Fitting rlmer (pre-whitened)...\n")
  model_robust_ar1 <- NULL
  if (!is.null(model_ar1)) {
    rho_hat <- tryCatch(
      coef(model_ar1$modelStruct$corStruct, unconstrained = FALSE),
      error = function(e) 0
    )
    cat("    rho =", round(rho_hat, 3), "\n")
    dat_w <- prewhiten_data(dat, rho_hat)

    # Construct psi functions fresh each iteration to avoid
    # "Cannot apply psi2propII multiple times" error
    psi_e <- chgDefaults(smoothPsi, k = 2.28, s = 10)
    psi_b <- chgDefaults(smoothPsi, k = 2.28, s = 10)

    model_robust_ar1 <- tryCatch(
      rlmer(
        EarlyAda_w ~ Reactive_w * group * visit + Contextual_w * group * visit +
          (1 + Reactive_w + Contextual_w | subject),
        data   = dat_w,
        rho.e  = psi_e,
        rho.b  = psi_b,
        method = "DASvar"    # explicit: DAStau only supports blocks ≤ 2
      ),
      error = function(e) { warning("rlmer failed for ", m, ": ", e$message); NULL }
    )
  }
  #this does converge, complains in R2 because some var is 0, conditioanlR2 is NA. marginal R2 slighly higher (0.01) then
  #model_baseLME_glmm, anova was not available for this class.
  #huge improvement in ACF, at lag1 the ACF is gone.
  #homoscedasticity and normality diagnosis showed no difference.
  #downweights only 3 % of the observations.
  
  cat("  Fitting rlmer null model (constant only with pre-whitened data)...\n")
  null_rlmer <- rlmer(
    EarlyAda ~ 1 + (1 | subject),
    data = dat_w   # pre-whitened data, same as model_robust_ar1
  )
  
  # ---- Step 3.4  glmmTMB: t-distribution + AR(1)  [RECOMMENDED] ----
  cat("  Fitting glmmTMB t-family null model...\n")
  # glmmTMB null — for model_t (must match t_family for valid LRT)
  null_tmb <- glmmTMB(
    EarlyAda ~ 1 + (1 | subject),
    data   = dat,
    family = t_family(link = "identity"),
    REML   = FALSE
  )
  
  cat("  Fitting glmmTMB t-family...\n")
  model_t <- tryCatch(
    glmmTMB(
      EarlyAda ~ Reactive * group * visit + Contextual * group * visit +
        (1 + Reactive + Contextual  || subject) +
        ar1(time_point + 0 | subject/visit),
      data   = dat,
      family = t_family(link = "identity"),
      REML   = FALSE
    ),
    error = function(e) { warning("glmmTMB t failed for ", m, ": ", e$message); NULL }
  )
  
  cat("  Fitting glmmTMB t-family with a psecified small nu...\n")
  model_t_fixednu <- tryCatch(
    glmmTMB(
      EarlyAda ~ Reactive * group * visit + Contextual * group * visit +
        (1 + Reactive + Contextual  || subject) +
        ar1(time_point + 0 | subject/visit),
      data   = dat,
      family = t_family(link = "identity", nu = 1),
      REML   = FALSE
    ),
    error = function(e) { warning("glmmTMB t failed for ", m, ": ", e$message); NULL }
  )
  
  # doens't work, and results not comparable with the glmmTMB above
  # fm0 <- heavyLme(EarlyAda ~ Reactive * group,
  #                 random      = ~ 1,
  #                 groups = ~ subject,
  #                 data = dat, family = Student(df = 4))
  # summary(fm0)
  
  # --- Step 3.5. Try fitting a robust LME with t-distribution ----
  cat("  Fitting glmmTMB t-family with robust iterative reweighted least square...\n")
  model_t_robust <- fit_robust_lme(
    dat      = dat,   # <-- replace with your data frame name
    df       = 4,           # t df: try 3, 4, 5 and compare AIC
    max_iter = 30,
    tol      = 1e-6,
    method   = "REML"
  )
  
  ## Inspect results
  summary(model_t_robust)
  intervals(model_t_robust, which = "var-cov")   # AR(1) phi + random effect SDs
  
  ## Fixed effects table
  fixed_ef <- data.frame(
    Estimate = fixef(model_t_robust),
    SE       = sqrt(diag(vcov(model_t_robust)))
  )
  fixed_ef$t_val <- fixed_ef$Estimate / fixed_ef$SE
  print(round(fixed_ef, 4))
  
  ## Diagnostics
  res_final   <- residuals(model_t_robust, type = "pearson")
  w_final     <- model_t_robust$irls_weights
  # w_final     <-  getME(model_robust_ar1, "w_e")
  
  par(mfrow = c(2, 2))
  
  ## 1. Weighted residuals vs fitted
  plot(fitted(model_t_robust), res_final * sqrt(w_final),
       xlab = "Fitted", ylab = "Weighted Pearson Residuals",
       main = "Weighted Residuals vs Fitted", pch = 19, cex = 0.6)
  abline(h = 0, col = "red", lty = 2)
  
  ## 2. QQ plot of raw residuals (expect heavier tails pre-weighting)
  qqnorm(res_final, main = "QQ Plot — Pearson Residuals"); qqline(res_final, col = "red")
  
  ## 3. Weight distribution — low weights = outlying observations
  hist(w_final, breaks = 20, col = "steelblue",
       main = "IRLS Weight Distribution",
       xlab = "Weight (1 = not downweighted)")
  
  # 4. Flagged outliers (w < 0.5 = heavily downweighted)
  outlier_idx <- which(w_final < 0.5)
  #this will by defaeult display some values are red with udnerline, but it appears that they don't mean anything at this level.
  cat("\nObservations downweighted below 0.5:\n")
  print(dat[outlier_idx, c("subject", "visit", "EarlyAda",
                                 "Reactive", "Contextual")])
  
  par(mfrow = c(1, 1))
  
  
  ## ============================================================
  # Step 4: Compare robust vs base model
  ## first print out % difference in the beta values, 
  ## then plot residual vs fitted with colors representing weights
  ## ============================================================
  compareModels <- NULL
  refModelName <- "model_baseLME_glmm"
  eval(parse(text = paste0("ref_model <-", refModelName))) #indexing doesn't work later on to run functions on this model
  best_modelName <- "model_robust_ar1"
  eval(parse(text = paste0("best_model <-", best_modelName))) #indexing doesn't work later on to run functions on this model
  
  robust <- extract_fixef(best_model)
  standard  <- extract_fixef(ref_model)   # or wherever `standard` comes from
  
  # Align on common terms (in case glmmTMB adds/drops any)
  common_terms <- intersect(names(robust), names(standard))
  
  if (!is.null(best_model)) {
    if (!is.null(ref_model)) {
      compareModels <- data.frame(
        term     = names(robust), #common_terms,
        robust   = unname(robust[common_terms]),
        standard = unname(standard[common_terms]),
        row.names = NULL
      ) |>
        mutate(
          abs_diff  = round(abs(robust - standard), 4),
          rel_diff_pct = round(
            100 * abs(robust - standard) / (abs(standard) + 1e-10), 1
          )
        )
      cat("  Robust vs Standard coefficient comparison:\n")
      print(compareModels)

      n_diverge <- sum(compareModels$rel_diff_pct > 10, na.rm = TRUE)
      if (n_diverge > 0) {
        cat("  WARNING:", n_diverge,
            "coefficient(s) differ by > 10% — outliers may be influential\n")
      } else {
        cat("  Coefficients agree within 10% — Gaussian model likely reliable\n")
      }
    }
  }

  ## Step 4. APPROACH 2: Residual comparison: Does the robust model substantially down-weight observations
  ## in the reference model
  resid_comp   <- residuals(ref_model)
  ## irls_w <- getME(model_t_robust, "w_e")
  irls_w <- model_t_robust$irls_weights
  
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
      "(", round(100 * n_downweighted / nrow(dat_w), 1), "%)\n")

  ## Shared colour scale so all three plots are visually comparable
  colour_scale <- scale_colour_gradient2(
    low      = "red",
    mid      = "orange",
    high     = "steelblue",
    midpoint = 0.75,
    name     = "IRLS weight\n(red = down-weighted)"
  )
  
  ## Plot 1: residuals vs fitted, coloured by IRLS weight
  p1 <- ggplot(resid_df, aes(x = fitted_y, y = resid_comp, colour = irls_weight)) +
    geom_point(alpha = 0.6, size = 1.5) +
    geom_hline(yintercept = 0, colour = "black", linewidth = 0.7) +
    colour_scale +
    labs(
      title    = paste(refModelName, "residuals coloured by robust IRLS weights —", m),
      subtitle = "Red points are observations the robust model down-weights",
      x        = "Fitted (model_t)",
      y        = paste("Residual", refModelName)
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
  
  ## Combine into one figure (3 panels side by side)
  combined_plot <- p1 + p2 + p3 +
    plot_layout(ncol = 3, guides = "collect") &   # requires {patchwork}
    theme(legend.position = "bottom")
  
  print(combined_plot)
  
  ggsave(
    file.path(resDir, paste0(m, "robust_vs_",refModelName,"_weights_", ".png")),
    plot   = combined_plot,
    width  = 18,   # wider to accommodate 3 panels
    height = 5
  )
  
  ## ============================================================
  # Step 5: Build top-level summary table to compare all models in A --------
  # ============================================================
  model_list <- list(
    model_baseLME_glmm    = list(mod = model_baseLME_glmm,   engine = "glmmTMB",    null = null_nlme),
    model_simp_nointercept    = list(mod = model_simp_nointercept,   engine = "glmmTMB",    null = null_nlme), #invalid
    model_simp_norandom    = list(mod = model_simp_norandom,   engine = "glmmTMB",    null = null_nlme),
    model_simp_diag    = list(mod = model_simp_diag,   engine = "glmmTMB",    null = null_nlme),
    model_simp_reactOnly    = list(mod = model_simp_reactOnly,   engine = "glmmTMB",    null = null_nlme),
    model_ar1        = list(mod = model_ar1,        engine = "nlme",    null = null_nlme),
    model_robust_ar1 = list(mod = model_robust_ar1, engine = "rlmer",   null = null_rlmer),
    model_t_robust   = list(mod = model_t_robust,   engine = "nlme",    null = null_nlme),
    fit_gamm   = list(mod = fit_gamm,   engine = "bam",    null = null_nlme),
    fit_gamm_ar   = list(mod = fit_gamm_ar,   engine = "bam",    null = null_nlme),
    model_t          = list(mod = model_t,          engine = "glmmTMB", null = null_tmb)
  )
  
  summary_rows <- lapply(names(model_list), function(nm) {
    obj <- model_list[[nm]]
    mod <- obj$mod
    eng <- obj$engine
    
    aic <- get_aic(mod)
    r2  <- get_r2(mod, engine = eng)
    
    lrt <- if (eng == "rlmer") {
      get_wald_f(mod, obj$null)
    } else {
      get_lrt(mod, obj$null, engine = eng)
    }
    
    data.frame(
      Model          = nm,
      Engine         = eng,
      AIC            = round(aic, 2),
      R2_marginal    = unname(r2["R2m"]),
      R2_conditional = unname(r2["R2c"]),
      Test           = lrt$test,
      Stat           = round(lrt$stat, 3),
      Test_df        = lrt$df,
      Test_p         = signif(lrt$p, 4),
      stringsAsFactors = FALSE
    )
  })
  
  tbl_summary <- do.call(rbind, summary_rows)
  tbl_summary$AIC_delta <- round(tbl_summary$AIC - min(tbl_summary$AIC, na.rm = TRUE), 2)
  
  cat("\n", strrep("=", 70), "\n")
  cat("  MODEL COMPARISON SUMMARY\n")
  cat(strrep("=", 70), "\n")
  print(tbl_summary, row.names = FALSE)
  
  ## list the best based on AIC
  cat("\n", strrep("=", 70), "\n")
  cat("  BEST MODEL RECOMMENDATION\n")
  cat(strrep("=", 70), "\n")
  
  cat("Lowest AIC (choosing as best):", tbl_summary$Model[which.min(tbl_summary$AIC)], "\n")
  cat("  Highest R²m      :", tbl_summary$Model[which.max(tbl_summary$R2_marginal)], "\n")
  cat("  Highest R²c      :", tbl_summary$Model[which.max(tbl_summary$R2_conditional)], "\n\n")
  best_modelName <- tbl_summary$Model[which.min(tbl_summary$AIC)]
  eval(parse(text = paste0("best_model <-", best_modelName))) #indexing doesn't work later on to run functions on this model
  cat("\n  ΔAIC from best model:\n")
  print(tbl_summary[, c("Model", "AIC", "AIC_delta")], row.names = FALSE)

  
  ## ============================================================
# STEP 7: Do diagnosis comparing the best vs base model -------------------
  ## included diagnosis: residual vs fitted (homoscedasticity), residual normality,
  ## residual autocorrelation
  ## ============================================================
  refModelName <- "model_baseLME_glmm"
  # Step 7.1 ACF plot
  # Compare every other model vs model_baseLME
  for (best_modelName in setdiff(names(model_list), refModelName)) {
    eval(parse(text = paste0("best_model <-", best_modelName))) #indexing doesn't work later on to run functions on this model
    cat("\n  ACF comparison:", best_modelName, "vs", refModelName, "\n")
  
    tryCatch({
    # Compute ACF for both models
    acf_best <- acf(residuals(best_model), plot = FALSE)
    acf_base <- acf(residuals(ref_model), plot = FALSE)
    
    offset <- 0.1  # Horizontal offset to separate overlaid bars
    lag_base <- as.numeric(acf_base$lag) - offset
    lag_best <- as.numeric(acf_best$lag) + offset
    
    plot_acf_overlay <- function() {
      plot(NULL,
           xlim = range(acf_base$lag) + c(-0.5, 0.5),
           ylim = c(-1, 1),
           xlab = "Lag", ylab = "ACF",
           main = paste("ACF of Residuals between ", best_modelName, " vs Base Model for ",m))
      
      # Confidence interval lines
      abline(h =  0.3, lty = 2, col = "gray40")
      abline(h = -0.3, lty = 2, col = "gray40")
      abline(h = 0,   lty = 1, col = "black")
      
      # Base model bars (red, left-offset)
      segments(x0 = lag_base, y0 = 0,
               x1 = lag_base, y1 = as.numeric(acf_base$acf),
               col = "steelblue", lwd = 2)
      
      # Best model bars (blue, right-offset)
      segments(x0 = lag_best, y0 = 0,
               x1 = lag_best, y1 = as.numeric(acf_best$acf),
               col = "tomato", lwd = 2)
      
      legend("topright",
             legend = c("Base Model", "Best Model"),
             col    = c("steelblue","tomato"),
             lwd    = 2, pch = 16, bty = "n")
    }
    
    # --- Display in command window first ---
    plot_acf_overlay()
    
    # --- Save to file ---
    png(file.path(resDir, paste0(m, "_acf_vs",best_modelName, ".png")), width = 800, height = 500)
    plot_acf_overlay()
    dev.off()
    
  }, error = function(e) NULL)
  
  ## Step 7.2 Residual diagnostics of best vs base (homoscedasticity and normality) 
  ## Build plot lists for each model
  cat("\n  Residual diagnostics comparison:", best_modelName, "vs", refModelName, "\n")
  best_plots <- if (!is.null(best_model))
    build_diag_plots(best_model, paste("Best:", best_modelName))   else NULL
  ref_plots  <- if (!is.null(ref_model))
    build_diag_plots(ref_model,       paste("Ref:", refModelName))   else NULL
  
  ## Synchronise x/y axis limits across column 1 (Residuals vs Fitted)
  synced     <- sync_rvf_limits(best_plots, ref_plots)
  best_plots <- synced[[1]]
  ref_plots  <- synced[[2]]

  ## Assemble rows and combine with patchwork
  # Determine whether *either* model produced a DHARMa panel so column counts match
  has_dharma_best <- !is.null(best_plots$dharma)
  has_dharma_ref  <- !is.null(ref_plots$dharma)
  has_dharma_any  <- has_dharma_best || has_dharma_ref

  row1 <- make_row_diagnostic(best_plots, has_dharma_any)
  row2 <- make_row_diagnostic(ref_plots,  has_dharma_any)
  
  n_cols       <- if (has_dharma_any) 3 else 2
  plot_width   <- n_cols * 6   # 6 in per panel
  plot_height  <- 10           # 5 in per row × 2 rows
  
  combined_diag <- (row1 / row2) +
    plot_annotation(
      title    = paste("Residual Diagnostics —", m),
      subtitle = "Row 1: Best model  |  Row 2: Reference model"
    )
  
  print(combined_diag)
  ggsave(
    file.path(resDir, paste0(m,"_diagnostics_vs",best_modelName, ".png")),
    combined_diag,
    width  = plot_width,
    height = plot_height
  )

  ## Step 7.3  Random effect normality
  cat("\n  Random effect normality comparison:", best_modelName, "vs", refModelName, "\n")
  re_normality <- NULL
  
  re_df_best <- get_re_df(best_model)
  re_df_ref  <- get_re_df(ref_model)
  
  has_best <- !is.null(re_df_best) && nrow(re_df_best) >= 5 && ncol(re_df_best) >= 1
  has_ref  <- !is.null(re_df_ref)  && nrow(re_df_ref)  >= 5 && ncol(re_df_ref)  >= 1
  
  if (has_best || has_ref) {
    
    n_cols <- max(
      if (has_best) ncol(re_df_best) else 0L,
      if (has_ref)  ncol(re_df_ref)  else 0L
    )
    n_cols <- max(n_cols, 1L)   # guard: never zero columns
    n_rows <- sum(c(has_best, has_ref))
    
    #  Reset graphics state before opening device
    # Avoids "figure margins too large" from a previous device
    # leaving stale par() settings
    if (dev.cur() != 1L) dev.off()   # close any orphaned device
    par(mfrow = c(1, 1), mar = c(4, 4, 2, 1))  # reset to safe defaults
    
    # Clamp panel dimensions to avoid over-wide devices 
    panel_w <- min(300, 900 / n_cols)   # px per column, max 300
    panel_h <- 350                       # px per row
    
    png(file.path(resDir, paste0(m, "_randeffect_qqplots_", best_modelName, ".png")),
        width  = panel_w * n_cols,
        height = panel_h * n_rows)
    
    # Narrow margins inside the device so panels don't crowd
    par(mfrow = c(n_rows, n_cols),
        mar   = c(3.5, 3.5, 2.5, 1),   # bottom, left, top, right (lines)
        oma   = c(0, 0, 2, 0))          # outer margin for overall title
    
    # Helper: fill remaining empty panels in a row
    pad_panels <- function(n_extra) {
      if (n_extra < 1L) return(invisible(NULL))
      op <- par(mar = c(0, 0, 0, 0))   # zero margins for blank panels
      on.exit(par(op))                  # restore after padding
      for (i in seq_len(n_extra)) frame()  # frame() is safer than plot.new()
    }
    
    # Row 1: best_model
    if (has_best) {
      for (nm in colnames(re_df_best)) {
        plot_re_qq(re_df_best[[nm]],
                   panel_title = paste("RE:", nm, "| best:", best_modelName, m))
      }
      pad_panels(n_cols - ncol(re_df_best))
    }
    
    #Row 2: ref_model 
    if (has_ref) {
      for (nm in colnames(re_df_ref)) {
        plot_re_qq(re_df_ref[[nm]],
                   panel_title = paste("RE:", nm, "| ref:", refModelName, m))
      }
      pad_panels(n_cols - ncol(re_df_ref))
    }
    
    dev.off()
    par(mfrow = c(1, 1), mar = c(4, 4, 2, 1))  # restore after device closes
  }
  
  #Console output (kept for logging)
  if (has_best) {
    re_normality <- check_re_normality(re_df_best, m)
    cat("  Shapiro-Wilk p-values (best_model):\n")
    print(re_normality$shapiro_wilk_pvalues)
  }
  
  if (has_ref) {
    re_normality_ref <- check_re_normality(re_df_ref, m)
    cat("  Shapiro-Wilk p-values (ref_model):\n")
    print(re_normality_ref$shapiro_wilk_pvalues)
  }
}
  
  ## ============================================================
  # STEP 6: Beta coefficient comparison table of best vs base model ----------------------------------------------------------------------
  ## ============================================================
  best_modelName <- "model_robust_ar1"
  eval(parse(text = paste0("best_model <-", best_modelName))) #indexing doesn't work later on to run functions on this model
  eval(parse(text = paste0("ref_model <-", refModelName))) #indexing doesn't work later on to run functions on this model
  
  # Extract fixed effects for both models 
  get_fe <- function(nm) {
    obj <- model_list[[nm]]
    fe  <- get_fixef(obj$mod, engine = obj$engine)
    if (!is.null(fe)) fe$model <- nm
    fe
  }
  
  fe_best <- get_fixef(best_model, engine = model_list[[best_modelName]]$engine) |>
    mutate(term = gsub("_w\\b", "", term))  # strip _w suffix, e.g. Reactive_w -> Reactive
  
  fe_ref  <- get_fixef(ref_model,  engine = model_list[[refModelName]]$engine)
  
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
      paste0("Beta (", refModelName,  ")"),
      paste0("SE (",   refModelName,  ")"),
      paste0("p (",    refModelName,  ")"),
      paste0("Beta (", best_modelName, ")"),
      paste0("SE (",   best_modelName, ")"),
      paste0("p (",    best_modelName, ")"),
      "% Change",
      "Sig Shift"
    )
    
    cat("\n", strrep("=", 70), "\n")
    cat(sprintf("  BETA COMPARISON  |  ref: %s  vs  best: %s\n", refModelName, best_modelName))
    cat(strrep("=", 70), "\n")
    print(display_tbl, row.names = FALSE)
    cat(strrep("-", 70), "\n")
    cat("  Sig Shift legend:  sig → ns  ⚠  = lost significance\n")
    cat("                     ns → sig  ✓  = gained significance\n")
    cat("                     (blank)       = no change in significance\n")
    cat(strrep("=", 70), "\n")
  }
  
  # ## ============================================================
  # Step 8: Partial dependence plots to visualize the fitting and the interactions---------------
  # ## ============================================================
  
  cat("  Stepial dependence plots...\n")
  combined_pdp <- NULL

  if (!is.null(best_model) && !is.null(ref_model)) {
    av<- tryCatch(
      anova(ref_model, best_model),
      error = function(e) {
        message("  anova() failed: ", e$message," Will fill in nans")
        data.frame(`p-value` = c(NaN, NaN), check.names = FALSE)
      }
    )
    combined_pdp <- tryCatch(
      make_pdp_combined(best_model, ref_model, best_modelName, refModelName, dat, m, tbl_summary, av, fe_best, fe_ref),
      error = function(e) { warning("PDP failed for ", m, ": ", e$message); NULL }
    )
    if (!is.null(combined_pdp)) {
      print(combined_pdp)
      ggsave(
        file.path(resDir, paste0(m, "_pdp_", best_modelName, ".png")),
        combined_pdp,
        width = 22, height = 16, dpi = 300   # taller to accommodate 4 rows
      )
    }
  }
  


# write_csv(emm_Reactive_all,   file.path(resDir, "emmeans_Reactive_all_muscles.csv"))
# write_csv(emm_Contextual_all, file.path(resDir, "emmeans_Contextual_all_muscles.csv"))
# cat("\nResults saved. Loop complete.\n")
# 
# write.csv(tbl_summary, file.path(resDir, "model_comparison_summary.csv"), row.names = FALSE)
# write.csv(tbl_beta,    file.path(resDir, "model_comparison_betas.csv"),   row.names = FALSE)
# cat("\n  Tables saved to:", resDir, "\n")
  
  ## ============================================================
  # STEP 9: Export all model outputs for MATLAB ----------------------------
  ## ============================================================
  # Exports per model:
  #   (a) fixed effects: estimate, SE, p-value
  #   (b) random effects: BLUPs per subject
  #   (c) fitted values + residuals per observation
  #   (d) model-level diagnostics (AIC, R2, AR1 rho)
  #   (e) raw data with group/visit/subject labels (for MATLAB to reconstruct lines)
  # To reconstruct a fitted line per subject in MATLAB:
  #   y_hat = X_fixed * beta_fixed + Z_subject * b_subject
  #   where X_fixed and Z_subject are built from the exported raw data columns
  ## ============================================================
  library(jsonlite)
  
  matlabDir <- file.path(resDir, "MATLAB_export")
  dir.create(matlabDir, showWarnings = FALSE, recursive = TRUE)
  
  ## ── helpers ──────────────────────────────────────────────────────────────────
  
  ## Safe fixed-effect extractor → data.frame(term, estimate, se, p_value)
  safe_fixef <- function(mod, eng) {
    tryCatch(get_fixef(mod, engine = eng), error = function(e) NULL)
  }
  
  ## Safe random-effect BLUP extractor → named list, one matrix per grouping
  ## Returns a list: $intercept, $Reactive, $Contextual (whatever slopes exist)
  ## Each element is a data.frame(subject, value)
  safe_ranef <- function(mod, eng) {
    tryCatch({
      if (eng == "glmmTMB") {
        re <- ranef(mod)$cond$subject          # data.frame, rows = subjects
        if (is.null(re)) return(NULL)
        re$subject <- rownames(re)
        re
      } else if (eng == "nlme") {
        re <- as.data.frame(ranef(mod))
        re$subject <- rownames(re)
        re
      } else if (eng == "rlmer") {
        re <- as.data.frame(ranef(mod)$subject)
        re$subject <- rownames(re)
        re
      } else if (eng == "bam") {
        # GAM subject random effects — posterior modes from gam.vcomp / coef
        re_idx <- grep("^s\\(subject\\)", names(coef(mod)))
        if (length(re_idx) == 0) return(NULL)
        vals <- coef(mod)[re_idx]
        data.frame(
          subject   = gsub("s\\(subject\\)\\.", "", names(vals)),
          Intercept = as.numeric(vals)
        )
      } else NULL
    }, error = function(e) NULL)
  }
  
  ## Safe AR(1) rho extractor
  safe_rho <- function(mod, eng) {
    tryCatch({
      if (eng == "glmmTMB") {
        vc <- VarCorr(mod)
        # ar1 term lives in $cond under the subject/visit grouping
        ar_name <- grep("subject\\.visit|visit", names(vc$cond), value = TRUE)
        if (length(ar_name) == 0) return(NA_real_)
        rho_raw <- attr(vc$cond[[ar_name[1]]], "correlation")
        if (!is.null(rho_raw)) as.numeric(rho_raw[1, 2]) else NA_real_
      } else if (eng == "nlme") {
        as.numeric(coef(mod$modelStruct$corStruct, unconstrained = FALSE))
      } else NA_real_
    }, error = function(e) NA_real_)
  }
  
  ## ── main export loop ─────────────────────────────────────────────────────────
  
  all_diagnostics <- list()
  
  for (nm in names(model_list)) {
    
    obj <- model_list[[nm]]
    mod <- obj$mod
    eng <- obj$engine
    
    if (is.null(mod)) {
      cat("  Skipping", nm, "(NULL)\n")
      next
    }
    cat("  Exporting:", nm, "\n")
    
    out <- list()   # collects everything for this model
    
    ## ── (a) Fixed effects ────────────────────────────────────────────────────
    fe <- safe_fixef(mod, eng)
    if (!is.null(fe)) {
      # strip pre-whitening suffix so terms match across models
      fe$term <- gsub("_w\\b", "", fe$term)
      out$fixed_effects <- fe
      write.csv(fe,
                file.path(matlabDir, paste0(nm, "_fixef.csv")),
                row.names = FALSE)
    }
    
    ## ── (b) Random effects (BLUPs) ───────────────────────────────────────────
    re <- safe_ranef(mod, eng)
    if (!is.null(re)) {
      # standardise column name: "(Intercept)" → "Intercept"
      colnames(re) <- gsub("^\\(Intercept\\)$", "Intercept", colnames(re))
      out$random_effects <- re
      write.csv(re,
                file.path(matlabDir, paste0(nm, "_ranef.csv")),
                row.names = FALSE)
    }
    
    ## ── (c) Fitted values, residuals, and full predictor matrix ─────────────
    ## We attach the original predictors so MATLAB can rebuild X for any subject
    tryCatch({
      # choose the right data source (pre-whitened for rlmer)
      src_dat <- if (eng == "rlmer") dat_w else dat
      
      fitted_df <- src_dat |>
        select(subject, group, visit, time_point, EarlyAda, Reactive, Contextual) |>
        mutate(
          fitted    = as.numeric(fitted(mod)),
          resid_raw = as.numeric(residuals(mod)),
          resid_prs = tryCatch(
            as.numeric(residuals(mod, type = "pearson")),
            error = function(e) NA_real_
          ),
          irls_weight = if (eng == "nlme" && !is.null(mod$irls_weights))
            as.numeric(mod$irls_weights)
          else if (eng == "rlmer")
            tryCatch(as.numeric(getME(mod, "w_e")), error = function(e) NA_real_)
          else NA_real_
        )
      
      out$fitted_data <- fitted_df
      write.csv(fitted_df,
                file.path(matlabDir, paste0(nm, "_fitted.csv")),
                row.names = FALSE)
    }, error = function(e) cat("    fitted export failed:", e$message, "\n"))
    
    ## ── (d) Model-level diagnostics ──────────────────────────────────────────
    aic_val <- tryCatch(get_aic(mod),       error = function(e) NA_real_)
    r2_vals <- tryCatch(get_r2(mod, eng),   error = function(e) c(R2m = NA, R2c = NA))
    rho_val <- safe_rho(mod, eng)
    
    diag_row <- data.frame(
      model          = nm,
      engine         = eng,
      AIC            = round(aic_val, 3),
      R2_marginal    = unname(r2_vals["R2m"]),
      R2_conditional = unname(r2_vals["R2c"]),
      AR1_rho        = rho_val,
      n_obs          = nrow(if (eng == "rlmer") dat_w else dat),
      n_subjects     = n_distinct(dat$subject),
      stringsAsFactors = FALSE
    )
    all_diagnostics[[nm]] <- diag_row
    out$diagnostics <- diag_row
    
    ## ── (e) JSON bundle (optional — useful for nested structures) ────────────
    tryCatch(
      write_json(out,
                 file.path(matlabDir, paste0(nm, "_bundle.json")),
                 pretty = TRUE, auto_unbox = TRUE, digits = 8),
      error = function(e) cat("    JSON export failed:", e$message, "\n")
    )
  }
  
  ## ── combined diagnostics table ───────────────────────────────────────────────
  diag_all <- do.call(rbind, all_diagnostics)
  write.csv(diag_all,
            file.path(matlabDir, "all_models_diagnostics.csv"),
            row.names = FALSE)
  
  ## ── raw data with design matrix columns ──────────────────────────────────────
  ## MATLAB needs these to build X_fixed and Z_subject for each model
  ## Includes dummy-coded group & visit so MATLAB can multiply directly
  raw_export <- dat |>
    mutate(
      group_OA   = as.integer(group == "OA"),          # 0 = YA, 1 = OA
      visit_Post = as.integer(visit == "Post"),         # 0 = Pre, 1 = Post
      time_num   = as.numeric(as.character(time_point)),
      subject_id = as.integer(factor(subject))          # integer index for MATLAB
    ) |>
    select(subject, subject_id, group, group_OA, visit, visit_Post,
           time_point, time_num, muscle,
           EarlyAda, Reactive, Contextual)
  
  write.csv(raw_export,
            file.path(matlabDir, "raw_data_with_design.csv"),
            row.names = FALSE)
  
  ## subject-level lookup (subject_id ↔ subject label + group)
  subj_lookup <- raw_export |>
    distinct(subject, subject_id, group, group_OA) |>
    arrange(subject_id)
  write.csv(subj_lookup,
            file.path(matlabDir, "subject_lookup.csv"),
            row.names = FALSE)
  
  cat("\n  Export complete →", matlabDir, "\n")
  cat("  Files per model : *_fixef.csv | *_ranef.csv | *_fitted.csv | *_bundle.json\n")
  cat("  Shared files    : all_models_diagnostics.csv | raw_data_with_design.csv | subject_lookup.csv\n")