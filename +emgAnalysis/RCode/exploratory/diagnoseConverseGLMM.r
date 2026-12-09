cat("  Fitting glmmTMB t-family...\n")

# --- Attempt 1: Full random effects, more iterations --------------------
cat("    Attempt 1: full RE, extended iterations\n")
model_t <- tryCatch(
  glmmTMB(
    EarlyAda ~ Reactive * group * visit + Contextual * group * visit +
      (1 + Reactive + Contextual || subject) +
      ar1(time_point + 0 | subject/visit),
    data    = dat,
    family  = t_family(link = "identity"),
    REML    = FALSE,
    control = glmmTMBControl(
      optimizer = nlminb,
      optArgs   = list(iter.max = 1000, eval.max = 1000)
    )
  ),
  error   = function(e) { warning("Attempt 1 failed: ", e$message); NULL }
)

#this converges with no issue and no complains in r2 call, showed 0 difference in diagnosis and acf
#1. EarlyAda ~ Reactive * group * visit + Contextual * group * visit +
#   (1 + Reactive + Contextual || subject)
#this model has lower AIC, much worse R2 than model_baselME_glmm, but the anova test shows the two are not sig different.
#2. changing to (1 + Reactive + Contextual | subject) will complain in R2
# gives NA in conditional R2, low marginal R2, but shows sig different than the model_baseLME_glmm with AIC -478 vs -296
#3. EarlyAda ~ Reactive * group * visit + Contextual * group * visit +
#   (1 + Reactive + Contextual || subject)+ar1(time_point + 0 | subject),
# complains in R2 and show no diff in anova vs model_baseLME_glmm 
# though the R2 is much smaller in the t model compared to the basemodel but the AIC is also much lower in the t model 
# AIC about -50 lower than model 2
#4. EarlyAda ~ Reactive * group * visit + Contextual * group * visit +
# (1 + Reactive + Contextual || subject)+ar1(time_point + 0 | subject/visit),
#  R2 will give NAN, anova will give a significant results, with lower AIC (~-50 than model3)
# this has the min AIC but also gave mostly no difference, ACF at lag1 was slightly lower. Normality and homoscedasticity issue remain the same
#5. EarlyAda ~ Reactive * group * visit + Contextual * group * visit +
# (1 + Reactive + Contextual | subject)+ar1(time_point + 0 | subject/visit),
#This wouldn't converge...
# --- Attempt 2: Drop zero-variance RE terms -----------------------------
if (is.null(model_t) || !is.null(model_t$fit$message)) {
  cat("    Attempt 2: trimmed RE (Reactive slope only)\n")
  model_t_ar_fullcov <- tryCatch(
    glmmTMB(
      EarlyAda ~ Reactive * group * visit + Contextual * group * visit +
        (1 + Reactive + Contextual | subject) + ar1(time_point + 0 | subject/visit),
      data    = dat,
      family  = t_family(link = "identity"),
      REML    = FALSE,
      control = glmmTMBControl(
        optimizer = nlminb,
        optArgs   = list(iter.max = 1000, eval.max = 1000)
      )
    ),
    error = function(e) { warning("Attempt 2 failed: ", e$message); NULL }
  )
}

# --- Attempt 3: Scaled predictors ---------------------------------------
if (is.null(model_t) || !is.null(model_t$fit$message)) {
  cat("    Attempt 3: scaled predictors\n")
  dat$Reactive_s   <- scale(dat$Reactive)
  dat$Contextual_s <- scale(dat$Contextual)
  model_t <- tryCatch(
    glmmTMB(
      EarlyAda ~ Reactive_s * group * visit + Contextual_s * group * visit +
        (0 + Reactive_s || subject) +
        ar1(time_point + 0 | subject/visit),
      data    = dat,
      family  = t_family(link = "identity"),
      REML    = TRUE,
      control = glmmTMBControl(
        optimizer = nlminb,
        optArgs   = list(iter.max = 1000, eval.max = 1000)
      )
    ),
    cat("Success attempt 3"),
    error = function(e) { warning("Attempt 3 failed: ", e$message); NULL }
  )
}

# --- Attempt 4: Simplified AR(1), no visit nesting ----------------------
if (is.null(model_t) || !is.null(model_t$fit$message)) {
  cat("    Attempt 4: simplified AR(1), no visit nesting\n")
  model_t <- tryCatch(
    glmmTMB(
      EarlyAda ~ Reactive * group * visit + Contextual * group * visit +
        (0 + Reactive || subject) +
        ar1(time_point + 0 | subject),
      data    = dat,
      family  = t_family(link = "identity"),
      REML    = FALSE,
      control = glmmTMBControl(
        optimizer = nlminb,
        optArgs   = list(iter.max = 1000, eval.max = 1000)
      )
    ),
    cat("Success attempt 4"),
    error = function(e) { warning("Attempt 4 failed: ", e$message); NULL }
  )
}

# --- Report which model was retained ------------------------------------
if (!is.null(model_t)) {
  cat("  Model converged successfully\n")
  print(VarCorr(model_t))
} else {
  cat("  WARNING: all attempts failed, model_t is NULL\n")
}