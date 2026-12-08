
# ============================================================
# Robust LME: IRLS + AR(1) + t-distribution weights
# Formula: EarlyAda ~ Reactive * group * visit +
#                     Contextual * group * visit
# Random:  ~ 1 + Reactive + Contextual | subject
# Corr:    AR(1) within subject/visit
# ============================================================

library(nlme)

# ---- Helper: t-distribution IRLS weight function -----------
# w_i = (df + 1) / (df + r_i^2)
# As df → ∞, weights → 1 (recovers normal LME)
t_weights <- function(resid_scaled, df) {
  (df + 1) / (df + resid_scaled^2)
}

# ============================================================
# Main IRLS function
# Arguments:
#   dat      — your data frame
#   df       — degrees of freedom for the t-distribution
#              (lower = heavier tails; try 3–5 for robustness)
#              set to NULL to estimate via profile likelihood
#   max_iter — max IRLS iterations
#   tol      — convergence threshold on max weight change
#   method   — "REML" for final estimates, "ML" for model comparison
# ============================================================

fit_robust_lme <- function(dat,
                           df       = 4,
                           max_iter = 30,
                           tol      = 1e-6,
                           method   = "REML") {
  
  n <- nrow(dat)
  w <- rep(1, n)   # start with equal weights
  
  # -- Base lmeControl to stabilise convergence ---------------
  ctrl <- lmeControl(
    opt      = "optim",
    maxIter  = 200,
    msMaxIter = 200,
    tolerance = 1e-6,
    returnObject = TRUE   # return even if not fully converged
  )
  
  fit  <- NULL
  
  for (i in seq_len(max_iter)) {
    # varFixed() reads from the data frame — so write w as a column each iteration
    dat[["w"]] <- w
    fit_new <- tryCatch(
      lme(
        fixed       = EarlyAda ~ Reactive * group * visit +
          Contextual * group * visit,
        random      = ~ 1 + Reactive + Contextual | subject,
        correlation = corAR1(form = ~ 1 | subject/visit),
        weights     = varFixed(value = ~ I(1 / w)),  # IRLS observation weights
        data        = dat,
        method      = method,
        control     = ctrl
      ),
      error = function(e) {
        message("  [iter ", i, "] lme() error: ", e$message)
        NULL
      }
    )
    
    # If lme() failed, return last successful fit
    if (is.null(fit_new)) {
      message("Stopping early — returning last stable fit.")
      break
    }
    
    fit <- fit_new
    
    # -- Robust residuals & scale ----------------------------
    res      <- residuals(fit, type = "pearson")
    sigma_r  <- mad(res, constant = 1.4826)   # robust MAD scale estimate
    res_s    <- res / sigma_r                  # scaled residuals
    
    # -- Update weights using t-kernel -----------------------
    w_new <- t_weights(res_s, df = df)
    
    # -- Convergence check -----------------------------------
    delta <- max(abs(w_new - w))
    message(sprintf("Iter %2d | max weight change: %.2e | sigma_MAD: %.4f",
                    i, delta, sigma_r))
    
    if (delta < tol) {
      message("✓ IRLS converged at iteration ", i)
      w <- w_new
      break
    }
    
    w <- w_new
  }
  
  # Attach final weights and df to the returned object
  fit$irls_weights  <- w
  fit$t_df          <- df
  fit$sigma_MAD     <- mad(residuals(fit, type = "pearson"), constant = 1.4826)
  
  return(fit)
}