# --- 1. Extract nu (t-family degrees of freedom) ------------------------
params <- model_t$fit$parfull
nu_log <- params[names(params) == "psi"]
nu     <- exp(nu_log)
cat("nu (t-df):", round(nu, 3), "\n")

# nu must be > 2 for variance to be defined
if (nu <= 2) stop("nu <= 2: t-distribution variance is undefined, R2 cannot be computed")

# --- 2. Variance components ---------------------------------------------
sigma2              <- sigma(model_t)^2
var_resid_corrected <- sigma2 * (nu / (nu - 2))

fitted_vals <- predict(model_t, re.form = NA)
var_fixed   <- var(fitted_vals)

vc         <- VarCorr(model_t)
var_random <- sum(
  sapply(vc$cond, function(x) sum(diag(as.matrix(x))))
)

# --- 3. R² --------------------------------------------------------------
var_total      <- var_fixed + var_random + var_resid_corrected
R2_marginal    <- var_fixed / var_total
R2_conditional <- (var_fixed + var_random) / var_total

# --- 4. Report ----------------------------------------------------------
cat("Var fixed:        ", round(var_fixed, 4),               "\n")
cat("Var random:       ", round(var_random, 4),              "\n")
cat("Var resid:        ", round(var_resid_corrected, 4),     "\n")
cat("Marginal R²:      ", round(R2_marginal, 3),             "\n")
cat("Conditional R²:   ", round(R2_conditional, 3),          "\n")