## ============================================================
## HELPER functions used in Step4_Primary_runGLME_inR.r
## ============================================================
library(ggtext)

# build ar1 through whitening
build_ar1_inv <- function(rho, n = 12) {
  chol2inv(chol(outer(1:n, 1:n, function(i, j) rho^abs(i - j))))
}

whiten_vec <- function(x, L) as.vector(L %*% x)

prewhiten_data <- function(dat, rho, n_tp = 12) {
  L <- t(chol(build_ar1_inv(rho, n_tp)))
  dat |>
    group_by(subject, visit) |>
    mutate(
      EarlyAda_w   = whiten_vec(EarlyAda,   L),
      Reactive_w   = whiten_vec(Reactive,   L),
      Contextual_w = whiten_vec(Contextual, L)
    ) |>
    ungroup()
}


# ── Safe fixed-effect extractor ──────────────────────────────
# Returns a plain named numeric vector regardless of model engine
extract_fixef <- function(mod) {
  cls <- class(mod)
  if (inherits(mod, "glmmTMB")) {
    fixef(mod)$cond                  # glmmTMB stores betas in $cond
  } else if (inherits(mod, "lme")) {
    fixef(mod)                       # nlme: already a named vector
  } else if (inherits(mod, "rlmerMod")) {
    fixef(mod)                       # robustlmm: already a named vector
  } else {
    tryCatch(fixef(mod),             # fallback for any other class
             error = function(e) {
               stop("Cannot extract fixef from class: ", paste(cls, collapse = ", "))
             })
  }
}

# ============================================================
# PART2 2: Helper functions for building the comparison table
# ============================================================

# --- 2a. Extract AIC safely --------------------------------
get_aic <- function(mod) {
  tryCatch(AIC(mod), error = function(e) NA_real_)
}

# --- 2b. R-squared (marginal + conditional) ----------------
# Manual Nakagawa & Schielzeth variance-partitioning approach
# avoids singularity issues in r.squaredGLMM() / performance::r2()
# with complex random slope structures
get_r2 <- function(mod, engine = c("nlme", "glmmTMB", "rlmer","bam")) {
  engine <- match.arg(engine)
  tryCatch({
    temp <- r2(mod)
    if (is.na(temp)[1]){
      if (engine == "nlme") {
        temp <- r.squaredGLMM(mod)
        if (is.na(temp)){
          warning(" R2 call and r.sqauredGLMM both returned nan for nlme, computing R2 manually.")
          X     <- model.matrix(mod, data = mod$data)
          beta  <- fixef(mod)
          var_f <- var(as.numeric(X %*% beta))
          vc    <- VarCorr(mod)
          var_r <- sum(sapply(vc, function(v) sum(diag(as.matrix(v)))))
          var_e <- mod$sigma^2
          var_total <- var_f + var_r + var_e
          c(R2m = round(var_f / var_total, 4),
            R2c = round((var_f + var_r) / var_total, 4))
        }else{
          c(R2m = round(temp[1], 4),
            R2c = round(temp[2], 4))#assume always R2m then R2c
        }
      } else if (engine == "glmmTMB") {
        warning(" r2() returned nan for glmmTMB. Computing Rsquared manually (not very accurate)")
        X     <- model.matrix(mod)
        beta  <- fixef(mod)$cond
        var_f <- var(as.numeric(X %*% beta))
        vc    <- VarCorr(mod)$cond
        var_r <- sum(sapply(vc, function(v) sum(diag(as.matrix(v)))))
        var_e <- sigma(mod)^2
        var_total <- var_f + var_r + var_e
        c(R2m = round(var_f / var_total, 4),
          R2c = round((var_f + var_r) / var_total, 4))
      }else {
        # rlmer
        warning(" r2() returned nan for rlmer. Computing Rsquared manually (not very accurate)")
        X     <- model.matrix(mod)
        beta  <- fixef(mod)
        var_f <- var(as.numeric(X %*% beta))
        vc    <- VarCorr(mod)
        var_r <- sum(sapply(vc, function(v) sum(diag(as.matrix(v)))))
        var_e <- sigma(mod)^2
        var_total <- var_f + var_r + var_e
        c(R2m = round(var_f / var_total, 4),
          R2c = round((var_f + var_r) / var_total, 4))
    }} else if (engine == "bam"){
        c(R2m = round(as.numeric(temp$R2),4),R2c=NA)
    }else{ #this had to be on the same line...
      c(R2m = round(as.numeric(temp$R2_conditional), 4),
        R2c = round(as.numeric(temp$R2_marginal), 4))
    }
  }, error = function(e) {
    message("  R2 failed for ", engine, ": ", e$message)
    c(R2m = NA_real_, R2c = NA_real_)
  })
}

# --- 2c. LRT vs null (nlme and glmmTMB) --------------------
# Both null and full must use ML (not REML) for valid LRT
get_lrt <- function(mod_reml, null_mod, engine = c("nlme", "glmmTMB","bam","rlmer")) {
  engine <- match.arg(engine)
  tryCatch({
    if (engine == "nlme") {
      mod_ml <- update(mod_reml, method = "ML")
      lrt    <- anova(null_mod, mod_ml)
      list(stat = lrt$L.Ratio[2],
           df   = lrt$df[2] - lrt$df[1],
           p    = lrt$`p-value`[2],
           test = "LRT (χ²)")
    } else {
      mod_ml <- update(mod_reml,
                       control = glmmTMBControl(optimizer = optim,
                                                optArgs   = list(method = "BFGS")),
                       REML = FALSE)
      lrt    <- anova(null_mod, mod_ml)
      list(stat = lrt$Chisq[2],
           df   = lrt$`Chi Df`[2],
           p    = lrt$`Pr(>Chisq)`[2],
           test = "LRT (χ²)")
    }
  }, error = function(e) {
    message("  LRT failed for ", engine, ": ", e$message)
    list(stat = NA, df = NA, p = NA, test = "LRT (χ²)")
  })
}

# --- 2d. Wald F approximation vs null (rlmer only) ---------
get_wald_f <- function(mod_full, mod_null) {
  tryCatch({
    b_full <- fixef(mod_full)
    p      <- length(b_full) - 1        # number of slope params
    R_mat  <- cbind(0, diag(p))         # contrast matrix (exclude intercept)
    b_vec  <- R_mat %*% b_full
    V_mat  <- R_mat %*% vcov(mod_full) %*% t(R_mat)
    F_stat <- as.numeric(t(b_vec) %*% solve(V_mat) %*% b_vec) / p
    df2    <- nrow(mod_full@frame) - length(b_full)
    p_val  <- pf(F_stat, df1 = p, df2 = df2, lower.tail = FALSE)
    list(stat = round(F_stat, 3), df = p, p = p_val, test = "Wald F (approx)")
  }, error = function(e) {
    message("  Wald F failed: ", e$message)
    list(stat = NA, df = NA, p = NA, test = "Wald F (approx)")
  })
}

# --- 2e. Extract fixed effects + p-values ------------------
get_fixef <- function(mod, engine = c("nlme", "glmmTMB", "rlmer","bam")) {
  engine <- match.arg(engine)
  tryCatch({
    if (engine == "nlme") {
      s <- summary(mod)$tTable
      data.frame(term     = rownames(s),
                 estimate = s[, "Value"],
                 se       = s[, "Std.Error"],
                 p_value  = s[, "p-value"],
                 stringsAsFactors = FALSE)
      
    } else if (engine == "glmmTMB") {
      s <- summary(mod)$coefficients$cond
      data.frame(term     = rownames(s),
                 estimate = s[, "Estimate"],
                 se       = s[, "Std. Error"],
                 p_value  = s[, "Pr(>|z|)"],
                 stringsAsFactors = FALSE)
      
    } else {
      # rlmer: no p-values natively; use normal approximation
      b  <- fixef(mod)
      se <- sqrt(diag(vcov(mod)))
      data.frame(term     = names(b),
                 estimate = b,
                 se       = se,
                 p_value  = 2 * pnorm(abs(b / se), lower.tail = FALSE),
                 stringsAsFactors = FALSE)
    }
  }, error = function(e) {
    message("  fixef failed for ", engine, ": ", e$message)
    NULL
  })
}

# ============================================================
# Part 3: Helper functions for plotting the residual diagnostics (homoscedasticity + normality)
# ============================================================

# Helper: build a single row, padding with plot_spacer() when DHARMa is absent
# but the other row has it (keeps columns aligned).
make_row_diagnostic <- function(plots, has_dharma_any) {
  if (is.null(plots)) {
    # Entire row unavailable – return three spacers to preserve layout
    return(plot_spacer() + plot_spacer() + plot_spacer())
  }
  if (has_dharma_any) {
    dharma_panel <- if (!is.null(plots$dharma)) plots$dharma else plot_spacer()
    plots$rvf + plots$qq + dharma_panel
  } else {
    plots$rvf + plots$qq
  }
}

# ----  Residual diagnostics (residual vs fitted + QQ + DHARMa) ----
# Row 1 = best_diag_model | Row 2 = ref_model
build_diag_plots <- function(model, label, alpha = 0.05) {
  # Returns a named list: $rvf, $qq, $dharma (NULL if unavailable)
  
  resid_vals  <- tryCatch(residuals(model), error = function(e) NULL)
  fitted_vals <- tryCatch(fitted(model),    error = function(e) NULL)
  
  if (is.null(resid_vals) || is.null(fitted_vals)) {
    warning("Could not extract residuals/fitted values for: ", label)
    return(NULL)
  }
  
  resid_df <- tibble(
    residual = as.numeric(resid_vals),
    fitted   = as.numeric(fitted_vals)
  )
  
  # ---- Normality test -------------------------------------------------------
  # Shapiro-Wilk (n <= 5000) with automatic fallback to KS for larger samples
  n <- nrow(resid_df)
  norm_test <- if (n <= 5000) {
    tryCatch(shapiro.test(resid_df$residual), error = function(e) NULL)
  } else {
    tryCatch(
      ks.test(scale(resid_df$residual), "pnorm"),
      error = function(e) NULL
    )
  }
  
  test_label <- if (!is.null(norm_test)) {
    test_name  <- if (n <= 5000) "Shapiro-Wilk" else "KS"
    p_val      <- norm_test$p.value
    p_fmt      <- ifelse(p_val < 0.001, "p < 0.001", paste0("p = ", round(p_val, 3)))
    paste0(test_name, ": W = ", round(norm_test$statistic, 3), ", ", p_fmt)
  } else {
    "Normality test unavailable"
  }
  
  violated    <- !is.null(norm_test) && norm_test$p.value < alpha
  annot_color <- if (violated) "red" else "grey40"
  
  # ---- Residuals vs Fitted --------------------------------------------------
  p_rvf <- ggplot(resid_df, aes(x = fitted, y = residual)) +
    geom_point(alpha = 0.4, size = 1.2) +
    geom_hline(yintercept = 0, colour = "red", linewidth = 0.8) +
    geom_smooth(method = "loess", se = TRUE,
                colour = "blue", linewidth = 0.8) +
    labs(
      title    = paste("Resid vs Fitted", label),
      subtitle = "Loess smoother should be flat and centred at 0",
      x = "Fitted EarlyAda", y = "Residuals"
    ) +
    theme_bw()
  
  # ---- QQ plot with normality test annotation -------------------------------
  qq_range   <- range(resid_df$residual, na.rm = TRUE)   # for annotation placement
  p_qq <- ggplot(resid_df, aes(sample = residual)) +
    stat_qq(alpha = 0.5, size = 1.2) +
    stat_qq_line(colour = "red", linewidth = 0.8) +
    annotate(
      "text",
      x     = -Inf, y = Inf,
      hjust = -0.05, vjust = 1.5,
      label = test_label,
      colour = annot_color,
      size  = 3.2,
      fontface = if (violated) "bold" else "plain"
    ) +
    labs(
      title    = paste("Resid QQ", label),
      subtitle = "Points should follow the red line if residuals are normal",
      x = "Theoretical quantiles", y = "Sample quantiles"
    ) +
    theme_bw()
  
  # ---- DHARMa QQ (glmmTMB only) --------------------------------------------
  p_dharma <- NULL
  if (inherits(model, "glmmTMB")) {
    sim_res <- tryCatch(
      simulateResiduals(model, n = 500, plot = FALSE),
      error = function(e) { warning("DHARMa failed for ", label); NULL }
    )
    if (!is.null(sim_res)) {
      dharma_df <- tibble(scaled_resid = sim_res$scaledResiduals)
      p_dharma <- ggplot(dharma_df, aes(sample = scaled_resid)) +
        stat_qq(distribution = qunif, alpha = 0.5, size = 1.2) +
        stat_qq_line(distribution = qunif, colour = "red", linewidth = 0.8) +
        labs(
          title    = paste("DHARMa QQ —", label),
          subtitle = "Scaled residuals should be Uniform(0,1)",
          x = "Expected (Uniform)", y = "Observed scaled residuals"
        ) +
        theme_bw()
    }
  }
  
  list(rvf = p_rvf, qq = p_qq, dharma = p_dharma)
}

#' Synchronise x/y axis limits across Residuals-vs-Fitted panels
#'
#' Given a list of plot-list objects (each produced by \code{build_diag_plots()}),
#' computes shared x and y limits from all \code{$rvf} panels and applies them
#' via \code{coord_cartesian()} so that column 1 is visually comparable across rows.
#'
#' @param ... Two or more named or unnamed plot-list objects. Each must be either
#'   \code{NULL} or a list with at least a \code{$rvf} ggplot element whose
#'   \code{$data} contains columns \code{fitted} and \code{residual}.
#'
#' @return A list of the same length as the input, with shared axis limits
#'   applied to every non-NULL \code{$rvf} panel.
#'
#' @examples
#' synced <- sync_rvf_limits(best_plots, ref_plots)
#' best_plots <- synced[[1]]
#' ref_plots  <- synced[[2]]

sync_rvf_limits <- function(...) {
  plot_lists <- list(...)
  
  # --- extract x or y range from a single plot-list's $rvf data --------------
  get_range <- function(plots, axis) {
    if (is.null(plots)) return(NULL)
    d <- plots$rvf$data
    if (axis == "x") range(d$fitted,   na.rm = TRUE)
    else             range(d$residual, na.rm = TRUE)
  }
  
  # --- compute shared limits across all supplied plot-lists ------------------
  get_shared_lim <- function(axis) {
    ranges <- Filter(Negate(is.null), lapply(plot_lists, get_range, axis = axis))
    if (length(ranges) == 0) NULL else range(unlist(ranges))
  }
  
  shared_xlim <- get_shared_lim("x")
  shared_ylim <- get_shared_lim("y")
  
  # --- apply limits to every non-NULL plot-list -------------------------------
  lapply(plot_lists, function(plots) {
    if (is.null(plots)) return(plots)
    if (!is.null(shared_xlim))
      plots$rvf <- plots$rvf +
        coord_cartesian(xlim = shared_xlim, ylim = shared_ylim)
    plots
  })
}

# ============================================================
# Part 4: check normality of the random effect
# ============================================================

# check random effect normality for console print out
check_re_normality <- function(re_df, muscle_name) {
  sw <- sapply(re_df, function(col) shapiro.test(col)$p.value)
  mvn_res <- tryCatch(
    mvn(re_df, mvnTest = "mardia")$multivariateNormality,
    error = function(e) data.frame(note = "MVN failed", message = e$message)
  )
  list(shapiro_wilk_pvalues = sw, mardia_test = mvn_res)
}

# Helper to extract RE data frame safely
# get_re_df <- function(model) {
#   if (is.null(model)) return(NULL)
#   tryCatch(
#     as.data.frame(ranef(model)),
#     error = function(e) NULL
#   )
# }

get_re_df <- function(model) {
  if (is.null(model)) return(NULL)
  tryCatch({
    re <- ranef(model)
    
    if (inherits(model, "glmmTMB")) {
      df <- as.data.frame(re$cond)
    } else {
      df <- as.data.frame(re)
    }
    
    df
  }, error = function(e) NULL)
}

# Helper to draw a single QQ panel with Shapiro-Wilk result embedded
plot_re_qq <- function(re_vec, panel_title) {
  qqnorm(re_vec, main = panel_title)
  qqline(re_vec)
  
  sw <- tryCatch(shapiro.test(re_vec), error = function(e) NULL)
  
  if (!is.null(sw)) {
    p   <- sw$p.value
    sig <- ifelse(p < 0.001, "***",
                  ifelse(p < 0.01,  "**",
                         ifelse(p < 0.05,  "*", "ns")))
    label <- sprintf("W = %.3f\np = %.4f %s", sw$statistic, p, sig)
    
    # Colour the label red if non-normal (p < 0.05), grey otherwise
    col <- ifelse(p < 0.05, "red", "grey30")
    
    legend("topleft",
           legend  = label,
           bty     = "n",       # no legend box
           text.col = col,
           cex     = 0.85)
  }
}