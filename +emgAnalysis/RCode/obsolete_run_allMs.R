# ====================================================================
# run_allMs.R
#
# Q1 omnibus worker. Fits a single 2-way mixed ANOVA model across all
# muscles (long-format data) with crossed random intercepts on subject
# and muscle:
#   lmer(data ~ group * visit + (1 | subID) + (1 | muscle))
#
# Then:
#   * runs assumption diagnostics (descriptive plots for BOTH raw data
#     and residuals; formal SW + Bartlett tests on RESIDUALS only),
#   * cluster bootstrap (subjects, stratified by group) for CIs on
#     fixed-effect betas and effect sizes,
#   * permutation test via the manual Freedman-Lane routine
#     (.perm_freedman_lane()) -- aovperm cannot express crossed random
#     effects via Error(), so manual FL is the sole permutation method
#     here, called as a helper from anova_helpers.R,
#   * BH-FDR over the 3 model terms on p_primary (handled inline
#     because it's a 3-row family, not a pooled across-muscles family).
#     The FDR-augmented table is written to a SEPARATE file
#     r_perm_fdr_<dataType>.csv with the same column schema as the Q2
#     pooled FDR file produced by obsolete_fdr_correct_pooled() (muscle column
#     prepended, with muscle="allMs"). The plain r_perm_<dataType>.csv
#     keeps the SAME schema as the per-muscle r_perm_<dataType>_<muscle>.csv
#     files emitted by run_one_muscle (no FDR columns), so downstream
#     readers can use one code path for both Q1 and Q2 perm files,
#   * sensitivity analyses (max-RE ladder, lme + varIdent + pdBlocked).
#
# Returns (invisibly) a list with scope = "allMs" and elapsed_secs.
#
# Depends on helpers loaded from anova_helpers.R:
#   .fmt_dur, .elapsed
#   .extract_obs_tables
#   .run_diagnostics
#   .perm_freedman_lane
#   .run_sensitivity, .run_varPerCell
# ====================================================================

.run_allMs <- function(dat_long, n_boot, n_perm,
                       output_dir, dataType, seed,
                       use_parallel, ncpus) {

  cat(sprintf(
    "\n----- Q1 omnibus: %d rows / %d muscles / %d subjects   start: %s -----\n",
    nrow(dat_long), length(unique(dat_long$muscle)),
    length(unique(dat_long$subID)),
    format(Sys.time(), "%H:%M:%S")))
  flush.console()
  t_start <- Sys.time()

  # ----- drop NA rows, set factors -----
  d <- dat_long
  d <- d[!is.na(d$data), ]
  d$subID  <- as.factor(d$subID)
  d$muscle <- as.factor(d$muscle)
  d$group  <- as.factor(d$group)
  d$visit  <- as.factor(d$visit)

  if (nrow(d) == 0) {
    cat("  No non-NA rows for any muscle -- skipping.\n")
    return(invisible(NULL))
  }

  # ==================================================================
  # MAIN OBSERVED MODEL: random intercepts on subID AND muscle
  # ==================================================================
  ctrl <- lmerControl(optimizer = "bobyqa",
                      optCtrl   = list(maxfun = 5e5)) #try more iterations since the model is more complex?
  cat("  main random-effects structure: (1 | subID) + (1 | muscle)\n")
  flush.console()
  m <- lmer(data ~ group * visit + (1 | subID) + (1 | muscle),
            data = d, REML = TRUE, control = ctrl)

  obs      <- .extract_obs_tables(m)
  beta_obs <- obs$beta
  eff_obs  <- obs$eff
  cat(sprintf("  observed model + effect sizes: %s\n",
              .fmt_dur(.elapsed(t_start))))
  flush.console()

  # ==================================================================
  # ASSUMPTION DIAGNOSTICS
  # Produces ONE figure that shows both the raw data view (row 1) and
  # the residual view (row 2). Formal SW + Bartlett tests run on
  # residuals only and are annotated on the residual row of the figure.
  # We capture the one-row violation-driver summary returned by
  # .run_diagnostics() so the entry point can include it in the
  # across-muscles roll-up CSV (Q1 contributes a single row with
  # muscle="allMs").
  # ==================================================================
  #This only works to write locally, if output to server, figure will not save. 
  #If want to skip diagnosis for performance, can comment the following section out, and 
  #uncomment the line to set driver_summary to null
  diag_res <- .run_diagnostics(
    m                   = m,
    d                   = d,
    output_dir          = output_dir,
    fig_name            = "descriptive_allMs",
    label               = sprintf("Q1 omnibus [%s]", dataType),
    summary_muscle_name = "allMs"
  )
  driver_summary <- if (!is.null(diag_res)) diag_res$driver_summary else NULL
  # Uncomment below to skip diagnosis
  # driver_summary <- NULL # skip diagnosis
  
  # ==================================================================
  # CLUSTER BOOTSTRAP (subjects, stratified by group)
  # ==================================================================
  subjects   <- as.character(unique(d$subID))
  n_subj     <- length(subjects)
  beta_names <- beta_obs$Term
  eff_names  <- eff_obs$Term
  n_b        <- length(beta_names)
  n_e        <- length(eff_names)

  subj_group_q1 <- vapply(subjects, function(s) {
    as.character(d$group[d$subID == s][1])
  }, character(1))
  cat(sprintf("  bootstrap stratified by group: %s\n",
              paste(sprintf("%s=%d",
                            names(table(subj_group_q1)),
                            as.integer(table(subj_group_q1))),
                    collapse = ", ")))
  flush.console()

  boot_stat <- function(data_df, i) {
    drawn <- subjects[i]
    parts <- vector("list", length(drawn))
    for (k in seq_along(drawn)) {
      sub       <- d[d$subID == drawn[k], ]
      sub$subID <- paste0(as.character(drawn[k]), "_b", k)
      parts[[k]] <- sub
    }
    bd <- do.call(rbind, parts)
    bd$subID  <- as.factor(bd$subID)
    bd$muscle <- as.factor(bd$muscle)
    bd$group  <- as.factor(bd$group)
    bd$visit  <- as.factor(bd$visit)

    mb <- tryCatch(
      suppressMessages(suppressWarnings(
        lmer(data ~ group * visit + (1 | subID) + (1 | muscle),
             data = bd, REML = TRUE, control = ctrl)
      )),
      error = function(e) NULL
    )
    if (is.null(mb)) return(rep(NA_real_, n_b + 3 * n_e))

    bvec <- fixef(mb)[beta_names]
    etab <- tryCatch(eta_squared(mb)$Eta2_partial,
                     error = function(e) rep(NA_real_, n_e))
    omgb <- tryCatch(omega_squared(mb)$Omega2_partial,
                     error = function(e) rep(NA_real_, n_e))
    cfb  <- tryCatch(cohens_f(mb)$Cohens_f,
                     error = function(e) rep(NA_real_, n_e))
    if (length(etab) != n_e) etab <- rep(NA_real_, n_e)
    if (length(omgb) != n_e) omgb <- rep(NA_real_, n_e)
    if (length(cfb)  != n_e) cfb  <- rep(NA_real_, n_e)
    c(bvec, etab, omgb, cfb)
  }

  if (use_parallel) {
    RNGkind("L'Ecuyer-CMRG"); set.seed(seed)
    cat(sprintf(
      "  bootstrap: %d iterations on %d subjects  (parallel: multicore, ncpus=%d)\n",
      n_boot, n_subj, ncpus))
  } else {
    set.seed(seed)
    cat(sprintf("  bootstrap: %d iterations on %d subjects  (serial)\n",
                n_boot, n_subj))
  }
  flush.console()

  t_boot <- Sys.time()
  cat(sprintf("    [boot] start:  %s\n", format(t_boot, "%H:%M:%S")))
  flush.console()

  if (use_parallel) {
    boot_obj <- boot(data      = data.frame(idx = seq_len(n_subj)),
                     statistic = boot_stat,
                     R         = n_boot,
                     strata    = factor(subj_group_q1),
                     parallel  = "multicore",
                     ncpus     = ncpus)
  } else {
    boot_obj <- boot(data      = data.frame(idx = seq_len(n_subj)),
                     statistic = boot_stat,
                     R         = n_boot,
                     strata    = factor(subj_group_q1))
  }
  cat(sprintf("    [boot] finish: %s   (elapsed %s)\n",
              format(Sys.time(), "%H:%M:%S"),
              .fmt_dur(.elapsed(t_boot))))
  flush.console()

  n_failed <- sum(apply(boot_obj$t, 1, function(r) all(is.na(r))))
  if (n_failed > 0)
    cat(sprintf(
      "  WARNING: %d / %d boot iterations failed (singular/convergence).\n",
      n_failed, n_boot))

  # ----- assemble bootstrap summaries -----
  boot_betas <- boot_obj$t[, 1:n_b, drop = FALSE]
  colnames(boot_betas) <- beta_names
  beta_boot_summary <- data.frame(
    Term         = beta_names,
    Boot_mean    = apply(boot_betas, 2, mean,     na.rm = TRUE),
    Boot_SE      = apply(boot_betas, 2, sd,       na.rm = TRUE),
    Boot_CI_low  = apply(boot_betas, 2, quantile, probs = 0.025, na.rm = TRUE),
    Boot_CI_high = apply(boot_betas, 2, quantile, probs = 0.975, na.rm = TRUE)
  )

  idx_eta <- (n_b + 1)           : (n_b + n_e)
  idx_omg <- (n_b + n_e + 1)     : (n_b + 2 * n_e)
  idx_cf  <- (n_b + 2 * n_e + 1) : (n_b + 3 * n_e)
  boot_eta <- boot_obj$t[, idx_eta, drop = FALSE]
  boot_omg <- boot_obj$t[, idx_omg, drop = FALSE]
  boot_cf  <- boot_obj$t[, idx_cf,  drop = FALSE]

  eff_boot_summary <- data.frame(
    Term                  = eff_names,
    Eta2_boot_mean        = apply(boot_eta, 2, mean,     na.rm = TRUE),
    Eta2_boot_CI_low      = apply(boot_eta, 2, quantile, probs = 0.025, na.rm = TRUE),
    Eta2_boot_CI_high     = apply(boot_eta, 2, quantile, probs = 0.975, na.rm = TRUE),
    Omega2_boot_mean      = apply(boot_omg, 2, mean,     na.rm = TRUE),
    Omega2_boot_CI_low    = apply(boot_omg, 2, quantile, probs = 0.025, na.rm = TRUE),
    Omega2_boot_CI_high   = apply(boot_omg, 2, quantile, probs = 0.975, na.rm = TRUE),
    Cohens_f_boot_mean    = apply(boot_cf,  2, mean,     na.rm = TRUE),
    Cohens_f_boot_CI_low  = apply(boot_cf,  2, quantile, probs = 0.025, na.rm = TRUE),
    Cohens_f_boot_CI_high = apply(boot_cf,  2, quantile, probs = 0.975, na.rm = TRUE)
  )

  # ==================================================================
  # PERMUTATION: manual FL only (via helper) -- aovperm cannot fit
  # crossed random effects.
  # ==================================================================
  cat("  Q1 omnibus has crossed random effects ((1|subID) + (1|muscle)),\n")
  cat("  which permuco::aovperm cannot express via Error(). Using manual\n")
  cat("  Freedman-Lane only -- no aovperm cross-check for Q1.\n")
  cat(sprintf("  permutation: %d perms (manual Freedman-Lane)\n", n_perm))
  t_perm <- Sys.time()
  cat(sprintf("    [perm] start:  %s\n", format(t_perm, "%H:%M:%S")))
  flush.console()

  re_part_q1 <- "(1 | subID) + (1 | muscle)"
  refit_q1 <- function(fchr, dat) {
    tryCatch(
      suppressMessages(suppressWarnings(
        lmer(as.formula(fchr), data = dat,
             REML = FALSE, control = ctrl)
      )),
      error = function(e) NULL
    )
  }
  perm_tbl <- tryCatch(
    .perm_freedman_lane(
      data            = d,
      formula_chr     = paste("data ~ group * visit +", re_part_q1),
      reduced_grp_chr = paste("data ~ visit +",         re_part_q1),
      reduced_vis_chr = paste("data ~ group +",         re_part_q1),
      reduced_int_chr = paste("data ~ group + visit +", re_part_q1),
      n_perm          = n_perm,
      control         = ctrl,
      verbose_label   = "Q1Omnibus",
      refit_fn        = refit_q1
    ),
    error = function(e) {
      cat(sprintf(
        "  manual FL failed: %s; using lmerTest p-values as fallback.\n",
        conditionMessage(e)))
      a3 <- as.data.frame(anova(m, type = 3))
      a3$Term <- rownames(a3); rownames(a3) <- NULL
      pcol_in <- grep("^Pr", names(a3), value = TRUE)[1]
      fcol_in <- grep("^F",  names(a3), value = TRUE)[1]
      data.frame(
        Term              = a3$Term,
        F_obs             = a3[[fcol_in]],
        `manual_FL P(>F)` = a3[[pcol_in]],
        n_perm_eff        = NA_integer_,
        check.names = FALSE, stringsAsFactors = FALSE
      )
    }
  )
  # aovperm column not available for Q1 -- record NA so column structure
  # matches the Q2 output schema.
  perm_tbl$`aovperm P(>F)` <- NA_real_
  perm_tbl$p_primary        <- perm_tbl$`manual_FL P(>F)`
  perm_tbl$p_primary_source <- ifelse(is.na(perm_tbl$`manual_FL P(>F)`),
                                      NA_character_, "manual_FL")

  # ----- BH-FDR across the 3 model terms on p_primary -----
  # Q1 has a tiny family (3 terms), so FDR is computed here rather than
  # going through obsolete_fdr_correct_pooled() which is built for the Q2
  # across-muscles pool. To keep downstream readers simple, we DO NOT
  # fold the FDR columns into perm_tbl (that would make the per-muscle
  # perm CSV schemas differ between Q1 and Q2). Instead we build a
  # separate perm_fdr_tbl that mirrors EXACTLY the schema that
  # obsolete_fdr_correct_pooled() writes for Q2:
  #   muscle, Term, F_obs, `manual_FL P(>F)`, n_perm_eff,
  #   `aovperm P(>F)`, p_primary, p_primary_source, p_fdr_bh, n_tests
  # The `muscle` column is set to "allMs" for all rows.
  perm_fdr_tbl <- perm_tbl
  perm_fdr_tbl$muscle <- "allMs"
  if (any(!is.na(perm_fdr_tbl$p_primary))) {
    perm_fdr_tbl$p_fdr_bh <- p.adjust(perm_fdr_tbl$p_primary, method = "BH")
    perm_fdr_tbl$n_tests  <- nrow(perm_fdr_tbl)
    cat(sprintf(
      "  Q1 Omnibus BH-FDR over %d model terms on p_primary (source=%s)\n",
      nrow(perm_fdr_tbl),
      paste(unique(perm_fdr_tbl$p_primary_source[!is.na(perm_fdr_tbl$p_primary_source)]),
            collapse = ",")))
  } else {
    perm_fdr_tbl$p_fdr_bh <- NA_real_
    perm_fdr_tbl$n_tests  <- NA_integer_
  }
  # Reorder columns to match obsolete_fdr_correct_pooled() exactly:
  # front: muscle, Term; tail: p_fdr_bh, n_tests; everything else
  # preserved in between, in its original order.
  .front <- c("muscle", "Term")
  .tail  <- c("p_fdr_bh", "n_tests")
  .rest  <- setdiff(names(perm_fdr_tbl), c(.front, .tail))
  perm_fdr_tbl <- perm_fdr_tbl[, c(.front, .rest, .tail)]

  cat(sprintf("    [perm] finish: %s   (elapsed %s)\n",
              format(Sys.time(), "%H:%M:%S"),
              .fmt_dur(.elapsed(t_perm))))
  flush.console()

  # ==================================================================
  # WRITE MAIN OUTPUTS
  # ==================================================================
  outpath <- function(kind) file.path(
    output_dir, sprintf("r_%s_%s.csv", kind, dataType))

  write.csv(beta_obs,          outpath("betas"),        row.names = FALSE)
  write.csv(eff_obs,           outpath("effects"),      row.names = FALSE)
  write.csv(beta_boot_summary, outpath("boot_betas"),   row.names = FALSE)
  write.csv(eff_boot_summary,  outpath("boot_effects"), row.names = FALSE)
  # r_perm_<dataType>.csv  -- same schema as the per-muscle perm files
  # produced by run_one_muscle (no FDR columns). Downstream code that
  # reads per-muscle perm files can use the same reader here.
  write.csv(perm_tbl,          outpath("perm"),         row.names = FALSE)
  # r_perm_fdr_<dataType>.csv  -- same schema as the pooled FDR file
  # produced by obsolete_fdr_correct_pooled() for Q2 (muscle column = "allMs",
  # plus p_fdr_bh and n_tests). Downstream code that reads the pooled
  # FDR file for Q2 can use the same reader here.
  write.csv(perm_fdr_tbl,      outpath("perm_fdr"),     row.names = FALSE)
  cat("  wrote 6 main CSVs (allMs)\n")

  # ==================================================================
  # SENSITIVITY: max-RE ladder, observed-only
  # ==================================================================
  sens_dir <- file.path(output_dir, "sensitivity")
  sens_formulas <- list(
    max       = data ~ group * visit + (1 + visit  | subID) + (1 + visit  | muscle),
    uncorr    = data ~ group * visit + (1 + visit || subID) + (1 + visit || muscle),
    intercept = data ~ group * visit + (1 | subID) + (1 | muscle)
  )
  .run_sensitivity(
    d        = d,
    formulas = sens_formulas,
    control  = ctrl,
    sens_dir = sens_dir,
    suffix   = sprintf("_%s_fullMdl", dataType),
    label    = "Q1Omnibus"
  )

  # ==================================================================
  # SENSITIVITY: lme + varIdent + pdBlocked observed-only fit
  # ==================================================================
  .run_varPerCell(
    d        = d,
    scope    = "Q1",
    sens_dir = sens_dir,
    suffix   = sprintf("_%s_varPerCell", dataType),
    label    = "Q1Omnibus"
  )

  total_secs <- .elapsed(t_start)
  cat(sprintf("----- Q1 omnibus done in %s -----\n", .fmt_dur(total_secs)))
  flush.console()

  invisible(list(scope          = "allMs",
                 elapsed_secs   = total_secs,
                 driver_summary = driver_summary))
}
