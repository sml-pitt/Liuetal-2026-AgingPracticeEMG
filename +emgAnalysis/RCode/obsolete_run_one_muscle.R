# ====================================================================
# run_one_muscle.R
#
# Q2 per-muscle worker. Fits a 2-way mixed ANOVA model
#   lmer(data ~ group * visit + (1 | subID))
# for ONE muscle column, then:
#   * runs assumption diagnostics (descriptive plots for BOTH raw data
#     and residuals; formal SW + Bartlett tests on RESIDUALS only),
#   * cluster bootstrap (subjects, stratified by group) for CIs on
#     fixed-effect betas and effect sizes,
#   * permutation test (permuco::aovperm primary; manual Freedman-Lane
#     from .perm_freedman_lane() ONLY as a fallback when aovperm errors
#     out for this muscle),
#   * sensitivity analyses (max-RE ladder, lme + varIdent observed-only).
#
# Returns (invisibly) a small list with the muscle name, elapsed seconds,
# and the final perm_tbl -- the caller (main entry point) pools these
# perm tables across muscles and runs BH-FDR on p_primary.
#
# Depends on helpers loaded from anova_helpers.R:
#   .banner, .fmt_dur, .elapsed
#   .extract_obs_tables
#   .run_diagnostics
#   .perm_freedman_lane
#   .run_sensitivity, .run_varPerCell
# ====================================================================

.run_one_muscle <- function(muscle_name, dat, n_boot, n_perm,
                            output_dir, dataType, seed,
                            muscle_idx, n_muscles,
                            use_parallel, ncpus) {

  cat(sprintf("\n----- [%d/%d] muscle: %s   start: %s -----\n",
              muscle_idx, n_muscles, muscle_name,
              format(Sys.time(), "%H:%M:%S")))
  flush.console()
  t_muscle <- Sys.time()

  # ----- subset to this muscle, drop NA rows -----
  #create a smaller table with only the needed columns, rename muscle_name to data so that the same equation can be used to fit models
  d <- dat[, c("group", "visit", "subID", muscle_name)]
  names(d)[4] <- "data"
  d <- d[!is.na(d$data), ] #drop nan rows

  if (nrow(d) == 0) {
    cat(sprintf("  No non-NA rows for %s -- skipping.\n", muscle_name))
    return(invisible(NULL))
  }

  # ==================================================================
  # MAIN OBSERVED MODEL: random intercept only
  # ==================================================================
  #set up optimizer, useful when fail to converge,
  #BOBYQA (Bound Optimization BY Quadratic Approximation) is a derivative-free numerical optimization algorithm designed to find the minimum of a function with several variables subject to simple box constraints
  #use maxfun to specify the maximum number of function evaluations they will try before giving up
  ctrl_q2 <- lmerControl(optimizer = "bobyqa",
                         optCtrl   = list(maxfun = 2e5))
  cat("  main random-effects structure: (1 | subID)\n")
  flush.console()
  m <- lmer(data ~ group * visit + (1 | subID),
            data = d, REML = TRUE, control = ctrl_q2)

  obs      <- .extract_obs_tables(m)
  beta_obs <- obs$beta #get beta and effect size table from them model
  eff_obs  <- obs$eff

  # ==================================================================
  # ASSUMPTION DIAGNOSTICS
  # Produces ONE figure that shows both the raw data view (row 1) and
  # the residual view (row 2). Formal SW + Bartlett tests run on
  # residuals only and are annotated on the residual row of the figure.
  # We capture the one-row violation-driver summary returned by
  # .run_diagnostics() so the entry point can roll all muscles into one
  # CSV.
  # ==================================================================
  #This only works to write locally, if output to server, figure will not save. 
  #If want to skip diagnosis for performance, can comment the following section out, and 
  #uncomment the line to set driver_summary to null
  diag_res <- .run_diagnostics(
    m                   = m,
    d                   = d,
    output_dir          = output_dir,
    fig_name            = sprintf("descriptive_%s", muscle_name),
    label               = sprintf("%s [%s]", muscle_name, dataType),
    summary_muscle_name = muscle_name
  )
  driver_summary <- if (!is.null(diag_res)) diag_res$driver_summary else NULL
  # Uncomment below to skip diagnosis
  # driver_summary <- NULL # skip diagnosis
  
  # ==================================================================
  # CLUSTER BOOTSTRAP (subjects, stratified by group)
  # ==================================================================
  subjects   <- as.character(unique(d$subID))
  n_subj     <- length(subjects)
  beta_names <- beta_obs$Term #intercept, group2, visit2, group2:visit2
  eff_names  <- eff_obs$Term #group, visit, group:visit
  n_b        <- length(beta_names)
  n_e        <- length(eff_names)

  subj_group_q2 <- vapply(subjects, function(s) {
    as.character(d$group[d$subID == s][1])
  }, character(1)) #return 1 character representing the grouping of each subject
  cat(sprintf("  bootstrap stratified by group: %s\n",
              paste(sprintf("%s=%d",
                            names(table(subj_group_q2)),
                            as.integer(table(subj_group_q2))),
                    collapse = ", ")))
  flush.console()

  boot_stat <- function(data_df, i) {
    drawn <- subjects[i] #this likely returns an array of reordered subjects
    parts <- vector("list", length(drawn))
    for (k in seq_along(drawn)) {
      sub       <- d[d$subID == drawn[k], ]#here find the actual data in the drawn subjects order (e.g., k = 1 and drawn(1) = AUF05)
      sub$subID <- paste0(as.character(drawn[k]), "_b", k) #but use subId assuming this is subject k #will not put AUF05's data in position one and assign ID _b1
      parts[[k]] <- sub
    }
    bd <- do.call(rbind, parts) #this binds the resampled data together in the desired table format to run the lmer model
    bd$subID <- as.factor(bd$subID)
    bd$group <- as.factor(bd$group)
    bd$visit <- as.factor(bd$visit)

    mb <- tryCatch(
      suppressMessages(suppressWarnings(
        lmer(data ~ group * visit + (1 | subID),
             data = bd, REML = TRUE, control = ctrl_q2)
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
    c(bvec, etab, omgb, cfb) #return betas, effect size eta, omg, cohen's f in a list; will assume this list and use index to retrieve the results later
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
                     strata    = factor(subj_group_q2), #this makes sure it resamples within group
                     parallel  = "multicore",
                     ncpus     = ncpus)
  } else {
    boot_obj <- boot(data      = data.frame(idx = seq_len(n_subj)),
                     statistic = boot_stat,
                     R         = n_boot,
                     strata    = factor(subj_group_q2))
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
  #assum return is in this order, first return n_b elements for betas, then n_b+n_e for etas, then omg and cohen f assume etas, omg and cohenf return the same # of elements each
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
  # PERMUTATION: aovperm primary; manual FL only if aovperm fails
  # ==================================================================
  cat(sprintf(
    "  permutation: %d perms (aovperm primary; manual FL only if aovperm fails)\n",
    n_perm))
  t_perm <- Sys.time()
  cat(sprintf("    [perm] start:  %s\n", format(t_perm, "%H:%M:%S")))
  flush.console()

  # ----- aovperm (primary) -----
  perm_aov_tbl <- tryCatch({ #use built in perm (this is equivalanet to the 1|subID model and with visit as repeated measure)
    pm <- aovperm(data ~ group * visit + Error(subID / visit),
                  data = d, np = n_perm)
    tab <- as.data.frame(pm$table)
    tab$Term <- rownames(tab); rownames(tab) <- NULL
    pcol_aov <- if ("permutation P(>F)" %in% names(tab)) "permutation P(>F)" else
                if ("parametric P(>F)"  %in% names(tab)) "parametric P(>F)"  else NA_character_
    fcol_aov <- grep("^F$", names(tab), value = TRUE)
    if (length(fcol_aov) == 0L) fcol_aov <- grep("^F", names(tab), value = TRUE)
    fcol_aov <- if (length(fcol_aov) > 0L) fcol_aov[1] else NA_character_
    if (!is.na(pcol_aov)) {
      data.frame(
        Term            = tab$Term,
        F_obs           = if (!is.na(fcol_aov)) tab[[fcol_aov]] else NA_real_,
        `aovperm P(>F)` = tab[[pcol_aov]],
        check.names = FALSE, stringsAsFactors = FALSE)
    } else NULL
  }, error = function(e) {
    cat(sprintf("  aovperm failed: %s\n", conditionMessage(e)))
    NULL
  })

  # ----- manual FL fallback (only if aovperm did not produce a result) -----
  if (is.null(perm_aov_tbl)) {
    cat("  aovperm unavailable for this muscle; falling back to manual Freedman-Lane.\n")
    flush.console()
    refit_q2 <- function(fchr, dat) {
      tryCatch(
        suppressMessages(suppressWarnings(
          lmer(as.formula(fchr), data = dat,
               REML = FALSE, control = ctrl_q2)
        )),
        error = function(e) NULL
      )
    }
    re_part_q2 <- "(1 | subID)"
    perm_fl_tbl <- tryCatch(
      .perm_freedman_lane(
        data            = d,
        formula_chr     = paste("data ~ group * visit +", re_part_q2),
        reduced_grp_chr = paste("data ~ visit +",         re_part_q2),
        reduced_vis_chr = paste("data ~ group +",         re_part_q2),
        reduced_int_chr = paste("data ~ group + visit +", re_part_q2),
        n_perm          = n_perm,
        control         = ctrl_q2,
        verbose_label   = sprintf("Q2PerMuscle:%s", muscle_name),
        refit_fn        = refit_q2
      ),
      error = function(e) {
        cat(sprintf("  manual FL failed: %s\n", conditionMessage(e)))
        NULL
      }
    )
  } else {
    perm_fl_tbl <- NULL
  }

  # ----- assemble perm_tbl with stable column schema -----
  # Schema: Term, F_obs, `manual_FL P(>F)`, n_perm_eff, `aovperm P(>F)`,
  #         p_primary, p_primary_source
  if (!is.null(perm_aov_tbl)) {
    perm_tbl <- data.frame(
      Term              = perm_aov_tbl$Term,
      F_obs             = perm_aov_tbl$F_obs,
      `manual_FL P(>F)` = NA_real_,
      n_perm_eff        = NA_integer_,
      `aovperm P(>F)`   = perm_aov_tbl$`aovperm P(>F)`,
      check.names = FALSE, stringsAsFactors = FALSE
    )
  } else if (!is.null(perm_fl_tbl)) {
    perm_tbl <- perm_fl_tbl
    perm_tbl$`aovperm P(>F)` <- NA_real_
  } else {
    perm_tbl <- data.frame(
      Term              = c("group", "visit", "group:visit"),
      F_obs             = NA_real_,
      `manual_FL P(>F)` = NA_real_,
      n_perm_eff        = NA_integer_,
      `aovperm P(>F)`   = NA_real_,
      check.names = FALSE, stringsAsFactors = FALSE
    )
  }
  perm_tbl <- perm_tbl[match(c("group", "visit", "group:visit"),
                             perm_tbl$Term), ]
  rownames(perm_tbl) <- NULL

  # p_primary: prefer aovperm; fall back to manual_FL where aovperm is NA.
  perm_tbl$p_primary <- ifelse(
    !is.na(perm_tbl$`aovperm P(>F)`),
    perm_tbl$`aovperm P(>F)`,
    perm_tbl$`manual_FL P(>F)`
  )
  perm_tbl$p_primary_source <- ifelse(
    !is.na(perm_tbl$`aovperm P(>F)`), "aovperm",
    ifelse(!is.na(perm_tbl$`manual_FL P(>F)`), "manual_FL", NA_character_)
  )

  cat(sprintf("    [perm] finish: %s   (elapsed %s)\n",
              format(Sys.time(), "%H:%M:%S"),
              .fmt_dur(.elapsed(t_perm))))
  flush.console()

  # ==================================================================
  # WRITE MAIN OUTPUTS
  # ==================================================================
  outpath <- function(kind) file.path(
    output_dir, sprintf("r_%s_%s_%s.csv", kind, dataType, muscle_name))

  write.csv(beta_obs,          outpath("betas"),        row.names = FALSE)
  write.csv(eff_obs,           outpath("effects"),      row.names = FALSE)
  write.csv(beta_boot_summary, outpath("boot_betas"),   row.names = FALSE)
  write.csv(eff_boot_summary,  outpath("boot_effects"), row.names = FALSE)
  write.csv(perm_tbl,          outpath("perm"),         row.names = FALSE)
  cat(sprintf("  wrote 5 main CSVs for %s\n", muscle_name))

  # ==================================================================
  # SENSITIVITY: max-RE ladder, observed-only
  # ==================================================================
  sens_dir <- file.path(output_dir, "sensitivity")
  sens_formulas <- list(
    max       = data ~ group * visit + (1 + visit  | subID),
    uncorr    = data ~ group * visit + (1 + visit || subID),
    intercept = data ~ group * visit + (1 | subID)
  )
  .run_sensitivity(
    d        = d,
    formulas = sens_formulas,
    control  = ctrl_q2,
    sens_dir = sens_dir,
    suffix   = sprintf("_%s_%s_fullMdl", dataType, muscle_name),
    label    = sprintf("Q2PerMuscle:%s", muscle_name)
  )

  # ==================================================================
  # SENSITIVITY: lme + varIdent observed-only (cell-wise residual SD)
  # ==================================================================
  .run_varPerCell(
    d        = d,
    scope    = "Q2",
    sens_dir = sens_dir,
    suffix   = sprintf("_%s_%s_varPerCell", dataType, muscle_name),
    label    = sprintf("Q2PerMuscle:%s", muscle_name)
  )

  total_secs <- .elapsed(t_muscle)
  cat(sprintf("----- [%d/%d] muscle %s done in %s -----\n",
              muscle_idx, n_muscles, muscle_name,
              .fmt_dur(total_secs)))
  flush.console()

  invisible(list(muscle         = muscle_name,
                 elapsed_secs   = total_secs,
                 perm_tbl       = perm_tbl,
                 driver_summary = driver_summary))
}
