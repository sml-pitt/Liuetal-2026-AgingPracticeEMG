# ====================================================================
# run_pooled.R
#
# Generic pooled (long-format) worker. Used for:
#   * Q1   : pooled 2-way (group * visit) in Condition A
#            formula = data ~ group * visit + RE
#              RE = (1|subID) + (1|muscle)  for standard cases
#              RE = (1|subID)                for emgnorm_allMs special case
#            terms_to_test = c("group", "visit", "group:visit")
#
#   * Q1.2 / Q2.2 : pooled 3-way (group * visit * condition) on stacked
#                   A + B data
#            formula = data ~ group * visit * condition + (1|subID) + (1|muscle)
#            terms_to_test depend on which path was taken (interaction
#              path: c("group:visit:condition"); main-effects path:
#              c("group:condition", "visit:condition"))
#
# Inputs:
#   dat_long          long-format data.frame with $group, $visit, $subID,
#                     $data, optionally $muscle and $condition
#   formula_full_chr  character string of the full lmer formula
#   reduced_chrs      named list (term -> character string) of reduced
#                     formulas used by Freedman-Lane; one entry per
#                     within-subject term being tested. Subject-level
#                     terms (group) don't need a reduced formula -- the
#                     FL helper handles them via subject-level relabel.
#   terms_to_test     character vector of fixed-effect terms whose
#                     permutation p-values + bootstrap CIs are wanted
#   sens_formulas     named list of formulas for the sensitivity ladder
#                     (defaults supplied if NULL)
#
# Outputs (CSV) written under matlab_output_dir:
#   r_<output_tag>_betas_<dataType>.csv
#   r_<output_tag>_effects_<dataType>.csv
#   r_<output_tag>_boot_betas_<dataType>.csv
#   r_<output_tag>_boot_effects_<dataType>.csv     (etaG, etaP, omega, cohf)
#   r_<output_tag>_perm_<dataType>.csv             (manual FL p-values)
#   <output_tag>_descriptive.png + assumption CSV
#   sensitivity/r_betas<...>.csv, r_effects<...>.csv
#
# Returns (invisibly) a list with:
#   perm_tbl        permutation results data.frame
#   boot_res        full cluster-bootstrap result (with $dist)
#   beta_obs, eff_obs
#   driver_summary  one-row violation-driver summary
#   sens_rung       which RE rung the sensitivity ladder ended up on
# ====================================================================

.run_pooled <- function(dat_long,
                        n_boot, n_perm,
                        output_dir, dataType, seed,
                        use_parallel, ncpus,
                        formula_full_chr,
                        reduced_chrs,
                        terms_to_test,
                        output_tag       = "pooled",
                        diag_fig_name    = NULL,
                        diag_label       = NULL,
                        sens_formulas    = NULL,
                        sens_suffix      = NULL,
                        run_varPerCell   = TRUE,
                        varPerCell_scope = "Q1",
                        # ---- NEW: gating flags for follow-ups -----------
                        # These default to TRUE so the existing callers
                        # (Q1 pooled in A) are unchanged. The pipeline
                        # passes run_bootstrap = run_diagnostics =
                        # run_sensitivity = FALSE for the pooled 3-way
                        # spec follow-ups (1.2 and 1.3), where the
                        # decision rides purely on the permutation
                        # p-value for the condition-interaction term(s)
                        # and bootstrap CIs, diagnostics, and the
                        # RE-structure sensitivity ladder are not part
                        # of the inferential gate.
                        run_bootstrap    = TRUE,
                        run_diagnostics  = TRUE,
                        run_sensitivity  = TRUE) {

  cat(sprintf(
    "\n----- [%s] pooled model: %d rows, %d subjects   start: %s -----\n",
    output_tag, nrow(dat_long), length(unique(dat_long$subID)),
    format(Sys.time(), "%H:%M:%S")))
  flush.console()
  t_start <- Sys.time()

  # ----- factorize ----------------------------------------------------
  d <- dat_long
  d <- d[!is.na(d$data), ]
  d$subID <- as.factor(d$subID)
  d$group <- as.factor(d$group)
  d$visit <- as.factor(d$visit)
  if ("muscle"    %in% names(d)) d$muscle    <- as.factor(d$muscle)
  if ("condition" %in% names(d)) d$condition <- as.factor(d$condition)

  if (nrow(d) == 0) {
    cat(sprintf("  [%s] No non-NA rows -- skipping.\n", output_tag))
    return(invisible(NULL))
  }

  # ----- main observed model -----------------------------------------
  ctrl <- lmerControl(optimizer = "bobyqa",
                      optCtrl   = list(maxfun = 5e5))
  cat(sprintf("  [%s] formula: %s\n", output_tag, formula_full_chr))
  flush.console()

  m <- tryCatch(
    lmer(as.formula(formula_full_chr),
         data = d, REML = TRUE, control = ctrl),
    error = function(e) {
      cat(sprintf("  [%s] ERROR fitting main model: %s\n",
                  output_tag, conditionMessage(e)))
      NULL
    }
  )
  if (is.null(m)) return(invisible(NULL))

  obs      <- .extract_obs_tables(m)
  beta_obs <- obs$beta
  eff_obs  <- obs$eff
  cat(sprintf("  [%s] observed model + effect sizes: %s\n",
              output_tag, .fmt_dur(.elapsed(t_start))))
  flush.console()

  # ----- diagnostics --------------------------------------------------
  # KEEP the existing diagnostic + violation-driver logic intact.
  # For 3-way data the descriptive plots still use the 2-way (group x
  # visit) cell layout; condition contributes to residuals and is
  # visible via the per-cell residual SDs.
  # GATED: skipped when run_diagnostics = FALSE (follow-up callers).
  driver_summary <- NULL
  if (run_diagnostics) {
    if (is.null(diag_fig_name)) diag_fig_name <- sprintf("descriptive_%s", output_tag)
    if (is.null(diag_label))    diag_label    <- sprintf("%s [%s]", output_tag, dataType)
    diag_res <- .run_diagnostics(
      m                   = m,
      d                   = d,
      output_dir          = output_dir,
      fig_name            = diag_fig_name,
      label               = diag_label,
      summary_muscle_name = output_tag
    )
    driver_summary <- if (!is.null(diag_res)) diag_res$driver_summary else NULL
  } else {
    cat(sprintf("  [%s] diagnostics SKIPPED (run_diagnostics = FALSE)\n",
                output_tag))
  }

  # ----- bootstrap (full betas + 4 ES) -------------------------------
  # GATED: skipped when run_bootstrap = FALSE (follow-up callers). In
  # the follow-up 3-way model the specificity decision rides on the
  # FL permutation p-value for the condition-interaction term;
  # bootstrap CIs on betas / eta^2_G / eta^2_p / omega / Cohen's f
  # are descriptive only and not used by the gate.
  beta_names <- beta_obs$Term
  eff_names  <- eff_obs$Term

  if (run_bootstrap) {
    boot_res <- tryCatch(
      .cluster_boot_full(
        d            = d,
        formula_str  = formula_full_chr,
        beta_names   = beta_names,
        eff_names    = eff_names,
        n_boot       = n_boot,
        use_parallel = use_parallel,
        ncpus        = ncpus,
        seed         = seed,
        ctrl         = ctrl,
        cluster_var  = "subID",
        verbose_label = output_tag
      ),
      error = function(e) {
        cat(sprintf("  [%s] cluster bootstrap failed: %s\n",
                    output_tag, conditionMessage(e)))
        NULL
      }
    )
  } else {
    cat(sprintf("  [%s] cluster bootstrap SKIPPED (run_bootstrap = FALSE)\n",
                output_tag))
    boot_res <- NULL
  }

  if (!is.null(boot_res)) {
    beta_boot_summary <- boot_res$summary$beta

    eff_boot_summary <- data.frame(
      Term                  = eff_names,
      Eta2G_boot_mean       = boot_res$summary$etaG$Boot_mean,
      Eta2G_boot_CI_low     = boot_res$summary$etaG$Boot_CI_low,
      Eta2G_boot_CI_high    = boot_res$summary$etaG$Boot_CI_high,
      Eta2_boot_mean        = boot_res$summary$etaP$Boot_mean,
      Eta2_boot_CI_low      = boot_res$summary$etaP$Boot_CI_low,
      Eta2_boot_CI_high     = boot_res$summary$etaP$Boot_CI_high,
      Omega2_boot_mean      = boot_res$summary$omega$Boot_mean,
      Omega2_boot_CI_low    = boot_res$summary$omega$Boot_CI_low,
      Omega2_boot_CI_high   = boot_res$summary$omega$Boot_CI_high,
      Cohens_f_boot_mean    = boot_res$summary$cohf$Boot_mean,
      Cohens_f_boot_CI_low  = boot_res$summary$cohf$Boot_CI_low,
      Cohens_f_boot_CI_high = boot_res$summary$cohf$Boot_CI_high,
      stringsAsFactors = FALSE
    )
  } else {
    beta_boot_summary <- data.frame(Term = beta_names, Boot_mean = NA_real_,
                                    Boot_SE = NA_real_, Boot_CI_low = NA_real_,
                                    Boot_CI_high = NA_real_,
                                    stringsAsFactors = FALSE)
    eff_boot_summary  <- data.frame(Term = eff_names,
                                    Eta2G_boot_mean = NA_real_,
                                    Eta2G_boot_CI_low = NA_real_,
                                    Eta2G_boot_CI_high = NA_real_,
                                    Eta2_boot_mean = NA_real_,
                                    Eta2_boot_CI_low = NA_real_,
                                    Eta2_boot_CI_high = NA_real_,
                                    Omega2_boot_mean = NA_real_,
                                    Omega2_boot_CI_low = NA_real_,
                                    Omega2_boot_CI_high = NA_real_,
                                    Cohens_f_boot_mean = NA_real_,
                                    Cohens_f_boot_CI_low = NA_real_,
                                    Cohens_f_boot_CI_high = NA_real_,
                                    stringsAsFactors = FALSE)
  }

  # ----- permutation (manual Freedman-Lane) ---------------------------
  # For pooled models with crossed RE we cannot use permuco::aovperm
  # (it doesn't express crossed REs via Error()). We use the manual FL
  # helper. For 2-way we use .perm_freedman_lane; for 3-way (any term
  # in terms_to_test contains "condition") we use
  # .perm_freedman_lane_3way.
  is_3way <- any(grepl("condition", terms_to_test))
  cat(sprintf("  [%s] permutation: %d perms (manual Freedman-Lane, %s)\n",
              output_tag, n_perm, if (is_3way) "3-way" else "2-way"))
  t_perm <- Sys.time()

  refit_fn <- function(fchr, dat) {
    tryCatch(
      suppressMessages(suppressWarnings(
        lmer(as.formula(fchr), data = dat,
             REML = FALSE, control = ctrl)
      )),
      error = function(e) NULL
    )
  }

  if (is_3way) {
    perm_tbl <- tryCatch(
      .perm_freedman_lane_3way(
        data           = d,
        formula_chr    = formula_full_chr,
        reduced_chrs   = reduced_chrs,
        terms_to_test  = terms_to_test,
        n_perm         = n_perm,
        control        = ctrl,
        verbose_label  = output_tag,
        refit_fn       = refit_fn
      ),
      error = function(e) {
        cat(sprintf("  [%s] manual FL 3-way failed: %s\n",
                    output_tag, conditionMessage(e)))
        data.frame(Term = terms_to_test, F_obs = NA_real_,
                   `manual_FL P(>F)` = NA_real_, n_perm_eff = NA_integer_,
                   check.names = FALSE, stringsAsFactors = FALSE)
      }
    )
  } else {
    perm_tbl <- tryCatch(
      .perm_freedman_lane(
        data            = d,
        formula_chr     = formula_full_chr,
        reduced_grp_chr = reduced_chrs[["group"]],
        reduced_vis_chr = reduced_chrs[["visit"]],
        reduced_int_chr = reduced_chrs[["group:visit"]],
        n_perm          = n_perm,
        control         = ctrl,
        verbose_label   = output_tag,
        refit_fn        = refit_fn
      ),
      error = function(e) {
        cat(sprintf("  [%s] manual FL 2-way failed: %s\n",
                    output_tag, conditionMessage(e)))
        data.frame(
          Term              = c("group", "visit", "group:visit"),
          F_obs             = NA_real_,
          `manual_FL P(>F)` = NA_real_,
          n_perm_eff        = NA_integer_,
          check.names = FALSE, stringsAsFactors = FALSE
        )
      }
    )
  }
  perm_tbl$`aovperm P(>F)` <- NA_real_
  perm_tbl$p_primary        <- perm_tbl$`manual_FL P(>F)`
  perm_tbl$p_primary_source <- ifelse(is.na(perm_tbl$`manual_FL P(>F)`),
                                      NA_character_, "manual_FL")
  cat(sprintf("    [%s] perm finished in %s\n",
              output_tag, .fmt_dur(.elapsed(t_perm))))
  flush.console()

  # ----- write CSVs ---------------------------------------------------
  outpath <- function(kind) file.path(
    output_dir, sprintf("r_%s_%s_%s.csv", output_tag, kind, dataType))

  write.csv(beta_obs,          outpath("betas"),        row.names = FALSE)
  write.csv(eff_obs,           outpath("effects"),      row.names = FALSE)
  if (run_bootstrap) {
    write.csv(beta_boot_summary, outpath("boot_betas"),   row.names = FALSE)
    write.csv(eff_boot_summary,  outpath("boot_effects"), row.names = FALSE)
  }
  write.csv(perm_tbl,          outpath("perm"),         row.names = FALSE)
  cat(sprintf("  [%s] wrote %d main CSVs\n",
              output_tag, if (run_bootstrap) 5L else 3L))

  # ----- sensitivity --------------------------------------------------
  # GATED: skipped when run_sensitivity = FALSE (follow-up callers).
  # The RE-structure sensitivity ladder and varPerCell diagnostic are
  # checks on the main inferential model (Q1 in A); the follow-up
  # 3-way model is a gate, not a headline inference, so re-running
  # these checks there isn't informative.
  sens_rung <- NULL
  if (run_sensitivity) {
    if (is.null(sens_suffix)) sens_suffix <- sprintf("_%s_%s", output_tag, dataType)
    if (!is.null(sens_formulas)) {
      sens_dir <- file.path(output_dir, "sensitivity")
      sens_rung <- .run_sensitivity(
        d        = d,
        formulas = sens_formulas,
        control  = ctrl,
        sens_dir = sens_dir,
        suffix   = sens_suffix,
        label    = output_tag
      )
      if (run_varPerCell) {
        .run_varPerCell(
          d        = d,
          scope    = varPerCell_scope,
          sens_dir = sens_dir,
          suffix   = paste0(sens_suffix, "_varPerCell"),
          label    = output_tag
        )
      }
    }
  } else {
    cat(sprintf(
      "  [%s] sensitivity ladder + varPerCell SKIPPED (run_sensitivity = FALSE)\n",
      output_tag))
  }

  total_secs <- .elapsed(t_start)
  cat(sprintf("----- [%s] pooled model done in %s -----\n",
              output_tag, .fmt_dur(total_secs)))
  flush.console()

  invisible(list(
    output_tag        = output_tag,
    elapsed_secs      = total_secs,
    formula_full_chr  = formula_full_chr,
    perm_tbl          = perm_tbl,
    beta_obs          = beta_obs,
    eff_obs           = eff_obs,
    beta_boot_summary = beta_boot_summary,
    eff_boot_summary  = eff_boot_summary,
    boot_res          = boot_res,    # full distributions (for TOST + diagnostics)
    driver_summary    = driver_summary,
    sens_rung         = sens_rung
  ))
}
