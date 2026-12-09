# ====================================================================
# run_per_muscle.R
#
# Generic per-muscle worker. Used for:
#
#   * Q1.1 / Q2.1 : per-muscle 2-way (group * visit) follow-ups in
#                   condition A.
#         formula      = data ~ group * visit + (1 | subID)
#         aov_formula  = data ~ group * visit + Error(subID/visit)
#         terms_to_test (interaction path) = c("group:visit")
#         terms_to_test (main-effects path) = c("group", "visit")
#
#   * Q1.3 / Q2.3 : per-muscle 3-way (group * visit * condition)
#                   specificity follow-ups, fit on stacked A+B data
#                   for one muscle.
#         formula      = data ~ group * visit * condition + (1 | subID)
#         aov_formula  = data ~ group * visit * condition +
#                          Error(subID/(visit*condition))
#         terms_to_test (interaction path) = c("group:visit:condition")
#         terms_to_test (main-effects path) = c("group:condition",
#                                                "visit:condition")
#
# The worker also accepts an optional condition-B per-muscle data
# frame and a vector of term-names to TOST in B; when supplied, it
# produces one TOST row per term (etaG upper-90% < SESOI -> equivalent).
#
# Input data structure:
#   `dat_one` is a long-format data.frame with at least
#     group, visit, subID, data
#   For 3-way models it must also contain `condition`. The caller is
#   responsible for filtering to a single muscle and (for 3-way)
#   stacking A + B rows for that muscle.
#
# Output CSVs (per-muscle):
#   r_<output_tag>_betas_<dataType>_<muscle>.csv
#   r_<output_tag>_effects_<dataType>_<muscle>.csv
#   r_<output_tag>_boot_betas_<dataType>_<muscle>.csv
#   r_<output_tag>_boot_effects_<dataType>_<muscle>.csv
#   r_<output_tag>_perm_<dataType>_<muscle>.csv
#   r_<output_tag>_tost_<dataType>_<muscle>.csv     (only if TOST run)
#   sensitivity/r_betas<...>.csv, r_effects<...>.csv
#
# Returns (invisibly):
#   muscle, elapsed_secs, formula_full_chr, perm_tbl,
#   beta_obs, eff_obs, beta_boot_summary, eff_boot_summary,
#   boot_res, tost_tbl, driver_summary, sens_rung
# ====================================================================

.run_per_muscle <- function(muscle_name,
                            dat_one,
                            n_boot, n_perm,
                            output_dir, dataType, seed,
                            muscle_idx, n_muscles,
                            use_parallel, ncpus,
                            formula_full_chr,
                            aov_formula_chr,
                            reduced_chrs,
                            terms_to_test,
                            output_tag       = "per_muscle",
                            sens_formulas    = NULL,
                            varPerCell_scope = "Q2",
                            run_varPerCell   = TRUE,
                            # TOST-in-comparator add-on
                            dat_B_one        = NULL,
                            tost_term        = NULL,
                            tost_formula_chr = NULL,
                            sesoi_etaG       = .SESOI_ETAG_DEFAULT,
                            # ---- NEW: gating flags for follow-ups -----------
                            # Default TRUE so the existing Q1.1 / Q2.1 callers
                            # (per-muscle 2-way in A) are unchanged. The
                            # pipeline passes run_bootstrap = run_diagnostics
                            # = run_sensitivity = FALSE for the per-muscle
                            # 3-way spec follow-ups (2.1 and 2.2), where the
                            # decision rides purely on the permutation
                            # p-value for the condition-interaction term.
                            # The TOST in the comparator still bootstraps
                            # (equivalence inference requires it), but only
                            # ONCE per comparator (not once per term).
                            run_bootstrap    = TRUE,
                            run_diagnostics  = TRUE,
                            run_sensitivity  = TRUE,
                            # Optional explicit comparator label ("B" or "C")
                            # to clarify TOST log messages and verbose tags
                            # when called from the follow-up 2.2 (vs C) path.
                            comparator_label = "B") {

  cat(sprintf("\n----- [%s] [%d/%d] muscle: %s   start: %s -----\n",
              output_tag, muscle_idx, n_muscles, muscle_name,
              format(Sys.time(), "%H:%M:%S")))
  flush.console()
  t_muscle <- Sys.time()

  # ----- factorize ---------------------------------------------------
  d <- dat_one
  d <- d[!is.na(d$data), ]
  if (nrow(d) == 0L) {
    cat(sprintf("  [%s] no non-NA rows for %s -- skipping.\n",
                output_tag, muscle_name))
    return(invisible(NULL))
  }
  d$subID <- as.factor(d$subID)
  d$group <- as.factor(d$group)
  d$visit <- as.factor(d$visit)
  if ("condition" %in% names(d)) d$condition <- as.factor(d$condition)

  is_3way <- any(grepl("condition", terms_to_test)) ||
             grepl("condition", formula_full_chr)

  # ----- main observed model -----------------------------------------
  ctrl <- lmerControl(optimizer = "bobyqa",
                      optCtrl   = list(maxfun = 2e5))
  cat(sprintf("  [%s] formula: %s\n", output_tag, formula_full_chr))
  flush.console()

  m <- tryCatch(
    lmer(as.formula(formula_full_chr),
         data = d, REML = TRUE, control = ctrl),
    error = function(e) {
      cat(sprintf("  [%s] ERROR fitting main model on %s: %s\n",
                  output_tag, muscle_name, conditionMessage(e)))
      NULL
    }
  )
  if (is.null(m)) return(invisible(NULL))

  obs      <- .extract_obs_tables(m)
  beta_obs <- obs$beta
  eff_obs  <- obs$eff

  # ----- diagnostics --------------------------------------------------
  # KEEP existing diagnostic + violation-driver logic intact.
  # For 3-way per-muscle data the descriptive plots still use group x
  # visit panels; condition contributes to residuals.
  # GATED: skipped when run_diagnostics = FALSE (follow-up callers).
  driver_summary <- NULL
  if (run_diagnostics) {
    diag_res <- tryCatch(
      .run_diagnostics(
        m                   = m,
        d                   = d,
        output_dir          = output_dir,
        fig_name            = sprintf("descriptive_%s_%s", output_tag, muscle_name),
        label               = sprintf("%s [%s][%s]",
                                       muscle_name, dataType, output_tag),
        summary_muscle_name = muscle_name
      ),
      error = function(e) {
        cat(sprintf("  [%s] diagnostics on %s failed: %s\n",
                    output_tag, muscle_name, conditionMessage(e)))
        NULL
      }
    )
    driver_summary <- if (!is.null(diag_res)) diag_res$driver_summary else NULL
  } else {
    cat(sprintf("  [%s:%s] diagnostics SKIPPED (run_diagnostics = FALSE)\n",
                output_tag, muscle_name))
  }

  # ----- bootstrap (full betas + 4 effect sizes) ---------------------
  # GATED: skipped when run_bootstrap = FALSE (follow-up callers).
  # For the per-muscle 3-way spec follow-up the decision rides on the
  # FL permutation p-value for the condition-interaction term; the
  # 4 effect-size CIs on the 3-way fit are descriptive only.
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
        verbose_label = sprintf("%s:%s", output_tag, muscle_name)
      ),
      error = function(e) {
        cat(sprintf("  [%s] cluster bootstrap failed on %s: %s\n",
                    output_tag, muscle_name, conditionMessage(e)))
        NULL
      }
    )
  } else {
    cat(sprintf(
      "  [%s:%s] cluster bootstrap SKIPPED (run_bootstrap = FALSE)\n",
      output_tag, muscle_name))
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
    beta_boot_summary <- data.frame(Term = beta_names,
                                    Boot_mean = NA_real_, Boot_SE = NA_real_,
                                    Boot_CI_low = NA_real_, Boot_CI_high = NA_real_,
                                    stringsAsFactors = FALSE)
    eff_boot_summary <- data.frame(Term = eff_names,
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

  # ----- permutation: aovperm primary, manual FL fallback ------------
  cat(sprintf(
    "  [%s] permutation: %d perms on %s (aovperm primary; manual FL fallback; %s)\n",
    output_tag, n_perm, muscle_name, if (is_3way) "3-way" else "2-way"))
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

  # ----- aovperm primary -----
  perm_aov_tbl <- NULL
  if (is_3way) {
    aov_out <- .perm_aovperm_3way(
      data          = d,
      n_perm        = n_perm,
      terms_to_test = c("group", "visit", "condition",
                        "group:visit", "group:condition",
                        "visit:condition", "group:visit:condition"),
      verbose_label = sprintf("%s:%s", output_tag, muscle_name)
    )
    if (!is.null(aov_out)) perm_aov_tbl <- aov_out
  } else {
    perm_aov_tbl <- tryCatch({
      pm <- aovperm(as.formula(aov_formula_chr),
                    data = d, np = n_perm)
      tab <- as.data.frame(pm$table)
      tab$Term <- rownames(tab); rownames(tab) <- NULL
      pcol <- if ("permutation P(>F)" %in% names(tab)) "permutation P(>F)" else
              if ("parametric P(>F)"  %in% names(tab)) "parametric P(>F)"  else NA_character_
      fcol <- grep("^F$", names(tab), value = TRUE)
      if (length(fcol) == 0L) fcol <- grep("^F", names(tab), value = TRUE)
      fcol <- if (length(fcol) > 0L) fcol[1] else NA_character_
      if (!is.na(pcol)) {
        data.frame(
          Term            = tab$Term,
          F_obs           = if (!is.na(fcol)) tab[[fcol]] else NA_real_,
          `aovperm P(>F)` = tab[[pcol]],
          check.names = FALSE, stringsAsFactors = FALSE)
      } else NULL
    }, error = function(e) {
      cat(sprintf("  [%s:%s] aovperm failed: %s\n",
                  output_tag, muscle_name, conditionMessage(e)))
      NULL
    })
  }

  # ----- manual FL fallback (if aovperm didn't produce a result) -----
  perm_fl_tbl <- NULL
  if (is.null(perm_aov_tbl)) {
    cat(sprintf(
      "  [%s:%s] aovperm unavailable; falling back to manual Freedman-Lane.\n",
      output_tag, muscle_name))
    flush.console()
    if (is_3way) {
      perm_fl_tbl <- tryCatch(
        .perm_freedman_lane_3way(
          data           = d,
          formula_chr    = formula_full_chr,
          reduced_chrs   = reduced_chrs,
          terms_to_test  = c("group", "visit", "condition",
                             "group:visit", "group:condition",
                             "visit:condition", "group:visit:condition"),
          n_perm         = n_perm,
          control        = ctrl,
          verbose_label  = sprintf("%s:%s", output_tag, muscle_name),
          refit_fn       = refit_fn
        ),
        error = function(e) {
          cat(sprintf("  [%s:%s] manual FL 3-way failed: %s\n",
                      output_tag, muscle_name, conditionMessage(e)))
          NULL
        }
      )
    } else {
      perm_fl_tbl <- tryCatch(
        .perm_freedman_lane(
          data            = d,
          formula_chr     = formula_full_chr,
          reduced_grp_chr = reduced_chrs[["group"]],
          reduced_vis_chr = reduced_chrs[["visit"]],
          reduced_int_chr = reduced_chrs[["group:visit"]],
          n_perm          = n_perm,
          control         = ctrl,
          verbose_label   = sprintf("%s:%s", output_tag, muscle_name),
          refit_fn        = refit_fn
        ),
        error = function(e) {
          cat(sprintf("  [%s:%s] manual FL 2-way failed: %s\n",
                      output_tag, muscle_name, conditionMessage(e)))
          NULL
        }
      )
    }
  }

  # ----- assemble perm_tbl with stable schema -----
  all_terms_2way <- c("group", "visit", "group:visit")
  all_terms_3way <- c("group", "visit", "condition",
                      "group:visit", "group:condition",
                      "visit:condition", "group:visit:condition")
  all_terms <- if (is_3way) all_terms_3way else all_terms_2way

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
      Term              = all_terms,
      F_obs             = NA_real_,
      `manual_FL P(>F)` = NA_real_,
      n_perm_eff        = NA_integer_,
      `aovperm P(>F)`   = NA_real_,
      check.names = FALSE, stringsAsFactors = FALSE
    )
  }
  # Reorder rows
  perm_tbl <- perm_tbl[match(all_terms, perm_tbl$Term), ]
  perm_tbl$Term <- all_terms
  rownames(perm_tbl) <- NULL

  perm_tbl$p_primary <- ifelse(
    !is.na(perm_tbl$`aovperm P(>F)`),
    perm_tbl$`aovperm P(>F)`,
    perm_tbl$`manual_FL P(>F)`
  )
  perm_tbl$p_primary_source <- ifelse(
    !is.na(perm_tbl$`aovperm P(>F)`), "aovperm",
    ifelse(!is.na(perm_tbl$`manual_FL P(>F)`),
           "manual_FL", NA_character_)
  )

  cat(sprintf("    [%s:%s] perm finished in %s\n",
              output_tag, muscle_name,
              .fmt_dur(.elapsed(t_perm))))
  flush.console()

  # ----- write main CSVs ---------------------------------------------
  outpath <- function(kind) file.path(
    output_dir,
    sprintf("r_%s_%s_%s_%s.csv",
            output_tag, kind, dataType, muscle_name))

  write.csv(beta_obs,          outpath("betas"),        row.names = FALSE)
  write.csv(eff_obs,           outpath("effects"),      row.names = FALSE)
  if (run_bootstrap) {
    write.csv(beta_boot_summary, outpath("boot_betas"),   row.names = FALSE)
    write.csv(eff_boot_summary,  outpath("boot_effects"), row.names = FALSE)
  }
  write.csv(perm_tbl,          outpath("perm"),         row.names = FALSE)
  cat(sprintf("  [%s] wrote %d main CSVs for %s\n",
              output_tag, if (run_bootstrap) 5L else 3L, muscle_name))

  # ----- TOST in comparator (optional, vector of terms) --------------
  # `dat_B_one` is the COMPARATOR data for this muscle. The variable
  # name is kept for backward compatibility but it carries B for
  # Follow-up 2.1 and C for Follow-up 2.2; `comparator_label` carries
  # the correct tag for logging and TOST CSV provenance.
  #
  # CHANGED: previously this block called obsolete_tost_equivalence_in_B()
  # once per term, which reran the same cluster bootstrap on the
  # comparator data once per term and used only one column of the
  # resulting eta^2_p distribution each time. The cluster bootstrap
  # already produces eta^2_p for every term in each iteration (the
  # resampling unit is the subject; the model fit is the same), so
  # we now run the bootstrap ONCE per comparator via
  # .tost_equivalence_multi_terms() and slice per term. This is
  # mathematically identical to the old per-term loop, just much
  # faster.
  tost_tbl <- NULL
  if (!is.null(dat_B_one) && !is.null(tost_term) && length(tost_term) > 0L) {
    if (is.null(tost_formula_chr)) tost_formula_chr <- formula_full_chr
    cat(sprintf(
      "  [%s:%s] TOST in %s for term(s) '%s' (SESOI eta^2_p = %g) -- single bootstrap, slice per term\n",
      output_tag, muscle_name, comparator_label,
      paste(tost_term, collapse = ", "), sesoi_etaG))
    flush.console()

    tost_tbl <- tryCatch(
      .tost_equivalence_multi_terms(
        d_X              = dat_B_one,
        formula_str      = tost_formula_chr,
        terms            = tost_term,
        sesoi_eta2P      = sesoi_etaG,
        n_boot           = n_boot,
        use_parallel     = use_parallel,
        ncpus            = ncpus,
        seed             = seed,
        ctrl             = ctrl,
        cluster_var      = "subID",
        comparator_label = comparator_label,
        verbose_label    = sprintf("TOST:%s:%s", output_tag, muscle_name)
      ),
      error = function(e) {
        cat(sprintf("  [%s:%s] TOST in %s failed: %s\n",
                    output_tag, muscle_name, comparator_label,
                    conditionMessage(e)))
        # Emit NA rows so downstream aggregation has the expected schema.
        data.frame(
          Term            = tost_term,
          eta2P_obs       = NA_real_,
          eta2P_upper_90  = NA_real_,
          sesoi_eta2P     = sesoi_etaG,
          equivalent      = NA,
          stringsAsFactors = FALSE
        )
      }
    )
    tost_tbl$muscle <- muscle_name
    write.csv(tost_tbl, outpath("tost"), row.names = FALSE)
  }

  # ----- sensitivity ladder ------------------------------------------
  # GATED: skipped when run_sensitivity = FALSE (follow-up callers).
  sens_rung <- NULL
  if (run_sensitivity) {
    if (is.null(sens_formulas)) {
      # default per-muscle ladder (2-way fixed part)
      fixed_part <- if (is_3way) "group * visit * condition" else "group * visit"
      sens_formulas <- list(
        max       = as.formula(sprintf("data ~ %s + (1 + visit  | subID)",
                                        fixed_part)),
        uncorr    = as.formula(sprintf("data ~ %s + (1 + visit || subID)",
                                        fixed_part)),
        intercept = as.formula(sprintf("data ~ %s + (1 | subID)", fixed_part))
      )
    }
    sens_dir <- file.path(output_dir, "sensitivity")
    sens_rung <- tryCatch(
      .run_sensitivity(
        d        = d,
        formulas = sens_formulas,
        control  = ctrl,
        sens_dir = sens_dir,
        suffix   = sprintf("_%s_%s_%s_fullMdl",
                            output_tag, dataType, muscle_name),
        label    = sprintf("%s:%s", output_tag, muscle_name)
      ),
      error = function(e) {
        cat(sprintf("  [%s:%s] sensitivity ladder failed: %s\n",
                    output_tag, muscle_name, conditionMessage(e)))
        NULL
      }
    )

    if (run_varPerCell) {
      tryCatch(
        .run_varPerCell(
          d        = d,
          scope    = varPerCell_scope,
          sens_dir = sens_dir,
          suffix   = sprintf("_%s_%s_%s_varPerCell",
                              output_tag, dataType, muscle_name),
          label    = sprintf("%s:%s", output_tag, muscle_name)
        ),
        error = function(e) {
          cat(sprintf("  [%s:%s] varPerCell sensitivity failed: %s\n",
                      output_tag, muscle_name, conditionMessage(e)))
        }
      )
    }
  } else {
    cat(sprintf(
      "  [%s:%s] sensitivity ladder + varPerCell SKIPPED (run_sensitivity = FALSE)\n",
      output_tag, muscle_name))
  }

  total_secs <- .elapsed(t_muscle)
  cat(sprintf("----- [%s] [%d/%d] %s done in %s -----\n",
              output_tag, muscle_idx, n_muscles,
              muscle_name, .fmt_dur(total_secs)))
  flush.console()

  invisible(list(
    muscle            = muscle_name,
    elapsed_secs      = total_secs,
    formula_full_chr  = formula_full_chr,
    perm_tbl          = perm_tbl,
    beta_obs          = beta_obs,
    eff_obs           = eff_obs,
    beta_boot_summary = beta_boot_summary,
    eff_boot_summary  = eff_boot_summary,
    boot_res          = boot_res,
    tost_tbl          = tost_tbl,
    driver_summary    = driver_summary,
    sens_rung         = sens_rung
  ))
}
