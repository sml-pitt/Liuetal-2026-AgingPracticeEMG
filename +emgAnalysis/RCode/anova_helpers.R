# ====================================================================
# anova_helpers.R
#
# Shared helper / utility functions for the analysis-plan-ordered
# 2x2 (and 2x2x2 specificity) mixed ANOVA pipeline.
#
# Loaded by:
#   run_2wayMixedAnova_pipeline.R   (top-level pipeline / orchestrator)
#   run_pooled.R                    (pooled worker: Q1 in A; Q1.2 / Q2.2 spec in A+B)
#   run_per_muscle.R                (per-muscle worker: Q1.1 / Q2.1 in A; Q1.3 / Q2.3 spec)
#
# --------------------------------------------------------------------
# WHAT'S NEW vs. the previous helpers file
# --------------------------------------------------------------------
# All the existing pieces are preserved unchanged:
#   - Run-time formatting helpers (.fmt_dur, .elapsed, .banner)
#   - Random-effects fallback ladder (.fit_ladder)
#   - Manual Freedman-Lane permutation for the 2-way model
#     (.perm_freedman_lane)
#   - Observed-model summary extractors (.extract_obs_tables /
#     .extract_obs_tables_lme)
#   - Assumption diagnostics: descriptive plots + SW / Bartlett on
#     residuals + per-cell / per-group / per-visit breakdowns +
#     violation-driver summary (.test_assumptions,
#     .breakdown_resid_normality, .breakdown_resid_homoscedasticity,
#     .summarize_violation_drivers, .plot_descriptive_panels,
#     .run_diagnostics)
#   - Sensitivity helpers (.run_sensitivity, .run_varPerCell)
#   - Multiple-comparison correction (obsolete_fdr_correct, obsolete_fdr_correct_pooled)
#
# New helpers added for the analysis-plan pipeline:
#
#   .compute_es_full(m, eff_names)
#       Extracts a row-per-effect data.frame with all four effect-size
#       families (Eta2_generalized, Eta2_partial, Omega2_partial,
#       Cohens_f) from a fitted lmer object. etaG is computed via
#       effectsize::eta_squared(generalized = TRUE) where supported;
#       NA on failure.
#
#   .cluster_boot_full(d, formula_str, beta_names, eff_names, n_boot,
#                      use_parallel, ncpus, seed, ctrl, group_strata,
#                      cluster_var = "subID", verbose_label)
#       Generic cluster bootstrap (subjects are the unit of independence,
#       stratified by group) that fits the supplied formula on each
#       draw and stores the full distribution of every requested beta
#       AND all four effect sizes for every effect. Returns a list
#       with both summary tables (point + 2.5/97.5 CI) and the raw
#       per-iteration matrices (used by obsolete_tost_equivalence_in_B).
#
#   obsolete_tost_equivalence_in_B(d_B, formula_str, term, sesoi_eta2P,
#                          beta_names, eff_names, n_boot, ...)
#       TOST-style equivalence in Condition B: cluster-bootstrap partial
#       eta squared (eta^2_p) for the supplied term in B, compute its
#       upper 90% bound, declare equivalence if the upper bound is
#       strictly below the SESOI (Lakens, 2017). Returns a one-row
#       data.frame with eta2P_obs, eta2P_upper_90, sesoi_eta2P,
#       equivalent (TRUE/FALSE/NA). Backward-compatibility: callers
#       may still pass `sesoi_etaG = X` and it will be treated as an
#       alias for `sesoi_eta2P`. Generalized eta squared was the
#       original metric but is unreliable on lmer fits (returns NA
#       for every iteration), so partial eta squared is used instead.
#
#   .perm_freedman_lane_3way(data, formula_chr, terms_to_test,
#                            n_perm, control, verbose_label, refit_fn)
#       Manual Freedman-Lane for the 3-way (group * visit * condition)
#       specificity model. Permutation primitives mirror the 2-way
#       version: subject-level for between-subject factors (group),
#       residual sign-flip within subject for within-subject factors
#       (visit, condition) on the matching reduced model. Returns a
#       perm_tbl with one row per term in terms_to_test.
#
#   .perm_aovperm_3way(data, n_perm, terms_to_test)
#       Per-muscle aovperm wrapper for the 3-way specificity model
#       with Error(subID/(visit*condition)) strata. Returns one row
#       per requested term; NA on failure.
#
#   .pivot_wide_to_long(d_wide, meta_cols, value_name = "data",
#                       muscle_name_col = "muscle")
#       Convert a wide-format muscle CSV (meta + N muscle columns)
#       to long format (meta + muscle + data). Drops NA rows.
#
#   .fdr_family(p_vec, method = "BH")
#       Thin wrapper around p.adjust that keeps the family size as
#       an attribute. Used by the pipeline to apply BH across the
#       correct 20- or 40-test family.
#
# Constants:
#   .SKIP_MARKER_TEXT
#       canned text written into maxWasInterceptOnly.txt markers.
#   .SESOI_ETA2P_DEFAULT
#       default smallest effect size of interest for the bootstrap TOST
#       in the comparator condition (Lakens, 2017; Lakens et al., 2018).
#       Applied to the upper 90% bound of the bootstrap distribution of
#       partial eta squared (eta^2_p) for the term in the comparator.
#   .SESOI_ETAG_DEFAULT
#       Deprecated alias for .SESOI_ETA2P_DEFAULT, kept so legacy
#       imports still resolve.
# ====================================================================

suppressPackageStartupMessages({
  # nlme loaded BEFORE lme4 so lme4's versions of overlapping generics
  # (fixef, ranef, VarCorr) take precedence in the global namespace.
  # nlme-specific functions (lme, varIdent, pdBlocked, intervals) are
  # called via the explicit `nlme::` prefix.
  library(nlme)
  library(lme4)
  library(lmerTest)
  library(effectsize)
  library(boot)
  library(permuco)
  library(parallel)
  library(scales)   # alpha() transparency in diagnostic plots
})


# ====================================================================
# Run-time formatting helpers
# ====================================================================

.fmt_dur <- function(secs) {
  if (is.na(secs)) return("--")
  if (secs < 60)   return(sprintf("%.1fs", secs))
  m <- floor(secs / 60); s <- secs - 60 * m
  if (m < 60)      return(sprintf("%dm %.0fs", m, s))
  h <- floor(m / 60); m <- m - 60 * h
  return(sprintf("%dh %dm", h, m))
}

.elapsed <- function(t0) as.numeric(difftime(Sys.time(), t0, units = "secs"))

.banner  <- function(msg, ch = "=") {
  bar <- paste(rep(ch, max(60, nchar(msg) + 4)), collapse = "")
  cat(bar, "\n", msg, "\n", bar, "\n", sep = "")
}


# ====================================================================
# Constants
# ====================================================================

.SKIP_MARKER_TEXT <- paste0(
  "Sensitivity skipped: the maximum random-effects model fell back all the way\n",
  "to random-intercept-only, which is identical to the main model. No additional\n",
  "fit was attempted.\n"
)

# SESOI for the partial-eta-squared-based TOST in Condition B.
# Lakens (2017); Lakens, Scheel, & Isager (2018). The default mirrors
# the value used in the analysis plan (Cohen's "small effect" benchmark
# of 0.01, which applies to both partial and generalized eta squared);
# callers can override.
#
# NOTE: The TOST used to compare against generalized eta squared
# (eta^2_G; Olejnik & Algina 2003) but effectsize::eta_squared(...,
# generalized = TRUE) is unreliable on lmer fits and was returning NA
# for every bootstrap iteration, which made TOST equivalence
# undecidable. The TOST now compares against partial eta squared
# (eta^2_p), which effectsize::eta_squared() returns reliably for lmer
# objects. Generalized eta squared is still computed where available
# and reported in the boot-effects CSVs for descriptive purposes.
.SESOI_ETA2P_DEFAULT <- 0.01

# Backward-compatibility alias so anything still importing the old
# constant name (or external scripts reading defaults) keeps working.
.SESOI_ETAG_DEFAULT  <- .SESOI_ETA2P_DEFAULT


# ====================================================================
# Random-effects fallback ladder
# --------------------------------------------------------------------
# Fits a model with a "max" random-effects structure; on singular/failed
# fit, falls back through `uncorr` (drop correlations between RE terms),
# then `intercept` (drop slopes entirely). Returns the fitted model AND
# a label saying which rung of the ladder succeeded.
#
# Used by sensitivity analyses (where we WANT the max model and document
# the fallback in column `model_fitted`). Main analyses use the
# requested random-effects structure directly and don't invoke this
# ladder.
# ====================================================================

.fit_ladder <- function(formulas_list, data, REML, control,
                        label = "", quiet = FALSE) {
  rungs   <- names(formulas_list)
  reasons <- character(0)

  for (r in rungs) {
    f <- formulas_list[[r]]
    fit <- tryCatch(
      suppressMessages(suppressWarnings(
        lmer(f, data = data, REML = REML, control = control)
      )),
      error = function(e) {
        reasons[[length(reasons) + 1]] <<- sprintf(
          "%s: error: %s", r, conditionMessage(e))
        NULL
      }
    )
    if (!is.null(fit)) {
      # For "max"/"uncorr"/"no_sub_muscle" we treat singular fits as a
      # fallback trigger. For "intercept" (the simplest rung), accept
      # whatever lmer returned.
      #
      # NOTE: lme4::isSingular() reaches into the model's deviance
      # function and can itself throw -- e.g. "Unable to extract
      # deviance function from model fit" -- on fragile max-RE fits
      # whose internal closure didn't survive optimization. When the
      # singularity probe fails, we cannot trust the fit either, so
      # we treat the probe failure the same as a singular fit and fall
      # through to the next rung.
      if (r != "intercept") {
        sing_check <- tryCatch(
          list(ok = TRUE, sing = lme4::isSingular(fit, tol = 1e-4)),
          error = function(e)
            list(ok = FALSE, msg = conditionMessage(e))
        )
        if (!sing_check$ok) {
          reasons[[length(reasons) + 1]] <- sprintf(
            "%s: isSingular() failed (%s)", r, sing_check$msg)
          next
        }
        if (isTRUE(sing_check$sing)) {
          reasons[[length(reasons) + 1]] <- sprintf("%s: singular fit", r)
          next
        }
      }
      if (!quiet) {
        if (length(reasons) == 0) {
          cat(sprintf("  [%s] fitted random-effects structure: %s\n",
                      label, r))
        } else {
          cat(sprintf(
            "  [%s] fitted random-effects structure: %s  (after fallback from: %s)\n",
            label, r, paste(reasons, collapse = " | ")))
        }
        flush.console()
      }
      return(list(fit = fit, model_fitted = r,
                  reason = paste(reasons, collapse = " | ")))
    }
  }

  if (!quiet) {
    cat(sprintf("  [%s] ALL random-effects structures failed: %s\n",
                label, paste(reasons, collapse = " | ")))
    flush.console()
  }
  list(fit = NULL, model_fitted = NA_character_,
       reason = paste(reasons, collapse = " | "))
}


# ====================================================================
# Manual Freedman-Lane permutation routine -- 2-way (group * visit)
# --------------------------------------------------------------------
# Permutes at the correct exchangeability level for an unbalanced
# 2x2 mixed design (group between, visit within) and refits the
# requested lmer model under each permutation to build empirical null
# distributions for F-statistics on group, visit, and group:visit.
# ====================================================================
.perm_freedman_lane <- function(data, formula_chr,
                                reduced_grp_chr, reduced_vis_chr,
                                reduced_int_chr,
                                n_perm, control, verbose_label = "",
                                refit_fn = NULL) {

  if (is.null(refit_fn)) {
    refit_fn <- function(fchr, dat) {
      tryCatch(
        suppressMessages(suppressWarnings(
          lmer(as.formula(fchr), data = dat,
               REML = FALSE, control = control)
        )),
        error = function(e) NULL
      )
    }
  }

  m_full <- refit_fn(formula_chr, data)
  if (is.null(m_full))
    stop(sprintf("[%s] observed full model failed to fit", verbose_label))

  obs_anova <- as.data.frame(anova(m_full, type = 3))
  obs_anova$Term <- rownames(obs_anova); rownames(obs_anova) <- NULL
  fcol <- grep("^F", names(obs_anova), value = TRUE)[1]
  obs_F <- setNames(obs_anova[[fcol]], obs_anova$Term)

  term_grp <- intersect("group",       names(obs_F))
  term_vis <- intersect("visit",       names(obs_F))
  term_int <- intersect("group:visit", names(obs_F))

  m_red_grp <- refit_fn(reduced_grp_chr, data)
  m_red_vis <- refit_fn(reduced_vis_chr, data)
  m_red_int <- refit_fn(reduced_int_chr, data)

  fitted_red_vis <- if (!is.null(m_red_vis)) fitted(m_red_vis) else NULL
  resid_red_vis  <- if (!is.null(m_red_vis)) resid(m_red_vis)  else NULL
  fitted_red_int <- if (!is.null(m_red_int)) fitted(m_red_int) else NULL
  resid_red_int  <- if (!is.null(m_red_int)) resid(m_red_int)  else NULL

  null_F_grp <- numeric(n_perm)
  null_F_vis <- numeric(n_perm)
  null_F_int <- numeric(n_perm)

  subjects     <- unique(as.character(data$subID))
  subj_rows    <- split(seq_len(nrow(data)), as.character(data$subID))
  subj_group   <- vapply(subjects, function(s) {
    g <- unique(as.character(data$group[data$subID == s]))
    if (length(g) != 1) NA_character_ else g
  }, character(1))

  .within_subj_signflip_resid <- function(resid_vec) {
    out <- resid_vec
    for (s in subjects) {
      rows <- subj_rows[[s]]
      if (length(rows) <= 1L) next
      if (runif(1) < 0.5) out[rows] <- -out[rows]
    }
    out
  }

  .extract_F <- function(mp, term) {
    if (is.null(mp)) return(NA_real_)
    a <- tryCatch(as.data.frame(anova(mp, type = 3)),
                  error = function(e) NULL)
    if (is.null(a)) return(NA_real_)
    val <- a[[fcol]][rownames(a) == term]
    if (!length(val)) NA_real_ else val[1]
  }

  fail_count <- 0L

  for (p in seq_len(n_perm)) {

    if (!is.null(m_red_grp) && length(term_grp) == 1L) {
      perm_subj_grp <- sample(subj_group)
      names(perm_subj_grp) <- subjects
      d_p <- data
      d_p$group <- factor(perm_subj_grp[as.character(d_p$subID)],
                          levels = levels(as.factor(data$group)))
      mp <- refit_fn(formula_chr, d_p)
      null_F_grp[p] <- .extract_F(mp, term_grp)
    } else {
      null_F_grp[p] <- NA_real_
    }

    if (!is.null(m_red_vis) && length(term_vis) == 1L) {
      d_p <- data
      d_p$data <- fitted_red_vis +
        .within_subj_signflip_resid(resid_red_vis)
      mp <- refit_fn(formula_chr, d_p)
      null_F_vis[p] <- .extract_F(mp, term_vis)
    } else {
      null_F_vis[p] <- NA_real_
    }

    if (!is.null(m_red_int) && length(term_int) == 1L) {
      d_p <- data
      d_p$data <- fitted_red_int +
        .within_subj_signflip_resid(resid_red_int)
      mp <- refit_fn(formula_chr, d_p)
      null_F_int[p] <- .extract_F(mp, term_int)
    } else {
      null_F_int[p] <- NA_real_
    }

    if (is.na(null_F_grp[p]) && is.na(null_F_vis[p]) && is.na(null_F_int[p]))
      fail_count <- fail_count + 1L
  }

  if (fail_count > 0)
    cat(sprintf("  [%s] %d / %d permutation refits failed (NA p-values).\n",
                verbose_label, fail_count, n_perm))

  emp_p <- function(obs, null_vec) {
    nv <- null_vec[!is.na(null_vec)]
    if (!length(nv) || is.na(obs)) return(NA_real_)
    (sum(nv >= obs) + 1) / (length(nv) + 1)
  }
  p_grp <- if (length(term_grp)) emp_p(obs_F[[term_grp]], null_F_grp) else NA_real_
  p_vis <- if (length(term_vis)) emp_p(obs_F[[term_vis]], null_F_vis) else NA_real_
  p_int <- if (length(term_int)) emp_p(obs_F[[term_int]], null_F_int) else NA_real_

  data.frame(
    Term                 = c("group", "visit", "group:visit"),
    F_obs                = c(if (length(term_grp)) obs_F[[term_grp]] else NA_real_,
                             if (length(term_vis)) obs_F[[term_vis]] else NA_real_,
                             if (length(term_int)) obs_F[[term_int]] else NA_real_),
    `manual_FL P(>F)`    = c(p_grp, p_vis, p_int),
    n_perm_eff           = c(sum(!is.na(null_F_grp)),
                             sum(!is.na(null_F_vis)),
                             sum(!is.na(null_F_int))),
    check.names = FALSE,
    stringsAsFactors = FALSE
  )
}


# ====================================================================
# Manual Freedman-Lane permutation -- 3-way (group * visit * condition)
# --------------------------------------------------------------------
# Used for specificity follow-ups (Q1.2, Q1.3, Q2.2, Q2.3) on stacked
# A+B data.
#
# Permutation primitives (same logic as the 2-way version, extended):
#   * group                : subject-level relabel of group
#                            (between-subject factor)
#   * visit                : residual sign-flip within (subject)
#   * condition            : residual sign-flip within (subject) on the
#                            no-condition reduced model
#                            (A vs B is within-subject here, because
#                            each subject contributes data in BOTH
#                            conditions)
#   * group:visit          : residual sign-flip on no-G:V reduced
#   * group:condition      : residual sign-flip on no-G:C reduced
#   * visit:condition      : residual sign-flip on no-V:C reduced
#   * group:visit:condition: residual sign-flip on no-G:V:C reduced
#
# The within-subject sign flip is the residual analogue of swapping
# within-subject labels under H0; it's valid for any within-subject
# factor.
# ====================================================================
.perm_freedman_lane_3way <- function(data, formula_chr,
                                     reduced_chrs,
                                     terms_to_test,
                                     n_perm, control,
                                     verbose_label = "",
                                     refit_fn = NULL) {

  if (is.null(refit_fn)) {
    refit_fn <- function(fchr, dat) {
      tryCatch(
        suppressMessages(suppressWarnings(
          lmer(as.formula(fchr), data = dat,
               REML = FALSE, control = control)
        )),
        error = function(e) NULL
      )
    }
  }

  m_full <- refit_fn(formula_chr, data)
  if (is.null(m_full))
    stop(sprintf("[%s] observed full 3-way model failed to fit",
                 verbose_label))

  obs_anova <- as.data.frame(anova(m_full, type = 3))
  obs_anova$Term <- rownames(obs_anova); rownames(obs_anova) <- NULL
  fcol <- grep("^F", names(obs_anova), value = TRUE)[1]
  obs_F <- setNames(obs_anova[[fcol]], obs_anova$Term)

  # Precompute fitted + residuals for each reduced model used.
  # Each reduced model corresponds to ONE term being tested.
  reduced_fits <- list()
  for (tm in names(reduced_chrs)) {
    mp <- refit_fn(reduced_chrs[[tm]], data)
    if (!is.null(mp)) {
      reduced_fits[[tm]] <- list(fitted = fitted(mp), resid = resid(mp))
    } else {
      reduced_fits[[tm]] <- NULL
    }
  }

  # Null F containers
  null_F <- lapply(terms_to_test, function(tm) numeric(n_perm))
  names(null_F) <- terms_to_test

  subjects   <- unique(as.character(data$subID))
  subj_rows  <- split(seq_len(nrow(data)), as.character(data$subID))
  subj_group <- vapply(subjects, function(s) {
    g <- unique(as.character(data$group[data$subID == s]))
    if (length(g) != 1) NA_character_ else g
  }, character(1))

  .within_subj_signflip_resid <- function(resid_vec) {
    out <- resid_vec
    for (s in subjects) {
      rows <- subj_rows[[s]]
      if (length(rows) <= 1L) next
      if (runif(1) < 0.5) out[rows] <- -out[rows]
    }
    out
  }

  .extract_F <- function(mp, term) {
    if (is.null(mp)) return(NA_real_)
    a <- tryCatch(as.data.frame(anova(mp, type = 3)),
                  error = function(e) NULL)
    if (is.null(a)) return(NA_real_)
    val <- a[[fcol]][rownames(a) == term]
    if (!length(val)) NA_real_ else val[1]
  }

  fail_count <- 0L

  for (p in seq_len(n_perm)) {
    any_ok <- FALSE
    for (tm in terms_to_test) {

      # GROUP is the only between-subject factor: use subject-level
      # label permutation rather than residual sign-flip.
      if (identical(tm, "group")) {
        perm_subj_grp <- sample(subj_group)
        names(perm_subj_grp) <- subjects
        d_p <- data
        d_p$group <- factor(perm_subj_grp[as.character(d_p$subID)],
                            levels = levels(as.factor(data$group)))
        mp <- refit_fn(formula_chr, d_p)
        null_F[[tm]][p] <- .extract_F(mp, tm)
      } else {
        # Within-subject terms (visit, condition, and all interactions):
        # FL on the matching reduced model with residual sign-flip.
        rf <- reduced_fits[[tm]]
        if (is.null(rf)) {
          null_F[[tm]][p] <- NA_real_
          next
        }
        d_p <- data
        d_p$data <- rf$fitted +
          .within_subj_signflip_resid(rf$resid)
        mp <- refit_fn(formula_chr, d_p)
        null_F[[tm]][p] <- .extract_F(mp, tm)
      }
      if (!is.na(null_F[[tm]][p])) any_ok <- TRUE
    }
    if (!any_ok) fail_count <- fail_count + 1L
  }

  if (fail_count > 0)
    cat(sprintf(
      "  [%s] %d / %d 3-way permutation refits failed entirely (all NA).\n",
      verbose_label, fail_count, n_perm))

  emp_p <- function(obs, null_vec) {
    nv <- null_vec[!is.na(null_vec)]
    if (!length(nv) || is.na(obs)) return(NA_real_)
    (sum(nv >= obs) + 1) / (length(nv) + 1)
  }

  data.frame(
    Term                 = terms_to_test,
    F_obs                = vapply(terms_to_test,
                                   function(tm) if (tm %in% names(obs_F)) obs_F[[tm]] else NA_real_,
                                   numeric(1)),
    `manual_FL P(>F)`    = vapply(terms_to_test,
                                   function(tm) emp_p(obs_F[[tm]], null_F[[tm]]),
                                   numeric(1)),
    n_perm_eff           = vapply(terms_to_test,
                                   function(tm) sum(!is.na(null_F[[tm]])),
                                   integer(1)),
    check.names = FALSE,
    stringsAsFactors = FALSE
  )
}


# ====================================================================
# Per-muscle aovperm wrapper -- 3-way (group * visit * condition)
# --------------------------------------------------------------------
# permuco::aovperm CAN handle a within-subject 3-way design with the
# Error(subID/(visit*condition)) strata. We use it for per-muscle
# specificity (Q1.3 / Q2.3) where there's no crossed muscle random
# effect.
# ====================================================================
.perm_aovperm_3way <- function(data, n_perm,
                               terms_to_test = c("group", "visit", "condition",
                                                 "group:visit", "group:condition",
                                                 "visit:condition",
                                                 "group:visit:condition"),
                               verbose_label = "") {
  tryCatch({
    pm <- aovperm(
      data ~ group * visit * condition + Error(subID / (visit * condition)),
      data = data, np = n_perm
    )
    tab <- as.data.frame(pm$table)
    tab$Term <- rownames(tab); rownames(tab) <- NULL
    pcol <- if ("permutation P(>F)" %in% names(tab)) "permutation P(>F)" else
            if ("parametric P(>F)"  %in% names(tab)) "parametric P(>F)"  else NA_character_
    fcol <- grep("^F$", names(tab), value = TRUE)
    if (length(fcol) == 0L) fcol <- grep("^F", names(tab), value = TRUE)
    fcol <- if (length(fcol) > 0L) fcol[1] else NA_character_
    if (is.na(pcol)) return(NULL)

    # Filter to terms we care about, in the requested order
    out <- data.frame(
      Term            = terms_to_test,
      F_obs           = vapply(terms_to_test, function(tm) {
        ix <- which(tab$Term == tm)
        if (!length(ix) || is.na(fcol)) NA_real_ else tab[[fcol]][ix[1]]
      }, numeric(1)),
      `aovperm P(>F)` = vapply(terms_to_test, function(tm) {
        ix <- which(tab$Term == tm)
        if (!length(ix)) NA_real_ else tab[[pcol]][ix[1]]
      }, numeric(1)),
      check.names = FALSE, stringsAsFactors = FALSE
    )
    out
  }, error = function(e) {
    cat(sprintf("  [%s] aovperm 3-way failed: %s\n",
                verbose_label, conditionMessage(e)))
    NULL
  })
}


# ====================================================================
# Design guard for the directional specificity contrast  (Cluster B / D2)
# --------------------------------------------------------------------
# The directional specificity statistic T = |delta_A| - |delta_X| reads
# the group x visit interaction (and the group / visit main effects) off
# a SINGLE treatment-contrast coefficient each. That only holds when
# group and visit each have exactly 2 levels (a 2x2 design), so each
# delta is a SCALAR and |.| is abs(). This guard makes that assumption
# fail LOUDLY if the design ever changes. The number of CONDITION levels
# is deliberately NOT asserted (2 for emgnorm A/B, 3 for coef A/B/C).
# ====================================================================
.assert_2x2_design <- function(d, label = "") {
  ng <- nlevels(as.factor(d$group))
  nv <- nlevels(as.factor(d$visit))
  if (ng != 2L || nv != 2L)
    stop(sprintf(paste0(
      "[%s] directional specificity contrast requires a 2x2 group x visit ",
      "design (each delta is a scalar so |.| = abs()), but found ",
      "nlevels(group) = %d, nlevels(visit) = %d. If the design genuinely ",
      "has >2 levels, .delta_from_fixef() must be generalized before use."),
      label, ng, nv))
  invisible(TRUE)
}


# ====================================================================
# Directional specificity contrast from fixed effects  (Cluster B / D2)
# --------------------------------------------------------------------
# Builds the directional specificity statistic
#       T = |delta_A| - |delta_X|
# for ONE comparator X and ONE target condition-interaction term, read
# off the LEVEL-SUFFIXED fixed-effect coefficients of a 3-level
# (condition = A,B[,C]; A = reference) treatment-contrast lmer fit.
#
# Treatment contrasts append the factor LEVEL label to the coefficient
# name -- e.g. b["group2:visit2:conditionB"], NOT b["group:visit:condition"]
# (verified empirically; see analysis_pipeline_change_plan.md). The bare
# condition-interaction coefficient is the DIFFERENCE of the comparator's
# effect from A's, so the comparator's own effect ADDS the A effect:
#       delta_A   = b[gv]
#       delta_X   = b[gv] + b[gv:conditionX]
# and analogously for the main-effect specificity terms:
#       session_A = b[v]   ; session_X = b[v] + b[v:conditionX]
#       group_A   = b[g]   ; group_X   = b[g] + b[g:conditionX]
#
# Because the group x visit design is 2x2 (asserted upstream by
# .assert_2x2_design), each delta is a SCALAR and |.| = abs().
#
# The group / visit non-reference coefficient LABELS are DISCOVERED from
# the fixef names (the single main-effect coefficient that begins with
# "group"/"visit" and contains no ":"), so this works whatever the actual
# factor level labels are -- it does NOT hard-code "group2"/"visit2".
#
# Args:
#   b           named numeric -- lme4::fixef() of the 3-level model
#   target_term one of:
#                 "group:visit:condition" -> interaction specificity
#                                            (plan Steps 2/6, delta = G:V int)
#                 "visit:condition"       -> session-main specificity
#                                            (plan Steps 4/8, delta = visit ME)
#                 "group:condition"       -> group-main specificity
#                                            (plan Steps 4/8, delta = group ME)
#   comparator  the comparator condition LEVEL label, e.g. "B" or "C"
#
# Returns the scalar T (NA_real_ if any required coefficient is absent --
# e.g. the comparator is not present in this fit).
# ====================================================================
.delta_from_fixef <- function(b, target_term, comparator) {
  if (is.null(b) || is.null(names(b))) return(NA_real_)
  nm <- names(b)

  # Discover the single non-reference group / visit main-effect labels.
  g_main <- grep("^group[^:]*$", nm, value = TRUE)
  v_main <- grep("^visit[^:]*$", nm, value = TRUE)
  if (length(g_main) != 1L || length(v_main) != 1L) return(NA_real_)
  g <- g_main[1L]; v <- v_main[1L]
  cond_suffix <- paste0("condition", comparator)

  getb <- function(name) {
    if (is.null(name) || !(name %in% nm)) return(NA_real_)
    as.numeric(b[[name]])
  }

  if (identical(target_term, "group:visit:condition")) {
    gv      <- paste0(g, ":", v)
    delta_A <- getb(gv)
    delta_X <- getb(gv) + getb(paste0(gv, ":", cond_suffix))
  } else if (identical(target_term, "visit:condition")) {
    delta_A <- getb(v)
    delta_X <- getb(v) + getb(paste0(v, ":", cond_suffix))
  } else if (identical(target_term, "group:condition")) {
    delta_A <- getb(g)
    delta_X <- getb(g) + getb(paste0(g, ":", cond_suffix))
  } else {
    return(NA_real_)
  }
  if (is.na(delta_A) || is.na(delta_X)) return(NA_real_)
  abs(delta_A) - abs(delta_X)
}


# ====================================================================
# Permutation null for the directional specificity contrast (D2)
# --------------------------------------------------------------------
# Reuses the Freedman-Lane residual-permutation machinery of
# .perm_freedman_lane_3way(), but the statistic extracted from each
# refit is the DIRECTIONAL contrast T = |delta_A| - |delta_X| (one-tailed,
# "A has the largest absolute effect") rather than the omnibus F.
#
# For each target condition-interaction term we permute under the
# matching FL reduced model (the model that DROPS that target term but
# keeps the condition main effect and the lower-order condition
# interactions -- exactly the reduced_chrs already used for the F-based
# 3-way test). Under that null the targeted term is zero, i.e.
#   - target group:visit:condition -> delta_A = delta_B = delta_C
#   - target visit:condition       -> session_A = session_X
#   - target group:condition       -> group_A   = group_X
# so the contrast T is centred at ~0. We sign-flip the reduced-model
# residuals within subject, refit the FULL 3-level model, and recompute
# T for EVERY present comparator off that single refit (one null per
# target term; the comparator only changes which coefficient is read).
#
# This is the null Decision 1 ratified: it tests "the group x visit
# interaction is the SAME size across conditions", NOT the broader
# "condition is completely irrelevant" that a literal condition-label
# shuffle would test.
#
# Args:
#   data         stacked 3-level long frame (group, visit, subID,
#                condition[, muscle], data); condition ref = A
#   formula_chr  full 3-way lmer formula string
#   reduced_chrs named list  target_term -> reduced formula string
#   targets      character vector of target terms to test (subset of
#                group:visit:condition, group:condition, visit:condition)
#   comparators  character vector of present comparator labels (e.g. c("B","C"))
#   n_perm, control, verbose_label, refit_fn  as in .perm_freedman_lane_3way
#
# Returns a LONG data.frame, one row per (target term x comparator):
#   Term, comparator, T_obs, p_onetailed, n_perm_eff
# (p_onetailed = (#{null T >= obs T} + 1) / (n_eff + 1)).
# ====================================================================
.perm_condition_specificity <- function(data, formula_chr,
                                        reduced_chrs,
                                        targets,
                                        comparators,
                                        n_perm, control,
                                        verbose_label = "",
                                        refit_fn = NULL) {

  if (is.null(refit_fn)) {
    refit_fn <- function(fchr, dat) {
      tryCatch(
        suppressMessages(suppressWarnings(
          lmer(as.formula(fchr), data = dat,
               REML = FALSE, control = control)
        )),
        error = function(e) NULL
      )
    }
  }

  empty_out <- data.frame(
    Term = character(0), comparator = character(0),
    T_obs = numeric(0), p_onetailed = numeric(0),
    n_perm_eff = integer(0), stringsAsFactors = FALSE)

  targets     <- intersect(targets, names(reduced_chrs))
  comparators <- unique(as.character(comparators))
  if (length(targets) == 0L || length(comparators) == 0L) return(empty_out)

  # ---- restrict to the complete-case sample the models actually fit ----
  # lmer drops rows with NA in the response or any model variable, so
  # fitted()/resid() from a reduced fit come back SHORTER than the full
  # `data` frame whenever NAs are present. Carrying the unfiltered frame
  # then fails in the permutation loop at
  #   d_p$data <- rf$fitted + .within_subj_signflip_resid(rf$resid)
  # with "replacement has <fitted-N> rows, data has <full-N>", and would
  # also misalign subj_rows (built over the full frame) against the
  # shorter residual vector. Filter ONCE here over every variable in the
  # full formula (response + fixed predictors + RE grouping factors) so
  # `data`, fitted(), resid(), and the per-subject row index share one
  # consistent row set across the observed fit, the reduced fits, and
  # every permutation refit. This is also the correct sample for the
  # Freedman-Lane permutation (it operates on the analyzed rows only).
  model_vars <- intersect(all.vars(stats::as.formula(formula_chr)), names(data))
  keep <- stats::complete.cases(data[, model_vars, drop = FALSE])
  if (any(!keep)) {
    cat(sprintf(
      "  [%s] dropping %d row(s) with NA in model variables (%d -> %d) before specificity permutation.\n",
      verbose_label, sum(!keep), nrow(data), sum(keep)))
    flush.console()
    data <- data[keep, , drop = FALSE]
  }
  if (nrow(data) == 0L) return(empty_out)

  # Observed full-model fixef -> observed directional T per (target, comparator)
  m_full <- refit_fn(formula_chr, data)
  if (is.null(m_full))
    stop(sprintf(
      "[%s] observed full 3-way model failed to fit (specificity contrast)",
      verbose_label))
  b_obs <- tryCatch(lme4::fixef(m_full), error = function(e) NULL)
  if (is.null(b_obs))
    stop(sprintf(
      "[%s] could not extract observed fixef for specificity contrast",
      verbose_label))

  # Reduced fits (one per target term) -> fitted + residuals for FL.
  reduced_fits <- list()
  for (tm in targets) {
    mp <- refit_fn(reduced_chrs[[tm]], data)
    reduced_fits[[tm]] <- if (!is.null(mp))
      list(fitted = fitted(mp), resid = resid(mp)) else NULL
  }

  subjects  <- unique(as.character(data$subID))
  subj_rows <- split(seq_len(nrow(data)), as.character(data$subID))

  .within_subj_signflip_resid <- function(resid_vec) {
    out <- resid_vec
    for (s in subjects) {
      rows <- subj_rows[[s]]
      if (length(rows) <= 1L) next
      if (runif(1) < 0.5) out[rows] <- -out[rows]
    }
    out
  }

  key    <- function(tm, cmp) paste(tm, cmp, sep = "\r")
  null_T <- list()
  for (tm in targets) for (cmp in comparators)
    null_T[[key(tm, cmp)]] <- rep(NA_real_, n_perm)

  fail_count <- 0L
  for (p in seq_len(n_perm)) {
    any_ok <- FALSE
    for (tm in targets) {
      rf <- reduced_fits[[tm]]
      if (is.null(rf)) next
      d_p <- data
      d_p$data <- rf$fitted + .within_subj_signflip_resid(rf$resid)
      mp  <- refit_fn(formula_chr, d_p)
      b_p <- if (is.null(mp)) NULL else
        tryCatch(lme4::fixef(mp), error = function(e) NULL)
      for (cmp in comparators) {
        val <- if (is.null(b_p)) NA_real_ else .delta_from_fixef(b_p, tm, cmp)
        null_T[[key(tm, cmp)]][p] <- val
        if (!is.na(val)) any_ok <- TRUE
      }
    }
    if (!any_ok) fail_count <- fail_count + 1L
  }
  if (fail_count > 0)
    cat(sprintf(
      "  [%s] %d / %d specificity-contrast permutation refits failed entirely.\n",
      verbose_label, fail_count, n_perm))

  emp_p_onetailed <- function(obs, null_vec) {
    nv <- null_vec[!is.na(null_vec)]
    if (!length(nv) || is.na(obs)) return(NA_real_)
    (sum(nv >= obs) + 1) / (length(nv) + 1)
  }

  rows <- list()
  for (tm in targets) for (cmp in comparators) {
    obsT <- .delta_from_fixef(b_obs, tm, cmp)
    rows[[key(tm, cmp)]] <- data.frame(
      Term        = tm,
      comparator  = cmp,
      T_obs       = obsT,
      p_onetailed = emp_p_onetailed(obsT, null_T[[key(tm, cmp)]]),
      n_perm_eff  = sum(!is.na(null_T[[key(tm, cmp)]])),
      stringsAsFactors = FALSE
    )
  }
  out <- do.call(rbind, rows); rownames(out) <- NULL
  out
}


# ====================================================================
# Observed-model summary extractors
# --------------------------------------------------------------------
# .extract_obs_tables()      lmer / lmerMod (used by main analyses)
# .extract_obs_tables_lme()  nlme::lme       (used by varPerCell sensitivity)
# ====================================================================

.extract_obs_tables <- function(m) {
  # Robust extractor with three independently-tryCatch'd pieces:
  #
  #   1. BETAS         -- summary(m) + Wald CIs from confint(m, method='Wald').
  #                       These read directly off the fit's slots and do
  #                       NOT touch the lme4 deviance function or lmerTest,
  #                       so they succeed whenever the model itself fit.
  #
  #   2. EFFECT SIZES  -- partial eta^2 / omega^2 / Cohen's f. Tried via
  #                       the effectsize package FIRST. Those calls route
  #                       through lmerTest::as_lmerModLmerTest() for the
  #                       Satterthwaite denominator df, which can fail on
  #                       fragile max-RE fits with
  #                         "Unable to extract deviance function from
  #                          model fit"
  #                       even when the fit itself succeeded (lme4 does
  #                       not store the devfun on the lmerMod object, and
  #                       lmerTest's re-evaluation of the model call to
  #                       recover it is brittle). On failure we fall back
  #                       to effectsize::F_to_eta2 / F_to_omega2 / F_to_f
  #                       applied to F-values from anova(m, type = 3),
  #                       with df.residual(m) as the denominator df.
  #                       The fallback path is approximate -- df.residual
  #                       counts subjects as fixed and is therefore
  #                       conservative relative to a Satterthwaite df --
  #                       but it doesn't need the devfun and is sufficient
  #                       for descriptive use (e.g., the sensitivity
  #                       ladder). The 'source' and 'df2_used' columns
  #                       record which path was taken on each call.
  #
  #   3. GENERALIZED ETA^2 (Olejnik & Algina, 2003) -- handled inside the
  #      effectsize branch since it has its own dispatch path. It is set
  #      to NA in the manual fallback (computing eta^2_G requires the
  #      sum-of-squares decomposition that effectsize builds internally).
  #
  # Each of the three pieces can independently fail. The function returns
  # list(beta, eff) where either component is NULL on catastrophic
  # failure of that piece. Callers (.run_sensitivity, TOST helper) must
  # tolerate NULL on either side.

  beta_obs <- .extract_betas_robust(m)

  eff_obs <- tryCatch(
    .effects_via_effectsize(m),
    error = function(e) {
      cat(sprintf(
        "  effect-size extraction via effectsize package failed: %s\n",
        conditionMessage(e)))
      cat("  falling back to manual F_to_eta2 / F_to_omega2 / F_to_f with df.residual(m).\n")
      flush.console()
      tryCatch(
        .effects_via_F_manual(m),
        error = function(e2) {
          cat(sprintf(
            "  manual F-to-effect-size fallback ALSO failed: %s\n",
            conditionMessage(e2)))
          flush.console()
          NULL
        }
      )
    }
  )

  list(beta = beta_obs, eff = eff_obs)
}


# --------------------------------------------------------------------
# Beta extractor: summary() + Wald CIs. Uses no devfun-touching code.
# Returns NULL on failure.
# --------------------------------------------------------------------
.extract_betas_robust <- function(m) {
  tryCatch({
    coef_tbl <- as.data.frame(summary(m)$coefficients)
    coef_tbl$Term <- rownames(coef_tbl); rownames(coef_tbl) <- NULL
    names(coef_tbl) <- c("Estimate", "SE", "df", "t_value", "p_value", "Term")
    coef_tbl <- coef_tbl[, c("Term", "Estimate", "SE", "df",
                             "t_value", "p_value")]

    ci_wald <- as.data.frame(confint(m, method = "Wald"))
    ci_wald$Term <- rownames(ci_wald)
    ci_wald <- ci_wald[ci_wald$Term %in% coef_tbl$Term, ]
    names(ci_wald) <- c("CI_low", "CI_high", "Term")
    out <- merge(coef_tbl, ci_wald, by = "Term", sort = FALSE)
    out <- out[match(coef_tbl$Term, out$Term), ]
    rownames(out) <- NULL
    out
  }, error = function(e) {
    cat(sprintf("  beta extraction failed: %s\n", conditionMessage(e)))
    flush.console()
    NULL
  })
}


# --------------------------------------------------------------------
# Effect-size extractor (PRIMARY): effectsize package calls.
# These give Satterthwaite-df-based eta^2_p / omega^2_p / Cohen's f
# plus, when available, generalized eta^2.
# Throws on failure (caller catches and falls back).
# --------------------------------------------------------------------
.effects_via_effectsize <- function(m) {
  eta_obs  <- as.data.frame(eta_squared(m))
  omg_obs  <- as.data.frame(omega_squared(m))
  cohf_obs <- as.data.frame(cohens_f(m))

  # Generalized eta^2 (Olejnik & Algina) has its own dispatch path
  # inside effectsize -- it can succeed even when the partial-eta^2
  # path failed earlier; but in this branch we are already in the
  # success path for partial values, so we just try it and NA on
  # failure (preserves existing behaviour).
  etaG_vec <- tryCatch({
    eg <- as.data.frame(eta_squared(m, generalized = TRUE))
    setNames(eg$Eta2_generalized, eg$Parameter)
  }, error = function(e) {
    setNames(rep(NA_real_, nrow(eta_obs)), eta_obs$Parameter)
  })

  data.frame(
    Term             = eta_obs$Parameter,
    Eta2_generalized = etaG_vec[eta_obs$Parameter],
    Eta2_partial     = eta_obs$Eta2_partial,
    Eta2_CI_low      = eta_obs$CI_low,
    Eta2_CI_high     = eta_obs$CI_high,
    Omega2_partial   = omg_obs$Omega2_partial,
    Omega2_CI_low    = omg_obs$CI_low,
    Omega2_CI_high   = omg_obs$CI_high,
    Cohens_f         = cohf_obs$Cohens_f,
    Cohens_f_CI_low  = cohf_obs$CI_low,
    Cohens_f_CI_high = cohf_obs$CI_high,
    source           = "effectsize",
    df2_used         = NA_real_,
    stringsAsFactors = FALSE
  )
}


# --------------------------------------------------------------------
# Effect-size extractor (FALLBACK): manual F-to-effect-size from
# anova(m, type = 3) F-values and df.residual(m).
# Used only when .effects_via_effectsize() throws.
# Throws on failure (caller catches and writes NA marker).
# --------------------------------------------------------------------
.effects_via_F_manual <- function(m) {
  aov_tbl <- as.data.frame(anova(m, type = 3))
  if (nrow(aov_tbl) == 0L)
    stop("anova(m, type = 3) returned 0 rows")
  aov_tbl$Term <- rownames(aov_tbl); rownames(aov_tbl) <- NULL

  # Locate F-value and numerator-df columns. Names differ slightly
  # across lme4 versions: F column is "F value" or "F"; numerator-df
  # column is "npar" (newer lme4) or "Df" (older).
  fcol   <- grep("^F",   names(aov_tbl), value = TRUE)[1]
  df1col <- if ("npar" %in% names(aov_tbl)) "npar" else
            if ("Df"   %in% names(aov_tbl)) "Df"   else NA_character_
  if (is.na(fcol) || is.na(df1col))
    stop(sprintf(
      "anova(m) has unrecognized column layout (have: %s)",
      paste(names(aov_tbl), collapse = ", ")))

  F_vals  <- aov_tbl[[fcol]]
  df1_val <- aov_tbl[[df1col]]
  df2_val <- tryCatch(df.residual(m), error = function(e) NA_real_)
  if (is.null(df2_val) || !is.finite(df2_val))
    stop("df.residual(m) returned non-finite value")

  # ci = 0.95 to match the effectsize defaults used in the primary path.
  eta_tbl <- as.data.frame(
    effectsize::F_to_eta2(  F_vals, df1_val, df2_val, ci = 0.95))
  omg_tbl <- as.data.frame(
    effectsize::F_to_omega2(F_vals, df1_val, df2_val, ci = 0.95))
  f_tbl   <- as.data.frame(
    effectsize::F_to_f(     F_vals, df1_val, df2_val, ci = 0.95))

  # F_to_f returns column "Cohens_f_partial"; cohens_f(model) returns
  # "Cohens_f". The output schema uses "Cohens_f" so we rename here.
  cohens_f_col <- intersect(c("Cohens_f_partial", "Cohens_f"),
                            names(f_tbl))
  if (length(cohens_f_col) == 0L)
    stop("F_to_f() output has no Cohens_f / Cohens_f_partial column")

  data.frame(
    Term             = aov_tbl$Term,
    Eta2_generalized = NA_real_,   # not derivable without SS decomposition
    Eta2_partial     = eta_tbl$Eta2_partial,
    Eta2_CI_low      = eta_tbl$CI_low,
    Eta2_CI_high     = eta_tbl$CI_high,
    Omega2_partial   = omg_tbl$Omega2_partial,
    Omega2_CI_low    = omg_tbl$CI_low,
    Omega2_CI_high   = omg_tbl$CI_high,
    Cohens_f         = f_tbl[[cohens_f_col[1]]],
    Cohens_f_CI_low  = f_tbl$CI_low,
    Cohens_f_CI_high = f_tbl$CI_high,
    source           = "F_to_eta2_residualDf",
    df2_used         = df2_val,
    stringsAsFactors = FALSE
  )
}


.extract_obs_tables_lme <- function(m) {
  beta_obs <- tryCatch({
    tt <- as.data.frame(summary(m)$tTable)
    tt$Term <- rownames(tt); rownames(tt) <- NULL
    names(tt)[1:5] <- c("Estimate", "SE", "df", "t_value", "p_value")
    coef_tbl <- tt[, c("Term", "Estimate", "SE", "df", "t_value", "p_value")]

    ci <- tryCatch({
      ci_mat <- nlme::intervals(m, which = "fixed")$fixed
      ci_df  <- as.data.frame(ci_mat)
      ci_df$Term <- rownames(ci_df); rownames(ci_df) <- NULL
      names(ci_df)[match(c("lower", "upper"), names(ci_df))] <-
        c("CI_low", "CI_high")
      ci_df[, c("Term", "CI_low", "CI_high")]
    }, error = function(e) {
      data.frame(Term = coef_tbl$Term,
                 CI_low = NA_real_, CI_high = NA_real_,
                 stringsAsFactors = FALSE)
    })

    out <- merge(coef_tbl, ci, by = "Term", sort = FALSE)
    out <- out[match(coef_tbl$Term, out$Term), ]
    rownames(out) <- NULL
    out
  }, error = function(e) NULL)

  eff_obs <- tryCatch({
    eta_obs  <- as.data.frame(eta_squared(m))
    omg_obs  <- as.data.frame(omega_squared(m))
    cohf_obs <- as.data.frame(cohens_f(m))
    etaG_vec <- tryCatch({
      eg <- as.data.frame(eta_squared(m, generalized = TRUE))
      setNames(eg$Eta2_generalized, eg$Parameter)
    }, error = function(e) {
      setNames(rep(NA_real_, nrow(eta_obs)), eta_obs$Parameter)
    })
    data.frame(
      Term             = eta_obs$Parameter,
      Eta2_generalized = etaG_vec[eta_obs$Parameter],
      Eta2_partial     = eta_obs$Eta2_partial,
      Eta2_CI_low      = eta_obs$CI_low,
      Eta2_CI_high     = eta_obs$CI_high,
      Omega2_partial   = omg_obs$Omega2_partial,
      Omega2_CI_low    = omg_obs$CI_low,
      Omega2_CI_high   = omg_obs$CI_high,
      Cohens_f         = cohf_obs$Cohens_f,
      Cohens_f_CI_low  = cohf_obs$CI_low,
      Cohens_f_CI_high = cohf_obs$CI_high,
      stringsAsFactors = FALSE
    )
  }, error = function(e) NULL)

  list(beta = beta_obs, eff = eff_obs)
}


# ====================================================================
# Compute all four effect sizes from a fitted lmer/lmerMod
# Returns a named-list per effect with: etaG, etaP, omega, cohf
# (each a named numeric, one element per term in eff_names).
# Used by the bootstrap.
#
# All four ES families are extracted by NAMED match against
# `eff_names`, so a missing or out-of-order Parameter in the
# effectsize output cleanly maps to NA in the right slot rather than
# silently corrupting downstream summaries.
#
# Note on etaG: effectsize::eta_squared(..., generalized = TRUE) is
# unstable on lmer fits (it often can't infer the within-subject
# factors) and frequently returns NaN/NA. We still attempt it for
# descriptive reporting; the TOST decision is driven by partial eta
# squared, which is robust.
# ====================================================================
.compute_es_full <- function(m, eff_names) {

  pull_named <- function(esr, value_col) {
    # esr is a data.frame from effectsize::eta_squared() / omega_squared()
    # / cohens_f(); value_col is the name of the column holding the
    # statistic ("Eta2_partial" / "Eta2_generalized" / ...).
    if (is.null(esr) || nrow(esr) == 0L)
      return(setNames(rep(NA_real_, length(eff_names)), eff_names))
    if (!"Parameter" %in% names(esr) || !(value_col %in% names(esr))) {
      # Fall back to positional if effectsize changed the column names;
      # only use this when the row count matches exactly.
      if (nrow(esr) == length(eff_names) && value_col %in% names(esr))
        return(setNames(as.numeric(esr[[value_col]]), eff_names))
      return(setNames(rep(NA_real_, length(eff_names)), eff_names))
    }
    setNames(as.numeric(esr[[value_col]]), as.character(esr$Parameter))[eff_names]
  }

  etap_df <- tryCatch(as.data.frame(eta_squared(m)),
                      error = function(e) NULL)
  etap    <- pull_named(etap_df, "Eta2_partial")

  omg_df  <- tryCatch(as.data.frame(omega_squared(m)),
                      error = function(e) NULL)
  omg     <- pull_named(omg_df, "Omega2_partial")

  cohf_df <- tryCatch(as.data.frame(cohens_f(m)),
                      error = function(e) NULL)
  cohf    <- pull_named(cohf_df, "Cohens_f")

  # Generalized eta squared: report when available, NA otherwise.
  etag_df <- tryCatch(
    suppressWarnings(as.data.frame(eta_squared(m, generalized = TRUE))),
    error = function(e) NULL
  )
  etag <- pull_named(etag_df, "Eta2_generalized")

  list(etaG  = etag,
       etaP  = etap,
       omega = omg,
       cohf  = cohf)
}


# ====================================================================
# Generic cluster bootstrap (Field & Welsh, 2007;
#                            Cameron, Gelbach & Miller, 2008)
# --------------------------------------------------------------------
# Subjects are the unit of independence; resampling is stratified by
# group so group sizes are preserved on every draw. Each iteration
# refits `formula_str` and stores the bootstrap-iteration values of
# every beta in `beta_names` and every effect size in `eff_names`
# (for all four ES families: etaG, etaP, omega, cohf).
#
# Returns:
#   point      list with elements beta, etaG, etaP, omega, cohf
#              (named numerics from the observed-data fit)
#   dist       list with elements beta, etaG, etaP, omega, cohf
#              (matrices: rows = bootstrap iterations,
#                          columns = term names)
#   summary    list with elements beta, etaG, etaP, omega, cohf
#              (data.frames: Term, mean, SE, CI_low (2.5%), CI_high (97.5%))
#   n_failed   number of bootstrap iterations that returned all NA
#
# Notes:
#   - `formula_str` is a character string; we pass it to as.formula()
#     inside the worker so the boot package handles it cleanly.
#   - `refit_fn(formula_str, data)` returns the fitted lmer object
#     (or NULL on failure). Defaults to bobyqa-controlled REML = TRUE.
#   - When `use_parallel` is TRUE on a *nix system the call uses
#     parallel = "multicore" with ncpus workers.
# ====================================================================
.cluster_boot_full <- function(d, formula_str, beta_names, eff_names,
                               n_boot, use_parallel = FALSE, ncpus = 1L,
                               seed = 42, ctrl = NULL,
                               cluster_var = "subID",
                               refit_fn = NULL,
                               verbose_label = "") {

  if (is.null(ctrl)) {
    ctrl <- lmerControl(optimizer = "bobyqa",
                        optCtrl   = list(maxfun = 2e5))
  }
  if (is.null(refit_fn)) {
    refit_fn <- function(fchr, dat) {
      tryCatch(
        suppressMessages(suppressWarnings(
          lmer(as.formula(fchr), data = dat,
               REML = TRUE, control = ctrl)
        )),
        error = function(e) NULL
      )
    }
  }

  subjects <- as.character(unique(d[[cluster_var]]))
  n_subj   <- length(subjects)
  n_b      <- length(beta_names)
  n_e      <- length(eff_names)

  # stratification by group (preserves group sizes across draws)
  subj_group <- vapply(subjects, function(s) {
    as.character(d$group[d[[cluster_var]] == s][1])
  }, character(1))

  # Observed point estimates
  m_obs <- refit_fn(formula_str, d)
  if (is.null(m_obs))
    stop(sprintf("[%s] observed model failed to fit in bootstrap setup",
                 verbose_label))

  obs_b   <- fixef(m_obs)[beta_names]
  obs_es  <- .compute_es_full(m_obs, eff_names)

  # boot statistic: 1 row per draw, layout
  #   [betas (n_b) | etaG (n_e) | etaP (n_e) | omega (n_e) | cohf (n_e)]
  boot_stat <- function(data_df, i) {
    drawn <- subjects[i]
    parts <- vector("list", length(drawn))
    for (k in seq_along(drawn)) {
      sub <- d[d[[cluster_var]] == drawn[k], ]
      sub[[cluster_var]] <- paste0(as.character(drawn[k]), "_b", k)
      parts[[k]] <- sub
    }
    bd <- do.call(rbind, parts)
    # set all factor columns appropriately
    for (cv in c(cluster_var, "group", "visit"))
      if (cv %in% names(bd)) bd[[cv]] <- as.factor(bd[[cv]])
    if ("muscle"    %in% names(bd)) bd$muscle    <- as.factor(bd$muscle)
    if ("condition" %in% names(bd)) bd$condition <- as.factor(bd$condition)

    mb <- refit_fn(formula_str, bd)
    if (is.null(mb)) return(rep(NA_real_, n_b + 4 * n_e))

    bvec <- tryCatch(fixef(mb)[beta_names],
                     error = function(e) rep(NA_real_, n_b))
    if (length(bvec) != n_b) bvec <- rep(NA_real_, n_b)
    es <- .compute_es_full(mb, eff_names)
    c(bvec, es$etaG, es$etaP, es$omega, es$cohf)
  }

  if (use_parallel) {
    RNGkind("L'Ecuyer-CMRG"); set.seed(seed)
    cat(sprintf(
      "  [%s] cluster bootstrap: %d iters on %d subjects (parallel, ncpus=%d)\n",
      verbose_label, n_boot, n_subj, ncpus))
  } else {
    set.seed(seed)
    cat(sprintf(
      "  [%s] cluster bootstrap: %d iters on %d subjects (serial)\n",
      verbose_label, n_boot, n_subj))
  }
  flush.console()

  t_boot <- Sys.time()
  if (use_parallel) {
    bo <- boot(data      = data.frame(idx = seq_len(n_subj)),
               statistic = boot_stat,
               R         = n_boot,
               strata    = factor(subj_group),
               parallel  = "multicore",
               ncpus     = ncpus)
  } else {
    bo <- boot(data      = data.frame(idx = seq_len(n_subj)),
               statistic = boot_stat,
               R         = n_boot,
               strata    = factor(subj_group))
  }
  cat(sprintf("    [%s] boot done in %s\n",
              verbose_label, .fmt_dur(.elapsed(t_boot))))
  flush.console()

  n_failed <- sum(apply(bo$t, 1, function(r) all(is.na(r))))
  if (n_failed > 0L)
    cat(sprintf("  [%s] WARNING: %d / %d boot iterations failed.\n",
                verbose_label, n_failed, n_boot))

  idx_b   <- seq_len(n_b)
  idx_eg  <- (n_b + 1):(n_b + n_e)
  idx_ep  <- (n_b + n_e + 1):(n_b + 2 * n_e)
  idx_om  <- (n_b + 2 * n_e + 1):(n_b + 3 * n_e)
  idx_cf  <- (n_b + 3 * n_e + 1):(n_b + 4 * n_e)

  boot_betas <- bo$t[, idx_b,  drop = FALSE]; colnames(boot_betas) <- beta_names
  boot_etaG  <- bo$t[, idx_eg, drop = FALSE]; colnames(boot_etaG)  <- eff_names
  boot_etaP  <- bo$t[, idx_ep, drop = FALSE]; colnames(boot_etaP)  <- eff_names
  boot_omega <- bo$t[, idx_om, drop = FALSE]; colnames(boot_omega) <- eff_names
  boot_cohf  <- bo$t[, idx_cf, drop = FALSE]; colnames(boot_cohf)  <- eff_names

  .summary_df <- function(mat, term_col_name) {
    data.frame(
      Term         = colnames(mat),
      Boot_mean    = apply(mat, 2, mean,     na.rm = TRUE),
      Boot_SE      = apply(mat, 2, sd,       na.rm = TRUE),
      Boot_CI_low  = apply(mat, 2, quantile, probs = 0.025, na.rm = TRUE),
      Boot_CI_high = apply(mat, 2, quantile, probs = 0.975, na.rm = TRUE),
      stringsAsFactors = FALSE
    )
  }

  list(
    point   = list(beta  = obs_b,
                   etaG  = setNames(obs_es$etaG, eff_names),
                   etaP  = setNames(obs_es$etaP, eff_names),
                   omega = setNames(obs_es$omega, eff_names),
                   cohf  = setNames(obs_es$cohf, eff_names)),
    dist    = list(beta  = boot_betas,
                   etaG  = boot_etaG,
                   etaP  = boot_etaP,
                   omega = boot_omega,
                   cohf  = boot_cohf),
    summary = list(beta  = .summary_df(boot_betas),
                   etaG  = .summary_df(boot_etaG),
                   etaP  = .summary_df(boot_etaP),
                   omega = .summary_df(boot_omega),
                   cohf  = .summary_df(boot_cohf)),
    n_failed = n_failed,
    n_boot   = n_boot
  )
}


# ====================================================================
# TOST equivalence in Condition B (Lakens, 2017; Lakens et al., 2018)
# --------------------------------------------------------------------
# Cluster-bootstraps partial eta squared (eta^2_p) for the requested
# term in Condition B and declares equivalence if the upper 90% bound
# of the bootstrap eta^2_p distribution is strictly below the SESOI.
# This is the bootstrap analogue of a one-sided TOST and is appropriate
# for use with mixed models where parametric TOST formulae are not
# readily available.
#
# Why partial eta squared (eta^2_p)?
#   effectsize::eta_squared(m, generalized = TRUE) on lmer fits is
#   unstable: it warns about not being able to infer within-subject
#   factors and frequently returns NA, which made every TOST row come
#   back undecidable. eta_squared() WITHOUT generalized = TRUE returns
#   Eta2_partial reliably for lmer, so the TOST now reads that channel.
#   The SESOI of 0.01 carries over directly since Cohen's small-effect
#   convention applies to both scales.
#
# Returns a one-row data.frame:
#   Term, eta2P_obs, eta2P_upper_90, sesoi_eta2P, equivalent
# ====================================================================
obsolete_tost_equivalence_in_B <- function(d_B, formula_str, term,
                                    beta_names, eff_names,
                                    sesoi_eta2P  = .SESOI_ETA2P_DEFAULT,
                                    n_boot = 5000,
                                    use_parallel = FALSE, ncpus = 1L,
                                    seed = 42, ctrl = NULL,
                                    cluster_var = "subID",
                                    refit_fn = NULL,
                                    verbose_label = "TOST_B",
                                    sesoi_etaG = NULL) {

  # Backward-compatibility: old callers passed `sesoi_etaG` -- accept
  # it as an alias for `sesoi_eta2P` so existing code keeps working.
  if (!is.null(sesoi_etaG)) sesoi_eta2P <- sesoi_etaG

  na_row <- data.frame(
    Term            = term,
    eta2P_obs       = NA_real_,
    eta2P_upper_90  = NA_real_,
    sesoi_eta2P     = sesoi_eta2P,
    equivalent      = NA,
    stringsAsFactors = FALSE
  )

  if (!(term %in% eff_names)) return(na_row)

  boot_res <- tryCatch(
    .cluster_boot_full(
      d            = d_B,
      formula_str  = formula_str,
      beta_names   = beta_names,
      eff_names    = eff_names,
      n_boot       = n_boot,
      use_parallel = use_parallel,
      ncpus        = ncpus,
      seed         = seed,
      ctrl         = ctrl,
      cluster_var  = cluster_var,
      refit_fn     = refit_fn,
      verbose_label = verbose_label
    ),
    error = function(e) {
      cat(sprintf("  [%s] TOST bootstrap failed: %s\n",
                  verbose_label, conditionMessage(e)))
      NULL
    }
  )

  if (is.null(boot_res)) return(na_row)

  # Partial eta squared distribution (was: $etaG; switched to $etaP for
  # reliability on lmer fits -- see header comment above).
  if (is.null(boot_res$dist$etaP) ||
      !term %in% colnames(boot_res$dist$etaP)) {
    cat(sprintf(
      "  [%s] TOST: term '%s' not in bootstrap eta^2_p distribution -- TOST undecidable.\n",
      verbose_label, term))
    return(na_row)
  }
  eta2P_dist <- boot_res$dist$etaP[, term]
  eta2P_obs  <- if (!is.null(boot_res$point$etaP))
    boot_res$point$etaP[term] else NA_real_

  n_valid <- sum(!is.na(eta2P_dist))
  if (n_valid == 0L) {
    cat(sprintf(
      "  [%s] TOST: zero non-NA bootstrap eta^2_p iterations -- TOST undecidable.\n",
      verbose_label))
    return(na_row)
  }
  if (n_valid < 0.5 * length(eta2P_dist))
    cat(sprintf(
      "  [%s] TOST WARNING: only %d / %d bootstrap iterations returned a valid eta^2_p.\n",
      verbose_label, n_valid, length(eta2P_dist)))

  upper_90  <- tryCatch(quantile(eta2P_dist, probs = 0.90, na.rm = TRUE),
                        error = function(e) NA_real_)
  equivalent <- if (is.na(upper_90)) NA else (upper_90 < sesoi_eta2P)

  data.frame(
    Term            = term,
    eta2P_obs       = as.numeric(eta2P_obs),
    eta2P_upper_90  = as.numeric(upper_90),
    sesoi_eta2P     = sesoi_eta2P,
    equivalent      = equivalent,
    stringsAsFactors = FALSE
  )
}


# ====================================================================
# Wide-to-long pivot for muscle columns
# --------------------------------------------------------------------
# Used by the pipeline to take a wide-format input CSV (one column
# per muscle, meta columns = group, visit, subID) and produce a long-
# format data.frame with `muscle` and `data` columns ready for the
# pooled (1|subID) + (1|muscle) model.
# ====================================================================
# ====================================================================
# POST-HOC: within-visit, between-group Brunner-Munzel  (non-parametric)
# --------------------------------------------------------------------
# Motivation / scope (see conversation design notes):
#   * This is a POST-HOC contrast run AFTER the main 2-way mixed model.
#     For each level of `visit` it compares the two `group` levels.
#   * `group` is BETWEEN-subject, so within a fixed visit the two samples
#     are independent across subjects -- PROVIDED there is exactly one
#     value per subject in that visit x group cell. The caller MUST pass
#     a one-value-per-subject-per-visit frame:
#       - per-muscle post-hoc  : one muscle column (already 1/subj/visit)
#       - emgnorm / bothLeg     : the single composite (already 1/subj/visit)
#     The standard POOLED multi-muscle frame is NOT valid here (each
#     subject contributes K muscle rows -> pseudoreplication); the caller
#     does not invoke this for that case.
#
# Test:
#   Brunner-Munzel (asymptotic, Satterthwaite df) via
#   brunnermunzel::brunnermunzel.test(). Chosen over Wilcoxon because the
#   groups may have unequal variance / shape and unequal n (the rank
#   Behrens-Fisher problem): BM tests P(X<Y)=1/2 without assuming equal
#   variance. Asymptotic is appropriate for the n>=~15/group here.
#
# Effect size:
#   Cliff's delta, computed DIRECTLY from the two samples as the
#   authoritative point estimate, with the fixed convention
#       delta = P(g2 > g1) - P(g1 > g2)   (g1,g2 = levels(factor(group)))
#   so delta > 0 means group 2 is stochastically LARGER than group 1.
#   delta relates to the BM relative effect phat = P(X<Y)+0.5*P(X=Y)
#   (X = g1, Y = g2) by  delta = 2*phat - 1. The delta CI is obtained by
#   transforming the BM confidence interval on phat. Because this
#   container could not run R to confirm the exact scale/sign the
#   installed `brunnermunzel` returns its `estimate`/`conf.int` on, the
#   CI transform is SCALE-DETECTED at run time (see below) and set to NA
#   with a status flag if it cannot be reconciled with the direct delta.
#
# Correction:
#   NONE here. Raw p (p_raw) is written; BH-FDR is applied in STAGE MC
#   (.run_multiple_comparison), per the two-stage design. The post-hoc is
#   run NON-GATED (regardless of the omnibus interaction significance).
# ====================================================================

# Direct Cliff's delta from two numeric samples (ties count as 0.5/0.5,
# i.e. contribute 0 to the dominance difference). Convention:
#   delta = P(y > x) - P(x > y)   -> delta > 0 means `y` tends to exceed `x`.
# Caller passes x = group1 values, y = group2 values.
.cliffs_delta_direct <- function(x, y) {
  x <- x[!is.na(x)]; y <- y[!is.na(y)]
  if (length(x) == 0L || length(y) == 0L) return(NA_real_)
  # outer sign matrix: +1 where y>x, -1 where y<x, 0 where equal
  gt <- 0L; lt <- 0L
  for (xi in x) {
    gt <- gt + sum(y > xi)
    lt <- lt + sum(y < xi)
  }
  (gt - lt) / (length(x) * length(y))
}

# One Brunner-Munzel post-hoc row for a single (already 1/subj) cell:
# compares g1 vs g2 among the supplied values. Returns a one-row list of
# statistics, or a status-flagged NA row on degeneracy / failure.
.bm_one_cell <- function(vals, grp, g1, g2, alpha = 0.05) {
  na_row <- function(status, n1 = NA_integer_, n2 = NA_integer_) {
    list(group1 = g1, group2 = g2, n1 = n1, n2 = n2,
         bm_stat = NA_real_, df = NA_real_, p_raw = NA_real_,
         phat = NA_real_, cliffs_delta = NA_real_,
         delta_CI_low = NA_real_, delta_CI_high = NA_real_,
         status = status)
  }
  grp <- as.character(grp)
  x <- vals[grp == g1]; y <- vals[grp == g2]
  x <- x[!is.na(x)];    y <- y[!is.na(y)]
  n1 <- length(x); n2 <- length(y)
  if (n1 < 2L || n2 < 2L)
    return(na_row("insufficient_n", n1, n2))
  # BM is undefined when a group has zero variance AND the two groups do
  # not overlap (complete separation) -> statistic degenerates. Let the
  # package try; trap failure / non-finite output.
  delta_direct <- .cliffs_delta_direct(x, y)   # authoritative point est.
  # est defaults to "original" (phat = P(X<Y)+0.5*P(X=Y)); not passed
  # explicitly because older package versions lack the `est` arg. The CI
  # scale is auto-detected below regardless. The CI-level argument is
  # `alpha` in current versions; if a version rejects it we fall back to
  # the bare call (package-default 95% CI), so the arg name never turns a
  # valid cell into a spurious "degenerate".
  bmf <- brunnermunzel::brunnermunzel.test
  bm <- tryCatch(
    suppressWarnings(bmf(x = x, y = y,
                         alternative = "two.sided", alpha = alpha)),
    error = function(e)
      tryCatch(
        suppressWarnings(bmf(x = x, y = y, alternative = "two.sided")),
        error = function(e2) NULL))
  if (is.null(bm) || !is.finite(as.numeric(bm$statistic)) ||
      !is.finite(as.numeric(bm$p.value))) {
    r <- na_row("bm_degenerate", n1, n2)
    r$cliffs_delta <- delta_direct           # still report the point ES
    return(r)
  }
  stat <- as.numeric(bm$statistic)
  df   <- as.numeric(bm$parameter)
  pval <- as.numeric(bm$p.value)
  phat <- as.numeric(bm$estimate)            # scale TBD (detected below)
  ci   <- as.numeric(bm$conf.int)            # length 2, same scale as est
  status <- "ok"

  # ---- CI scale detection -----------------------------------------
  # We trust delta_direct as the point estimate. The package `estimate`
  # is either on the "original" phat scale in [0,1] (delta = 2*phat - 1)
  # or already a difference in [-1,1] (delta = +/- phat). Detect which by
  # matching to delta_direct, then transform the CI the same way. If none
  # matches within tol, we keep delta_direct but drop the CI.
  tol <- 1e-6
  d_lo <- d_hi <- NA_real_
  if (is.finite(phat) && all(is.finite(ci))) {
    cand <- list(
      original     = list(chk = 2 * phat - 1,
                          lo = 2 * ci[1] - 1, hi = 2 * ci[2] - 1),
      difference   = list(chk =  phat,        lo = ci[1],       hi = ci[2]),
      difference_n = list(chk = -phat,        lo = -ci[2],      hi = -ci[1])
    )
    errs <- vapply(cand, function(z) abs(z$chk - delta_direct), numeric(1))
    best <- names(which.min(errs))
    if (min(errs) <= max(tol, 1e-3)) {           # loose: n differences OK
      d_lo <- min(cand[[best]]$lo, cand[[best]]$hi)
      d_hi <- max(cand[[best]]$lo, cand[[best]]$hi)
      # report phat on the canonical [0,1] relative-effect scale
      phat <- (delta_direct + 1) / 2
    } else {
      status <- "ci_scale_unresolved"
      phat   <- (delta_direct + 1) / 2
    }
  } else {
    status <- "ci_unavailable"
    phat   <- (delta_direct + 1) / 2
  }

  list(group1 = g1, group2 = g2, n1 = n1, n2 = n2,
       bm_stat = stat, df = df, p_raw = pval,
       phat = phat, cliffs_delta = delta_direct,
       delta_CI_low = d_lo, delta_CI_high = d_hi,
       status = status)
}

# Loop the visit levels of a one-value-per-subject frame and run
# .bm_one_cell() for the two group levels at each visit. `d` needs
# columns: group, visit, and `value_col` (default "data"). Returns a tidy
# data.frame, one row per visit, with the extra columns supplied via
# `extra` (e.g. list(muscle = "TA")) prepended.
.posthoc_bm_within_visit <- function(d, value_col = "data",
                                     alpha = 0.05, extra = NULL) {
  d <- d[!is.na(d[[value_col]]), , drop = FALSE]
  g_levels <- levels(factor(d$group))
  v_levels <- levels(factor(d$visit))
  rows <- list()
  if (length(g_levels) != 2L) {
    # cannot form a 2-group contrast -- emit one status row per visit
    for (vv in v_levels) {
      r <- list(group1 = NA_character_, group2 = NA_character_,
                n1 = NA_integer_, n2 = NA_integer_, bm_stat = NA_real_,
                df = NA_real_, p_raw = NA_real_, phat = NA_real_,
                cliffs_delta = NA_real_, delta_CI_low = NA_real_,
                delta_CI_high = NA_real_, status = "group_levels_ne_2")
      rows[[length(rows) + 1L]] <- c(list(visit = vv), r)
    }
  } else {
    g1 <- g_levels[1]; g2 <- g_levels[2]
    for (vv in v_levels) {
      sub <- d[as.character(d$visit) == vv, , drop = FALSE]
      r <- .bm_one_cell(vals = sub[[value_col]], grp = sub$group,
                        g1 = g1, g2 = g2, alpha = alpha)
      rows[[length(rows) + 1L]] <- c(list(visit = vv), r)
    }
  }
  out <- do.call(rbind, lapply(rows, function(r) {
    ex <- if (!is.null(extra)) as.data.frame(extra, stringsAsFactors = FALSE)
          else NULL
    base <- as.data.frame(r, stringsAsFactors = FALSE)
    if (!is.null(ex)) cbind(ex, base) else base
  }))
  rownames(out) <- NULL
  out
}


.pivot_wide_to_long <- function(d_wide, meta_cols = c("group", "visit", "subID"),
                                value_name = "data",
                                muscle_name_col = "muscle") {
  muscle_cols <- setdiff(names(d_wide), meta_cols)
  if (length(muscle_cols) == 0L)
    stop("No muscle columns found in input data.")
  parts <- lapply(muscle_cols, function(mn) {
    sub <- d_wide[, c(meta_cols, mn)]
    names(sub)[length(meta_cols) + 1L] <- value_name
    sub[[muscle_name_col]] <- mn
    sub
  })
  out <- do.call(rbind, parts)
  out <- out[!is.na(out[[value_name]]), ]
  rownames(out) <- NULL
  out
}


# ====================================================================
# Assumption diagnostics: descriptive plots + stats
# (UNCHANGED from the original pipeline -- this is exactly the
#  diagnostic and violation-driver logic the user asked us to keep.)
# ====================================================================

.test_assumptions <- function(values, cell = NULL, label = "") {

  vals_nona <- values[!is.na(values)]
  n_vals    <- length(vals_nona)
  if (n_vals < 3 || n_vals > 5000) {
    cat(sprintf(
      "  [diagnostics:%s] WARNING: n=%d outside SW reliable range (3-5000); SW skipped.\n",
      label, n_vals))
    sw <- list(statistic = NA_real_, p.value = NA_real_)
  } else {
    sw <- shapiro.test(vals_nona)
  }

  if (is.null(cell) || length(unique(cell)) < 2) {
    cat(sprintf(
      "  [diagnostics:%s] WARNING: <2 cells supplied; Bartlett skipped.\n",
      label))
    bart <- list(statistic = NA_real_, p.value = NA_real_,
                 parameter = NA_real_)
  } else {
    bart <- tryCatch(
      bartlett.test(values ~ cell),
      error = function(e) {
        cat(sprintf("  [diagnostics:%s] Bartlett failed: %s\n",
                    label, conditionMessage(e)))
        list(statistic = NA_real_, p.value = NA_real_,
             parameter = NA_real_)
      }
    )
  }

  list(sw = sw, bart = bart, n = n_vals)
}


.breakdown_resid_normality <- function(resid_vals, d, label = "") {

  .sw_one <- function(v) {
    v <- v[!is.na(v)]
    n <- length(v)
    if (n < 3 || n > 5000) {
      return(list(W = NA_real_, p = NA_real_, n = n))
    }
    sw <- tryCatch(shapiro.test(v),
                   error = function(e)
                     list(statistic = NA_real_, p.value = NA_real_))
    list(W = as.numeric(sw$statistic),
         p = as.numeric(sw$p.value),
         n = n)
  }

  rows <- list()

  cell <- interaction(d$group, d$visit, drop = TRUE)
  for (ce in levels(cell)) {
    s <- .sw_one(resid_vals[cell == ce])
    rows[[length(rows) + 1]] <- data.frame(
      level_type  = "cell",
      level_value = as.character(ce),
      n           = s$n,
      W           = s$W,
      p_value     = s$p,
      flag        = ifelse(is.na(s$p), "SKIPPED",
                    ifelse(s$p < 0.05, "NON-NORMAL", "OK")),
      stringsAsFactors = FALSE
    )
  }

  for (g in levels(as.factor(d$group))) {
    s <- .sw_one(resid_vals[d$group == g])
    rows[[length(rows) + 1]] <- data.frame(
      level_type  = "group",
      level_value = as.character(g),
      n           = s$n,
      W           = s$W,
      p_value     = s$p,
      flag        = ifelse(is.na(s$p), "SKIPPED",
                    ifelse(s$p < 0.05, "NON-NORMAL", "OK")),
      stringsAsFactors = FALSE
    )
  }

  for (v in levels(as.factor(d$visit))) {
    s <- .sw_one(resid_vals[d$visit == v])
    rows[[length(rows) + 1]] <- data.frame(
      level_type  = "visit",
      level_value = as.character(v),
      n           = s$n,
      W           = s$W,
      p_value     = s$p,
      flag        = ifelse(is.na(s$p), "SKIPPED",
                    ifelse(s$p < 0.05, "NON-NORMAL", "OK")),
      stringsAsFactors = FALSE
    )
  }

  do.call(rbind, rows)
}


.breakdown_resid_homoscedasticity <- function(resid_vals, d, label = "") {

  cell <- interaction(d$group, d$visit, drop = TRUE)
  cells <- levels(cell)

  cell_n  <- vapply(cells, function(ce)
    sum(cell == ce & !is.na(resid_vals)), integer(1))
  cell_sd <- vapply(cells, function(ce) {
    v <- resid_vals[cell == ce]
    v <- v[!is.na(v)]
    if (length(v) < 2) NA_real_ else sd(v)
  }, numeric(1))

  .bart_safe <- function(vals, cl) {
    cl <- droplevels(as.factor(cl))
    if (length(levels(cl)) < 2)
      return(list(statistic = NA_real_, p.value = NA_real_,
                  parameter = NA_real_))
    tryCatch(bartlett.test(vals ~ cl),
             error = function(e)
               list(statistic = NA_real_, p.value = NA_real_,
                    parameter = NA_real_))
  }

  loo_K2 <- numeric(length(cells))
  loo_p  <- numeric(length(cells))
  for (i in seq_along(cells)) {
    keep <- cell != cells[i]
    b <- .bart_safe(resid_vals[keep], cell[keep])
    loo_K2[i] <- as.numeric(b$statistic)
    loo_p[i]  <- as.numeric(b$p.value)
  }

  cell_summary <- data.frame(
    level_type   = "cell",
    level_value  = as.character(cells),
    n            = cell_n,
    SD           = cell_sd,
    leave_out_K2 = loo_K2,
    leave_out_p  = loo_p,
    stringsAsFactors = FALSE
  )

  b_grp <- .bart_safe(resid_vals, d$group)
  b_vis <- .bart_safe(resid_vals, d$visit)

  marginal <- data.frame(
    level_type  = c("group_marginal", "visit_marginal"),
    level_value = c("group (collapsed across visit)",
                    "visit (collapsed across group)"),
    K2          = c(as.numeric(b_grp$statistic),
                    as.numeric(b_vis$statistic)),
    df          = c(as.numeric(b_grp$parameter),
                    as.numeric(b_vis$parameter)),
    p_value     = c(as.numeric(b_grp$p.value),
                    as.numeric(b_vis$p.value)),
    flag        = c(
      ifelse(is.na(b_grp$p.value), "SKIPPED",
      ifelse(b_grp$p.value < 0.05, "HETEROSCEDASTIC", "OK")),
      ifelse(is.na(b_vis$p.value), "SKIPPED",
      ifelse(b_vis$p.value < 0.05, "HETEROSCEDASTIC", "OK"))
    ),
    stringsAsFactors = FALSE
  )
  list(cell_summary = cell_summary, marginal = marginal)
}


.summarize_violation_drivers <- function(muscle_name,
                                         sw_resid, bart_resid,
                                         norm_break, hsk_break) {

  .cell_to_pair <- function(s) {
    if (is.na(s) || !nzchar(s)) return(NA_character_)
    pos <- regexpr("\\.", s)
    if (pos < 1L) {
      return(sprintf("(%s, ?)", s))
    }
    g <- substr(s, 1L, pos - 1L)
    v <- substr(s, pos + 1L, nchar(s))
    if (grepl("\\.", v)) {
      cat(sprintf(
        "  [drivers] WARNING: cell label '%s' contains multiple '.'; assuming first separates group from visit (group='%s', visit='%s').\n",
        s, g, v))
    }
    sprintf("(%s, %s)", g, v)
  }

  cell_rows <- norm_break[norm_break$level_type == "cell", , drop = FALSE]
  bad_cells <- cell_rows$level_value[cell_rows$flag == "NON-NORMAL"]
  bad_cells <- bad_cells[!is.na(bad_cells)]

  overall_sw_violated <- !is.null(sw_resid$p.value) &&
                         !is.na(sw_resid$p.value) &&
                         sw_resid$p.value < 0.05
  if (!overall_sw_violated){
    norm_driver <- "none"
  } else if (length(bad_cells) > 0L) {
    norm_driver <- paste(vapply(bad_cells, .cell_to_pair, character(1)),
                         collapse = "; ")
  } else {
    norm_driver <- "diffuse (overall non-normal, no single cell flagged)"
  }

  overall_bart_violated <- !is.null(bart_resid$p.value) &&
                           !is.na(bart_resid$p.value) &&
                           bart_resid$p.value < 0.05

  cs <- hsk_break$cell_summary
  if (!overall_bart_violated) {
    hsk_driver <- "none"
  } else if (!is.null(cs) && any(!is.na(cs$leave_out_K2))) {
    drop_idx   <- which.min(cs$leave_out_K2)
    hsk_driver <- .cell_to_pair(cs$level_value[drop_idx])
  } else {
    hsk_driver <- "diffuse (overall heteroscedastic, no single cell isolatable)"
  }

  data.frame(
    muscle                            = muscle_name,
    normality_violation_driver        = norm_driver,
    homoscedasticity_violation_driver = hsk_driver,
    stringsAsFactors = FALSE
  )
}


.plot_descriptive_panels <- function(raw_vals, resid_vals, d,
                                     sw_resid, bart_resid,
                                     fig_path, title_label,
                                     panel_label) {

  d$cell <- interaction(d$group, d$visit, drop = TRUE)

  fmt_p <- function(p) {
    if (is.na(p)) return("p = NA")
    if (p < 0.001) return("p < .001")
    sprintf("p = %.3f", p)
  }
  fmt_w <- function(w) if (is.na(w)) "W = NA"  else sprintf("W = %.3f", w)
  fmt_k <- function(k) if (is.na(k)) "K2 = NA" else sprintf("K\u00b2 = %.3f", k)

  sub_resid <- sprintf("SW: %s, %s",
                       fmt_w(sw_resid$statistic), fmt_p(sw_resid$p.value))
  sub_bart  <- sprintf("Bartlett: %s, %s",
                       fmt_k(bart_resid$statistic), fmt_p(bart_resid$p.value))

  col_resid <- if (!is.na(sw_resid$p.value)   && sw_resid$p.value   < 0.05) "red" else "black"
  col_bart  <- if (!is.na(bart_resid$p.value) && bart_resid$p.value < 0.05) "red" else "black"

  cells           <- levels(d$cell)
  n_cells         <- length(cells)
  cell_labels     <- gsub("\\.", "\n", cells)
  groups_in_cells <- sapply(strsplit(cells, "\\."), `[`, 1)
  unique_grps     <- unique(groups_in_cells)
  grp_pal  <- c("#4C72B0", "#DD8452", "#55A868", "#C44E52",
                "#8172B2", "#937860", "#DA8BC3", "#8C8C8C")
  grp_cols <- grp_pal[match(groups_in_cells, unique_grps)]

  .per_cell <- function(vec) {
    lapply(cells, function(ce) vec[d$cell == ce & !is.na(vec)])
  }

  n_cols <- 3L + n_cells

  png_width <- max(1800, as.integer(600 * n_cols))
  png_ok <- tryCatch({
    png(fig_path, width = png_width, height = 1200, res = 130)
    TRUE
  }, error = function(e) {
    cat(sprintf("  [diagnostics:%s] ERROR: png() failed: %s\n",
                panel_label, conditionMessage(e)))
    flush.console()
    FALSE
  })
  if (!png_ok) return(invisible(NULL))

  dev_closed <- FALSE
  on.exit({
    if (!dev_closed && length(dev.list()) > 0)
      try(dev.off(), silent = TRUE)
  }, add = TRUE)

  par(mfrow = c(2, n_cols),
      mar   = c(4.5, 4.5, 3.5, 1.5),
      oma   = c(0, 0, 2.5, 0),
      mgp   = c(2.8, 0.8, 0))

  .safe_panel <- function(expr, panel_name) {
    tryCatch(
      eval(expr),
      error = function(e) {
        plot.new(); title(main = panel_name)
        text(0.5, 0.5,
             sprintf("Plot failed:\n%s", conditionMessage(e)),
             cex = 0.8, col = "red")
        cat(sprintf("  [diagnostics:%s] WARNING: panel '%s' failed: %s\n",
                    panel_label, panel_name, conditionMessage(e)))
      }
    )
  }

  raw_xlim   <- if (any(is.finite(raw_vals)))   range(raw_vals,   na.rm = TRUE) else c(0, 1)
  resid_xlim <- if (any(is.finite(resid_vals))) range(resid_vals, na.rm = TRUE) else c(0, 1)

  .cell_hist <- function(vec_cell, cell_name, fill_col, xlim_shared,
                         xlab_txt) {
    if (length(vec_cell) < 2L || !any(is.finite(vec_cell))) {
      plot.new()
      title(main = cell_name)
      text(0.5, 0.5, "n < 2", cex = 0.9, col = "grey40")
      return(invisible(NULL))
    }
    hist(vec_cell, breaks = "Sturges",
         col = fill_col, border = "white",
         xlim = xlim_shared,
         main = cell_name,
         xlab = xlab_txt, ylab = "Frequency", las = 1,
         cex.main = 0.95)
    box()
  }

  # ========== Row 1: RAW data (descriptive only, no stats) ==========
  .safe_panel(quote({
    hist(raw_vals, breaks = "Sturges",
         col = "#4C72B0", border = "white",
         main = "Histogram \u2014 raw data",
         xlab = "Value", ylab = "Frequency", las = 1)
    box()
  }), "hist_raw")

  .safe_panel(quote({
    qqnorm(raw_vals,
           main = "QQ plot \u2014 raw data",
           pch = 16, col = "#4C72B0", cex = 0.8, las = 1)
    qqline(raw_vals, col = "firebrick", lwd = 1.5, lty = 2)
  }), "qq_raw")

  .safe_panel(quote({
    boxplot(.per_cell(raw_vals),
            names = cell_labels, col = grp_cols,
            border = "grey30", outline = TRUE, pch = 16, cex = 0.7,
            main = "Raw data by group \u00d7 visit cell",
            xlab = "Group \u00d7 Visit", ylab = "Value", las = 1)
    stripchart(.per_cell(raw_vals),
               vertical = TRUE, method = "jitter",
               jitter = 0.08, pch = 16, cex = 0.55,
               col = scales::alpha(grp_cols, 0.55), add = TRUE)
  }), "box_raw")

  raw_per_cell <- .per_cell(raw_vals)
  for (i in seq_len(n_cells)) {
    panel_nm <- sprintf("hist_raw_cell_%s", cells[i])
    tryCatch(
      .cell_hist(raw_per_cell[[i]], cell_labels[i], grp_cols[i],
                 raw_xlim, "Value"),
      error = function(e) {
        plot.new(); title(main = panel_nm)
        text(0.5, 0.5,
             sprintf("Plot failed:\n%s", conditionMessage(e)),
             cex = 0.8, col = "red")
        cat(sprintf("  [diagnostics:%s] WARNING: panel '%s' failed: %s\n",
                    panel_label, panel_nm, conditionMessage(e)))
      }
    )
  }

  # ========== Row 2: RESIDUALS (with stats annotations) ==========
  .safe_panel(quote({
    hist(resid_vals, breaks = "Sturges",
         col = "#DD8452", border = "white",
         main = "Histogram \u2014 residuals",
         xlab = "Residual", ylab = "Frequency", las = 1)
    box()
  }), "hist_resid")

  .safe_panel(quote({
    qqnorm(resid_vals,
           main = "QQ plot \u2014 residuals",
           pch = 16, col = "#DD8452", cex = 0.8, las = 1)
    qqline(resid_vals, col = "firebrick", lwd = 1.5, lty = 2)
    mtext(sub_resid, side = 3, line = -1.4,
          col = col_resid, cex = 0.78, adj = 0.5)
  }), "qq_resid")

  .safe_panel(quote({
    boxplot(.per_cell(resid_vals),
            names = cell_labels, col = grp_cols,
            border = "grey30", outline = TRUE, pch = 16, cex = 0.7,
            main = "Residuals by group \u00d7 visit cell",
            xlab = "Group \u00d7 Visit", ylab = "Residual", las = 1)
    stripchart(.per_cell(resid_vals),
               vertical = TRUE, method = "jitter",
               jitter = 0.08, pch = 16, cex = 0.55,
               col = scales::alpha(grp_cols, 0.55), add = TRUE)
    mtext(sub_bart, side = 3, line = -1.4,
          col = col_bart, cex = 0.78, adj = 0.5)
  }), "box_resid")

  resid_per_cell <- .per_cell(resid_vals)
  for (i in seq_len(n_cells)) {
    panel_nm <- sprintf("hist_resid_cell_%s", cells[i])
    tryCatch(
      .cell_hist(resid_per_cell[[i]], cell_labels[i], grp_cols[i],
                 resid_xlim, "Residual"),
      error = function(e) {
        plot.new(); title(main = panel_nm)
        text(0.5, 0.5,
             sprintf("Plot failed:\n%s", conditionMessage(e)),
             cex = 0.8, col = "red")
        cat(sprintf("  [diagnostics:%s] WARNING: panel '%s' failed: %s\n",
                    panel_label, panel_nm, conditionMessage(e)))
      }
    )
  }

  mtext(title_label, outer = TRUE, cex = 1.1, font = 2, line = 0.8)

  dev.off()
  dev_closed <- TRUE

  if (file.exists(fig_path)) {
    cat(sprintf("  [diagnostics:%s] figure saved (%d bytes) -> %s\n",
                panel_label, file.info(fig_path)$size, fig_path))
  } else {
    cat(sprintf("  [diagnostics:%s] ERROR: figure NOT on disk after dev.off(): %s\n",
                panel_label, fig_path))
  }
  flush.console()
  invisible(fig_path)
}


.run_diagnostics <- function(m, d, output_dir, fig_name, label,
                             summary_muscle_name = NULL) {

  cat(sprintf("\n  [diagnostics:%s] running assumption checks on residuals...\n",
              label))
  flush.console()

  raw_vals   <- d$data
  resid_vals <- resid(m)

  cell <- interaction(d$group, d$visit, drop = TRUE)

  tests      <- .test_assumptions(resid_vals, cell = cell, label = label)
  sw_resid   <- tests$sw
  bart_resid <- tests$bart

  norm_break <- .breakdown_resid_normality(resid_vals, d, label = label)
  hsk_break  <- .breakdown_resid_homoscedasticity(resid_vals, d,
                                                  label = label)

  cat("  -- Normality (Shapiro-Wilk on residuals) ------------------------\n")
  cat(sprintf("     Overall residuals : W = %.4f,  p = %.4f%s\n",
              sw_resid$statistic, sw_resid$p.value,
              ifelse(!is.na(sw_resid$p.value) && sw_resid$p.value < 0.05,
                     "  ** NON-NORMAL **", "")))
  cat("  -- Homoscedasticity (Bartlett on residuals across group:visit) --\n")
  cat(sprintf("     Bartlett K2 = %.4f,  df = %s,  p = %.4f%s\n",
              bart_resid$statistic,
              ifelse(is.na(bart_resid$parameter), "NA",
                     as.character(bart_resid$parameter)),
              bart_resid$p.value,
              ifelse(!is.na(bart_resid$p.value) && bart_resid$p.value < 0.05,
                     "  ** HETEROSCEDASTIC **", "")))
  flush.console()

  cat("  -- Residual normality breakdown (where is non-normality?) -------\n")
  for (i in seq_len(nrow(norm_break))) {
    rr <- norm_break[i, , drop = FALSE]
    cat(sprintf("     %-6s  %-22s  n=%-4d  W=%s  p=%s   [%s]\n",
                rr$level_type, rr$level_value, rr$n,
                ifelse(is.na(rr$W), "    NA", sprintf("%.4f", rr$W)),
                ifelse(is.na(rr$p_value), "    NA", sprintf("%.4f", rr$p_value)),
                rr$flag))
  }
  n_nonnorm_cell <- sum(norm_break$level_type == "cell" &
                          norm_break$flag == "NON-NORMAL")
  if (n_nonnorm_cell > 0L) {
    bad_cells <- norm_break$level_value[norm_break$level_type == "cell" &
                                          norm_break$flag == "NON-NORMAL"]
    cat(sprintf(
      "     -> %d of %d group x visit cell(s) flagged NON-NORMAL: %s\n",
      n_nonnorm_cell,
      sum(norm_break$level_type == "cell"),
      paste(bad_cells, collapse = ", ")))
  } else {
    cat("     -> no individual group x visit cell flagged NON-NORMAL.\n")
  }
  flush.console()

  cat("  -- Residual homoscedasticity breakdown (what drives Bartlett?) --\n")
  cs <- hsk_break$cell_summary
  cat("     Per-cell residual SDs and leave-one-out Bartlett:\n")
  for (i in seq_len(nrow(cs))) {
    rr <- cs[i, , drop = FALSE]
    cat(sprintf(
      "       cell  %-22s  n=%-4d  SD=%s   LOO Bartlett: K2=%s, p=%s\n",
      rr$level_value, rr$n,
      ifelse(is.na(rr$SD), "    NA", sprintf("%.4f", rr$SD)),
      ifelse(is.na(rr$leave_out_K2), "    NA",
             sprintf("%.4f", rr$leave_out_K2)),
      ifelse(is.na(rr$leave_out_p), "    NA",
             sprintf("%.4f", rr$leave_out_p))))
  }
  if (!is.na(bart_resid$p.value) && bart_resid$p.value < 0.05 &&
      any(!is.na(cs$leave_out_K2))) {
    drop_idx <- which.min(cs$leave_out_K2)
    cat(sprintf(
      "     -> dropping cell '%s' yields the smallest leave-one-out K2 (%.4f, p=%.4f)\n",
      cs$level_value[drop_idx],
      cs$leave_out_K2[drop_idx],
      cs$leave_out_p[drop_idx]))
    cat("        => this cell appears to drive the heteroscedasticity.\n")
  }
  mg <- hsk_break$marginal
  cat("     Marginal Bartlett (collapsing the other factor):\n")
  for (i in seq_len(nrow(mg))) {
    rr <- mg[i, , drop = FALSE]
    cat(sprintf("       %-30s  K2=%s  df=%s  p=%s   [%s]\n",
                rr$level_value,
                ifelse(is.na(rr$K2), "    NA", sprintf("%.4f", rr$K2)),
                ifelse(is.na(rr$df), "NA", sprintf("%.0f", rr$df)),
                ifelse(is.na(rr$p_value), "    NA",
                       sprintf("%.4f", rr$p_value)),
                rr$flag))
  }
  flush.console()

  if (!dir.exists(output_dir)) {
    created <- dir.create(output_dir, recursive = TRUE,
                          showWarnings = TRUE)
    if (!created) {
      cat(sprintf("  [diagnostics:%s] ERROR: cannot create output dir: %s\n",
                  label, output_dir))
      flush.console()
      return(invisible(NULL))
    }
  }
  fig_path <- normalizePath(file.path(output_dir,
                                      paste0(fig_name, ".png")),
                            winslash = "/", mustWork = FALSE)
  cat(sprintf("  [diagnostics:%s] writing figure to: %s\n",
              label, fig_path))
  flush.console()

  .plot_descriptive_panels(
    raw_vals    = raw_vals,
    resid_vals  = resid_vals,
    d           = d,
    sw_resid    = sw_resid,
    bart_resid  = bart_resid,
    fig_path    = fig_path,
    title_label = sprintf("Assumption checks: %s", label),
    panel_label = label
  )

  n_resid <- length(resid_vals[!is.na(resid_vals)])
  overall_tbl <- data.frame(
    section         = "overall",
    test_name       = c("Shapiro-Wilk", "Bartlett"),
    target          = c("model residuals",
                        "residuals ~ group:visit cells"),
    level_type      = c("overall", "overall"),
    level_value     = c("all residuals",
                        "all group:visit cells"),
    statistic_name  = c("W", "K2"),
    statistic_value = c(
      if (is.null(sw_resid$statistic))   NA_real_ else as.numeric(sw_resid$statistic),
      if (is.null(bart_resid$statistic)) NA_real_ else as.numeric(bart_resid$statistic)
    ),
    df              = c(
      NA_real_,
      if (is.null(bart_resid$parameter)) NA_real_ else as.numeric(bart_resid$parameter)
    ),
    p_value         = c(
      if (is.null(sw_resid$p.value))   NA_real_ else as.numeric(sw_resid$p.value),
      if (is.null(bart_resid$p.value)) NA_real_ else as.numeric(bart_resid$p.value)
    ),
    n               = c(n_resid, n_resid),
    extra           = c(NA_character_, NA_character_),
    flag            = c(
      ifelse(!is.na(sw_resid$p.value)   && sw_resid$p.value   < 0.05, "NON-NORMAL",      "OK"),
      ifelse(!is.na(bart_resid$p.value) && bart_resid$p.value < 0.05, "HETEROSCEDASTIC", "OK")
    ),
    stringsAsFactors = FALSE
  )

  norm_tbl <- data.frame(
    section         = "normality_break",
    test_name       = "Shapiro-Wilk",
    target          = "model residuals (subset)",
    level_type      = norm_break$level_type,
    level_value     = norm_break$level_value,
    statistic_name  = "W",
    statistic_value = norm_break$W,
    df              = NA_real_,
    p_value         = norm_break$p_value,
    n               = norm_break$n,
    extra           = NA_character_,
    flag            = norm_break$flag,
    stringsAsFactors = FALSE
  )

  cs <- hsk_break$cell_summary
  hsk_cell_tbl <- data.frame(
    section         = "homoscedast_break",
    test_name       = "Bartlett (leave-one-out)",
    target          = "residuals ~ remaining group:visit cells",
    level_type      = cs$level_type,
    level_value     = cs$level_value,
    statistic_name  = "K2",
    statistic_value = cs$leave_out_K2,
    df              = NA_real_,
    p_value         = cs$leave_out_p,
    n               = cs$n,
    extra           = sprintf("SD=%s",
                              ifelse(is.na(cs$SD), "NA",
                                     sprintf("%.4f", cs$SD))),
    flag            = ifelse(is.na(cs$leave_out_p), "SKIPPED",
                      ifelse(cs$leave_out_p < 0.05,
                             "HETEROSCEDASTIC_WITHOUT_THIS_CELL",
                             "OK_WITHOUT_THIS_CELL")),
    stringsAsFactors = FALSE
  )

  mg <- hsk_break$marginal
  hsk_marg_tbl <- data.frame(
    section         = "homoscedast_break",
    test_name       = "Bartlett (marginal)",
    target          = "residuals across marginal factor",
    level_type      = mg$level_type,
    level_value     = mg$level_value,
    statistic_name  = "K2",
    statistic_value = mg$K2,
    df              = mg$df,
    p_value         = mg$p_value,
    n               = n_resid,
    extra           = NA_character_,
    flag            = mg$flag,
    stringsAsFactors = FALSE
  )

  assump_tbl <- rbind(overall_tbl, norm_tbl, hsk_cell_tbl, hsk_marg_tbl)

  csv_path <- file.path(output_dir,
                        paste0(fig_name, "_assumption_checks.csv"))
  write.csv(assump_tbl, csv_path, row.names = FALSE)
  cat(sprintf("  [diagnostics:%s] assumption CSV saved -> %s\n",
              label, csv_path))
  flush.console()

  muscle_name_for_summary <- if (!is.null(summary_muscle_name)) {
    summary_muscle_name
  } else {
    sub("^descriptive_", "", fig_name)
  }
  driver_summary <- .summarize_violation_drivers(
    muscle_name = muscle_name_for_summary,
    sw_resid    = sw_resid,
    bart_resid  = bart_resid,
    norm_break  = norm_break,
    hsk_break   = hsk_break
  )
  invisible(list(
    sw_resid       = sw_resid,
    bartlett       = bart_resid,
    norm_breakdown = norm_break,
    hsk_breakdown  = hsk_break,
    driver_summary = driver_summary,
    fig_path       = fig_path,
    csv_path       = csv_path,
    assump_tbl     = assump_tbl
  ))
}


# ====================================================================
# Sensitivity-analysis helpers
# (UNCHANGED -- observed-only, used by every primary model.)
# --------------------------------------------------------------------
# Per the analysis plan, we fit the max RE structure once on observed
# data, take the first non-singular rung from the ladder, and write
# betas + effects (no resampling). The intercept-only rung is a marker:
# it duplicates the main analysis, so we write a skip marker instead
# of duplicate CSVs.
# ====================================================================

.run_sensitivity <- function(d, formulas, control, sens_dir, suffix, label) {
  if (!dir.exists(sens_dir)) dir.create(sens_dir, recursive = TRUE)

  cat(sprintf("  [sensitivity:%s] trying max-RE ladder...\n", label))
  flush.console()
  fit_res <- .fit_ladder(formulas, d, REML = TRUE, control = control,
                         label = sprintf("sensitivity:%s", label))

  if (is.null(fit_res$fit)) {
    cat(sprintf(
      "  [sensitivity:%s] all rungs failed; no sensitivity output written.\n",
      label))
    return(invisible(NULL))
  }

  if (identical(fit_res$model_fitted, "intercept")) {
    marker_path <- file.path(sens_dir, paste0("maxWasInterceptOnly", suffix, ".txt"))
    writeLines(.SKIP_MARKER_TEXT, marker_path)
    cat(sprintf(
      "  [sensitivity:%s] max ladder fell to intercept-only; wrote marker: %s\n",
      label, marker_path))
    return(invisible(NULL))
  }

  # .extract_obs_tables() now degrades gracefully (effectsize-first
  # with manual F-to-effect-size fallback for the eff side; Wald-based
  # betas on the beta side, which doesn't need the devfun). It returns
  # list(beta = ..., eff = ...) where either component may be NULL on
  # catastrophic failure of that piece. We write whatever is non-NULL
  # and reserve the marker file for the case where BOTH are NULL.
  obs <- tryCatch(
    .extract_obs_tables(fit_res$fit),
    error = function(e) {
      cat(sprintf(
        "  [sensitivity:%s] extract_obs_tables() failed on rung '%s': %s\n",
        label, fit_res$model_fitted, conditionMessage(e)))
      list(beta = NULL, eff = NULL)
    }
  )
  if (is.null(obs$beta) && is.null(obs$eff)) {
    marker_path <- file.path(sens_dir,
                             paste0("extractFailed", suffix, ".txt"))
    writeLines(sprintf(paste0(
      "Sensitivity ladder fitted random-effects structure '%s' for: %s,\n",
      "but BOTH beta and effect-size extraction failed.\n",
      "No betas / effects CSVs written for this rung.\n",
      "See console log of the run for the underlying error message.\n"),
      fit_res$model_fitted, label), marker_path)
    cat(sprintf(
      "  [sensitivity:%s] wrote extraction-failure marker: %s\n",
      label, marker_path))
    flush.console()
    return(invisible(NULL))
  }

  beta_path <- file.path(sens_dir, sprintf("r_betas%s.csv",   suffix))
  eff_path  <- file.path(sens_dir, sprintf("r_effects%s.csv", suffix))
  n_written <- 0L
  if (!is.null(obs$beta)) {
    obs$beta$model_fitted <- fit_res$model_fitted
    write.csv(obs$beta, beta_path, row.names = FALSE)
    n_written <- n_written + 1L
  } else {
    cat(sprintf(
      "  [sensitivity:%s] beta extraction failed; betas CSV not written.\n",
      label))
  }
  if (!is.null(obs$eff)) {
    obs$eff$model_fitted <- fit_res$model_fitted
    write.csv(obs$eff, eff_path, row.names = FALSE)
    src_chr <- if ("source" %in% names(obs$eff))
      unique(obs$eff$source)[1] else NA_character_
    cat(sprintf(
      "  [sensitivity:%s] effects CSV written (effect-size source = %s)\n",
      label, ifelse(is.na(src_chr), "<unknown>", src_chr)))
    n_written <- n_written + 1L
  } else {
    cat(sprintf(
      "  [sensitivity:%s] effect-size extraction failed (both effectsize and manual fallback); effects CSV not written.\n",
      label))
  }
  cat(sprintf("  [sensitivity:%s] wrote %d CSV(s) (model_fitted=%s) -> %s\n",
              label, n_written, fit_res$model_fitted, sens_dir))
  flush.console()
  invisible(fit_res$model_fitted)
}


.run_varPerCell <- function(d, scope, sens_dir, suffix, label) {
  if (!dir.exists(sens_dir)) dir.create(sens_dir, recursive = TRUE)

  cat(sprintf(
    "  [varPerCell:%s] fitting lme + varIdent observed model (scope=%s)...\n",
    label, scope))
  flush.console()

  d$subID <- droplevels(as.factor(d$subID))
  d$group <- droplevels(as.factor(d$group))
  d$visit <- droplevels(as.factor(d$visit))
  if (identical(scope, "Q1"))
    d$muscle <- droplevels(as.factor(d$muscle))

  ctrl_lme <- nlme::lmeControl(
    opt          = "optim",
    maxIter      = 200,
    msMaxIter    = 200,
    niterEM      = 50,
    msMaxEval    = 400,
    returnObject = TRUE
  )

  m <- tryCatch({
    if (identical(scope, "Q2")) {
      nlme::lme(
        fixed   = data ~ group * visit,
        random  = ~ 1 | subID,
        weights = nlme::varIdent(form = ~ 1 | group * visit),
        data    = d, method = "REML", control = ctrl_lme
      )
    } else if (identical(scope, "Q1")) {
      d$.all <- factor(rep(1L, nrow(d)))
      nlme::lme(
        fixed   = data ~ group * visit,
        random  = list(.all = nlme::pdBlocked(list(
                                 nlme::pdIdent(~ 0 + subID),
                                 nlme::pdIdent(~ 0 + muscle)))),
        weights = nlme::varIdent(form = ~ 1 | group * visit),
        data    = d, method = "REML", control = ctrl_lme
      )
    } else {
      stop(sprintf("unknown scope: %s", scope))
    }
  }, error = function(e) {
    cat(sprintf("  [varPerCell:%s] lme fit FAILED: %s\n",
                label, conditionMessage(e)))
    flush.console()
    NULL
  })

  if (is.null(m)) {
    marker_path <- file.path(sens_dir,
                             sprintf("varPerCell_failed%s.txt", suffix))
    writeLines(sprintf(paste0(
      "varPerCell observed-only fit failed for: %s (scope=%s).\n",
      "No betas / effects CSVs written for this scope.\n",
      "See console log of the run for the underlying error message.\n"),
      label, scope), marker_path)
    cat(sprintf("  [varPerCell:%s] wrote failure marker: %s\n",
                label, marker_path))
    flush.console()
    return(invisible(NULL))
  }

  obs <- .extract_obs_tables_lme(m)

  if (is.null(obs$beta) && is.null(obs$eff)) {
    marker_path <- file.path(sens_dir,
                             sprintf("varPerCell_failed%s.txt", suffix))
    writeLines(sprintf(paste0(
      "varPerCell fit succeeded for %s (scope=%s) but BOTH beta and ",
      "effect-size extraction failed.\nNo CSVs written.\n"),
      label, scope), marker_path)
    cat(sprintf(
      "  [varPerCell:%s] extraction failed entirely; wrote marker: %s\n",
      label, marker_path))
    flush.console()
    return(invisible(NULL))
  }

  beta_path <- file.path(sens_dir, sprintf("r_betas%s.csv",   suffix))
  eff_path  <- file.path(sens_dir, sprintf("r_effects%s.csv", suffix))

  if (!is.null(obs$beta)) {
    obs$beta$model_fitted <- "varPerCell"
    write.csv(obs$beta, beta_path, row.names = FALSE)
    cat(sprintf("  [varPerCell:%s] wrote betas CSV   -> %s\n",
                label, beta_path))
  } else {
    cat(sprintf(
      "  [varPerCell:%s] beta extraction failed; betas CSV skipped.\n",
      label))
  }

  if (!is.null(obs$eff)) {
    obs$eff$model_fitted <- "varPerCell"
    write.csv(obs$eff, eff_path, row.names = FALSE)
    cat(sprintf("  [varPerCell:%s] wrote effects CSV -> %s\n",
                label, eff_path))
  } else {
    cat(sprintf(
      "  [varPerCell:%s] effect-size extraction failed; effects CSV skipped.\n",
      label))
  }
  flush.console()

  invisible(m)
}


# ====================================================================
# Multiple-comparison correction
# (UNCHANGED behaviour. `.fdr_family` is a thin convenience wrapper
# used by the pipeline to make the family size explicit at call sites.)
# ====================================================================

obsolete_fdr_correct <- function(pvals, method = "BH") {
  data.frame(
    p_value  = pvals,
    p_fdr    = p.adjust(pvals, method = method),
    n_tests  = length(pvals),
    method   = method,
    stringsAsFactors = FALSE
  )
}

.fdr_family <- function(p_vec, method = "BH") {
  res <- p.adjust(p_vec, method = method)
  attr(res, "family_size") <- length(p_vec)
  attr(res, "method")      <- method
  res
}

obsolete_fdr_correct_pooled <- function(per_muscle, output_dir, dataType,
                                n_effects = 3L,
                                file_tag = "perm_fdr") {

  .banner("Multiple comparison correction: FDR (Benjamini-Hochberg)")

  pool_list <- list()
  for (mname in names(per_muscle)) {
    r <- per_muscle[[mname]]
    if (is.null(r) || is.null(r$perm_tbl)) next
    pt <- r$perm_tbl
    pt$muscle <- mname
    pool_list[[mname]] <- pt
  }

  if (length(pool_list) == 0L) {
    cat("WARNING: no muscle results available to pool for FDR correction.\n")
    flush.console()
    return(invisible(NULL))
  }

  n_muscles <- length(pool_list)
  cat(sprintf("Family size: %d effects x %d muscles = %d tests\n",
              n_effects, n_muscles, n_effects * n_muscles))
  cat("FDR is computed on the `p_primary` column, which uses aovperm where available\n")
  cat("and falls back to manual_FL otherwise. Both columns are\n")
  cat("preserved in the output for reference.\n")

  pooled <- do.call(rbind, pool_list)
  rownames(pooled) <- NULL

  if (!("p_primary" %in% names(pooled)) || !any(!is.na(pooled$p_primary))) {
    cat("WARNING: no p_primary values available; skipping FDR file.\n")
    flush.console()
    return(invisible(NULL))
  }

  pooled$p_fdr_bh <- p.adjust(pooled$p_primary, method = "BH")
  pooled$n_tests  <- nrow(pooled)
  front <- c("muscle", "Term")
  rest  <- setdiff(names(pooled), c(front, "p_fdr_bh", "n_tests"))
  pooled <- pooled[, c(front, rest, "p_fdr_bh", "n_tests")]

  fdr_path <- file.path(output_dir,
                        sprintf("r_%s_%s.csv", file_tag, dataType))
  write.csv(pooled, fdr_path, row.names = FALSE)
  cat(sprintf("Wrote FDR-corrected combined table: %s\n", fdr_path))

  sources_present <- pooled$p_primary_source[!is.na(pooled$p_primary_source)]
  if (length(sources_present) > 0) {
    src_summary <- paste(names(table(sources_present)),
                         as.integer(table(sources_present)),
                         sep = "=", collapse = ", ")
    cat(sprintf("  rows: %d   p_primary sources: %s\n",
                nrow(pooled), src_summary))
  } else {
    cat(sprintf("  rows: %d   (no p_primary_source values recorded)\n",
                nrow(pooled)))
  }
  flush.console()

  invisible(pooled)
}


# ====================================================================
# STAGE MC -- cross-outcome multiple-comparison correction
# --------------------------------------------------------------------
# Re-runnable correction pass that is fully DECOUPLED from model
# fitting. STAGE FIT (run_2wayMixedAnova_pipeline) persists RAW per-fit
# permutation p-values (the `p_primary` column) to disk per outcome;
# this routine reads those raw CSVs back and applies Benjamini-Hochberg
# ACROSS the analysis-plan outcomes (and across muscles for Q2), per
# the families in analysis_pipeline.txt. Nothing is re-fit -- change
# your mind on how the correction should be done and re-run this alone.
#
# SCOPE (Step 1): the MAIN questions only --
#   Q1 pooled  (Step 1 / Step 3 of the plan): terms group, visit, group:visit
#   Q2 per-muscle (Step 5 / Step 7):           same terms, per muscle
# The specificity tables (plan Steps 2/4/6/8) are added in a later step.
#
# FAMILIES (decision 1/3/4 from analysis_pipeline_change_plan.md):
#   Q1 interaction : the outcomes' `group:visit` p  -> BH (family <= 3)
#   Q1 group       : the outcomes' `group` p        -> BH (family <= 3)
#   Q1 visit       : the outcomes' `visit` p         -> BH (family <= 3)
#   Q2 interaction : (outcome x muscle) `group:visit` p -> BH (3 x n_muscles)
#   Q2 group/visit : (outcome x muscle) `group`/`visit` p -> BH each
#   Decision 3: main-effect families are ALWAYS over all outcomes
#     (fixed size); gating only sets passedGate, it never shrinks the
#     family. BH ignores NA cells, so a missing outcome/file simply
#     reduces the realized family size rather than corrupting it.
#
# passedGate (the hierarchy, encoded per row):
#   main-interaction table -> TRUE  (top of the hierarchy)
#   main-effect table      -> interaction NOT significant for that
#                             outcome [/muscle] after BH (a missing
#                             interaction p is treated as not-significant)
#
# OUTPUT TABLES (written to mc_out_dir, follow the existing aggregated
# FDR-table convention: outcome[, muscle], Term, p_primary, p_fdr_bh,
# family, passedGate):
#   r_mc_main_interaction.csv
#   r_mc_main_effects.csv
#   r_mc_per_muscle_main_interaction.csv
#   r_mc_per_muscle_main_effects.csv
#   r_mc_spec_interaction.csv              (pooled specificity; dual BH)
#   r_mc_main_effect_spec.csv              (pooled spec, main-effect target)
#   r_mc_per_muscle_spec_interaction.csv   (per-muscle specificity; dual BH)
#   r_mc_per_muscle_main_effect_spec.csv   (per-muscle spec, main-effect)
#   r_mc_summary.csv
#
# The specificity tables read the directional p_onetailed from the
# *_spec_contrast_*.csv files and carry dual BH columns (p_fdr_bh over
# gated cells only; p_fdr_bh_all over all fitted cells). passedGate on the
# spec tables encodes the same interaction-first hierarchy: the
# interaction-target spec table is unconditional, while the main-effect
# spec table requires the interaction to be NOT significant for that
# outcome [/muscle].
#
# INPUT:
#   out_dirs : NAMED character vector  dataType -> case out_dir. Raw
#              CSVs are read from <out_dir>/allMs (pooled Q1) and
#              <out_dir>/perMs (per-muscle Q2).
# ====================================================================

# Read one raw perm CSV and return the p_primary value for each
# requested term (NA where the file/term is absent). check.names =
# FALSE is REQUIRED: the raw perm CSVs carry headers with spaces and
# parentheses ('manual_FL P(>F)', 'aovperm P(>F)') that the default
# read.csv would mangle. We only need the already-resolved p_primary
# column (pooled = manual_FL; per-muscle = aovperm-then-manual_FL), so
# we never touch those raw-source columns directly.
.read_perm_primary <- function(path, terms) {
  if (!file.exists(path))
    return(setNames(rep(NA_real_, length(terms)), terms))
  d <- tryCatch(
    read.csv(path, check.names = FALSE, stringsAsFactors = FALSE),
    error = function(e) NULL)
  if (is.null(d) || !("p_primary" %in% names(d)) || !("Term" %in% names(d)))
    return(setNames(rep(NA_real_, length(terms)), terms))
  vapply(terms, function(tm) {
    rr <- d$p_primary[d$Term == tm]
    if (length(rr) == 0L) NA_real_ else as.numeric(rr[1])
  }, numeric(1))
}

# Read one directional specificity-contrast CSV (written by the
# collapsed spec stages -- columns Term, comparator, T_obs, p_onetailed,
# n_perm_eff). Returns the data.frame (Term, comparator, T_obs,
# p_onetailed) or NULL when the file is absent / malformed. This is the
# UNIFIED CONTRACT: STAGE MC corrects the directional `p_onetailed`,
# NEVER the omnibus two-tailed `p_primary`, for specificity families.
.read_spec_contrast <- function(path) {
  if (!file.exists(path)) return(NULL)
  d <- tryCatch(
    read.csv(path, check.names = FALSE, stringsAsFactors = FALSE),
    error = function(e) NULL)
  if (is.null(d) ||
      !all(c("Term", "comparator", "p_onetailed") %in% names(d)))
    return(NULL)
  if (!("T_obs" %in% names(d))) d$T_obs <- NA_real_
  d[, c("Term", "comparator", "T_obs", "p_onetailed")]
}

# Read one within-visit between-group post-hoc CSV (written by the
# post-hoc pass in run_2wayMixedAnova_pipeline). Columns include (muscle,)
# visit, p_raw, cliffs_delta, delta_CI_low/high, bm_stat, df, status.
# Returns the data.frame with a leading `outcome` column, or NULL when the
# file is absent / malformed. `has_muscle` toggles the per-muscle vs the
# pooled (allMs, single-cell) layout.
.read_posthoc_bg <- function(path, outcome, has_muscle) {
  if (!file.exists(path)) return(NULL)
  d <- tryCatch(
    read.csv(path, check.names = FALSE, stringsAsFactors = FALSE),
    error = function(e) NULL)
  need <- c("visit", "p_raw")
  if (has_muscle) need <- c("muscle", need)
  if (is.null(d) || !all(need %in% names(d))) return(NULL)
  d$outcome <- outcome
  d
}

# Dual Benjamini-Hochberg for a specificity family (decision 2):
#   p_fdr_bh_all -> BH over ALL fitted cells in the family
#   p_fdr_bh     -> BH over the GATED cells only (passedGate & non-NA),
#                   NA elsewhere (matches the hierarchy)
# Returns `df` with passedGate, p_fdr_bh_all, p_fdr_bh, family appended.
.spec_family_tbl <- function(df, gate, family_label) {
  df$passedGate   <- as.logical(gate)
  df$p_fdr_bh_all <- as.numeric(.fdr_family(df$p_onetailed))
  df$p_fdr_bh     <- NA_real_
  gi <- which(df$passedGate & !is.na(df$p_onetailed))
  if (length(gi) > 0L) #correct for passing gate only
    df$p_fdr_bh[gi] <- as.numeric(.fdr_family(df$p_onetailed[gi]))
  df$family <- family_label
  df
}

.run_multiple_comparison <- function(out_dirs,
                                     mc_out_dir,
                                     alpha = 0.05,
                                     terms = c("group", "visit", "group:visit"),
                                     allMs_dir = NULL,
                                     perMs_dir = NULL) {

  if (is.null(names(out_dirs)) || any(!nzchar(names(out_dirs))))
    stop(".run_multiple_comparison: `out_dirs` must be a NAMED vector dataType -> out_dir")
  if (!dir.exists(mc_out_dir)) dir.create(mc_out_dir, recursive = TRUE)

  # Effective output directories for allMs (Q1 pooled + pooled spec) and
  # perMs (Q2 per-muscle + per-muscle spec) tables. When non-NULL, these
  # override mc_out_dir for their respective scopes so that within-variable
  # MC outputs land alongside the raw permutation files in the outcome's
  # own allMs/ and perMs/ subdirectories. For the cross-outcome family
  # (crossOutcome_MC) both are left NULL so everything stays in mc_out_dir.
  eff_allMs_dir <- if (!is.null(allMs_dir)) allMs_dir else mc_out_dir
  eff_perMs_dir <- if (!is.null(perMs_dir)) perMs_dir else mc_out_dir
  if (!dir.exists(eff_allMs_dir)) dir.create(eff_allMs_dir, recursive = TRUE)
  if (!dir.exists(eff_perMs_dir)) dir.create(eff_perMs_dir, recursive = TRUE)

  dataTypes  <- names(out_dirs)
  int_term   <- "group:visit"
  main_terms <- setdiff(terms, int_term)   # group, visit

  .banner("STAGE MC -- cross-outcome multiple comparison (main questions)")
  cat(sprintf("Outcomes (%d): %s\n", length(dataTypes),
              paste(dataTypes, collapse = ", ")))
  cat(sprintf("alpha = %g\nsummary/log -> %s\nallMs MC    -> %s\nperMs MC    -> %s\n",
              alpha, mc_out_dir, eff_allMs_dir, eff_perMs_dir))
  flush.console()

  # ================================================================
  # Q1 -- pooled, across outcomes
  # ================================================================
  q1_raw <- list()
  for (dt in dataTypes) {
    f <- file.path(out_dirs[[dt]], "allMs", sprintf("r_q1_pooled_perm_%s.csv", dt))
    if (!file.exists(f))
      cat(sprintf("  [Q1] WARNING: raw pooled perm file missing for %s:\n        %s\n", dt, f))
    q1_raw[[dt]] <- .read_perm_primary(f, terms)
  }

  # ---- Table 1: main interaction (family = outcomes) ----
  p_int     <- vapply(dataTypes, function(dt) q1_raw[[dt]][int_term], numeric(1))
  p_int_fdr <- as.numeric(.fdr_family(p_int))
  int_sig   <- setNames(!is.na(p_int_fdr) & p_int_fdr < alpha, dataTypes)
  tbl1 <- data.frame(
    outcome    = dataTypes,
    Term       = int_term,
    p_primary  = unname(p_int),
    p_fdr_bh   = p_int_fdr,
    family     = sprintf("Q1_interaction_across_outcomes_n%d", sum(!is.na(p_int))),
    passedGate = TRUE,
    stringsAsFactors = FALSE)
  write.csv(tbl1, file.path(eff_allMs_dir, "r_mc_main_interaction.csv"), row.names = FALSE)
  cat(sprintf("\nQ1 interaction (family = %d outcomes): %d significant after BH\n",
              sum(!is.na(p_int)), sum(int_sig)))
  print(tbl1, row.names = FALSE)

  # ---- Table 2: main effects (one BH family per term, across outcomes) ----
  tbl2_rows <- list()
  for (tm in main_terms) { #correct per term
    p_tm     <- vapply(dataTypes, function(dt) q1_raw[[dt]][tm], numeric(1))
    p_tm_fdr <- as.numeric(.fdr_family(p_tm))
    tbl2_rows[[tm]] <- data.frame(
      outcome    = dataTypes,
      Term       = tm,
      p_primary  = unname(p_tm),
      p_fdr_bh   = p_tm_fdr,
      family     = sprintf("Q1_%s_across_outcomes_n%d", tm, sum(!is.na(p_tm))),
      # passedGate: a main effect is only a valid follow-up when the
      # interaction was NOT significant for that outcome (decision 3 +
      # plan Step 3). Family size stays fixed; only the flag changes.
      passedGate = !int_sig[dataTypes],
      stringsAsFactors = FALSE)
  }
  tbl2 <- do.call(rbind, tbl2_rows); rownames(tbl2) <- NULL
  write.csv(tbl2, file.path(eff_allMs_dir, "r_mc_main_effects.csv"), row.names = FALSE)
  cat("\nQ1 main effects (per-term BH across outcomes; passedGate = interaction not sig):\n")
  print(tbl2, row.names = FALSE)
  flush.console()

  # ================================================================
  # Q2 -- per muscle, across (outcome x muscle)
  # ================================================================
  pm_rows <- list()
  for (dt in dataTypes) {
    src_perMs_dir <- file.path(out_dirs[[dt]], "perMs")
    if (!dir.exists(src_perMs_dir)) {
      cat(sprintf("  [Q2] %s: no perMs dir -- skipped (%s)\n", dt, src_perMs_dir))
      next
    }
    # dataTypes are alphanumeric/underscore, so no regex escaping needed.
    # Pattern matches r_per_muscle_2way_perm_<dt>_<muscle>.csv and NOT the
    # within-outcome FDR file r_per_muscle_2way_perm_fdr_<dt>.csv.
    pat   <- sprintf("^r_per_muscle_2way_perm_%s_(.+)\\.csv$", dt)
    files <- list.files(src_perMs_dir, pattern = pat)
    if (length(files) == 0L)
      cat(sprintf("  [Q2] %s: no per-muscle raw perm CSVs matched.\n", dt))
    for (fn in files) {
      mus <- sub(pat, "\\1", fn)
      pv  <- .read_perm_primary(file.path(src_perMs_dir, fn), terms)
      for (tm in terms) {
        pm_rows[[paste(dt, mus, tm, sep = "\r")]] <- data.frame(
          outcome   = dt,
          muscle    = mus,
          Term      = tm,
          p_primary = unname(pv[tm]),
          stringsAsFactors = FALSE)
      }
    }
  }

  pm <- if (length(pm_rows) > 0L) {
    x <- do.call(rbind, pm_rows); rownames(x) <- NULL; x
  } else NULL

  q2_summary <- NULL
  if (!is.null(pm)) {
    # ---- per-muscle interaction table ----
    pm_int <- pm[pm$Term == int_term, , drop = FALSE]
    pm_int$p_fdr_bh   <- as.numeric(.fdr_family(pm_int$p_primary))
    pm_int$family     <- sprintf("Q2_interaction_n%d", sum(!is.na(pm_int$p_primary)))
    pm_int$passedGate <- TRUE
    pm_int <- pm_int[, c("outcome", "muscle", "Term", "p_primary",
                         "p_fdr_bh", "family", "passedGate")]
    write.csv(pm_int, file.path(eff_perMs_dir, "r_mc_per_muscle_main_interaction.csv"),
              row.names = FALSE)

    # per-(outcome,muscle) interaction significance lookup for gating
    int_key    <- paste(pm_int$outcome, pm_int$muscle, sep = "\r")
    int_sig_pm <- setNames(!is.na(pm_int$p_fdr_bh) & pm_int$p_fdr_bh < alpha, int_key)

    # ---- per-muscle main-effect table ----
    me_list <- list()
    for (tm in main_terms) {
      sub <- pm[pm$Term == tm, , drop = FALSE]
      sub$p_fdr_bh <- as.numeric(.fdr_family(sub$p_primary))
      sub$family   <- sprintf("Q2_%s_n%d", tm, sum(!is.na(sub$p_primary)))
      gate <- int_sig_pm[paste(sub$outcome, sub$muscle, sep = "\r")]
      gate[is.na(gate)] <- FALSE
      sub$passedGate <- !gate
      me_list[[tm]] <- sub[, c("outcome", "muscle", "Term", "p_primary",
                               "p_fdr_bh", "family", "passedGate")]
    }
    pm_me <- do.call(rbind, me_list); rownames(pm_me) <- NULL
    write.csv(pm_me, file.path(eff_perMs_dir, "r_mc_per_muscle_main_effects.csv"),
              row.names = FALSE)

    cat(sprintf("\nQ2 per-muscle interaction (family = %d cells): %d significant after BH\n",
                sum(!is.na(pm_int$p_primary)),
                sum(pm_int$p_fdr_bh < alpha, na.rm = TRUE)))

    # ---- per-outcome Q2 rollup for the summary ----
    q2_rows <- list()
    for (dt in dataTypes) {
      ii <- pm_int[pm_int$outcome == dt, ]
      gg <- pm_me[pm_me$outcome == dt & pm_me$Term == "group", ]
      vv <- pm_me[pm_me$outcome == dt & pm_me$Term == "visit", ]
      q2_rows[[dt]] <- data.frame(
        scope             = "Q2_per_muscle",
        outcome           = dt,
        n_muscles         = nrow(ii),
        n_interaction_sig = sum(!is.na(ii$p_fdr_bh) & ii$p_fdr_bh < alpha),
        # gated main-effect hits: passedGate TRUE (interaction not sig) AND sig
        n_group_sig       = sum(gg$passedGate & !is.na(gg$p_fdr_bh) & gg$p_fdr_bh < alpha),
        n_visit_sig       = sum(vv$passedGate & !is.na(vv$p_fdr_bh) & vv$p_fdr_bh < alpha),
        path              = NA_character_,
        stringsAsFactors  = FALSE)
    }
    q2_summary <- do.call(rbind, q2_rows); rownames(q2_summary) <- NULL
  } else {
    cat("\n  [Q2] no per-muscle raw perm CSVs found across outcomes -- per-muscle tables skipped.\n")
  }

  # ================================================================
  # SPECIFICITY -- directional one-tailed contrast, cross-outcome
  # (plan Steps 2/4/6/8; tables 3 & 4 + per-muscle analogs)
  # --------------------------------------------------------------------
  # Reads the UNIFIED CONTRACT (`p_onetailed` in the *_spec_contrast_*
  # files), builds the analysis-plan specificity families, and applies
  # dual BH (gated cells + all fitted cells, decision 2). Families are
  # SEPARATE per comparator (plan: "correct for 3 for A vs B, THEN
  # correct for 3 for A vs C").
  #
  # Gating (passedGate):
  #   interaction spec (target group:visit:condition)
  #       -> interaction significant for that outcome[/muscle]
  #   main-effect spec (target group:condition / visit:condition)
  #       -> that main effect significant AND interaction NOT significant
  # ================================================================
  spec_target_int <- "group:visit:condition"
  spec_target_me  <- c("group:condition", "visit:condition")
  # main-effect-spec target term -> the 2-way main effect that gates it
  spec_gate_main  <- c(`group:condition` = "group", `visit:condition` = "visit")

  # pooled per-outcome main-effect significance (from table 2)
  grp_fdr0 <- setNames(tbl2$p_fdr_bh[tbl2$Term == "group"],
                       tbl2$outcome[tbl2$Term == "group"])
  vis_fdr0 <- setNames(tbl2$p_fdr_bh[tbl2$Term == "visit"],
                       tbl2$outcome[tbl2$Term == "visit"])
  grp_sig0 <- setNames(!is.na(grp_fdr0[dataTypes]) & grp_fdr0[dataTypes] < alpha,
                       dataTypes)
  vis_sig0 <- setNames(!is.na(vis_fdr0[dataTypes]) & vis_fdr0[dataTypes] < alpha,
                       dataTypes)
  me_sig0  <- list(group = grp_sig0, visit = vis_sig0)

  # ---- pooled spec contrasts (Step 2 / Step 4) ----
  spec_pooled_rows <- list()
  for (dt in dataTypes) {
    f <- file.path(out_dirs[[dt]], "allMs",
                   sprintf("r_followup_1_pooled_spec_contrast_%s.csv", dt))
    sc <- .read_spec_contrast(f)
    if (is.null(sc) || nrow(sc) == 0L) next
    sc$outcome <- dt
    spec_pooled_rows[[dt]] <- sc[, c("outcome", "Term", "comparator",
                                     "T_obs", "p_onetailed")]
  }
  spec_pooled <- if (length(spec_pooled_rows) > 0L) {
    x <- do.call(rbind, spec_pooled_rows); rownames(x) <- NULL; x
  } else NULL

  spec_int_tbl <- NULL
  spec_me_tbl  <- NULL
  if (!is.null(spec_pooled)) {
    # Table 3: pooled interaction specificity, one BH family per comparator
    si <- spec_pooled[spec_pooled$Term == spec_target_int, , drop = FALSE]
    if (nrow(si) > 0L) {
      parts <- list()
      for (cmp in sort(unique(si$comparator))) {
        sub  <- si[si$comparator == cmp, , drop = FALSE]
        gate <- int_sig[sub$outcome]; gate[is.na(gate)] <- FALSE
        parts[[cmp]] <- .spec_family_tbl(
          sub, gate,
          sprintf("Q1a_interactionSpec_Avs%s_n%d", cmp, sum(!is.na(sub$p_onetailed))))
      }
      spec_int_tbl <- do.call(rbind, parts); rownames(spec_int_tbl) <- NULL
      spec_int_tbl <- spec_int_tbl[, c("outcome", "Term", "comparator", "T_obs",
                                       "p_onetailed", "p_fdr_bh", "p_fdr_bh_all",
                                       "family", "passedGate")]
      write.csv(spec_int_tbl, file.path(eff_allMs_dir, "r_mc_spec_interaction.csv"),
                row.names = FALSE)
    }
    # Table 4: pooled main-effect specificity, one BH family per (target, comparator)
    sm <- spec_pooled[spec_pooled$Term %in% spec_target_me, , drop = FALSE]
    if (nrow(sm) > 0L) {
      parts <- list()
      for (tm in spec_target_me) {
        base_sig <- me_sig0[[spec_gate_main[[tm]]]]
        for (cmp in sort(unique(sm$comparator[sm$Term == tm]))) {
          sub  <- sm[sm$Term == tm & sm$comparator == cmp, , drop = FALSE]
          if (nrow(sub) == 0L) next
          gate <- base_sig[sub$outcome] & !int_sig[sub$outcome]
          gate[is.na(gate)] <- FALSE
          parts[[paste(tm, cmp, sep = "\r")]] <- .spec_family_tbl(
            sub, gate,
            sprintf("Q1b1_%sSpec_Avs%s_n%d",
                    spec_gate_main[[tm]], cmp, sum(!is.na(sub$p_onetailed))))
        }
      }
      if (length(parts) > 0L) {
        spec_me_tbl <- do.call(rbind, parts); rownames(spec_me_tbl) <- NULL
        spec_me_tbl <- spec_me_tbl[, c("outcome", "Term", "comparator", "T_obs",
                                       "p_onetailed", "p_fdr_bh", "p_fdr_bh_all",
                                       "family", "passedGate")]
        write.csv(spec_me_tbl, file.path(eff_allMs_dir, "r_mc_spec_main_effect.csv"),
                  row.names = FALSE)
      }
    }
    cat(sprintf("\nPooled specificity: read %d outcome(s); interaction-spec rows = %d, main-effect-spec rows = %d\n",
                length(spec_pooled_rows),
                if (is.null(spec_int_tbl)) 0L else nrow(spec_int_tbl),
                if (is.null(spec_me_tbl))  0L else nrow(spec_me_tbl)))
  } else {
    cat("\n  [spec] no pooled *_spec_contrast_* files found -- pooled specificity tables skipped.\n")
  }

  # ---- per-muscle spec contrasts (Step 6 / Step 8) ----
  spec_pm_int_tbl <- NULL
  spec_pm_me_tbl  <- NULL
  if (!is.null(pm)) {
    # per-(outcome,muscle) main-effect significance lookup (from pm_me)
    me_key  <- paste(pm_me$outcome, pm_me$muscle, pm_me$Term, sep = "\r")
    me_sigp <- setNames(!is.na(pm_me$p_fdr_bh) & pm_me$p_fdr_bh < alpha, me_key)

    spec_pm_rows <- list()
    for (dt in dataTypes) {
      src_perMs_dir <- file.path(out_dirs[[dt]], "perMs")
      if (!dir.exists(src_perMs_dir)) next
      pat   <- sprintf("^r_followup_2_spec_contrast_%s_(.+)\\.csv$", dt)
      files <- list.files(src_perMs_dir, pattern = pat)
      for (fn in files) {
        mus <- sub(pat, "\\1", fn)
        sc  <- .read_spec_contrast(file.path(src_perMs_dir, fn))
        if (is.null(sc) || nrow(sc) == 0L) next
        sc$outcome <- dt; sc$muscle <- mus
        spec_pm_rows[[paste(dt, mus, sep = "\r")]] <-
          sc[, c("outcome", "muscle", "Term", "comparator", "T_obs", "p_onetailed")]
      }
    }
    spec_pm <- if (length(spec_pm_rows) > 0L) {
      x <- do.call(rbind, spec_pm_rows); rownames(x) <- NULL; x
    } else NULL

    if (!is.null(spec_pm)) {
      # per-muscle interaction specificity (one family per comparator,
      # family = outcome x muscle)
      si <- spec_pm[spec_pm$Term == spec_target_int, , drop = FALSE]
      if (nrow(si) > 0L) {
        parts <- list()
        for (cmp in sort(unique(si$comparator))) {
          sub  <- si[si$comparator == cmp, , drop = FALSE]
          gate <- int_sig_pm[paste(sub$outcome, sub$muscle, sep = "\r")]
          gate[is.na(gate)] <- FALSE
          parts[[cmp]] <- .spec_family_tbl(
            sub, gate,
            sprintf("Q2a_interactionSpec_Avs%s_n%d", cmp, sum(!is.na(sub$p_onetailed))))
        }
        spec_pm_int_tbl <- do.call(rbind, parts); rownames(spec_pm_int_tbl) <- NULL
        spec_pm_int_tbl <- spec_pm_int_tbl[, c("outcome", "muscle", "Term",
                                               "comparator", "T_obs", "p_onetailed",
                                               "p_fdr_bh", "p_fdr_bh_all",
                                               "family", "passedGate")]
        write.csv(spec_pm_int_tbl,
                  file.path(eff_perMs_dir, "r_mc_per_muscle_spec_interaction.csv"),
                  row.names = FALSE)
      }
      # per-muscle main-effect specificity (one family per (target, comparator))
      sm <- spec_pm[spec_pm$Term %in% spec_target_me, , drop = FALSE]
      if (nrow(sm) > 0L) {
        parts <- list()
        for (tm in spec_target_me) {
          base <- spec_gate_main[[tm]]
          for (cmp in sort(unique(sm$comparator[sm$Term == tm]))) {
            sub <- sm[sm$Term == tm & sm$comparator == cmp, , drop = FALSE]
            if (nrow(sub) == 0L) next
            kk      <- paste(sub$outcome, sub$muscle, sep = "\r")
            base_ok <- me_sigp[paste(sub$outcome, sub$muscle, base, sep = "\r")]
            int_ok  <- int_sig_pm[kk]
            base_ok[is.na(base_ok)] <- FALSE
            int_ok[is.na(int_ok)]   <- FALSE
            gate <- base_ok & !int_ok
            parts[[paste(tm, cmp, sep = "\r")]] <- .spec_family_tbl(
              sub, gate,
              sprintf("Q2b1_%sSpec_Avs%s_n%d", base, cmp, sum(!is.na(sub$p_onetailed))))
          }
        }
        if (length(parts) > 0L) {
          spec_pm_me_tbl <- do.call(rbind, parts); rownames(spec_pm_me_tbl) <- NULL
          spec_pm_me_tbl <- spec_pm_me_tbl[, c("outcome", "muscle", "Term",
                                               "comparator", "T_obs", "p_onetailed",
                                               "p_fdr_bh", "p_fdr_bh_all",
                                               "family", "passedGate")]
          write.csv(spec_pm_me_tbl,
                    file.path(eff_perMs_dir, "r_mc_per_muscle_spec_main_effect.csv"),
                    row.names = FALSE)
        }
      }
      cat(sprintf("Per-muscle specificity: interaction-spec rows = %d, main-effect-spec rows = %d\n",
                  if (is.null(spec_pm_int_tbl)) 0L else nrow(spec_pm_int_tbl),
                  if (is.null(spec_pm_me_tbl))  0L else nrow(spec_pm_me_tbl)))
    } else {
      cat("  [spec] no per-muscle *_spec_contrast_* files found -- per-muscle specificity tables skipped.\n")
    }
  }
  flush.console()

  # ================================================================
  # POST-HOC: within-visit, between-group Brunner-Munzel
  # --------------------------------------------------------------------
  # NON-GATED. Raw p (p_raw) written by STAGE FIT; here we apply BH
  # WITHIN each outcome (per the design: correct per variable/outcome):
  #   * per-muscle post-hoc : family = 2 visits x n_muscles, per outcome
  #                           (perMs; present for every outcome)
  #   * pooled  post-hoc    : family = 2 visits, its own BH, per outcome
  #                           (allMs; present for emgnorm/bothLeg only)
  # passedGate is NA throughout (the post-hoc is intentionally ungated).
  # ================================================================
  posthoc_pm_tbl <- NULL
  posthoc_allMs_tbl <- NULL

  # ---- per-muscle post-hoc (perMs) ----
  ph_pm_rows <- list()
  for (dt in dataTypes) {
    f <- file.path(out_dirs[[dt]], "perMs",
                   sprintf("r_posthoc_within_visit_bg_%s.csv", dt))
    d <- .read_posthoc_bg(f, dt, has_muscle = TRUE)
    if (!is.null(d)) ph_pm_rows[[dt]] <- d
  }
  if (length(ph_pm_rows) > 0L) {
    posthoc_pm_tbl <- do.call(rbind, lapply(ph_pm_rows, function(d) {
      # BH within THIS outcome over its (2 x n_muscles) raw p's. The
      # family size is FIXED to the full number of cells (n = nrow), so a
      # degenerate/NA cell does NOT shrink the denominator (matches the
      # pre-registered "2 x n_muscles" family; slightly conservative if
      # any cell is NA). NA p's stay NA in the output.
      d$p_fdr_bh <- as.numeric(
        p.adjust(d$p_raw, method = "BH", n = length(d$p_raw)))
      d$family   <- sprintf("posthoc_bg_perMs_%s_nfam%d_nvalid%d",
                            d$outcome[1], length(d$p_raw),
                            sum(!is.na(d$p_raw)))
      d$passedGate <- NA
      d
    }))
    rownames(posthoc_pm_tbl) <- NULL
    keep <- intersect(
      c("outcome", "muscle", "visit", "group1", "group2", "n1", "n2",
        "bm_stat", "df", "p_raw", "p_fdr_bh", "cliffs_delta",
        "delta_CI_low", "delta_CI_high", "phat", "status", "family",
        "passedGate"),
      names(posthoc_pm_tbl))
    posthoc_pm_tbl <- posthoc_pm_tbl[, keep]
    write.csv(posthoc_pm_tbl,
              file.path(eff_perMs_dir, "r_mc_posthoc_within_visit_perMs.csv"),
              row.names = FALSE)
    cat(sprintf(
      "\nPost-hoc (per-muscle, within-visit between-group): %d cell(s); BH within outcome; %d with p_fdr_bh < %g\n",
      nrow(posthoc_pm_tbl),
      sum(posthoc_pm_tbl$p_fdr_bh < alpha, na.rm = TRUE), alpha))
  } else {
    cat("\n  [post-hoc perMs] no raw post-hoc CSVs found across outcomes -- skipped.\n")
  }

  # ---- pooled post-hoc (allMs; emgnorm/bothLeg only) ----
  ph_am_rows <- list()
  for (dt in dataTypes) {
    f <- file.path(out_dirs[[dt]], "allMs",
                   sprintf("r_posthoc_within_visit_bg_%s.csv", dt))
    d <- .read_posthoc_bg(f, dt, has_muscle = FALSE)
    if (!is.null(d)) ph_am_rows[[dt]] <- d
  }
  if (length(ph_am_rows) > 0L) {
    posthoc_allMs_tbl <- do.call(rbind, lapply(ph_am_rows, function(d) {
      # its own BH family = the 2 visit p's within THIS outcome (family
      # size fixed to nrow; NA p's stay NA).
      d$p_fdr_bh <- as.numeric(
        p.adjust(d$p_raw, method = "BH", n = length(d$p_raw)))
      d$family   <- sprintf("posthoc_bg_allMs_%s_nfam%d_nvalid%d",
                            d$outcome[1], length(d$p_raw),
                            sum(!is.na(d$p_raw)))
      d$passedGate <- NA
      d
    }))
    rownames(posthoc_allMs_tbl) <- NULL
    keep <- intersect(
      c("outcome", "visit", "group1", "group2", "n1", "n2", "bm_stat",
        "df", "p_raw", "p_fdr_bh", "cliffs_delta", "delta_CI_low",
        "delta_CI_high", "phat", "status", "family", "passedGate"),
      names(posthoc_allMs_tbl))
    posthoc_allMs_tbl <- posthoc_allMs_tbl[, keep]
    write.csv(posthoc_allMs_tbl,
              file.path(eff_allMs_dir, "r_mc_posthoc_within_visit_allMs.csv"),
              row.names = FALSE)
    cat(sprintf(
      "Post-hoc (pooled, within-visit between-group): %d cell(s); BH within outcome; %d with p_fdr_bh < %g\n",
      nrow(posthoc_allMs_tbl),
      sum(posthoc_allMs_tbl$p_fdr_bh < alpha, na.rm = TRUE), alpha))
  } else {
    cat("  [post-hoc allMs] no pooled post-hoc CSVs found (expected only for emgnorm/bothLeg).\n")
  }
  flush.console()

  # ================================================================
  # Cross-outcome summary
  # ================================================================
  grp_fdr <- setNames(tbl2$p_fdr_bh[tbl2$Term == "group"],
                      tbl2$outcome[tbl2$Term == "group"])
  vis_fdr <- setNames(tbl2$p_fdr_bh[tbl2$Term == "visit"],
                      tbl2$outcome[tbl2$Term == "visit"])
  grp_sig <- !is.na(grp_fdr[dataTypes]) & grp_fdr[dataTypes] < alpha
  vis_sig <- !is.na(vis_fdr[dataTypes]) & vis_fdr[dataTypes] < alpha
  q1_summary <- data.frame(
    scope             = "Q1_pooled",
    outcome           = dataTypes,
    n_muscles         = NA_integer_,
    n_interaction_sig = as.integer(int_sig[dataTypes]),
    n_group_sig       = as.integer(grp_sig),
    n_visit_sig       = as.integer(vis_sig),
    path              = ifelse(int_sig[dataTypes], "interaction",
                          ifelse(grp_sig | vis_sig, "main_effects", "none")),
    stringsAsFactors  = FALSE)

  summary_tbl <- if (is.null(q2_summary)) q1_summary else rbind(q1_summary, q2_summary)
  rownames(summary_tbl) <- NULL
  write.csv(summary_tbl, file.path(mc_out_dir, "r_mc_summary.csv"), row.names = FALSE)
  cat("\nCross-outcome summary:\n")
  print(summary_tbl, row.names = FALSE)
  # Count tables actually written (the spec / per-muscle tables are conditional
  # on the corresponding raw files existing), so the message never over-claims.
  .n_written <- sum(!vapply(list(
    tbl1, tbl2,
    if (!is.null(pm)) pm_int else NULL,
    if (!is.null(pm)) pm_me  else NULL,
    spec_int_tbl, spec_me_tbl,
    spec_pm_int_tbl, spec_pm_me_tbl,
    posthoc_pm_tbl, posthoc_allMs_tbl,
    summary_tbl), is.null, logical(1)))
  cat(sprintf("\nSTAGE MC wrote %d tables to %s\n", .n_written, mc_out_dir))
  flush.console()

  invisible(list(
    main_interaction            = tbl1,
    main_effects                = tbl2,
    per_muscle_main_interaction = if (!is.null(pm)) pm_int else NULL,
    per_muscle_main_effects     = if (!is.null(pm)) pm_me  else NULL,
    spec_interaction            = spec_int_tbl,
    main_effect_spec            = spec_me_tbl,
    per_muscle_spec_interaction = spec_pm_int_tbl,
    per_muscle_main_effect_spec = spec_pm_me_tbl,
    posthoc_within_visit_perMs  = posthoc_pm_tbl,
    posthoc_within_visit_allMs  = posthoc_allMs_tbl,
    summary                     = summary_tbl))
}


# ====================================================================
# anova_helpers_addon_tost_multi.R
#
# Provides .tost_equivalence_multi_terms(): a TOST helper that runs
# the cluster bootstrap on a comparator data frame ONCE and returns
# one equivalence row per requested term.
#
# Why this is mathematically identical to calling
# obsolete_tost_equivalence_in_B() once per term
# --------------------------------------------------------------------
# The cluster bootstrap in .cluster_boot_full() resamples subjects
# (whole clusters) with replacement, then refits the FULL model in
# each iteration and computes eta^2_p for EVERY term in eff_names.
# The resulting boot_res$dist$etaP is already an [n_boot x n_terms]
# matrix; the per-term TOST quantile (upper 90% of eta^2_p) is just a
# column slice of that matrix.
#
# The "exchangeable unit" concern that legitimately applies to
# permutation testing does NOT apply here. In permutation, the
# exchangeable unit depends on which fixed-effect term you are
# testing under H0 (between-subjects -> subject labels, within-
# subjects -> visit labels within subject, etc.). In a cluster
# bootstrap, the resampling unit is dictated by the random-effects
# structure (the cluster, i.e. subID), and that choice is the same
# for every term you might later infer about, because each iteration
# refits the full model and reads all term-level statistics off the
# same fit. Slicing the eta^2_p matrix per term is reading off pre-
# computed values, not pooling information.
#
# Previously, obsolete_tost_equivalence_in_B() was called once per term in
# `tost_term`, which reran the same n_boot-iteration cluster
# bootstrap |terms| times and used only one column of eta^2_p each
# time. This helper hoists that bootstrap to a single call.
# ====================================================================

.tost_equivalence_multi_terms <- function(d_X,
                                          formula_str,
                                          terms,
                                          sesoi_eta2P  = .SESOI_ETA2P_DEFAULT,
                                          n_boot       = 5000,
                                          use_parallel = FALSE,
                                          ncpus        = 1L,
                                          seed         = 42,
                                          ctrl         = NULL,
                                          cluster_var  = "subID",
                                          refit_fn     = NULL,
                                          comparator_label = "X",
                                          verbose_label    = "TOST",
                                          sesoi_etaG       = NULL) {
  
  # Backward-compat alias for the older argument name.
  if (!is.null(sesoi_etaG)) sesoi_eta2P <- sesoi_etaG
  
  if (is.null(ctrl)) {
    ctrl <- lmerControl(optimizer = "bobyqa",
                        optCtrl   = list(maxfun = 2e5))
  }
  
  na_rows <- function(reason = NULL) {
    if (!is.null(reason))
      cat(sprintf("  [%s] TOST in %s undecidable: %s\n",
                  verbose_label, comparator_label, reason))
    data.frame(
      Term           = terms,
      eta2P_obs      = NA_real_,
      eta2P_upper_90 = NA_real_,
      sesoi_eta2P    = sesoi_eta2P,
      equivalent     = NA,
      stringsAsFactors = FALSE
    )
  }
  
  dX <- d_X[!is.na(d_X$data), ]
  if (nrow(dX) == 0L) return(na_rows("no non-NA rows in comparator data"))
  dX$subID <- as.factor(dX$subID)
  dX$group <- as.factor(dX$group)
  dX$visit <- as.factor(dX$visit)
  if ("muscle"    %in% names(dX)) dX$muscle    <- as.factor(dX$muscle)
  if ("condition" %in% names(dX)) dX$condition <- as.factor(dX$condition)
  
  # Fit comparator model once to get term names that will populate
  # the bootstrap distribution columns.
  m_X <- tryCatch(
    lmer(as.formula(formula_str), data = dX, REML = TRUE, control = ctrl),
    error = function(e) NULL
  )
  if (is.null(m_X)) return(na_rows("comparator model fit failed"))
  
  obs_X      <- .extract_obs_tables(m_X)
  # The new .extract_obs_tables can return list(beta = NULL, eff = ...)
  # or list(beta = ..., eff = NULL) on partial failure (see helper docs).
  # The TOST bootstrap needs both name vectors, so treat either NULL as
  # an undecidable comparator and bail out with NA rows.
  if (is.null(obs_X$beta) || is.null(obs_X$eff))
    return(na_rows("observed-model extraction failed for comparator (beta or eff NULL)"))
  beta_names <- obs_X$beta$Term
  eff_names  <- obs_X$eff$Term
  
  cat(sprintf(
    "  [%s] TOST in %s: bootstrapping comparator once for %d term(s) [%s]\n",
    verbose_label, comparator_label, length(terms),
    paste(terms, collapse = ", ")))
  flush.console()
  
  # Cluster bootstrap ONCE -- each iteration computes eta^2_p for all
  # terms simultaneously.
  boot_res <- tryCatch(
    .cluster_boot_full(
      d             = dX,
      formula_str   = formula_str,
      beta_names    = beta_names,
      eff_names     = eff_names,
      n_boot        = n_boot,
      use_parallel  = use_parallel,
      ncpus         = ncpus,
      seed          = seed,
      ctrl          = ctrl,
      cluster_var   = cluster_var,
      refit_fn      = refit_fn,
      verbose_label = sprintf("%s_%s", verbose_label, comparator_label)
    ),
    error = function(e) {
      cat(sprintf("  [%s] TOST bootstrap on %s failed: %s\n",
                  verbose_label, comparator_label, conditionMessage(e)))
      NULL
    }
  )
  if (is.null(boot_res)) return(na_rows("cluster bootstrap failed"))
  if (is.null(boot_res$dist$etaP))
    return(na_rows("bootstrap eta^2_p distribution missing"))
  
  # Slice the shared eta^2_p matrix per term.
  out_rows <- lapply(terms, function(tm) {
    if (!(tm %in% colnames(boot_res$dist$etaP))) {
      cat(sprintf(
        "  [%s] TOST in %s: term '%s' absent from eta^2_p matrix -- NA.\n",
        verbose_label, comparator_label, tm))
      return(data.frame(
        Term = tm, eta2P_obs = NA_real_,
        eta2P_upper_90 = NA_real_,
        sesoi_eta2P = sesoi_eta2P, equivalent = NA,
        stringsAsFactors = FALSE
      ))
    }
    eta2P_dist <- boot_res$dist$etaP[, tm]
    eta2P_obs  <- if (!is.null(boot_res$point$etaP))
      boot_res$point$etaP[tm] else NA_real_
    
    n_valid <- sum(!is.na(eta2P_dist))
    if (n_valid == 0L) {
      cat(sprintf(
        "  [%s] TOST in %s: zero non-NA boot iterations for '%s' -- NA.\n",
        verbose_label, comparator_label, tm))
      return(data.frame(
        Term = tm,
        eta2P_obs = as.numeric(eta2P_obs),
        eta2P_upper_90 = NA_real_,
        sesoi_eta2P = sesoi_eta2P, equivalent = NA,
        stringsAsFactors = FALSE
      ))
    }
    if (n_valid < 0.5 * length(eta2P_dist))
      cat(sprintf(
        "  [%s] TOST in %s WARNING: only %d / %d boot iters returned a valid eta^2_p for '%s'.\n",
        verbose_label, comparator_label,
        n_valid, length(eta2P_dist), tm))
    
    upper_90 <- tryCatch(
      quantile(eta2P_dist, probs = 0.90, na.rm = TRUE),
      error = function(e) NA_real_
    )
    equivalent <- if (is.na(upper_90)) NA else (upper_90 < sesoi_eta2P)
    
    data.frame(
      Term           = tm,
      eta2P_obs      = as.numeric(eta2P_obs),
      eta2P_upper_90 = as.numeric(upper_90),
      sesoi_eta2P    = sesoi_eta2P,
      equivalent     = equivalent,
      stringsAsFactors = FALSE
    )
  })
  
  out <- do.call(rbind, out_rows)
  rownames(out) <- NULL
  out
}

