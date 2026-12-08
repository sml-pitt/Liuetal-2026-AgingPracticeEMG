# ====================================================================
# run_2wayMixedAnova_pipeline.R
#
# TOP-LEVEL orchestrator for the analysis-plan-ordered pipeline.
# Sources the helpers + worker files and defines the exported entry
# function:
#
#   run_2wayMixedAnova_pipeline(
#     A_pooled_filepath,        # path to Condition A pooled-data CSV
#     A_per_muscle_filepath,    # path to Condition A wide per-muscle CSV
#     B_pooled_filepath,        # path to Condition B pooled-data CSV
#                                #   (NULL when no B comparator is wanted,
#                                #    e.g. R2 / coef_all_* which are
#                                #    sensitivity tests themselves)
#     B_per_muscle_filepath,    # path to Condition B wide per-muscle CSV
#                                #   (NULL when no B comparator is wanted)
#     C_pooled_filepath,        # path to Condition C pooled-data CSV
#                                #   (NULL when no C exists; e.g.
#                                #    emgnorm, R2 / coef_all_*, biased path)
#     C_per_muscle_filepath,    # path to Condition C wide per-muscle CSV
#                                #   (NULL when no C exists)
#     output_dir,
#     dataType,
#     case_kind  = c("standard", "emgnorm"),
#     n_boot     = 5000,
#     n_perm     = 5000,
#     alpha      = 0.05,
#     sesoi_etaG = 0.01,           # SESOI for the bootstrap TOST.
#                                  # Despite the parameter name, this
#                                  # threshold is applied to the upper
#                                  # 90% bound of the bootstrap PARTIAL
#                                  # eta squared (eta^2_p) of the term
#                                  # in the comparator condition.
#                                  # Generalized eta squared (eta^2_G)
#                                  # was previously used but is
#                                  # unstable on lmer fits; partial
#                                  # eta squared is robust and Cohen's
#                                  # small-effect benchmark (0.01)
#                                  # carries over to either scale.
#     use_parallel = FALSE,
#     seed         = 42,
#     run_sensitivity = TRUE)    # master switch for the main-model
#                                # sensitivity outputs (RE-structure
#                                # ladder + varPerCell). Affects Q1
#                                # pooled-in-A and Q2 per-muscle-in-A
#                                # only. Set to FALSE for cases that
#                                # are themselves sensitivity analyses
#                                # (R2, coef_all_*). Follow-up stages
#                                # skip the ladder unconditionally.
#
# CONDITIONS:
#   Condition A : Adaptation epoch (main condition of interest)
#   Condition B : 1st null/control comparator
#                   (TMBase for coef_lowvif_* and emgnorm;
#                    NOT used for R2 / coef_all_* / regR2)
#   Condition C : 2nd null/control comparator
#                   (RefBaseByLegSpeed for coef_lowvif_*;
#                    RefBaseByLegSpeed for emgnorm at per-muscle level
#                    only (C_pooled stays NULL);
#                    NOT used for R2 / coef_all_*)
#
# DATA FILE CONVENTIONS:
#
#   STANDARD case (coef_lowvif_x1react, coef_lowvif_x2context, ...):
#     A_pooled_filepath  = wide CSV with cols (group, visit, subID, m1..mK)
#         -> we pivot to long and fit
#         data ~ group * visit + (1 | subID) + (1 | muscle)
#     A_per_muscle_filepath  = same file (used for per-muscle worker)
#     B_pooled_filepath  = corresponding wide CSV for condition B
#     B_per_muscle_filepath = same file (for per-muscle worker)
#     C_pooled_filepath  = corresponding wide CSV for condition C
#     C_per_muscle_filepath = same file (for per-muscle worker)
#
#   EMGNORM case (single-column composite measure):
#     A_pooled_filepath  = CSV with (group, visit, subID, alms) -- 1 column
#         -> fit data ~ group * visit + (1 | subID)   [no muscle RE]
#     A_per_muscle_filepath  = the wide per-muscle CSV used for
#         per-muscle localization (and per-muscle specificity).
#     B_pooled_filepath  = CSV with (group, visit, subID, avgNormBothLegs)
#         The data column is renamed to match the A pooled column name
#         on load, for consistent stacking.
#     B_per_muscle_filepath = the wide per-muscle CSV used for TOST
#         and per-muscle specificity.
#     C_pooled_filepath, C_per_muscle_filepath  = NULL (no C for emgnorm)
#
# ANALYSIS FLOW:
#
#   This function is STAGE FIT of a two-stage design (see
#   analysis_pipeline_change_plan.md). It fits every model and persists
#   RAW per-term outputs to disk. It does NO cross-outcome FDR and NO
#   FDR-dependent gating -- those live in STAGE MC
#   (.run_multiple_comparison() in anova_helpers.R, driven by
#   run_multipleComparison.R), which reads the raw files of all 3 main
#   outcomes together and emits the corrected, gated cross-outcome
#   tables. Specificity models are therefore fit UNCONDITIONALLY here
#   (the gate cannot be known until cross-outcome FDR exists).
#
#   1. MAIN QUESTION -- pooled model in A (always run)
#        data ~ group * visit + (1|subID) [+ (1|muscle)]
#        Test all 3 terms (group, visit, group:visit). Writes the RAW
#        permutation p-values (r_q1_pooled_perm_<dataType>.csv). No FDR
#        here; STAGE MC corrects across outcomes.
#
#   2. SECONDARY QUESTION -- per-muscle 2-way in A (always run)
#        data ~ group * visit + (1|subID)  fit per muscle.
#        Writes RAW per-muscle permutation p-values
#        (r_per_muscle_2way_perm_<dataType>_<muscle>.csv). No FDR here.
#
#   3. FOLLOW-UP 1 (pooled specificity) -- UNCONDITIONAL
#        ONE pooled 3-level model on A + every present comparator stacked
#        into a single $condition factor (.stack_ABC; ref = A). delta_A is
#        estimated ONCE and shared across the A>B and A>C contrasts. The
#        directional specificity statistic T = |delta_A| - |delta_X|
#        (one-tailed) is permuted via Freedman-Lane on the term-dropping
#        reduced model (.perm_condition_specificity) for all three target
#        terms -- group:visit:condition, group:condition, visit:condition --
#        and every present comparator. Writes r_followup_1_pooled_spec_
#        contrast_<dataType>.csv (directional p_onetailed -- the UNIFIED
#        CONTRACT STAGE MC corrects). D8 within-X observed betas / effect
#        sizes / Satterthwaite p (no permutation) come from releveling
#        condition ref=X and refitting observed-only. A per-comparator TOST
#        in the comparator alone is kept as exploratory equivalence support.
#
#   4. FOLLOW-UP 2 (per-muscle specificity) -- UNCONDITIONAL
#        Same idea per muscle, over the common A-and-comparator muscle set
#        (A intersect B [intersect C]). One 3-level model per muscle;
#        .perm_condition_specificity replaces the old 2-df omnibus aovperm.
#        Writes r_followup_2_spec_contrast_<dataType>_<muscle>.csv (+ D8
#        within-X betas/effects per muscle) and an aggregated exploratory
#        TOST roll-up.
#
#   SENSITIVITY (observed-only max-RE ladder) runs inside the MAIN worker
#   calls (Q1 pooled in A, per-muscle 2-way in A) only. Specificity stages
#   skip the ladder, varPerCell, diagnostics, and the cluster bootstrap on
#   the 3-level fit (the exploratory comparator TOST still bootstraps, once
#   per comparator, since equivalence needs a one-sided CI on eta^2_p).
#
# OUTPUTS:
#   Layout under <output_dir>:
#     <output_dir>/                  pipeline-level outputs:
#         r_pipeline_summary_<dataType>.csv  (RAW-only; correction in MC)
#         r_violation_drivers_<dataType>.csv
#         (and the log file written by the wrapper script)
#     <output_dir>/allMs/            pooled-model stage outputs:
#         q1_pooled                                  (always)
#         r_q1_pooled_perm_<dataType>.csv            (RAW perm; read by MC)
#         r_followup_1_pooled_spec_contrast_<dataType>.csv   (p_onetailed)
#         r_followup_1_pooled_spec_omnibus_betas_<dataType>.csv   (3-way fit, ref=A)
#         r_followup_1_pooled_spec_omnibus_effects_<dataType>.csv (3-way fit, ref=A)
#         r_followup_1_pooled_spec_within_betas_<dataType>.csv   (D8)
#         r_followup_1_pooled_spec_within_effects_<dataType>.csv (D8)
#         r_followup_1_tost_pooled_<dataType>.csv    (exploratory; comparator col)
#         sensitivity ladder.
#     <output_dir>/perMs/            per-muscle stage outputs:
#         per_muscle_2way                            (always)
#         r_per_muscle_2way_perm_<dataType>_<muscle>.csv   (RAW perm; read by MC)
#         r_followup_2_spec_contrast_<dataType>_<muscle>.csv   (p_onetailed)
#         r_followup_2_spec_omnibus_betas_<dataType>_<muscle>.csv   (3-way fit, ref=A)
#         r_followup_2_spec_omnibus_effects_<dataType>_<muscle>.csv (3-way fit, ref=A)
#         r_followup_2_spec_within_betas_<dataType>_<muscle>.csv   (D8)
#         r_followup_2_spec_within_effects_<dataType>_<muscle>.csv (D8)
#         r_followup_2_tost_per_muscle_<dataType>.csv   (exploratory; muscle+comparator cols)
#         sensitivity ladder.
#
#   NOTE (file attribution deviation from the plan): the plan sketched the
#   D8 within-X writers as new outpath() kinds inside run_pooled.R /
#   run_per_muscle.R. Because the collapsed specificity functions below own
#   the single 3-level fit (and the releveled observed refits), the D8 CSVs
#   are written directly from those functions instead. The generic workers
#   are left unchanged and still write the RAW Q1/Q2 perm CSVs that MC reads.
# ====================================================================

# ----- source helpers + workers -----
.this_dir <- tryCatch({
  this_file <- sys.frame(1)$ofile
  if (is.null(this_file)) getwd() else dirname(normalizePath(this_file))
}, error = function(e) getwd())

source(file.path(.this_dir, "anova_helpers.R"))
source(file.path(.this_dir, "run_pooled.R"))
source(file.path(.this_dir, "run_per_muscle.R"))

# Optional addon: .tost_equivalence_multi_terms() lives in a separate
# small file. If the user pasted the function into anova_helpers.R
# directly instead, this source() is a no-op (file absent). The
# pipeline will error early in the follow-up TOST if the function is
# not found, so we check explicitly here.
.addon_tost_multi <- file.path(.this_dir,
                                "anova_helpers_addon_tost_multi.R")
if (file.exists(.addon_tost_multi)) source(.addon_tost_multi)
if (!exists(".tost_equivalence_multi_terms", mode = "function")) {
  stop("Function .tost_equivalence_multi_terms() not found. Either keep ",
       "anova_helpers_addon_tost_multi.R next to the pipeline files, ",
       "or paste its function body into anova_helpers.R.")
}


# --------------------------------------------------------------------
# Internal: build the sensitivity-ladder formula list for a fixed-part
# string and a given RE pattern (pooled vs per-muscle).
# --------------------------------------------------------------------
.build_pooled_sens <- function(fixed_part_chr,
                                include_muscle_RE = TRUE) {
  if (include_muscle_RE) {
    list(
      max           = as.formula(sprintf(
        "data ~ %s + (1 + visit | subID) + (1 + visit | muscle) + (1 | subID:muscle)",
        fixed_part_chr)),
      no_sub_muscle = as.formula(sprintf(
        "data ~ %s + (1 + visit | subID) + (1 + visit | muscle)",
        fixed_part_chr)),
      uncorr        = as.formula(sprintf(
        "data ~ %s + (1 + visit || subID) + (1 + visit || muscle)",
        fixed_part_chr)),
      intercept     = as.formula(sprintf(
        "data ~ %s + (1 | subID) + (1 | muscle)", fixed_part_chr))
    )
  } else {
    list(
      max       = as.formula(sprintf(
        "data ~ %s + (1 + visit | subID)", fixed_part_chr)),
      uncorr    = as.formula(sprintf(
        "data ~ %s + (1 + visit || subID)", fixed_part_chr)),
      intercept = as.formula(sprintf(
        "data ~ %s + (1 | subID)", fixed_part_chr))
    )
  }
}


# --------------------------------------------------------------------
# Internal: load and validate a wide-format CSV (group/visit/subID +
# muscle columns). Returns the data.frame and the muscle col vector.
# --------------------------------------------------------------------
.load_wide_csv <- function(filepath, label = "") {
  if (!file.exists(filepath))
    stop(sprintf("[%s] input file not found: %s", label, filepath))
  d <- read.csv(filepath, stringsAsFactors = FALSE)
  meta <- c("group", "visit", "subID")
  miss <- setdiff(meta, names(d))
  if (length(miss) > 0L)
    stop(sprintf("[%s] CSV missing required columns: %s",
                 label, paste(miss, collapse = ", ")))
  muscle_cols <- setdiff(names(d), meta)
  if (length(muscle_cols) == 0L)
    stop(sprintf("[%s] CSV has no muscle columns", label))
  d$group <- as.factor(d$group)
  d$visit <- as.factor(d$visit)
  d$subID <- as.factor(d$subID)
  list(d = d, muscle_cols = muscle_cols)
}


# --------------------------------------------------------------------
# Internal: take a long-format A frame and a long-format B frame
# (each with group, visit, subID, muscle, data) and stack them with
# an added factor column $condition (levels A, B).
# --------------------------------------------------------------------
.stack_AB <- function(long_A, long_B, levelA = "A", levelB = "B") {
  long_A$condition <- levelA
  long_B$condition <- levelB
  out <- rbind(long_A, long_B)
  out$condition <- factor(out$condition, levels = c(levelA, levelB))
  out
}


# --------------------------------------------------------------------
# Internal: stack A + EVERY present comparator into ONE long frame with
# a $condition factor (ref = A). (Cluster B / D3.)
#
#   comparator_longs : NAMED list  label -> long frame, e.g.
#                      list(B = long_B, C = long_C). NULL entries are
#                      dropped, so a case with only B present yields 2
#                      condition levels (A, B); A + B + C yields 3.
#
# A single 3-level model on this frame estimates delta_A ONCE and shares
# it across the A>B and A>C directional contrasts (the old code fit a
# separate A-vs-B and A-vs-C model, so delta_A was estimated twice on
# different subsets). The condition factor is ordered (A, <comparators in
# list order>) so A stays the treatment-contrast reference.
# --------------------------------------------------------------------
.stack_ABC <- function(long_A, comparator_longs, levelA = "A") {
  comparator_longs <- comparator_longs[
    !vapply(comparator_longs, is.null, logical(1))]
  long_A$condition <- levelA
  parts <- list(long_A)
  labs  <- names(comparator_longs)
  for (lab in labs) {
    cl <- comparator_longs[[lab]]
    cl$condition <- lab
    parts[[length(parts) + 1L]] <- cl
  }
  out <- do.call(rbind, parts)
  out$condition <- factor(out$condition, levels = c(levelA, labs))
  out
}


# --------------------------------------------------------------------
# Internal: POOLED specificity (Cluster B / D2, D3, D8). Replaces the
# old per-comparator .run_pooled_spec_for_comparator(). Fits ONE pooled
# 3-level model on A + every present comparator stacked into a single
# $condition factor (ref = A), so delta_A is estimated once and SHARED
# across the A>B and A>C directional contrasts. Runs UNCONDITIONALLY
# (the FDR gate moved to STAGE MC).
#
# For every target condition-interaction term -- group:visit:condition
# (Step 2), group:condition / visit:condition (Step 4) -- and every
# present comparator, .perm_condition_specificity() returns the
# directional T = |delta_A| - |delta_X| with a one-tailed Freedman-Lane
# p (p_onetailed). These rows are the UNIFIED CONTRACT STAGE MC corrects.
#
# D8 within-X observed quantities (within-X interaction beta + Wald CI +
# Satterthwaite p + eta^2_p/omega^2/Cohen's f, and the within-X group /
# visit main effects) come from releveling condition ref=X and refitting
# OBSERVED ONLY -- no permutation, no reduced-model refit (decision 4).
#
# A per-comparator TOST in the comparator alone is retained as
# EXPLORATORY equivalence support (now over all three 2-way terms, since
# there is no gated term subset any more).
#
#   comparator_longs : NAMED list label -> long pooled frame, present
#                      comparators only (e.g. list(B=.., C=..)).
#
# Returns list(spec_contrast, omnibus_betas, omnibus_effects, within_betas,
# within_effects, tost_pooled, comparators) or NULL when no comparator data
# exists. omnibus_betas / omnibus_effects are the full observed term tables of
# the group * visit * condition fit (condition ref = A).
# --------------------------------------------------------------------
.run_pooled_spec <- function(comparator_longs,
                             long_A_pooled,
                             include_muscle_RE,
                             F_pooled_A_chr,
                             pooled_dir, dataType, seed,
                             n_boot, n_perm,
                             use_parallel, ncpus,
                             sesoi_etaG, alpha) {

  comparator_longs <- comparator_longs[
    !vapply(comparator_longs, is.null, logical(1))]
  comparators <- names(comparator_longs)
  if (length(comparators) == 0L) {
    cat("Follow-up 1 (pooled specificity) SKIPPED: no comparator pooled data available.\n")
    return(NULL)
  }

  .banner(sprintf(
    "Follow-up 1 -- pooled specificity (A vs %s), unconditional",
    paste(comparators, collapse = " & ")))

  long_ABC <- .stack_ABC(long_A_pooled, comparator_longs, levelA = "A")
  .assert_2x2_design(long_ABC, "followup_1_pooled_spec")

  ctrl <- lmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 5e5))

  F3 <- if (include_muscle_RE)
    "data ~ group * visit * condition + (1 | subID) + (1 | muscle)" else
    "data ~ group * visit * condition + (1 | subID)"

  # FL reduced models: drop ONLY the target term, keep the condition main
  # effect and the lower-order condition interactions (same reduced set
  # the F-based 3-way test used).
  red3 <- list(
    `group:condition`       = sub("group \\* visit \\* condition",
                                  "group * visit + visit * condition", F3),
    `visit:condition`       = sub("group \\* visit \\* condition",
                                  "group * visit + group * condition", F3),
    `group:visit:condition` = sub("group \\* visit \\* condition",
                                  "group * visit + group * condition + visit * condition", F3)
  )
  targets <- c("group:visit:condition", "group:condition", "visit:condition")

  # ---- directional specificity contrast + FL permutation null ----
  set.seed(seed)
  spec_contrast <- tryCatch(
    .perm_condition_specificity(
      data          = long_ABC,
      formula_chr   = F3,
      reduced_chrs  = red3,
      targets       = targets,
      comparators   = comparators,
      n_perm        = n_perm,
      control       = ctrl,
      verbose_label = sprintf("followup_1_pooled_spec_%s", dataType)
    ),
    error = function(e) {
      cat(sprintf("Follow-up 1 pooled specificity contrast FAILED: %s\n",
                  conditionMessage(e)))
      NULL
    }
  )
  if (!is.null(spec_contrast) && nrow(spec_contrast) > 0L) {
    write.csv(spec_contrast,
              file.path(pooled_dir,
                        sprintf("r_followup_1_pooled_spec_contrast_%s.csv", dataType)),
              row.names = FALSE)
    cat(sprintf(
      "Follow-up 1 pooled spec: %d contrast row(s); %d with raw p_onetailed < %g (correction in STAGE MC).\n",
      nrow(spec_contrast),
      sum(spec_contrast$p_onetailed < alpha, na.rm = TRUE), alpha))
  } else {
    cat("Follow-up 1 pooled spec: no contrast rows produced.\n")
  }

  # ---- 3-way omnibus model fit (A-reference) -- observed estimates + p ----
  # Fit the full group * visit * condition model ONCE with condition ref = A
  # (the level order from .stack_ABC is c("A", <comparators>)), and persist the
  # complete observed term table: every fixed-effect coefficient (Estimate, SE,
  # Satterthwaite df, t, p_value, Wald CI) and every term's effect sizes
  # (eta^2_p / eta^2_G / omega^2 / Cohen's f). Unlike the D8 within-X tables
  # below (which relevel to each comparator and keep only group / visit /
  # group:visit), this captures ALL 3-way terms -- the condition main
  # effect(s) and the condition interactions (group:condition, visit:condition,
  # group:visit:condition) -- so the raw model-fitting parameters of the
  # specificity model are available directly. REML = TRUE for the observed
  # report (the FL permutation refits inside .perm_condition_specificity use
  # REML = FALSE; this fit is observed-only and not part of the gate).
  m_ref_omni <- tryCatch(
    lmer(as.formula(F3), data = long_ABC, REML = TRUE, control = ctrl),
    error = function(e) {
      cat(sprintf("  [omnibus pooled] 3-way A-ref fit failed: %s\n",
                  conditionMessage(e)))
      NULL
    })
  omnibus_betas <- NULL; omnibus_effects <- NULL
  if (!is.null(m_ref_omni)) {
    ob_omni <- .extract_obs_tables(m_ref_omni)
    omnibus_betas   <- ob_omni$beta
    omnibus_effects <- ob_omni$eff
    if (!is.null(omnibus_betas)) {
      omnibus_betas$condition_ref <- "A"
      write.csv(omnibus_betas,
                file.path(pooled_dir,
                          sprintf("r_followup_1_pooled_spec_omnibus_betas_%s.csv", dataType)),
                row.names = FALSE)
    }
    if (!is.null(omnibus_effects)) {
      omnibus_effects$condition_ref <- "A"
      write.csv(omnibus_effects,
                file.path(pooled_dir,
                          sprintf("r_followup_1_pooled_spec_omnibus_effects_%s.csv", dataType)),
                row.names = FALSE)
    }
    cat(sprintf(
      "Follow-up 1 pooled spec omnibus (group*visit*condition, ref=A): %s beta row(s), %s effect row(s) written.\n",
      if (!is.null(omnibus_betas))   nrow(omnibus_betas)   else "0",
      if (!is.null(omnibus_effects)) nrow(omnibus_effects) else "0"))
  }

  # ---- D8: within-X observed betas / effect sizes / Satterthwaite p ----
  # Relevel condition ref = X, refit OBSERVED only. The bare group:visit
  # coefficient is then the within-X interaction; bare group / visit are
  # the within-X main effects. The BETA term names are level-suffixed
  # (e.g. group2:visit2) while the EFFECT term labels are bare
  # (group:visit) -- match each accordingly.
  eff_keep   <- c("group", "visit", "group:visit")
  betas_rows <- list(); effs_rows <- list()
  for (X in comparators) {
    dXrel <- long_ABC
    dXrel$condition <- stats::relevel(factor(dXrel$condition), ref = X)
    mXrel <- tryCatch(
      lmer(as.formula(F3), data = dXrel, REML = TRUE, control = ctrl),
      error = function(e) NULL)
    if (is.null(mXrel)) {
      cat(sprintf("  [D8 pooled] within-%s refit failed; within betas/effects NA.\n", X))
      next
    }
    ob <- .extract_obs_tables(mXrel)
    if (!is.null(ob$beta)) {
      bnm    <- ob$beta$Term
      g_main <- grep("^group[^:]*$", bnm, value = TRUE)
      v_main <- grep("^visit[^:]*$", bnm, value = TRUE)
      gv_int <- bnm[grepl("^group[^:]*:visit[^:]*$", bnm)]
      lab    <- setNames(rep(NA_character_, length(bnm)), bnm)
      lab[g_main] <- "group"; lab[v_main] <- "visit"; lab[gv_int] <- "group:visit"
      bsub <- ob$beta[ob$beta$Term %in% c(g_main, v_main, gv_int), , drop = FALSE]
      if (nrow(bsub) > 0L) {
        bsub$effect <- unname(lab[bsub$Term]); bsub$within <- X
        betas_rows[[X]] <- bsub
      }
    }
    if (!is.null(ob$eff)) {
      esub <- ob$eff[ob$eff$Term %in% eff_keep, , drop = FALSE]
      if (nrow(esub) > 0L) { esub$within <- X; effs_rows[[X]] <- esub }
    }
  }
  within_betas <- if (length(betas_rows) > 0L) {
    x <- do.call(rbind, betas_rows); rownames(x) <- NULL; x } else NULL
  within_effects <- if (length(effs_rows) > 0L) {
    x <- do.call(rbind, effs_rows); rownames(x) <- NULL; x } else NULL
  if (!is.null(within_betas))
    write.csv(within_betas,
              file.path(pooled_dir,
                        sprintf("r_followup_1_pooled_spec_within_betas_%s.csv", dataType)),
              row.names = FALSE)
  if (!is.null(within_effects))
    write.csv(within_effects,
              file.path(pooled_dir,
                        sprintf("r_followup_1_pooled_spec_within_effects_%s.csv", dataType)),
              row.names = FALSE)

  # ---- exploratory TOST: each 2-way term in the comparator alone ----
  tost_terms <- c("group", "visit", "group:visit")
  tost_rows  <- list()
  for (X in comparators) {
    tt <- tryCatch(
      .tost_equivalence_multi_terms(
        d_X              = comparator_longs[[X]],
        formula_str      = F_pooled_A_chr,
        terms            = tost_terms,
        sesoi_eta2P      = sesoi_etaG,
        n_boot           = n_boot,
        use_parallel     = use_parallel,
        ncpus            = ncpus,
        seed             = seed,
        cluster_var      = "subID",
        comparator_label = X,
        verbose_label    = sprintf("followup_1_TOST_%s", dataType)
      ),
      error = function(e) {
        cat(sprintf("Follow-up 1 TOST (vs %s) failed: %s\n",
                    X, conditionMessage(e)))
        NULL
      })
    if (!is.null(tt)) { tt$comparator <- X; tost_rows[[X]] <- tt }
  }
  tost_pooled <- if (length(tost_rows) > 0L) {
    x <- do.call(rbind, tost_rows); rownames(x) <- NULL; x } else NULL
  if (!is.null(tost_pooled)) {
    write.csv(tost_pooled,
              file.path(pooled_dir,
                        sprintf("r_followup_1_tost_pooled_%s.csv", dataType)),
              row.names = FALSE)
    cat(sprintf("Follow-up 1 TOST: equivalent in %d / %d cell(s) (exploratory).\n",
                sum(tost_pooled$equivalent, na.rm = TRUE), nrow(tost_pooled)))
  }

  list(spec_contrast   = spec_contrast,
       omnibus_betas   = omnibus_betas,
       omnibus_effects = omnibus_effects,
       within_betas    = within_betas,
       within_effects  = within_effects,
       tost_pooled     = tost_pooled,
       comparators     = comparators)
}


# --------------------------------------------------------------------
# Internal: PER-MUSCLE specificity (Cluster B / D2, D3, D8). Replaces
# the old per-comparator .run_per_muscle_spec_for_comparator(). For each
# muscle COMMON to A and every present comparator (A intersect B
# [intersect C]), fits ONE 3-level per-muscle model on the stacked
# A + comparator(s) data and routes the directional specificity contrast
# through .perm_condition_specificity() -- this replaces the old 2-df
# omnibus aovperm, which could not yield the directional statistic.
# Runs UNCONDITIONALLY over the common-muscle set (the per-muscle FDR
# gate moved to STAGE MC).
#
# Per muscle, writes:
#   r_followup_2_spec_contrast_<dataType>_<muscle>.csv     (p_onetailed; read by MC)
#   r_followup_2_spec_omnibus_betas_<dataType>_<muscle>.csv   (3-way fit, ref=A)
#   r_followup_2_spec_omnibus_effects_<dataType>_<muscle>.csv (3-way fit, ref=A)
#   r_followup_2_spec_within_betas_<dataType>_<muscle>.csv (D8 observed)
#   r_followup_2_spec_within_effects_<dataType>_<muscle>.csv (D8 observed)
# and one aggregated exploratory TOST roll-up across muscles+comparators.
# NO within-outcome spec FDR is written (decision: correction is in MC).
#
#   comparators_pm : NAMED list label -> list(dataTable=, muscle_cols=),
#                    present comparators only (e.g. list(B=.., C=..)).
#
# Returns NULL when no comparator / no common muscle, otherwise
# list(per_muscle, spec_contrast, tost_tbl, comparators, common_muscles).
# --------------------------------------------------------------------
.run_per_muscle_spec <- function(dataTable_A,
                                 comparators_pm,
                                 per_muscle_dir, dataType, seed,
                                 n_boot, n_perm,
                                 use_parallel, ncpus,
                                 sesoi_etaG, alpha) {

  comparators_pm <- comparators_pm[
    !vapply(comparators_pm, is.null, logical(1))]
  comparators <- names(comparators_pm)
  if (length(comparators) == 0L) {
    cat("Follow-up 2 (per-muscle specificity) SKIPPED: no comparator per-muscle input.\n")
    return(NULL)
  }

  muscle_cols_A  <- setdiff(names(dataTable_A), c("group", "visit", "subID"))
  common_muscles <- muscle_cols_A
  for (X in comparators)
    common_muscles <- intersect(common_muscles, comparators_pm[[X]]$muscle_cols)
  if (length(common_muscles) == 0L) {
    cat(sprintf(
      "Follow-up 2 SKIPPED: no muscle common to A and comparator(s) [%s].\n",
      paste(comparators, collapse = ", ")))
    return(NULL)
  }

  .banner(sprintf(
    "Follow-up 2 -- per-muscle specificity (A vs %s) over %d common muscle(s), unconditional",
    paste(comparators, collapse = " & "), length(common_muscles)))

  ctrl <- lmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 5e5))
  F3   <- "data ~ group * visit * condition + (1 | subID)"
  red3 <- list(
    `group:condition`       = "data ~ group * visit + visit * condition + (1 | subID)",
    `visit:condition`       = "data ~ group * visit + group * condition + (1 | subID)",
    `group:visit:condition` = "data ~ group * visit + group * condition + visit * condition + (1 | subID)"
  )
  targets  <- c("group:visit:condition", "group:condition", "visit:condition")
  eff_keep <- c("group", "visit", "group:visit")

  per_muscle  <- list()
  tost_rows   <- list()
  n_contrasts <- 0L

  for (j in seq_along(common_muscles)) {
    mn <- common_muscles[j]
    cat(sprintf("\n  [follow-up 2] muscle %d/%d: %s\n",
                j, length(common_muscles), mn))
    flush.console()

    # Stack A + present comparators for THIS muscle.
    dA <- dataTable_A[, c("group", "visit", "subID", mn)]
    names(dA)[4] <- "data"; dA$condition <- "A"
    parts <- list(dA)
    for (X in comparators) {
      dX <- comparators_pm[[X]]$dataTable[, c("group", "visit", "subID", mn)]
      names(dX)[4] <- "data"; dX$condition <- X
      parts[[length(parts) + 1L]] <- dX
    }
    d_stack <- do.call(rbind, parts)
    d_stack$condition <- factor(d_stack$condition, levels = c("A", comparators))
    d_stack$group <- as.factor(d_stack$group)
    d_stack$visit <- as.factor(d_stack$visit)
    d_stack$subID <- as.factor(d_stack$subID)

    ok_design <- tryCatch({
      .assert_2x2_design(d_stack, sprintf("followup_2_spec[%s]", mn)); TRUE
    }, error = function(e) {
      cat(sprintf("  [%s] %s\n", mn, conditionMessage(e))); FALSE })
    if (!ok_design) next

    # directional specificity contrast + FL null for this muscle
    set.seed(seed + j)
    sc <- tryCatch(
      .perm_condition_specificity(
        data = d_stack, formula_chr = F3, reduced_chrs = red3,
        targets = targets, comparators = comparators,
        n_perm = n_perm, control = ctrl,
        verbose_label = sprintf("followup_2_spec_%s_%s", dataType, mn)),
      error = function(e) {
        cat(sprintf("  [%s] specificity contrast FAILED: %s\n",
                    mn, conditionMessage(e)))
        NULL
      })
    if (!is.null(sc) && nrow(sc) > 0L) {
      write.csv(sc,
                file.path(per_muscle_dir,
                          sprintf("r_followup_2_spec_contrast_%s_%s.csv", dataType, mn)),
                row.names = FALSE)
      n_contrasts <- n_contrasts + nrow(sc)
    }

    # 3-way omnibus model fit (A-reference) for THIS muscle -- observed
    # estimates + p. Same idea as the pooled omnibus output: fit the full
    # group * visit * condition model with condition ref = A and persist the
    # complete observed term table (all coefficients + all term effect sizes),
    # including the condition main effect(s) and condition interactions, which
    # the D8 within-X tables below do not carry. REML = TRUE (observed-only).
    m_ref_omni <- tryCatch(
      lmer(as.formula(F3), data = d_stack, REML = TRUE, control = ctrl),
      error = function(e) {
        cat(sprintf("  [%s] omnibus 3-way A-ref fit failed: %s\n",
                    mn, conditionMessage(e)))
        NULL
      })
    if (!is.null(m_ref_omni)) {
      ob_omni <- .extract_obs_tables(m_ref_omni)
      if (!is.null(ob_omni$beta)) {
        ob_omni$beta$condition_ref <- "A"; ob_omni$beta$muscle <- mn
        write.csv(ob_omni$beta, file.path(per_muscle_dir,
                    sprintf("r_followup_2_spec_omnibus_betas_%s_%s.csv", dataType, mn)),
                  row.names = FALSE)
      }
      if (!is.null(ob_omni$eff)) {
        ob_omni$eff$condition_ref <- "A"; ob_omni$eff$muscle <- mn
        write.csv(ob_omni$eff, file.path(per_muscle_dir,
                    sprintf("r_followup_2_spec_omnibus_effects_%s_%s.csv", dataType, mn)),
                  row.names = FALSE)
      }
    }

    # D8 within-X observed betas / effects per muscle
    betas_rows <- list(); effs_rows <- list()
    for (X in comparators) {
      drel <- d_stack
      drel$condition <- stats::relevel(drel$condition, ref = X)
      mrel <- tryCatch(
        lmer(as.formula(F3), data = drel, REML = TRUE, control = ctrl),
        error = function(e) NULL)
      if (is.null(mrel)) next
      ob <- .extract_obs_tables(mrel)
      if (!is.null(ob$beta)) {
        bnm    <- ob$beta$Term
        g_main <- grep("^group[^:]*$", bnm, value = TRUE)
        v_main <- grep("^visit[^:]*$", bnm, value = TRUE)
        gv_int <- bnm[grepl("^group[^:]*:visit[^:]*$", bnm)]
        lab    <- setNames(rep(NA_character_, length(bnm)), bnm)
        lab[g_main] <- "group"; lab[v_main] <- "visit"; lab[gv_int] <- "group:visit"
        bsub <- ob$beta[ob$beta$Term %in% c(g_main, v_main, gv_int), , drop = FALSE]
        if (nrow(bsub) > 0L) {
          bsub$effect <- unname(lab[bsub$Term]); bsub$within <- X
          betas_rows[[X]] <- bsub
        }
      }
      if (!is.null(ob$eff)) {
        esub <- ob$eff[ob$eff$Term %in% eff_keep, , drop = FALSE]
        if (nrow(esub) > 0L) { esub$within <- X; effs_rows[[X]] <- esub }
      }
    }
    if (length(betas_rows) > 0L) {
      wb <- do.call(rbind, betas_rows); rownames(wb) <- NULL; wb$muscle <- mn
      write.csv(wb, file.path(per_muscle_dir,
                  sprintf("r_followup_2_spec_within_betas_%s_%s.csv", dataType, mn)),
                row.names = FALSE)
    }
    if (length(effs_rows) > 0L) {
      we <- do.call(rbind, effs_rows); rownames(we) <- NULL; we$muscle <- mn
      write.csv(we, file.path(per_muscle_dir,
                  sprintf("r_followup_2_spec_within_effects_%s_%s.csv", dataType, mn)),
                row.names = FALSE)
    }

    # exploratory per-comparator TOST for this muscle
    for (X in comparators) {
      dX <- comparators_pm[[X]]$dataTable[, c("group", "visit", "subID", mn)]
      names(dX)[4] <- "data"
      tt <- tryCatch(
        .tost_equivalence_multi_terms(
          d_X = dX, formula_str = "data ~ group * visit + (1 | subID)",
          terms = c("group", "visit", "group:visit"),
          sesoi_eta2P = sesoi_etaG, n_boot = n_boot,
          use_parallel = use_parallel, ncpus = ncpus, seed = seed + j,
          cluster_var = "subID", comparator_label = X,
          verbose_label = sprintf("followup_2_TOST_%s_%s", dataType, mn)),
        error = function(e) {
          cat(sprintf("  [%s] TOST (vs %s) failed: %s\n",
                      mn, X, conditionMessage(e)))
          NULL
        })
      if (!is.null(tt)) {
        tt$muscle <- mn; tt$comparator <- X
        tost_rows[[paste(mn, X, sep = "__")]] <- tt
      }
    }

    per_muscle[[mn]] <- list(spec_contrast = sc)
  }

  tost_tbl <- if (length(tost_rows) > 0L) {
    x <- do.call(rbind, tost_rows); rownames(x) <- NULL; x } else NULL
  if (!is.null(tost_tbl)) {
    write.csv(tost_tbl,
              file.path(per_muscle_dir,
                        sprintf("r_followup_2_tost_per_muscle_%s.csv", dataType)),
              row.names = FALSE)
    cat(sprintf("Follow-up 2 TOST: equivalent in %d / %d cell(s) (exploratory).\n",
                sum(tost_tbl$equivalent, na.rm = TRUE), nrow(tost_tbl)))
  }
  cat(sprintf(
    "Follow-up 2 per-muscle spec: %d muscle(s) fit, %d total contrast row(s) (correction in STAGE MC).\n",
    length(per_muscle), n_contrasts))

  # spec-contrast roll-up across muscles (for the pipeline-summary count;
  # STAGE MC reads the per-muscle files directly, not this roll-up).
  sc_all_rows <- lapply(names(per_muscle), function(mn) {
    s <- per_muscle[[mn]]$spec_contrast
    if (is.null(s) || nrow(s) == 0L) return(NULL)
    s$muscle <- mn; s
  })
  sc_all_rows <- sc_all_rows[!vapply(sc_all_rows, is.null, logical(1))]
  spec_contrast_all <- if (length(sc_all_rows) > 0L) {
    x <- do.call(rbind, sc_all_rows); rownames(x) <- NULL; x } else NULL

  list(per_muscle     = per_muscle,
       spec_contrast  = spec_contrast_all,
       tost_tbl       = tost_tbl,
       comparators    = comparators,
       common_muscles = common_muscles)
}


# ====================================================================
# Main exported function
# ====================================================================
run_2wayMixedAnova_pipeline <- function(A_pooled_filepath,
                                        A_per_muscle_filepath,
                                        B_pooled_filepath     = NULL,
                                        B_per_muscle_filepath = NULL,
                                        C_pooled_filepath     = NULL,
                                        C_per_muscle_filepath = NULL,
                                        output_dir,
                                        dataType,
                                        case_kind     = c("standard", "emgnorm"),
                                        n_boot        = 5000,
                                        n_perm        = 5000,
                                        alpha         = 0.05,
                                        sesoi_etaG    = 0.01,
                                        use_parallel  = FALSE,
                                        seed          = 42,
                                        # ---- NEW: master switch for the main-model
                                        # sensitivity outputs (Q1 pooled in A + Q2
                                        # per-muscle 2-way in A). When FALSE, both the
                                        # RE-structure sensitivity ladder AND the
                                        # varPerCell diagnostic are skipped for the
                                        # main analyses. Follow-up specificity stages
                                        # (1.2 / 1.3 / 2.1 / 2.2) already skip the
                                        # ladder internally regardless of this flag.
                                        # Set to FALSE for cases that are themselves
                                        # sensitivity analyses (e.g. R2, coef_all_*),
                                        # where running a sensitivity check on a
                                        # sensitivity check is not informative.
                                        run_sensitivity = TRUE) {
  case_kind <- match.arg(case_kind)
  t_total <- Sys.time()

  # ----- resolve parallel mode -----
  ncpus <- 1L
  if (isTRUE(use_parallel)) {
    if (.Platform$OS.type == "windows") {
      warning("multicore parallel not supported on Windows; serial.")
      use_parallel <- FALSE
    } else {
      ncpus <- max(1L, parallel::detectCores(logical = TRUE) - 1L)
    }
  }

  if (!dir.exists(output_dir))
    dir.create(output_dir, recursive = TRUE)

  # ----- output sub-directories -----
  # Pooled (all-muscles) stages   -> output_dir/allMs
  # Per-muscle stages             -> output_dir/perMs
  # Top-level (output_dir itself) -> r_pipeline_summary, violation_drivers, log
  pooled_dir     <- file.path(output_dir, "allMs")
  per_muscle_dir <- file.path(output_dir, "perMs")
  if (!dir.exists(pooled_dir))     dir.create(pooled_dir,     recursive = TRUE)
  if (!dir.exists(per_muscle_dir)) dir.create(per_muscle_dir, recursive = TRUE)

  # ----- banner -----
  .banner(sprintf("run_2wayMixedAnova_pipeline  [dataType = %s, case = %s]",
                  dataType, case_kind))
  cat(sprintf("A_pooled_filepath     : %s\n", A_pooled_filepath))
  cat(sprintf("A_per_muscle_filepath : %s\n", A_per_muscle_filepath))
  cat(sprintf("B_pooled_filepath     : %s\n",
              if (is.null(B_pooled_filepath)) "<NULL>" else B_pooled_filepath))
  cat(sprintf("B_per_muscle_filepath : %s\n",
              if (is.null(B_per_muscle_filepath)) "<NULL>" else B_per_muscle_filepath))
  cat(sprintf("C_pooled_filepath     : %s\n",
              if (is.null(C_pooled_filepath)) "<NULL>" else C_pooled_filepath))
  cat(sprintf("C_per_muscle_filepath : %s\n",
              if (is.null(C_per_muscle_filepath)) "<NULL>" else C_per_muscle_filepath))
  cat(sprintf("output_dir            : %s\n", output_dir))
  cat(sprintf("  pooled_dir          : %s\n", pooled_dir))
  cat(sprintf("  per_muscle_dir      : %s\n", per_muscle_dir))
  cat(sprintf("n_boot, n_perm        : %d, %d\n", n_boot, n_perm))
  cat(sprintf("alpha, sesoi_eta2P    : %g, %g\n", alpha, sesoi_etaG))
  cat(sprintf("run_sensitivity       : %s  (main-model ladder + varPerCell)\n",
              ifelse(isTRUE(run_sensitivity), "TRUE", "FALSE")))
  cat(sprintf("use_parallel          : %s%s\n",
              ifelse(use_parallel, "TRUE", "FALSE"),
              ifelse(use_parallel,
                     sprintf(" (multicore, ncpus = %d)", ncpus), "")))
  cat(sprintf("started at            : %s\n",
              format(Sys.time(), "%Y-%m-%d %H:%M:%S")))
  flush.console()

  # ====================================================================
  # ----- 1. LOAD ALL INPUT FILES --------------------------------------
  # --------------------------------------------------------------------
  # Per-muscle: A always required. B and C are both optional (NULL when
  # no comparator is defined for this case -- e.g. R2 / coef_all_* are
  # sensitivity tests themselves so both B and C are skipped; emgnorm
  # has B + C at per-muscle level, B only at pooled level; coef_lowvif_*
  # have both B and C at both levels).
  # Pooled: A always required. B optional (provided for emgnorm and
  # coef_lowvif_*; NULL for R2 / coef_all_*). C optional.
  # ====================================================================
  cat("\n--- Loading inputs ---\n")
  A_per_load <- .load_wide_csv(A_per_muscle_filepath, "A_per_muscle")
  dataTable_A   <- A_per_load$d
  muscle_cols_A <- A_per_load$muscle_cols

  # ---- Condition B per-muscle (optional) ----
  dataTable_B   <- NULL
  muscle_cols_B <- character(0)
  if (!is.null(B_per_muscle_filepath)) {
    B_per_load <- .load_wide_csv(B_per_muscle_filepath, "B_per_muscle")
    dataTable_B   <- B_per_load$d
    muscle_cols_B <- B_per_load$muscle_cols
  }

  # ---- Condition C per-muscle (optional) ----
  dataTable_C   <- NULL
  muscle_cols_C <- character(0)
  if (!is.null(C_per_muscle_filepath)) {
    C_per_load <- .load_wide_csv(C_per_muscle_filepath, "C_per_muscle")
    dataTable_C   <- C_per_load$d
    muscle_cols_C <- C_per_load$muscle_cols
  }

  # Pooled A: differs by case kind
  if (case_kind == "emgnorm") {
    # emgnorm pooled is a single-column composite: read as-is.
    A_pooled_load <- .load_wide_csv(A_pooled_filepath, "A_pooled_emgnorm")
    A_pooled_wide <- A_pooled_load$d
    if (length(A_pooled_load$muscle_cols) != 1L)
      cat(sprintf(
        "  WARNING [emgnorm]: expected 1 data column in A pooled, found %d (%s)\n",
        length(A_pooled_load$muscle_cols),
        paste(A_pooled_load$muscle_cols, collapse = ", ")))
    A_pooled_data_col <- A_pooled_load$muscle_cols[1]  # e.g. "alms"
    # Convert to long (1 muscle, name = the column name e.g. "alms")
    long_A_pooled <- .pivot_wide_to_long(
      A_pooled_wide,
      meta_cols = c("group", "visit", "subID"),
      value_name = "data",
      muscle_name_col = "muscle"
    )
    # Pooled formula has NO muscle RE
    F_pooled_A_chr <- "data ~ group * visit + (1 | subID)"
    sens_pooled_A  <- .build_pooled_sens("group * visit",
                                          include_muscle_RE = FALSE)
    include_muscle_RE <- FALSE
  } else {
    # standard cases: pooled is wide per-muscle pivoted to long
    A_pooled_load <- .load_wide_csv(A_pooled_filepath, "A_pooled_std")
    long_A_pooled <- .pivot_wide_to_long(
      A_pooled_load$d,
      meta_cols = c("group", "visit", "subID"),
      value_name = "data",
      muscle_name_col = "muscle"
    )
    F_pooled_A_chr <- "data ~ group * visit + (1 | subID) + (1 | muscle)"
    sens_pooled_A  <- .build_pooled_sens("group * visit",
                                          include_muscle_RE = TRUE)
    include_muscle_RE <- TRUE
    A_pooled_data_col <- NULL  # not needed for standard
  }

  # Pivot per-muscle wide -> long for downstream stacking
  long_A_per <- .pivot_wide_to_long(dataTable_A)
  long_B_per <- if (!is.null(dataTable_B))
    .pivot_wide_to_long(dataTable_B) else NULL
  long_C_per <- if (!is.null(dataTable_C))
    .pivot_wide_to_long(dataTable_C) else NULL

  # ---- B pooled (used for the 3-way spec model A+B) ----
  # Standard cases:   wide per-muscle pivoted to long.
  # Emgnorm case:     single-column composite (e.g. avgNormBothLegs).
  #                   The data column is renamed to match A's pooled
  #                   data column so that the stacked $muscle factor is
  #                   consistent (the model does not use $muscle here
  #                   anyway, but this keeps the data frame tidy).
  long_B_pooled <- NULL
  if (!is.null(B_pooled_filepath)) {
    if (case_kind == "emgnorm") {
      B_pooled_load <- .load_wide_csv(B_pooled_filepath, "B_pooled_emgnorm")
      B_pooled_wide <- B_pooled_load$d
      if (length(B_pooled_load$muscle_cols) != 1L)
        cat(sprintf(
          "  WARNING [emgnorm]: expected 1 data column in B pooled, found %d (%s)\n",
          length(B_pooled_load$muscle_cols),
          paste(B_pooled_load$muscle_cols, collapse = ", ")))
      src_name <- B_pooled_load$muscle_cols[1]            # e.g. "avgNormBothLegs"
      tgt_name <- if (!is.null(A_pooled_data_col)) A_pooled_data_col else src_name
      if (!identical(src_name, tgt_name)) {
        names(B_pooled_wide)[names(B_pooled_wide) == src_name] <- tgt_name
        cat(sprintf(
          "  [emgnorm] renaming B pooled data column '%s' -> '%s' for consistent stacking with A.\n",
          src_name, tgt_name))
      }
      long_B_pooled <- .pivot_wide_to_long(
        B_pooled_wide,
        meta_cols = c("group", "visit", "subID"),
        value_name = "data",
        muscle_name_col = "muscle"
      )
    } else {
      B_pooled_load <- .load_wide_csv(B_pooled_filepath, "B_pooled_std")
      long_B_pooled <- .pivot_wide_to_long(
        B_pooled_load$d,
        meta_cols = c("group", "visit", "subID"),
        value_name = "data",
        muscle_name_col = "muscle"
      )
    }
  }

  # ---- C pooled (used for the 3-way spec model A+C) ----
  # Standard cases only -- emgnorm has no C comparator.
  long_C_pooled <- NULL
  if (!is.null(C_pooled_filepath)) {
    if (case_kind == "emgnorm") {
      cat("  WARNING: C_pooled_filepath supplied for emgnorm case -- ignoring.\n")
    } else {
      C_pooled_load <- .load_wide_csv(C_pooled_filepath, "C_pooled_std")
      long_C_pooled <- .pivot_wide_to_long(
        C_pooled_load$d,
        meta_cols = c("group", "visit", "subID"),
        value_name = "data",
        muscle_name_col = "muscle"
      )
    }
  }

  # 3-way pooled data: A + B and A + C stacked with $condition.
  long_AB_pooled <- if (!is.null(long_B_pooled))
    .stack_AB(long_A_pooled, long_B_pooled, levelA = "A", levelB = "B") else NULL
  long_AC_pooled <- if (!is.null(long_C_pooled))
    .stack_AB(long_A_pooled, long_C_pooled, levelA = "A", levelB = "C") else NULL

  cat(sprintf("Condition A pooled rows : %d  (muscles=%d, subjects=%d)\n",
              nrow(long_A_pooled),
              length(unique(long_A_pooled$muscle)),
              length(unique(long_A_pooled$subID))))
  cat(sprintf("Condition A per-muscle  : %d muscles (%s)\n",
              length(muscle_cols_A), paste(muscle_cols_A, collapse = ", ")))
  if (!is.null(dataTable_B))
    cat(sprintf("Condition B per-muscle  : %d muscles\n",
                length(muscle_cols_B)))
  if (!is.null(dataTable_C))
    cat(sprintf("Condition C per-muscle  : %d muscles\n",
                length(muscle_cols_C)))
  if (!is.null(long_AB_pooled))
    cat(sprintf("Stacked A+B pooled rows : %d\n", nrow(long_AB_pooled)))
  if (!is.null(long_AC_pooled))
    cat(sprintf("Stacked A+C pooled rows : %d\n", nrow(long_AC_pooled)))
  flush.console()

  # Containers. STAGE FIT is RAW-only: it persists raw permutation
  # outputs and the (unconditional) specificity contrasts. FDR + gating
  # are NOT computed here -- STAGE MC (.run_multiple_comparison) reads the
  # raw files of all outcomes together and produces the corrected tables.
  results <- list(
    case_kind        = case_kind,
    dataType         = dataType,
    Q1               = NULL,
    per_muscle_2way  = NULL,
    followup_1       = NULL,  # pooled specificity (A vs present comparators)
    followup_2       = NULL   # per-muscle specificity (A vs present comparators)
  )

  # ====================================================================
  # ----- 2. POOLED MODEL IN A: main question --------------------------
  # --------------------------------------------------------------------
  # Always run. Fit the pooled 2-way mixed-effects model in condition
  # A and test all three terms (group, visit, group:visit). Apply BH
  # FDR across these three tests (family of 3) since the question is
  # "is there ANY effect -- interaction or main effect -- in A?".
  #
  # Pooled hierarchy for the control follow-up:
  #   interaction first; if not significant, fall back to whichever
  #   main effect(s) are significant. The follow-up tests specificity
  #   for those term(s) in the pooled 3-way (A+B) model and TOSTs
  #   them in condition B alone.
  # ====================================================================
  .banner("Pooled model in A -- main question (always run)")
  reduced_chrs_2way <- list(
    group         = sub("group \\* visit", "visit",         F_pooled_A_chr),
    visit         = sub("group \\* visit", "group",         F_pooled_A_chr),
    `group:visit` = sub("group \\* visit", "group + visit", F_pooled_A_chr)
  )

  Q1_res <- .run_pooled(
    dat_long          = long_A_pooled,
    n_boot            = n_boot, n_perm = n_perm,
    output_dir        = pooled_dir, dataType = dataType, seed = seed,
    use_parallel      = use_parallel, ncpus = ncpus,
    formula_full_chr  = F_pooled_A_chr,
    reduced_chrs      = reduced_chrs_2way,
    terms_to_test     = c("group", "visit", "group:visit"),
    output_tag        = "q1_pooled",
    diag_fig_name     = sprintf("descriptive_q1_pooled_%s", dataType),
    diag_label        = sprintf("Q1 pooled A [%s]", dataType),
    sens_formulas     = sens_pooled_A,
    sens_suffix       = sprintf("_q1_pooled_%s", dataType),
    run_varPerCell    = TRUE,
    varPerCell_scope  = "Q1",
    run_sensitivity   = run_sensitivity
  )
  results$Q1 <- Q1_res

  # --- pooled main-question: read RAW permutation p-values only ---
  # FDR + the interaction-first hierarchy moved to STAGE MC
  # (.run_multiple_comparison). The raw per-term perm p's
  # (r_q1_pooled_perm_<dataType>.csv) were already written by .run_pooled
  # above and are what MC reads. Here we only keep the raw values for the
  # RAW-only pipeline summary; we do NOT compute FDR, a path, or a
  # follow-up term set (specificity now runs unconditionally).
  pooled_terms <- c("group", "visit", "group:visit")
  p_pooled_raw <- setNames(rep(NA_real_, length(pooled_terms)), pooled_terms)
  if (!is.null(Q1_res) && !is.null(Q1_res$perm_tbl)) {
    for (tm in pooled_terms) {
      rr <- Q1_res$perm_tbl[Q1_res$perm_tbl$Term == tm, ]
      if (nrow(rr) > 0L) p_pooled_raw[tm] <- rr$p_primary[1]
    }
  }
  cat("\nPooled main-question RAW permutation p-values (FDR + gating in STAGE MC):\n")
  print(data.frame(Term = pooled_terms, p_primary = unname(p_pooled_raw),
                   stringsAsFactors = FALSE), row.names = FALSE)
  flush.console()

  # ====================================================================
  # ----- 2b. POST-HOC (pooled/allMs): within-visit between-group ------
  # --------------------------------------------------------------------
  # NON-GATED Brunner-Munzel post-hoc comparing the two groups within
  # each visit. Runs ONLY for the single-composite case (emgnorm /
  # bothLeg parameter), where long_A_pooled is one value per subject per
  # visit so the two groups are independent samples. For the STANDARD
  # multi-muscle pooled model this is SKIPPED on purpose: each subject
  # contributes K muscle rows per visit x group cell, which would
  # pseudoreplicate a between-group nonparametric test. The muscle-
  # resolved answer is given by the per-muscle post-hoc (section 3b).
  # Raw p only; BH-FDR (its own 2-test family per outcome) is in STAGE MC.
  # ====================================================================
  if (!include_muscle_RE) {
    .banner("Post-hoc (pooled/allMs) -- within-visit between-group (BM), non-gated")
    if (!requireNamespace("brunnermunzel", quietly = TRUE)) {
      cat("  [post-hoc allMs] package 'brunnermunzel' not installed -- SKIPPED.\n")
    } else {
      ph_allMs <- tryCatch(
        .posthoc_bm_within_visit(
          d         = long_A_pooled,   # 1 value / subject / visit here
          value_col = "data",
          alpha     = alpha,
          extra     = NULL),
        error = function(e) {
          cat(sprintf("  [post-hoc allMs] FAILED: %s\n", conditionMessage(e)))
          NULL
        })
      if (!is.null(ph_allMs) && nrow(ph_allMs) > 0L) {
        ph_allMs_path <- file.path(
          pooled_dir, sprintf("r_posthoc_within_visit_bg_%s.csv", dataType))
        write.csv(ph_allMs, ph_allMs_path, row.names = FALSE)
        cat(sprintf("  [post-hoc allMs] wrote %d visit row(s) -> %s\n",
                    nrow(ph_allMs), ph_allMs_path))
        print(ph_allMs[, intersect(c("visit","group1","group2","n1","n2",
                                     "bm_stat","df","p_raw","cliffs_delta",
                                     "delta_CI_low","delta_CI_high","status"),
                                   names(ph_allMs))], row.names = FALSE)
      }
    }
    flush.console()
  } else {
    cat("\nPost-hoc (pooled/allMs) SKIPPED: multi-muscle pooled model ",
        "(would pseudoreplicate a between-group test). See per-muscle post-hoc.\n",
        sep = "")
  }

  # Helper for the per-muscle observed aov formula (2-way only; the 3-way
  # omnibus aovperm path was removed -- specificity now uses the
  # directional Freedman-Lane contrast in .run_per_muscle_spec).
  aov_formula_2way <- "data ~ group * visit + Error(subID/visit)"

  # ====================================================================
  # ----- 3. PER-MUSCLE 2-WAY IN A: secondary question -----------------
  # --------------------------------------------------------------------
  # Always run. One lmer fit per muscle: data ~ group * visit + (1|subID).
  # Question: which muscles show ANY effect (interaction OR main effect)?
  # This stage only PERSISTS the raw per-term permutation p-values
  # (r_per_muscle_2way_perm_<dataType>_<muscle>.csv). The BH family
  # (3 outcomes x n_muscles) and the per-muscle interaction-first gating are
  # applied in STAGE MC (.run_multiple_comparison), reading those raw files,
  # so they can be re-run without refitting. No FDR or gating is done here.
  # ====================================================================
  .banner("Per-muscle 2-way in A -- secondary question (always run)")
  per_muscle_2way <- list()
  reduced_chrs_per_2way <- list(
    group         = "data ~ visit + (1 | subID)",
    visit         = "data ~ group + (1 | subID)",
    `group:visit` = "data ~ group + visit + (1 | subID)"
  )
  for (j in seq_along(muscle_cols_A)) {
    mn <- muscle_cols_A[j]
    d_one <- dataTable_A[, c("group", "visit", "subID", mn)]
    names(d_one)[4] <- "data"
    r <- tryCatch(
      .run_per_muscle(
        muscle_name      = mn,
        dat_one          = d_one,
        n_boot           = n_boot, n_perm = n_perm,
        output_dir       = per_muscle_dir, dataType = dataType, seed = seed,
        muscle_idx       = j, n_muscles = length(muscle_cols_A),
        use_parallel     = use_parallel, ncpus = ncpus,
        formula_full_chr = "data ~ group * visit + (1 | subID)",
        aov_formula_chr  = aov_formula_2way,
        reduced_chrs     = reduced_chrs_per_2way,
        terms_to_test    = c("group", "visit", "group:visit"),
        output_tag       = "per_muscle_2way",
        varPerCell_scope = "Q2",
        run_varPerCell   = TRUE,
        run_sensitivity  = run_sensitivity
      ),
      error = function(e) {
        cat(sprintf("ERROR on muscle '%s' (per-muscle 2-way): %s\n",
                    mn, conditionMessage(e)))
        NULL
      }
    )
    per_muscle_2way[[mn]] <- r
  }

  # ====================================================================
  # ----- 3b. POST-HOC (per-muscle): within-visit between-group --------
  # --------------------------------------------------------------------
  # NON-GATED Brunner-Munzel post-hoc, per muscle, comparing the two
  # groups within each visit. One value per subject per (visit x group)
  # cell (single muscle) -> independent samples, no clustering issue.
  # One aggregate file for all muscles (2 x n_muscles rows). Raw p only;
  # BH-FDR (family = 2 x n_muscles per outcome) is applied in STAGE MC.
  # ====================================================================
  .banner("Post-hoc (per-muscle) -- within-visit between-group (BM), non-gated")
  if (!requireNamespace("brunnermunzel", quietly = TRUE)) {
    cat("  [post-hoc perMs] package 'brunnermunzel' not installed -- SKIPPED.\n")
  } else {
    ph_pm_rows <- list()
    for (j in seq_along(muscle_cols_A)) {
      mn <- muscle_cols_A[j]
      d_one <- dataTable_A[, c("group", "visit", "subID", mn)]
      names(d_one)[4] <- "data"
      rr <- tryCatch(
        .posthoc_bm_within_visit(
          d         = d_one,
          value_col = "data",
          alpha     = alpha,
          extra     = list(muscle = mn)),
        error = function(e) {
          cat(sprintf("  [post-hoc perMs] muscle '%s' FAILED: %s\n",
                      mn, conditionMessage(e)))
          NULL
        })
      if (!is.null(rr)) ph_pm_rows[[mn]] <- rr
    }
    if (length(ph_pm_rows) > 0L) {
      ph_pm_tbl <- do.call(rbind, ph_pm_rows)
      rownames(ph_pm_tbl) <- NULL
      ph_pm_path <- file.path(
        per_muscle_dir, sprintf("r_posthoc_within_visit_bg_%s.csv", dataType))
      write.csv(ph_pm_tbl, ph_pm_path, row.names = FALSE)
      cat(sprintf(
        "  [post-hoc perMs] wrote %d row(s) (%d muscles x %d visits) -> %s\n",
        nrow(ph_pm_tbl), length(ph_pm_rows),
        length(unique(ph_pm_tbl$visit)), ph_pm_path))
      n_deg <- sum(ph_pm_tbl$status != "ok", na.rm = TRUE)
      if (n_deg > 0L)
        cat(sprintf("  [post-hoc perMs] %d/%d cell(s) flagged (non-'ok' status).\n",
                    n_deg, nrow(ph_pm_tbl)))
    } else {
      cat("  [post-hoc perMs] no rows produced.\n")
    }
  }
  flush.console()

  # --- per-muscle secondary question: RAW only ---
  # The family-of-(3 x n_muscles) BH-FDR and the per-muscle
  # interaction-first hierarchy moved to STAGE MC. The raw per-muscle
  # perm p's (r_per_muscle_2way_perm_<dataType>_<muscle>.csv) were
  # already written by .run_per_muscle above and are what MC reads. We
  # keep only the fitted results here; specificity now runs
  # unconditionally over the common-muscle set in .run_per_muscle_spec.
  results$per_muscle_2way <- per_muscle_2way
  n_pm_fit <- sum(vapply(per_muscle_2way,
                         function(x) !is.null(x), logical(1)))
  cat(sprintf(
    "Per-muscle secondary question: %d / %d muscle fits succeeded (FDR + gating in STAGE MC).\n",
    n_pm_fit, length(muscle_cols_A)))

  # ====================================================================
  # ----- 4. FOLLOW-UP 1 -- pooled specificity (UNCONDITIONAL) ---------
  # --------------------------------------------------------------------
  # ONE pooled 3-level model on A + every present comparator stacked into
  # a single $condition factor. All three target terms
  # (group:visit:condition, group:condition, visit:condition) are tested
  # for every present comparator via the directional Freedman-Lane
  # contrast. No gate -- FDR + gating are applied later in STAGE MC, which
  # cannot know the gate until the cross-outcome family exists. Present
  # comparators: B when long_B_pooled exists (incl. emgnorm), C when
  # long_C_pooled exists (coef_lowvif_* etc.).
  # ====================================================================
  results$followup_1 <- .run_pooled_spec(
    comparator_longs  = list(B = long_B_pooled, C = long_C_pooled),
    long_A_pooled     = long_A_pooled,
    include_muscle_RE = include_muscle_RE,
    F_pooled_A_chr    = F_pooled_A_chr,
    pooled_dir        = pooled_dir,
    dataType          = dataType,
    seed              = seed,
    n_boot            = n_boot,
    n_perm            = n_perm,
    use_parallel      = use_parallel,
    ncpus             = ncpus,
    sesoi_etaG        = sesoi_etaG,
    alpha             = alpha
  )

  # ====================================================================
  # ----- 5. FOLLOW-UP 2 -- per-muscle specificity (UNCONDITIONAL) -----
  # --------------------------------------------------------------------
  # One 3-level model per muscle over the common A-and-comparator muscle
  # set (A intersect B [intersect C]); the directional Freedman-Lane
  # contrast (.perm_condition_specificity) replaces the old 2-df omnibus
  # aovperm. No per-muscle gate (correction in STAGE MC).
  # ====================================================================
  results$followup_2 <- .run_per_muscle_spec(
    dataTable_A    = dataTable_A,
    comparators_pm = list(
      B = if (!is.null(dataTable_B))
            list(dataTable = dataTable_B, muscle_cols = muscle_cols_B) else NULL,
      C = if (!is.null(dataTable_C))
            list(dataTable = dataTable_C, muscle_cols = muscle_cols_C) else NULL),
    per_muscle_dir = per_muscle_dir,
    dataType       = dataType,
    seed           = seed,
    n_boot         = n_boot,
    n_perm         = n_perm,
    use_parallel   = use_parallel,
    ncpus          = ncpus,
    sesoi_etaG     = sesoi_etaG,
    alpha          = alpha
  )

  # ====================================================================
  # ----- 6. AGGREGATE VIOLATION-DRIVER SUMMARY ------------------------
  # ====================================================================
  .banner("Aggregating violation-driver summaries across all fits")
  driver_rows <- list()

  # Pooled main (Q1) driver
  if (!is.null(results$Q1) && !is.null(results$Q1$driver_summary)) {
    dr <- results$Q1$driver_summary
    dr$source <- "q1_pooled"
    driver_rows[["q1_pooled"]] <- dr
  }
  # NOTE: the specificity pipelines (.run_pooled_spec / .run_per_muscle_spec)
  # fit a single 3-level model and do NOT call .run_pooled / .run_per_muscle,
  # so they produce no `driver_summary`. The only driver summaries available
  # are the main Q1 pooled fit and the per-muscle 2-way (Q2) fits.
  # Per-muscle main (secondary question, Q2) drivers
  if (!is.null(results$per_muscle_2way)) {
    for (nm in names(results$per_muscle_2way)) {
      r <- results$per_muscle_2way[[nm]]
      if (!is.null(r) && !is.null(r$driver_summary)) {
        dr <- r$driver_summary
        dr$source <- "per_muscle_2way"
        driver_rows[[sprintf("per_muscle_2way_%s", nm)]] <- dr
      }
    }
  }

  if (length(driver_rows) > 0L) {
    drivers_tbl <- do.call(rbind, driver_rows)
    rownames(drivers_tbl) <- NULL
    drivers_path <- file.path(
      output_dir,
      sprintf("r_violation_drivers_%s.csv", dataType))
    write.csv(drivers_tbl, drivers_path, row.names = FALSE)
    cat(sprintf(
      "Wrote across-fit violation-driver summary (%d row(s)) -> %s\n",
      nrow(drivers_tbl), drivers_path))
  } else {
    cat("No violation-driver rows to aggregate.\n")
  }
  flush.console()

  # ====================================================================
  # ----- 7. PIPELINE SUMMARY (headline decisions) ---------------------
  # ====================================================================
  # RAW-ONLY summary. FDR, the interaction-first hierarchy, gating, and the
  # cross-outcome correction all moved to STAGE MC (.run_multiple_comparison,
  # run_multipleComparison.R), whose own r_mc_summary.csv is the place to read
  # corrected/gated decisions. Specificity now runs UNCONDITIONALLY, so there
  # is no "path"/"followup term set" to record here. We persist only raw
  # inputs and run-shape facts.
  summary_tbl <- data.frame(
    dataType  = dataType,
    case_kind = case_kind,

    # Pooled main question (Q1): RAW per-term permutation p-values.
    # FDR over the family of 3 outcomes is applied in STAGE MC.
    pooled_p_group_raw       = unname(p_pooled_raw["group"]),
    pooled_p_visit_raw       = unname(p_pooled_raw["visit"]),
    pooled_p_interaction_raw = unname(p_pooled_raw["group:visit"]),

    # Per-muscle secondary question (Q2): family shape only. The BH family is
    # 3 outcomes x n_muscles and is corrected in STAGE MC.
    per_muscle_n_muscles   = length(muscle_cols_A),
    per_muscle_family_size = 3L * length(muscle_cols_A),

    # Specificity (pooled, Follow-up 1): ran unconditionally; record whether a
    # result was produced and how many directional contrasts it carries. The
    # directional p_onetailed values are corrected (dual BH) in STAGE MC.
    pooled_spec_ran         = !is.null(results$followup_1),
    pooled_spec_n_contrasts = if (!is.null(results$followup_1) &&
                                  !is.null(results$followup_1$spec_contrast))
      nrow(results$followup_1$spec_contrast) else NA_integer_,

    # Specificity (per-muscle, Follow-up 2): same, over the common-muscle set.
    per_muscle_spec_ran         = !is.null(results$followup_2),
    per_muscle_spec_n_contrasts = if (!is.null(results$followup_2) &&
                                      !is.null(results$followup_2$spec_contrast))
      nrow(results$followup_2$spec_contrast) else NA_integer_,

    # Post-hoc within-visit between-group (Brunner-Munzel), NON-GATED.
    # Raw p written this stage; BH-FDR applied per-outcome in STAGE MC.
    #   perMs family = 2 visits x n_muscles (always run).
    #   allMs family = 2 visits, its own BH (emgnorm/bothLeg only).
    posthoc_bg_perMs_family = 2L * length(muscle_cols_A),
    posthoc_bg_allMs_ran    = !include_muscle_RE,

    n_boot      = n_boot,
    n_perm      = n_perm,
    alpha       = alpha,
    sesoi_eta2P = sesoi_etaG,   # SESOI applied to the bootstrap upper-90%
                                # of partial eta squared (eta^2_p) in the
                                # comparator condition; default 0.01.
    stringsAsFactors = FALSE
  )
  summary_path <- file.path(output_dir,
                            sprintf("r_pipeline_summary_%s.csv", dataType))
  write.csv(summary_tbl, summary_path, row.names = FALSE)
  cat(sprintf("\nPipeline summary -> %s\n", summary_path))

  # ----- final timing -----
  total_secs <- .elapsed(t_total)
  .banner(sprintf("PIPELINE DONE for [%s, %s] in %s",
                  dataType, case_kind, .fmt_dur(total_secs)))
  cat("FDR correction, interaction-first gating, and the cross-outcome\n",
      "decision live in STAGE MC -- run run_multipleComparison.R after all\n",
      "outcomes have been fit to produce the corrected/gated tables.\n",
      sep = "")
  cat(sprintf("Finished at: %s\n",
              format(Sys.time(), "%Y-%m-%d %H:%M:%S")))
  flush.console()

  invisible(c(results, list(
    total_secs        = total_secs,
    started_at        = t_total,
    use_parallel      = use_parallel,
    ncpus             = ncpus,
    pipeline_summary  = summary_tbl
  )))
}
