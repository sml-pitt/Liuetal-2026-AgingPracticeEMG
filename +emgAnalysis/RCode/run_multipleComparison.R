# ====================================================================
# run_multipleComparison.R
#
# STAGE MC driver (main questions AND condition-specificity).
#
# Re-runnable cross-outcome multiple-comparison pass. Reads the RAW
# per-fit permutation CSVs that STAGE FIT (logR2wayMixedAnovaOutput.r ->
# run_2wayMixedAnova_pipeline) already wrote for each of the 3
# analysis-plan outcomes, then applies Benjamini-Hochberg across the
# 3 outcomes (and across muscles for Q2) per analysis_pipeline.txt, and
# writes the aggregated tables. NOTHING is re-fit here -- change your
# mind on the correction and re-run this script alone.
#
# It reads (per outcome):
#   <out_dir>/allMs/r_q1_pooled_perm_<dataType>.csv             (Q1 pooled)
#   <out_dir>/perMs/r_per_muscle_2way_perm_<dataType>_<muscle>.csv (Q2)
#   <out_dir>/allMs/r_followup_1_pooled_spec_contrast_<dataType>.csv
#                                                       (pooled specificity)
#   <out_dir>/perMs/r_followup_2_spec_contrast_<dataType>_<muscle>.csv
#                                                  (per-muscle specificity)
# and writes to <Adaptation-parent>/crossOutcome_MC/:
#   r_mc_main_interaction.csv, r_mc_main_effects.csv,
#   r_mc_per_muscle_main_interaction.csv, r_mc_per_muscle_main_effects.csv,
#   r_mc_spec_interaction.csv, r_mc_main_effect_spec.csv,
#   r_mc_per_muscle_spec_interaction.csv,
#   r_mc_per_muscle_main_effect_spec.csv,
#   r_mc_summary.csv
# The specificity tables apply the dual-BH correction (gated-only +
# all-cells) to the directional p_onetailed statistic, with the same
# interaction-first hierarchy encoded via passedGate.
#
# NOTE: the out_dir path rules below MIRROR resolve_case_paths() in
# logR2wayMixedAnovaOutput.r for the 3 plan outcomes (unbiased path). If
# you change the path layout there, update it here too. (A later refactor
# can extract a single shared path resolver so this duplication goes away.)
# ====================================================================


# -------------------- CONFIG (mirror logR2wayMixedAnovaOutput.r) -----
# Every value below is guarded with `if (!exists(...))`, so this script
# works two ways:
#   (a) STANDALONE  -- run it directly and the defaults reproduce the
#       original 3-outcome cross-correction.
#   (b) DRIVEN      -- logR2wayMixedAnovaOutput.r pre-sets some of these
#       variables (outcome_subdirs, mc_out_dir_name, adaptation_subdir,
#       this_dir, ...) before source()-ing this file, to correct a chosen
#       group of outcomes. The guards mean a caller-set value is NOT
#       clobbered, while anything the caller leaves unset falls back to
#       the standalone default.

# Local output root (same as matlab_output_root in the FIT wrapper).
if (!exists("matlab_output_root"))
  matlab_output_root <- "/Users/mac/Downloads/EMG"

# Unbiased Adaptation parent (ctx_A$subdir for useUnbiasedData = TRUE).
# For the biased sensitivity path use "anova_biasedData_Adaptation6_10".
if (!exists("adaptation_subdir"))
  adaptation_subdir <- "anova_RmBiasTMBase_Adaptation6_10"

if (!exists("r_subfolder_output"))
  r_subfolder_output <- "ResultGeneratedData/ROutput"

if (!exists("alpha"))
  alpha <- 0.05

# The outcomes corrected TOGETHER (one BH family) and their out_subdir
# (matches resolve_case_paths): emgnorm lives at <subdir>/emgnorm/...;
# the regbeta cases live at <subdir>/regbeta/<case>/.... The default
# below is the 3 analysis-plan outcomes corrected as a single family.
if (!exists("outcome_subdirs"))
  outcome_subdirs <- c(
    emgnorm               = "emgnorm",
    coef_lowvif_x1react   = file.path("regbeta", "coef_lowvif_x1react"),
    coef_lowvif_x2context = file.path("regbeta", "coef_lowvif_x2context")
  )

# Folder (under out_A_base) the aggregated MC tables are written to. The
# cross-outcome family uses "crossOutcome_MC"; the wrapper points each
# within-variable run at a per-variable folder so they do not collide.
if (!exists("mc_out_dir_name"))
  mc_out_dir_name <- "crossOutcome_MC"

# Optional per-scope output directories.
# When set by the caller (logR2wayMixedAnovaOutput.r for the withinVariable
# case), pooled-Q1 / pooled-spec tables go to allMs_dir and per-muscle Q2 /
# per-muscle-spec tables go to perMs_dir. When NULL (default, including the
# crossOutcome family), all outputs go to mc_out_dir.
if (!exists("allMs_dir"))
  allMs_dir <- NULL
if (!exists("perMs_dir"))
  perMs_dir <- NULL


# -------------------- Resolve paths + source helpers -----------------
# `this_dir` may be pre-set by a caller (logR2wayMixedAnovaOutput.r sets
# it to dirname(function_path)); otherwise resolve it from this file.
if (!exists("this_dir"))
  this_dir <- tryCatch(
    dirname(normalizePath(sys.frame(1)$ofile)),
    error = function(e) getwd())
source(file.path(this_dir, "anova_helpers.R"))

out_A_base <- file.path(matlab_output_root, adaptation_subdir)
out_dirs <- vapply(names(outcome_subdirs), function(dt)
  file.path(out_A_base, outcome_subdirs[[dt]], r_subfolder_output),
  character(1))
names(out_dirs) <- names(outcome_subdirs)

mc_out_dir <- file.path(out_A_base, mc_out_dir_name)
if (!dir.exists(mc_out_dir)) dir.create(mc_out_dir, recursive = TRUE)


# -------------------- Log + run --------------------------------------
timestamp <- gsub("[: .]", "_", format(Sys.time()))
log_file  <- file.path(mc_out_dir,
                       sprintf("r_multipleComparison_%s.log", timestamp))
message(sprintf("Logging STAGE MC output to:\n  %s", log_file))

sink(log_file, split = TRUE)
tryCatch({
  .run_multiple_comparison(
    out_dirs   = out_dirs,
    mc_out_dir = mc_out_dir,
    alpha      = alpha,
    allMs_dir  = allMs_dir,
    perMs_dir  = perMs_dir)
}, error = function(e) {
  message(sprintf("STAGE MC failed: %s", conditionMessage(e)))
}, finally = {
  sink()
})

message(sprintf("STAGE MC done. Log written to:\n  %s", log_file))
