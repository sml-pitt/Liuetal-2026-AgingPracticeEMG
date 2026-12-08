# ====================================================================
# logR2wayMixedAnovaOutput.r
#
# Wrapper script that opens a sink to a timestamped log file AND
# mirrors everything to the R console (sink(..., split = TRUE)). It
# sources run_2wayMixedAnova_pipeline.R, runs the pipeline once per
# data case (emgnorm, coef_lowvif_x1react, coef_lowvif_x2context),
# then closes the sink.
#
# Edit the CONFIG block below for your environment.
#
# WHAT CHANGED vs. the previous version
# -------------------------------------
# The pipeline no longer has separate `*_allMs` and per-muscle cases.
# Each case now ALWAYS needs both:
#   * the pooled-data input (used for the Q1 omnibus model)
#   * the per-muscle input  (used for the Q1.1 / Q2.1 follow-ups AND
#                             for the per-muscle specificity 3-way model)
#
# Each case ALSO usually provides Condition B files (and, when defined,
# Condition C files) for the specificity follow-ups. Two exceptions:
#   * R2, coef_all_x1react, coef_all_x2context: these cases ARE
#     sensitivity tests themselves, so B and C are both NULL and no
#     specificity follow-up runs. Only the main model in A is fitted.
#   * emgnorm: B is provided (TMBase) and C is provided at the
#     per-muscle level only (RefBaseByLegSpeed). C_pooled stays NULL,
#     so Follow-up 1.3 does not run for emgnorm; Follow-up 2.2 does.
#
# Case C is now resolved on BOTH the unbiased AND the biased paths,
# for the same set of cases (coef_lowvif_* + emgnorm-perMs). The biased
# RefBaseByLegSpeed files are expected under
#   <input_root>/RefBaseForSensisitivity/anova_biasedData_RefBase-44_-5/
#     <case_folder>/ResultGeneratedData/RInput/
#       matlab_to_r_data_RefBaseByLegSpeed_<dataType>_byMs.csv
# i.e. the same layout as the unbiased path but under the
# anova_biasedData_RefBase-44_-5 subdir and with an empty
# filenameSuffix (no "unbiasedByTMBase_" tag). Previously the biased
# path forced C = NULL.
#
# Mapping from the previous list:
#   coef_lowvif_x1react_allMs   + coef_lowvif_x1react   -> "coef_lowvif_x1react"
#   coef_lowvif_x2context_allMs + coef_lowvif_x2context -> "coef_lowvif_x2context"
#   emgnorm_allMs (input)       + emgnorm (input)       -> "emgnorm" (special)
#
# Condition A = Adaptation epoch (main condition of interest)
# Condition B = TMBase epoch                (1st null/control comparator,
#                                            for coef_lowvif_* / emgnorm)
# Condition C = RefBaseByLegSpeed epoch     (2nd null/control comparator,
#                                            for coef_lowvif_* AND
#                                            emgnorm-perMs)
#
# Specificity follow-ups (gated on a significant Q1 or per-muscle term)
# are run for each comparator that has data provided:
#   Follow-up 1.2  pooled spec  A vs B  (coef_lowvif_*, emgnorm)
#   Follow-up 1.3  pooled spec  A vs C  (coef_lowvif_* only)
#   Follow-up 2.1  per-muscle spec  A vs B  (coef_lowvif_*, emgnorm)
#   Follow-up 2.2  per-muscle spec  A vs C  (coef_lowvif_*, emgnorm-perMs)
# The C path runs regardless of the outcome of the B path. R2 and
# coef_all_* skip ALL follow-ups (no B, no C).
#
# Special handling for emgnorm:
#   The pooled-A input is a single-column composite measure file
#   (bothlegParam, column = "alms"); the model uses
#       data ~ group * visit + (1 | subID)        [no muscle RE]
#   The pooled-B input is the matching bothlegParam file from the
#   RefBase epoch (RefBaseByLegSpeed), whose data column is named
#   `avgNormBothLegs` (renamed to `data` after loading). Pooled
#   specificity (Follow-up 1.2) is therefore run for emgnorm too.
#   Per-muscle C for emgnorm uses the RefBaseByLegSpeed byMs file
#   (matlab_to_r_data_RefBaseByLegSpeed_emgnorm_<...>byMs.csv) under
#   the same RefBase subdir as B.
# ====================================================================


# -------------------- HOW TO RUN --------------------
# From a terminal (or from main_reproducePaper.m, which calls this):
#   Rscript +emgAnalysis/RCode/Step14_logR2wayMixedAnovaOutput.r --pass=main
#   Rscript ... --pass=highVIF
#   Rscript ... --pass=outlier
# Optional: --config=<path to paths.json>  --nboot=<N, overrides the preset>
#           --dry-run   (print the resolved input/output files and stop)
# From RStudio: set e.g. `rPass <- "main"` in the console, then source() this
# file. To run your own list, set `rPass <- "custom"` and define
# `dataToComputeList` and `n_boot` before sourcing.
#
# Input/output locations come from <repo>/config/paths.json (shared with
# MATLAB; see README.md):
#   layout "legacy"  : R reads/writes the local mirror `rLocalMirror`
#                      (default ~/Downloads/EMGV5local), because R could not
#                      read reliably from the lab server. MATLAB's
#                      emgAnalysis.io.syncForR('push'/'pull') copies RInput to
#                      the mirror and ROutput back to the server.
#   layout "portable": R reads <outputRoot>/NormByTMFast (seeded from the data
#                      repository by emgAnalysis.io.seedOutputs; falls back to
#                      <dataRoot>/NormByTMFast) and writes <outputRoot>/NormByTMFast.

# -------------------- CONFIG --------------------
use_parallel    <- TRUE   # multicore on Mac (uses detectCores() - 1)

# Default TRUE, When FALSE, load biased data but don't permute or bootstrap (sensitivity only).
useUnbiasedData <- TRUE

# Branch / TOST decision thresholds (passed straight to the pipeline)
alpha           <- 0.05
# SESOI for the bootstrap TOST equivalence test in the comparator
# condition. Despite the historical name, this is the upper bound on
# PARTIAL eta squared (eta^2_p): the comparator's effect is declared
# equivalent to zero when the upper 90% of the bootstrap eta^2_p
# distribution falls strictly below this value. Switched from
# generalized eta squared because effectsize::eta_squared(...,
# generalized = TRUE) is unstable on lmer fits and returned NA for
# every iteration. Cohen's small-effect benchmark (0.01) is the same
# on both eta squared scales.
sesoi_etaG      <- 0.01

# Analysis passes used for the paper (all with useUnbiasedData = TRUE).
# NOTE: resolve_case_paths() below sets n_boot_override = 3 for R2_lowvif,
# the *_outlierRmd cases and coef_all_*, so those always run with 3
# bootstrap/permutation iterations whatever the pass's n_boot is.
r_passes <- list(
  main    = list(n_boot = 5000,
                 cases  = c("coef_lowvif_x1react", "coef_lowvif_x2context",
                            "emgnorm", "R2_lowvif")),
  highVIF = list(n_boot = 3,   # sensitivity: impact of high-VIF strides (internal only)
                 cases  = c("coef_all_x1react", "coef_all_x2context")),
  outlier = list(n_boot = 3,   # sensitivity: impact of outliers
                 cases  = c("coef_lowvif_x1react_outlierRmd",
                            "coef_lowvif_x2context_outlierRmd",
                            "emgnorm_outlierRmd"))
)
# Other combinations used during development (run with rPass <- "custom"):
#   Sensitivity R2: c("R2"), n_boot = 3
#   Sensitivity (biased): useUnbiasedData = FALSE (forces n_boot/n_perm to small) and
#       c("coef_all_x1react","coef_all_x2context","R2","emgnorm","coef_lowvif_x1react",
#         "coef_lowvif_x2context","coef_x2only_x2context", "cos_y_x2context")

# -------------------- Command line / pass selection --------------------
.cli <- commandArgs(trailingOnly = TRUE)
.cli_value <- function(name, default = NULL) {
  hit <- grep(sprintf("^--%s=", name), .cli, value = TRUE)
  if (length(hit)) sub(sprintf("^--%s=", name), "", hit[1]) else default
}
.dry_run <- "--dry-run" %in% .cli
if (!is.null(.cli_value("pass"))) rPass <- .cli_value("pass")
if (!exists("rPass")) rPass <- "main"
if (identical(rPass, "custom")) {
  if (!exists("dataToComputeList") || !exists("n_boot"))
    stop("rPass = 'custom' needs dataToComputeList and n_boot to be defined first.")
} else {
  if (!rPass %in% names(r_passes))
    stop(sprintf("Unknown pass '%s'. Use one of: %s, custom",
                 rPass, paste(names(r_passes), collapse = ", ")))
  dataToComputeList <- r_passes[[rPass]]$cases
  n_boot            <- r_passes[[rPass]]$n_boot
}
if (!is.null(.cli_value("nboot"))) n_boot <- as.integer(.cli_value("nboot"))
n_perm <- n_boot

# -------------------- Locations (from config/paths.json) --------------------
.this_script <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", grep("^--file=", args, value = TRUE))
  if (length(f)) return(normalizePath(f[1]))
  for (i in rev(seq_len(sys.nframe()))) {
    of <- sys.frame(i)$ofile
    if (!is.null(of)) return(normalizePath(of))
  }
  if (requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable()) {
    f <- rstudioapi::getSourceEditorContext()$path
    if (nzchar(f)) return(normalizePath(f))
  }
  stop("Cannot locate this script. Run it with Rscript or source() it from its file.")
}
rcode_dir <- dirname(.this_script())
repo_root <- normalizePath(file.path(rcode_dir, "..", ".."))

# Path to the pipeline file (next to this script)
function_path <- file.path(rcode_dir, "run_2wayMixedAnova_pipeline.R")

.config_file <- .cli_value("config", file.path(repo_root, "config", "paths.json"))
.paths <- if (file.exists(.config_file)) jsonlite::fromJSON(.config_file) else list()
.cfg <- function(name, default = "") {
  v <- .paths[[name]]
  if (is.null(v) || !nzchar(v)) default else v
}
.layout  <- tolower(.cfg("layout", "legacy"))
.normDir <- "NormByTMFast"
if (.layout == "legacy") {
  # R cannot read reliably from the server: use the local mirror
  matlab_input_root  <- path.expand(.cfg("rLocalMirror", "~/Downloads/EMGV5local"))
  matlab_output_root <- matlab_input_root
} else if (.layout == "portable") {
  .out <- .cfg("outputRoot", file.path(repo_root, "results"))
  matlab_output_root <- file.path(.out, .normDir)
  matlab_input_root  <- matlab_output_root
  if (!dir.exists(matlab_input_root)) {
    # outputs not seeded yet: read straight from the downloaded data
    matlab_input_root <- file.path(.cfg("dataRoot"), .normDir)
  }
} else {
  stop(sprintf("Unknown layout '%s' in %s", .layout, .config_file))
}
r_subfolder_input  <- "ResultGeneratedData/RInput"
r_subfolder_output <- "ResultGeneratedData/ROutput"
message(sprintf(paste0("Step14: pass = %s, n_boot = n_perm = %d, layout = %s\n",
                       "  input root : %s\n  output root: %s\n  cases      : %s"),
                rPass, n_boot, .layout, matlab_input_root, matlab_output_root,
                paste(dataToComputeList, collapse = ", ")))


# -------------------- Helpers --------------------

# Resolve dataset-level context for one condition.
#   cond_kind = "A" -> Adaptation epoch (main condition of interest)
#   cond_kind = "B" -> first null/control comparator (TMBase for coef
#                       cases, RefBaseByLegSpeed for emgnorm)
#   cond_kind = "C" -> second null/control comparator (RefBaseByLegSpeed
#                       for coef cases and emgnorm-perMs). Returns NULL
#                       when no C comparator is defined for the case.
#
# `dataToCompute` is required for cond_kind %in% c("B", "C") because the
# condName depends on the case. C is now resolved on BOTH the biased and
# unbiased paths (previously biased always returned NULL for C); subdir
# and filenameSuffix above already encode the biased/unbiased difference.
get_dataset_context <- function(cond_kind, useUnbiasedData,
                                 dataToCompute = NULL) {
  if (cond_kind == "A") {
    # Adaptation epoch (Condition A, the main condition of interest)
    return(list(
      subdir         = if (useUnbiasedData)
        "anova_RmBiasTMBase_Adaptation6_30"
      else
        "anova_biasedData_Adaptation6_30",
      condName       = "Adaptation",
      filenameSuffix = if (useUnbiasedData) "unbiasedByTMBase_" else ""
    ))
  }

  # B / C share the same RefBase subdir (and same biased subdir).
  subdir <- if (useUnbiasedData)
    "RefBaseForSensisitivity/anova_RmBiasTMBase_RefBase-44_-5"
  else
    "RefBaseForSensisitivity/anova_biasedData_RefBase-44_-5"
  filenameSuffix <- if (useUnbiasedData) "unbiasedByTMBase_" else ""

  # B / C resolution is now identical for biased and unbiased paths --
  # subdir + filenameSuffix above already encode the difference. The
  # biased RefBase files (TMBase for B, RefBaseByLegSpeed for C) live
  # under anova_biasedData_RefBase-44_-5/ with an empty filenameSuffix,
  # e.g.
  #   <input_root>/RefBaseForSensisitivity/anova_biasedData_RefBase-44_-5/
  #     emgnorm/ResultGeneratedData/RInput/
  #       matlab_to_r_data_RefBaseByLegSpeed_emgnorm_byMs.csv
  # The case-specific switch in resolve_case_paths() still decides
  # whether C is actually used (e.g. coef_all_* / R2 keep C NULL because
  # they are themselves sensitivity tests; emgnorm keeps C_pooled NULL
  # because no bothlegParam file exists for RefBaseByLegSpeed).
  if (is.null(dataToCompute))
    stop("get_dataset_context: dataToCompute required for B/C")

  is_coef <- dataToCompute %in% c(
    "coef_lowvif_x1react", "coef_lowvif_x2context",
    "coef_all_x1react",    "coef_all_x2context",
    "R2", "R2_lowvif"
  )
  is_emgnorm <- identical(dataToCompute, "emgnorm")

  if (cond_kind == "B") {
    condName <- "TMBase"
    return(list(subdir = subdir, condName = condName,
                filenameSuffix = filenameSuffix))
  }

  if (cond_kind == "C") {
    # coef cases: RefBaseByLegSpeed (pooled + per-muscle).
    # emgnorm  : RefBaseByLegSpeed (per-muscle ONLY -- C_pooled_filepath
    #            is kept NULL for emgnorm in resolve_case_paths(), so
    #            Follow-up 1.3 does not run on the allMs side; only
    #            Follow-up 2.2 runs on the perMs side, against the
    #            matlab_to_r_data_RefBaseByLegSpeed_emgnorm_<...>byMs.csv
    #            file under the same RefBase subdir as B).
    if (is_coef || is_emgnorm)
      return(list(subdir = subdir, condName = "RefBaseByLegSpeed",
                  filenameSuffix = filenameSuffix))
    return(NULL)  # no C comparator for anything else
  }

  stop(sprintf("get_dataset_context: unknown cond_kind '%s'", cond_kind))
}

# Standard per-muscle CSV filename used by most cases.
std_byMs_filename <- function(condName, dataType, filenameSuffix) {
  sprintf("matlab_to_r_data_%s_%s_%sbyMs.csv",
          condName, dataType, filenameSuffix)
}

# emgnorm composite-measure filename. Used for BOTH A and B for the
# emgnorm pooled model. The data column inside the CSV is "alms" for A
# and "avgNormBothLegs" for B; the pipeline normalizes them after load.
emgnorm_pooled_filename <- function(condName, filenameSuffix, dataTypeName) {
  sprintf("matlab_to_r_data_%s_%s_%sbothlegParam.csv",
          condName, dataTypeName, filenameSuffix)
}

# Resolve the 6 input file paths (A pooled, A per-muscle, B pooled,
# B per-muscle, C pooled, C per-muscle) for one case. Any of the C
# entries (and B_pooled for cases without a pooled-B file) may be NULL.
#
# Returns:
#   list(case_kind,
#        A_pooled_filepath, A_per_muscle_filepath,
#        B_pooled_filepath, B_per_muscle_filepath,
#        C_pooled_filepath, C_per_muscle_filepath,
#        out_dir, n_boot_override)
resolve_case_paths <- function(dataToCompute, useUnbiasedData,
                                input_root, output_root,
                                in_sub, out_sub) {

  ctx_A <- get_dataset_context("A", useUnbiasedData, dataToCompute)
  ctx_B <- get_dataset_context("B", useUnbiasedData, dataToCompute)
  ctx_C <- get_dataset_context("C", useUnbiasedData, dataToCompute)  # may be NULL

  in_A_base  <- file.path(input_root,  ctx_A$subdir)
  in_B_base  <- file.path(input_root,  ctx_B$subdir)
  in_C_base  <- if (!is.null(ctx_C)) file.path(input_root, ctx_C$subdir) else NULL
  out_A_base <- file.path(output_root, ctx_A$subdir)

  # filenames per condition (byMs = per-muscle wide CSV)
  std_A <- std_byMs_filename(ctx_A$condName, dataToCompute, ctx_A$filenameSuffix)
  std_B <- std_byMs_filename(ctx_B$condName, dataToCompute, ctx_B$filenameSuffix)
  std_C <- if (!is.null(ctx_C))
    std_byMs_filename(ctx_C$condName, dataToCompute, ctx_C$filenameSuffix)
  else NULL

  case <- switch(dataToCompute,

    # ---- emgnorm: pooled = bothlegParam, per-muscle = byMs ----
    # Pooled-B file (bothlegParam from RefBaseByLegSpeed) exists, so
    # pooled specificity (Follow-up 1.2) runs for emgnorm at the allMs
    # level (B only -- C_pooled_filepath stays NULL).
    # NEW: per-muscle C (RefBaseByLegSpeed byMs) is now wired in for
    # emgnorm so Follow-up 2.2 runs at the perMs level against C in
    # addition to B. File layout mirrors A/B (NO "regbeta" subdir --
    # emgnorm files live directly under <input_root>/<subdir>/emgnorm/).
    emgnorm = list(
      case_kind  = dataToCompute,
      folder     = dataToCompute,
      A_pooled_filepath     = file.path(
        in_A_base, dataToCompute, r_subfolder_input,
        emgnorm_pooled_filename(ctx_A$condName, ctx_A$filenameSuffix, dataToCompute)),
      A_per_muscle_filepath = file.path(
        in_A_base, dataToCompute, r_subfolder_input, std_A),
      # B_pooled_filepath     = file.path(
      #   in_B_base, dataToCompute, r_subfolder_input,
      #   emgnorm_pooled_filename(ctx_B$condName, ctx_B$filenameSuffix)),
      # B_per_muscle_filepath = file.path(
      #   in_B_base, dataToCompute, r_subfolder_input, std_B),
      B_pooled_filepath    = NULL, #don't run against B (TMBase)
      B_per_muscle_filepath    = NULL,
      C_pooled_filepath     = NULL,   # No pooled C for emgnorm: keep
                                       # the allMs side as B-only.
      C_per_muscle_filepath = if (!is.null(in_C_base) && !is.null(std_C))
        file.path(in_C_base, dataToCompute, r_subfolder_input, std_C)
      else NULL,
      out_subdir = dataToCompute,
      n_boot_override = NULL
    ),

    # ---- standard coefficient cases: pooled AND per-muscle BOTH = byMs ----
    # NEW: C condition resolved (RefBaseByLegSpeed) in addition to B
    # (TMBase). Both specificity follow-ups run when Q1 / per-muscle
    # is significant.
    coef_x2only_x2context = ,
    cos_y_x2context = ,
    coef_lowvif_x1react = ,
    coef_lowvif_x2context = list(
      case_kind  = "standard",
      folder     = file.path("regbeta", dataToCompute),
      A_pooled_filepath     = file.path(
        in_A_base, "regbeta", dataToCompute, r_subfolder_input, std_A),
      A_per_muscle_filepath = file.path(
        in_A_base, "regbeta", dataToCompute, r_subfolder_input, std_A),
      # B_pooled_filepath     = file.path(
      #   in_B_base, "regbeta", dataToCompute, r_subfolder_input, std_B),
      # B_per_muscle_filepath = file.path(
      #   in_B_base, "regbeta", dataToCompute, r_subfolder_input, std_B),
      B_pooled_filepath    = NULL, #don't run against B (TMBase)
      B_per_muscle_filepath    = NULL,
      C_pooled_filepath     = if (!is.null(in_C_base) && !is.null(std_C))
        file.path(in_C_base, "regbeta", dataToCompute, r_subfolder_input, std_C)
        else NULL,
      C_per_muscle_filepath = if (!is.null(in_C_base) && !is.null(std_C))
        file.path(in_C_base, "regbeta", dataToCompute, r_subfolder_input, std_C)
      else NULL,
      C_pooled_filepath     = NULL,
      C_per_muscle_filepath = NULL,
      out_subdir = file.path("regbeta", dataToCompute),
      n_boot_override = NULL
    ),

    # ---- high-VIF + R2 sensitivity cases (rarely run, n_boot=3) ----
    # These cases are SENSITIVITY ANALYSES themselves (R2 = fit quality
    # check; coef_all_* = full-coefficient set including high-VIF terms,
    # used to check whether the low-VIF subset is materially different).
    # We therefore only need the MAIN MODEL VALUE in condition A:
    #   * Q1 pooled in A (always runs)
    #   * Per-muscle 2-way in A (always runs)
    # No specificity follow-ups are wanted, so B and C are NULL on both
    # the pooled and per-muscle sides. The pipeline tolerates NULL B
    # inputs and will skip Follow-ups 1.2 / 1.3 / 2.1 / 2.2 accordingly.
    # The MAIN-MODEL sensitivity outputs (RE-structure ladder +
    # varPerCell) are also skipped via run_sensitivity = FALSE -- running
    # a sensitivity check on a sensitivity analysis is not informative.
    coef_lowvif_x1react_outlierRmd = ,
    coef_lowvif_x2context_outlierRmd = ,
    coef_all_x1react   = ,
    coef_all_x2context = ,
    R2_x2contextonly = ,
    R2_lowvif = ,
    R2              = list(
      case_kind  = "standard",
      folder     = file.path("regbeta", dataToCompute),
      A_pooled_filepath     = file.path(
        in_A_base, "regbeta", dataToCompute, r_subfolder_input, std_A),
      A_per_muscle_filepath = file.path(
        in_A_base, "regbeta", dataToCompute, r_subfolder_input, std_A),
      B_pooled_filepath     = NULL,
      B_per_muscle_filepath = NULL,
      C_pooled_filepath     = NULL,
      C_per_muscle_filepath = NULL,
      out_subdir = file.path("regbeta", dataToCompute),
      n_boot_override = 3,
      run_sensitivity = FALSE
    ),
    
    emgnorm_outlierRmd = list(
      case_kind  = "emgnorm",
      folder     = dataToCompute,
      A_pooled_filepath     = file.path(
        in_A_base, dataToCompute, r_subfolder_input,
        emgnorm_pooled_filename(ctx_A$condName, ctx_A$filenameSuffix, dataToCompute)),
      A_per_muscle_filepath = file.path(
        in_A_base, dataToCompute, r_subfolder_input, std_A),
      B_pooled_filepath     = NULL,
      B_per_muscle_filepath = NULL,
      C_pooled_filepath     = NULL,
      C_per_muscle_filepath = NULL,
      out_subdir = dataToCompute,
      n_boot_override = 3,
      run_sensitivity = FALSE
    ),

    stop(sprintf("Invalid dataToCompute type: '%s'. Check your input.",
                 dataToCompute))
  )

  # case$out_dir is the case-level output root. The pipeline creates
  #   <out_dir>/allMs/   (pooled stage outputs)
  #   <out_dir>/perMs/   (per-muscle stage outputs)
  # and writes r_pipeline_summary, r_violation_drivers, and the log
  # file at the <out_dir> top level.
  case$out_dir <- file.path(out_A_base, case$out_subdir,
                            r_subfolder_output)
  case
}


# -------------------- Main loop --------------------

# -------------------- Dry run: list resolved files and stop --------------------
if (.dry_run) {
  for (dt in dataToComputeList) {
    cs <- resolve_case_paths(dt, useUnbiasedData, matlab_input_root,
                             matlab_output_root, r_subfolder_input,
                             r_subfolder_output)
    message(sprintf("\n[%s]  n_boot = %s", dt,
                    if (is.null(cs$n_boot_override)) n_boot else cs$n_boot_override))
    for (nm in grep("_filepath$", names(cs), value = TRUE)) {
      f <- cs[[nm]]
      if (!is.null(f))
        message(sprintf("  %-22s %s  %s", nm, if (file.exists(f)) "OK     " else "MISSING", f))
    }
    message(sprintf("  %-22s %s", "out_dir", cs$out_dir))
  }
  if (!interactive()) quit(save = "no", status = 0)
  stop("Dry run finished (stopping here on purpose).")
}

# Biased data is for sensitivity only: only observed model, no permutation.
if (!useUnbiasedData) {
  n_boot <- 3
  n_perm <- n_boot
}

# Preserve originals so per-iteration overrides don't leak
.n_boot_orig <- n_boot
.n_perm_orig <- n_perm

# Records each case's out_subdir as it is resolved in the loop, so the
# STAGE MC pass below can reuse the exact same path mapping (emgnorm ->
# "emgnorm"; regbeta cases -> "regbeta/<case>") instead of duplicating it.
case_out_subdirs <- list()

for (dataToCompute in dataToComputeList) {

  message(sprintf("\n========== Running dataToCompute:\n==========  %s ==========",
                  dataToCompute))

  # Reset per-iteration overrides
  n_boot   <- .n_boot_orig
  n_perm   <- .n_perm_orig
  dataType <- dataToCompute

  case <- resolve_case_paths(
    dataToCompute   = dataToCompute,
    useUnbiasedData = useUnbiasedData,
    input_root      = matlab_input_root,
    output_root     = matlab_output_root,
    in_sub          = r_subfolder_input,
    out_sub         = r_subfolder_output
  )

  # Remember where this case's outputs live (relative to the Adaptation
  # parent) for the STAGE MC correction that runs after the loop.
  case_out_subdirs[[dataToCompute]] <- case$out_subdir

  if (!is.null(case$n_boot_override)) {
    n_boot <- case$n_boot_override
    n_perm <- n_boot
  }

  # -------------------- Log file --------------------
  log_dir <- case$out_dir
  if (!dir.exists(log_dir)) dir.create(log_dir, recursive = TRUE)

  timestamp     <- gsub("[: .]", "_", format(Sys.time()))
  log_file_path <- file.path(
    log_dir,
    sprintf("r_2wayMixedAnova_pipeline_%s_%s.log",
            dataToCompute, timestamp))

  message(sprintf("Logging R output to:\n  %s", log_file_path))

  # Open log with split = TRUE so cat() appears in BOTH console and log.
  sink(log_file_path, split = TRUE)

  # Source the pipeline (echo = FALSE to keep the source out of the log)
  source(function_path, echo = FALSE)

  # Resolve the per-case sensitivity switch. Defaults to TRUE so cases
  # without an explicit run_sensitivity field keep the existing
  # behaviour. R2 / coef_all_* set this to FALSE so the main-model
  # RE-structure ladder + varPerCell are skipped (those cases are
  # themselves sensitivity analyses).
  run_sensitivity_this <- if (is.null(case$run_sensitivity)) TRUE else
    isTRUE(case$run_sensitivity)

  # Run the pipeline. tryCatch keeps the loop going (and the sink properly
  # closed) if a single iteration fails.
  tryCatch({
    run_2wayMixedAnova_pipeline(
      A_pooled_filepath     = case$A_pooled_filepath,
      A_per_muscle_filepath = case$A_per_muscle_filepath,
      B_pooled_filepath     = case$B_pooled_filepath,
      B_per_muscle_filepath = case$B_per_muscle_filepath,
      C_pooled_filepath     = case$C_pooled_filepath,
      C_per_muscle_filepath = case$C_per_muscle_filepath,
      output_dir            = case$out_dir,
      dataType              = dataType,
      case_kind             = case$case_kind,
      n_boot                = n_boot,
      n_perm                = n_perm,
      alpha                 = alpha,
      sesoi_etaG            = sesoi_etaG,
      use_parallel          = use_parallel,
      run_sensitivity       = run_sensitivity_this
    )
  }, error = function(e) {
    message(sprintf("ERROR in iteration '%s': %s",
                    dataToCompute, conditionMessage(e)))
  }, finally = {
    sink()
  })

  message(sprintf("Done. Log written to:\n  %s", log_file_path))
}


# -------------------- STAGE MC: multiple-comparison correction -------
# Every requested case has now been FIT (the raw per-fit permutation CSVs
# are on disk). Apply the Benjamini-Hochberg multiple-comparison pass by
# SOURCING run_multipleComparison.R -- nothing is re-fit. That script is
# parameterized via variables it reads with `if (!exists(...))` guards, so
# we pre-set them here and source it once per correction family.
#
# Correction rule:
#   * If the three analysis-plan outcomes -- emgnorm, coef_lowvif_x1react
#     and coef_lowvif_x2context -- are ALL present in dataToComputeList,
#     correct those three TOGETHER as one family. Q1 BH is taken across
#     the 3 outcomes and Q2 BH across the 3 outcomes x their muscles.
#       output -> <Adaptation-parent>/crossOutcome_MC/
#   * EVERY other outcome present in dataToComputeList is corrected on its
#     OWN, i.e. within that single variable: Q2 BH runs across that one
#     outcome's muscles, while the single-outcome Q1 BH is a no-op by
#     construction (BH of one p-value returns it unchanged).
#       output -> <Adaptation-parent>/withinVariable_MC/<outcome>/
#   * If the three plan outcomes are NOT all present, none is treated
#     specially -- whichever are present fall through to the per-variable
#     (within) correction like any other outcome.

# run_multipleComparison.R lives next to the pipeline file.
multipleComparison_path <- file.path(dirname(function_path),
                                      "run_multipleComparison.R")

# out_subdir for an outcome: reuse what the FIT loop already resolved;
# fall back to a fresh resolve_case_paths() for any outcome that did not
# reach the capture line (e.g. it errored earlier in the loop).
.mc_out_subdir_for <- function(dt) {
  if (!is.null(case_out_subdirs[[dt]])) return(case_out_subdirs[[dt]])
  resolve_case_paths(
    dataToCompute   = dt,
    useUnbiasedData = useUnbiasedData,
    input_root      = matlab_input_root,
    output_root     = matlab_output_root,
    in_sub          = r_subfolder_input,
    out_sub         = r_subfolder_output
  )$out_subdir
}

# Source run_multipleComparison.R for ONE named set of outcomes, writing
# its aggregated tables under <Adaptation-parent>/<mc_dir_name>/.
# local = TRUE keeps the variables we set (and the ones the script
# derives: out_dirs, mc_out_dir, ...) in THIS frame instead of leaking
# into the global workspace between calls. The script's `if (!exists(...))`
# guards then pick up:
#   - outcome_subdirs / mc_out_dir_name / adaptation_subdir / this_dir
#     from the locals defined just below, and
#   - matlab_output_root / r_subfolder_output / alpha from this wrapper's
#     CONFIG (global) -- single source of truth.
run_mc_for <- function(dt_vec, mc_dir_name, split_by_scope = FALSE) {
  outcome_subdirs <- setNames(
    vapply(dt_vec, .mc_out_subdir_for, character(1)), dt_vec)
  mc_out_dir_name <- mc_dir_name
  # The Adaptation parent must track useUnbiasedData (biased vs unbiased),
  # so pull it from the same resolver the FIT loop used.
  adaptation_subdir <- get_dataset_context("A", useUnbiasedData)$subdir
  this_dir          <- dirname(function_path)  # where anova_helpers.R lives

  # When split_by_scope = TRUE (withinVariable case, always single outcome):
  # route allMs MC outputs into <out_dir>/allMs/ and perMs MC outputs into
  # <out_dir>/perMs/ alongside the raw permutation files, rather than into
  # a separate withinVariable_MC/<outcome>/ subdirectory. The summary and
  # log still go to mc_out_dir (= <out_dir> itself).
  allMs_dir <- NULL
  perMs_dir <- NULL
  if (split_by_scope && length(dt_vec) == 1L) {
    out_A_base_local <- file.path(matlab_output_root, adaptation_subdir)
    single_out_dir   <- file.path(out_A_base_local,
                                   outcome_subdirs[[1]],
                                   r_subfolder_output)
    allMs_dir       <- file.path(single_out_dir, "allMs")
    perMs_dir       <- file.path(single_out_dir, "perMs")
    # Summary and log go directly into the outcome's output root (same
    # level as r_pipeline_summary_*.csv), so set mc_out_dir_name to
    # point there rather than to a withinVariable_MC/ subdirectory.
    mc_out_dir_name  <- file.path(outcome_subdirs[[1]], r_subfolder_output)
  }

  message(sprintf(
    "\n========== STAGE MC: %s ==========\n==========  outcomes: %s ==========",
    mc_dir_name, paste(dt_vec, collapse = ", ")))

  t0 <- proc.time()
  tryCatch(
    source(multipleComparison_path, echo = FALSE, local = TRUE),
    error = function(e) message(sprintf(
      "ERROR in STAGE MC '%s': %s", mc_dir_name, conditionMessage(e))))
  elapsed <- proc.time() - t0
  message(sprintf("STAGE MC '%s' finished in %.1f s (wall) / %.1f s (CPU).",
                  mc_dir_name, elapsed["elapsed"], elapsed["user.self"] + elapsed["sys.self"]))
}

if (!file.exists(multipleComparison_path)) {
  message(sprintf(
    "STAGE MC skipped: run_multipleComparison.R not found at\n  %s",
    multipleComparison_path))
} else {
  # plan_crossCorrect <- c("coef_lowvif_x1react", "coef_lowvif_x2context","emgnorm") #correct for directions together
  # plan_crossCorrect <- c("coef_lowvif_x1react", "coef_lowvif_x2context") #correct for directions together
  plan_crossCorrect <- c("spaceholder") #no across family corrections
  
  have_crossCorrect <- all(plan_crossCorrect %in% dataToComputeList)

  t0_mc_total <- proc.time()

  if (have_crossCorrect) {
    # (1) the three plan outcomes, corrected together
    run_mc_for(plan_crossCorrect, "crossOutcome_MC")
    other_terms <- setdiff(dataToComputeList, plan_crossCorrect)
  } else {
    other_terms <- dataToComputeList
  }

  # (2) every remaining outcome, corrected within its own variable.
  # split_by_scope = TRUE routes allMs MC files to <out_dir>/allMs/ and
  # perMs MC files to <out_dir>/perMs/, alongside the raw perm files they
  # correct. Summary and log go to <out_dir>/ (top-level of that outcome).
  for (dt in other_terms) {
    run_mc_for(dt, mc_dir_name = sprintf("withinVariable [%s]", dt),
               split_by_scope = TRUE)
  }

  elapsed_mc_total <- proc.time() - t0_mc_total
  message(sprintf(
    "\nAll STAGE MC corrections complete. Total: %.1f s (wall) / %.1f s (CPU).",
    elapsed_mc_total["elapsed"],
    elapsed_mc_total["user.self"] + elapsed_mc_total["sys.self"]))
}
