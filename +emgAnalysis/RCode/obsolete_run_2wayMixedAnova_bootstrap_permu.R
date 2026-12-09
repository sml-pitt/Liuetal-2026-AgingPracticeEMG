# ====================================================================
# run_2wayMixedAnova_bootstrap_permu.R
#
# Main entry point for the 2-way mixed ANOVA pipeline. Sources the
# helper / utility file and the two worker files, then defines the
# exported function:
#
#   run_2wayMixedAnova_bootstrap_permu(matlab_input_filepath,
#                                      matlab_output_dir,
#                                      dataType,
#                                      n_boot       = 1000,
#                                      n_perm       = 5000,
#                                      use_parallel = FALSE,
#                                      seed         = 42,
#                                      runModelPerMuscle = TRUE)
#
# This function:
#   * loads the input CSV (<matlab_input_filepath>/matlab_to_r_data_<dataType>.csv),
#   * sets up the output directory (perMs/ for Q2, allMs/ for Q1),
#   * dispatches to the per-muscle worker (.run_one_muscle()) or the
#     omnibus worker (.run_allMs()) according to runModelPerMuscle,
#   * for Q2 mode, calls the FDR-correction helper
#     (obsolete_fdr_correct_pooled()) once all muscles have been processed.
#
# --------------------------------------------------------------------
# FILE LAYOUT
# --------------------------------------------------------------------
#   anova_helpers.R   shared helpers / utilities
#                       - run-time formatting
#                       - (a) manual Freedman-Lane permutation routine
#                       - (b) descriptive plots + normality / homo-
#                             scedasticity tests (.run_diagnostics)
#                       - (c) multiple-comparison correction
#                       - sensitivity-analysis helpers
#                       - observed-model summary extractors
#   run_one_muscle.R  Q2 per-muscle worker (.run_one_muscle)
#   run_allMs.R       Q1 omnibus worker    (.run_allMs)
#   run_2wayMixedAnova_bootstrap_permu.R   this file (entry point)
#
# --------------------------------------------------------------------
# MODE 1: runModelPerMuscle = TRUE  [Q2: per-muscle effects]
# --------------------------------------------------------------------
# For every muscle column the per-muscle worker runs:
#   MAIN analysis: lmer(<muscle> ~ group * visit + (1 | subID))
#     bootstrap + permutation (aovperm primary; manual FL only on
#     fallback). Writes per-muscle CSVs under perMs/.
#   SENSITIVITY (max RE ladder, observed-only): tries
#     (1 + visit | subID) -> (1 + visit || subID) -> (1 | subID).
#     Writes to perMs/sensitivity/.
#   SENSITIVITY (cell-wise residual variance, observed-only): lme +
#     varIdent observed-only. Writes to perMs/sensitivity/.
# After all muscles, the multiple-comparison helper
# obsolete_fdr_correct_pooled() is called on the union of perm-tables to
# produce r_perm_fdr_<dataType>.csv.
#
# --------------------------------------------------------------------
# MODE 2: runModelPerMuscle = FALSE [Q1: omnibus across all muscles]
# --------------------------------------------------------------------
# Wide data is reshaped to long format and the omnibus worker runs:
#   MAIN analysis: lmer(data ~ group * visit + (1 | subID) + (1 | muscle))
#     bootstrap + permutation (manual Freedman-Lane only -- aovperm
#     cannot express crossed RE). Writes allMs CSVs. FDR over the 3
#     model terms is folded into the perm_tbl by the worker (tiny
#     family; not pooled across muscles).
#   SENSITIVITY (max RE ladder, observed-only).
#   SENSITIVITY (lme + varIdent + pdBlocked observed-only).
#
# --------------------------------------------------------------------
# REFERENCES
# --------------------------------------------------------------------
# Cluster bootstrap: Field & Welsh (2007). Subjects are the unit of
# independence; resampling is stratified by group so group sizes are
# preserved on every draw.
# Permutations:
#   * permuco::aovperm  -- Kherad-Pajouh & Renaud (2015), used as
#     p_primary for Q2 designs.
#   * manual FL         -- Freedman & Lane (1983) with per-subject
#     residual sign-flip; used for Q1 (crossed RE) and as Q2 fallback.
# Parametric F-tests, manual FL, and aovperm all measure the same thing
# under the design's contrast parameterization. See header notes for
# contrast-coding decisions.
# ====================================================================

# ----- source the helper / utility file and the worker files -----
# These paths assume all four files live in the same directory. The
# caller (e.g. a project-level script) is expected to setwd() or source()
# this file by its absolute path, in which case dirname(parent.frame())
# is unreliable -- so we resolve relative to the file itself when
# possible, and fall back to the working directory.
.this_dir <- tryCatch({
  this_file <- sys.frame(1)$ofile
  if (is.null(this_file)) getwd() else dirname(normalizePath(this_file))
}, error = function(e) getwd())

source(file.path(.this_dir, "anova_helpers.R"))
source(file.path(.this_dir, "run_one_muscle.R"))
source(file.path(.this_dir, "run_allMs.R"))


# ====================================================================
# Main exported function
# ====================================================================
run_2wayMixedAnova_bootstrap_permu <- function(matlab_input_filepath,
                                               matlab_output_dir,
                                               dataType,
                                               n_boot            = 1000,
                                               n_perm            = 5000,
                                               use_parallel      = FALSE,
                                               seed              = 42,
                                               runModelPerMuscle = TRUE) {
  t_total <- Sys.time()

  # ----- resolve parallel mode -----
  ncpus <- 1L #define 1 as integer
  if (isTRUE(use_parallel)) {
    if (.Platform$OS.type == "windows") {
      warning(
        "multicore parallel boot is not supported on Windows; falling back to serial. ",
        "For parallel on Windows, use parallel = 'snow' (not implemented here).")
      use_parallel <- FALSE
    } else { #set up ncpu = max allowed - 1 (save 1 for other processes in the PC)
      ncpus <- max(1L, parallel::detectCores(logical = TRUE) - 1L)
    }
  }

  # ----- header banner / parameter echo -----
  .banner(sprintf("run_2wayMixedAnova_bootstrap_permu  [dataType = %s]",
                  dataType))
  cat(sprintf("matlab_input_filepath  : %s\n",  matlab_input_filepath))
  cat(sprintf("matlab_output_dir : %s\n",  matlab_output_dir))
  cat(sprintf("n_boot            : %d\n",  n_boot))
  cat(sprintf("n_perm            : %d\n",  n_perm))
  cat(sprintf("use_parallel      : %s%s\n",
              ifelse(use_parallel, "TRUE", "FALSE"),
              ifelse(use_parallel,
                     sprintf("  (multicore, ncpus = %d)", ncpus), "")))
  cat(sprintf("seed              : %d\n",  seed))
  cat(sprintf("runModelPerMuscle : %s\n",
              ifelse(runModelPerMuscle, "TRUE", "FALSE")))
  cat(sprintf("started at        : %s\n",
              format(Sys.time(), "%Y-%m-%d %H:%M:%S")))

  # ----- load + validate input data -----
  input_file <- file.path(matlab_input_filepath)
  if (!file.exists(input_file))
    stop(sprintf("Input file not found: %s", input_file))
  cat(sprintf("input file        : %s\n\n", input_file))
  flush.console()

  dataTable <- read.csv(input_file, stringsAsFactors = FALSE)

  meta_cols <- c("group", "visit", "subID")
  missing   <- setdiff(meta_cols, names(dataTable)) #check if any of the key columns are missing
  if (length(missing) > 0)
    stop(sprintf("Input CSV missing required column(s): %s",
                 paste(missing, collapse = ", ")))

  muscle_cols <- setdiff(names(dataTable), meta_cols) #find column names other than the required grouping columns
  if (length(muscle_cols) == 0)
    stop("No muscle columns found (need at least one column other than group/visit/subID).")

  cat(sprintf("Found %d muscle column(s): %s\n",
              length(muscle_cols), paste(muscle_cols, collapse = ", ")))
  cat(sprintf("subjects: %d   rows: %d\n",
              length(unique(dataTable$subID)), nrow(dataTable)))
  #set up categorical variables for the models to run properly
  dataTable$group <- as.factor(dataTable$group)
  dataTable$visit <- as.factor(dataTable$visit)
  dataTable$subID <- as.factor(dataTable$subID)

  # ----- create output dir if not exist yet -----
  output_dir <- matlab_output_dir

  if (!dir.exists(output_dir)) {
    dir.create(output_dir, recursive = TRUE)
    cat(sprintf("Created output directory: %s\n", output_dir))
  }
  cat(sprintf("output_dir        : %s\n", output_dir))
  flush.console()

  per_muscle <- list() #container list to hold the returned results from per muscle worker, an array with index = muscle_cols
  #each list contains muscle name, elapsed seconds, and permutation table results 

  if (isTRUE(runModelPerMuscle)) {
    # ============== Q2: per-muscle separate models ==============
    for (j in seq_along(muscle_cols)) { #this is equivalenet to 1:numel(muscle_cols)
      mname <- muscle_cols[j]
      res <- tryCatch(
        .run_one_muscle(mname, dataTable, n_boot, n_perm,
                        output_dir, dataType, seed,
                        muscle_idx   = j,
                        n_muscles    = length(muscle_cols),
                        use_parallel = use_parallel,
                        ncpus        = ncpus),
        error = function(e) {
          cat(sprintf("\nERROR on muscle '%s': %s\n",
                      mname, conditionMessage(e)))
          flush.console()
          NULL
        }
      )
      per_muscle[[mname]] <- res
    }

    # ----- pooled FDR across muscles via helper -----
    cat("\n") #give the input list = results per muscle, and run correction 
    obsolete_fdr_correct_pooled(per_muscle  = per_muscle,
                        output_dir  = output_dir,
                        dataType    = dataType,
                        n_effects   = 3L)

  } else {
    # ============== Q1: single omnibus model across muscles ==============
    cat("Reshaping wide muscle data to long format for Q1 omnibus model...\n")
    long_list <- lapply(muscle_cols, function(mn) {
      sub <- dataTable[, c("group", "visit", "subID", mn)]
      names(sub)[4] <- "data"
      sub$muscle <- mn
      sub
    })
    dat_long <- do.call(rbind, long_list)
    cat(sprintf("Long-format rows: %d  (subjects: %d, muscles: %d)\n",
                nrow(dat_long), length(unique(dat_long$subID)),
                length(unique(dat_long$muscle))))

    res <- tryCatch(
      .run_allMs(dat_long, n_boot, n_perm,
                 output_dir, dataType, seed,
                 use_parallel = use_parallel, ncpus = ncpus),
      error = function(e) {
        cat(sprintf("\nERROR in Q1 omnibus model: %s\n",
                    conditionMessage(e)))
        flush.console()
        NULL
      }
    )
    per_muscle[["allMs"]] <- res
  }

  # ====================================================================
  # AGGREGATE PER-MUSCLE VIOLATION-DRIVER SUMMARIES
  # --------------------------------------------------------------------
  # Each worker (.run_one_muscle / .run_allMs) returns a `driver_summary`
  # one-row data.frame with columns:
  #   muscle, normality_violation_driver, homoscedasticity_violation_driver
  # produced by .summarize_violation_drivers() inside .run_diagnostics().
  #
  # We stack those rows here into a single CSV written to `output_dir`
  # (perMs/ for Q2, allMs/ for Q1). The filename embeds dataType and the
  # analysis mode so Q1 and Q2 runs against the same input don't collide.
  # Workers that errored out (per_muscle entry NULL) or that returned a
  # NULL driver_summary (diagnostics failed) contribute a row with NA
  # drivers so the muscle isn't silently missing from the roll-up.
  # ====================================================================
  driver_rows <- list()
  for (nm in names(per_muscle)) {
    r <- per_muscle[[nm]]
    if (!is.null(r) && !is.null(r$driver_summary)) {
      driver_rows[[nm]] <- r$driver_summary
    } else {
      driver_rows[[nm]] <- data.frame(
        muscle                            = nm,
        normality_violation_driver        = NA_character_,
        homoscedasticity_violation_driver = NA_character_,
        stringsAsFactors = FALSE
      )
    }
  }
  if (length(driver_rows) > 0L) {
    drivers_tbl <- do.call(rbind, driver_rows)
    rownames(drivers_tbl) <- NULL
    #the model tag is part of the dataType now, not needed anymore
    # mode_tag <- if (isTRUE(runModelPerMuscle)) "perMs" else "allMs"
    drivers_path <- file.path(
      output_dir,
      sprintf("r_violation_drivers_%s.csv", dataType))
    write.csv(drivers_tbl, drivers_path, row.names = FALSE)
    cat(sprintf(
      "\nWrote across-muscles violation-driver summary (%d row(s)) -> %s\n",
      nrow(drivers_tbl), drivers_path))
    flush.console()
  } else {
    cat("\nNo violation-driver rows to aggregate; skipping roll-up CSV.\n")
    flush.console()
  }

  # ----- final summary -----
  total_secs <- .elapsed(t_total)
  cat("\n")
  if (isTRUE(runModelPerMuscle)) {
    .banner(sprintf("ALL DONE in %s   (%d muscle(s))",
                    .fmt_dur(total_secs), length(muscle_cols)))
  } else {
    .banner(sprintf("ALL DONE in %s   (Q1 omnibus across %d muscle(s))",
                    .fmt_dur(total_secs), length(muscle_cols)))
  }
  
  #print out run time per muscle, first filter out any muscle results that are nan.
  finished <- per_muscle[!sapply(per_muscle, is.null)]
  if (length(finished) > 0) { #if there is any non-nan left, calculate avg run time per muscle, then print per muscle
    avg <- mean(sapply(finished, function(x) x$elapsed_secs))
    cat(sprintf("Average per fit: %s\n", .fmt_dur(avg)))
    cat("Elapsed:\n")
    for (nm in names(finished))
      cat(sprintf("  %-20s %s\n", nm,
                  .fmt_dur(finished[[nm]]$elapsed_secs)))
  }
  cat(sprintf("Finished at: %s\n",
              format(Sys.time(), "%Y-%m-%d %H:%M:%S")))
  flush.console() #print out everything that's in the buffer
  
  #if we want to return any values, can return this list.
  #here assign the return variables without printing them in the console (invisible fcn purpose)
  #here seems to use the implicit return where the last variable called is the one returned.
  invisible(list(
    dataType          = dataType,
    muscles           = muscle_cols,
    per_muscle        = per_muscle,
    total_secs        = total_secs,
    started_at        = t_total,
    use_parallel      = use_parallel,
    ncpus             = ncpus,
    runModelPerMuscle = runModelPerMuscle
  ))
}
