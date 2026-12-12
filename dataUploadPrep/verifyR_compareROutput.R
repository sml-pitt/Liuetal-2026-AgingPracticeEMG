# verifyR_compareROutput.R
# Compare every .csv in a reference ROutput folder with the same file in a
# newly generated ROutput folder.
#
#   Rscript verifyR_compareROutput.R <refROutput> <newROutput> <resultCsv> [observedOnly]
#
# observedOnly = TRUE compares only files that do not depend on the random
# number stream (observed betas/effect sizes); use it after a quick run with
# a small n_boot. Bootstrap (*boot*), permutation (*perm*), TOST, specificity
# contrasts and summary/multiple-comparison tables are then skipped.
# r_mc_* (multiple-comparison) files are always reported separately: they
# depend on which outcomes were corrected together.
#
# Result per file: IDENTICAL, NUMERIC_EQUAL (max relative diff <= 1e-8),
# DIFFERENT (with max abs / rel diff), MISSING_NEW, or READ_ERROR.

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3) stop("usage: Rscript verifyR_compareROutput.R <refROutput> <newROutput> <resultCsv> [observedOnly]")
ref_dir <- args[1]; new_dir <- args[2]; out_csv <- args[3]
observed_only <- length(args) >= 4 && toupper(args[4]) %in% c("TRUE", "T", "1")

files <- list.files(ref_dir, pattern = "\\.csv$", recursive = TRUE)
files <- files[!grepl("(^|/)history", files)]
is_random <- grepl("boot|perm|tost|_contrast_|pipeline_summary|violation_drivers|posthoc", files)
is_mc <- grepl("(^|/)r_mc_", files)
if (observed_only) files <- files[!is_random | is_mc]

res <- data.frame(file = files, kind = ifelse(grepl("(^|/)r_mc_", files), "multiple-comparison", "case"),
                  result = NA_character_, max_abs_diff = NA_real_, max_rel_diff = NA_real_,
                  stringsAsFactors = FALSE)
for (i in seq_along(files)) {
  a <- file.path(ref_dir, files[i]); b <- file.path(new_dir, files[i])
  if (!file.exists(b)) { res$result[i] <- "MISSING_NEW"; next }
  r <- tryCatch({
    A <- read.csv(a, stringsAsFactors = FALSE, check.names = FALSE)
    B <- read.csv(b, stringsAsFactors = FALSE, check.names = FALSE)
    if (identical(A, B)) {
      list("IDENTICAL", 0, 0)
    } else if (!identical(dim(A), dim(B)) || !identical(names(A), names(B))) {
      list("DIFFERENT (shape/columns)", NA, NA)
    } else {
      num <- vapply(A, is.numeric, TRUE) & vapply(B, is.numeric, TRUE)
      txt_same <- identical(A[!num], B[!num])
      x <- as.matrix(A[num]); y <- as.matrix(B[num])
      na_same <- identical(is.na(x), is.na(y))
      d <- abs(x - y); rel <- d / pmax(abs(x), abs(y), 1e-12)
      mad <- suppressWarnings(max(d, na.rm = TRUE)); mrd <- suppressWarnings(max(rel, na.rm = TRUE))
      if (!is.finite(mad)) mad <- 0
      if (!is.finite(mrd)) mrd <- 0
      ok <- txt_same && na_same && mrd <= 1e-8
      list(if (ok) "NUMERIC_EQUAL" else "DIFFERENT", mad, mrd)
    }
  }, error = function(e) list(paste("READ_ERROR:", conditionMessage(e)), NA, NA))
  res$result[i] <- r[[1]]; res$max_abs_diff[i] <- r[[2]]; res$max_rel_diff[i] <- r[[3]]
}
write.csv(res, out_csv, row.names = FALSE)
cat(sprintf("\nCompared %d file(s): %s vs %s\n", nrow(res), new_dir, ref_dir))
print(table(res$kind, sub(" .*|:.*", "", res$result)))
bad <- res[!res$result %in% c("IDENTICAL", "NUMERIC_EQUAL") & res$kind == "case", ]
if (nrow(bad)) { cat("\nNot equal (case files):\n"); print(bad, row.names = FALSE) }
cat(sprintf("\nFull table: %s\n", out_csv))
