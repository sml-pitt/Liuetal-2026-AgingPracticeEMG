# Changes to the 2-way mixed ANOVA pipeline

## Goal
Speed up the specificity follow-ups (1.2, 1.3, 2.1, 2.2) without
affecting the main inferential stages (Q1 pooled, per-muscle 2-way).

## Behavior change summary

| Stage                            | Bootstrap (3-way) | Diagnostics | Sensitivity ladder + varPerCell | TOST bootstrap |
|----------------------------------|:-----------------:|:-----------:|:-------------------------------:|:--------------:|
| Q1 pooled in A                   | yes               | yes         | yes                             | n/a            |
| Per-muscle 2-way in A            | yes               | yes         | yes                             | n/a            |
| Follow-up 1.2 (pooled, A vs B)   | **no**            | **no**      | **no**                          | once per B     |
| Follow-up 1.3 (pooled, A vs C)   | **no**            | **no**      | **no**                          | once per C     |
| Follow-up 2.1 (per-muscle vs B)  | **no**            | **no**      | **no**                          | once per B/muscle |
| Follow-up 2.2 (per-muscle vs C)  | **no**            | **no**      | **no**                          | once per C/muscle |

Previously the per-term TOST loop called the same cluster bootstrap
on the comparator |terms| times and read one column of the eta^2_p
matrix each time. The new helper bootstraps the comparator once and
slices per term. This is mathematically identical to the old loop
(each bootstrap iteration already produces eta^2_p for every term in
the model fit) and saves a factor of |terms| in compute.

## Files

Replace these three files with the modified versions:

  run_pooled.R
  run_per_muscle.R
  run_2wayMixedAnova_pipeline.R

Place this new file next to the others:

  anova_helpers_addon_tost_multi.R

The pipeline source()s the addon file automatically. If you prefer,
you can paste the .tost_equivalence_multi_terms function body into
the existing anova_helpers.R and delete the addon file -- the
pipeline checks for the function and accepts either layout.

## New function signatures

run_pooled.R::.run_pooled() gained three TRUE-default flags:
  run_bootstrap, run_diagnostics, run_sensitivity

run_per_muscle.R::.run_per_muscle() gained the same three flags plus
a 'comparator_label' parameter (default "B") used only to clarify
TOST log lines and provenance when the comparator is C.

Existing call sites (Q1 pooled, per-muscle 2-way in A) do not pass
any of these new args and therefore use the TRUE defaults -- their
behavior is unchanged.

## Output-file changes

For the follow-up stages only:
  - r_followup_*_pooled_spec_boot_betas_<dataType>.csv  -- no longer written
  - r_followup_*_pooled_spec_boot_effects_<dataType>.csv -- no longer written
  - r_followup_*_spec_per_muscle_boot_betas_<dataType>_<muscle>.csv -- no longer written
  - r_followup_*_spec_per_muscle_boot_effects_<dataType>_<muscle>.csv -- no longer written
  - <per_muscle_dir>/sensitivity/... files for the spec-per-muscle stage
    are no longer written (the Q1 / per-muscle-2way sensitivity files
    in A are still written as before).
  - descriptive_followup_*.png and the violation-driver rows for
    follow-up stages are no longer written (driver_summary returns
    NULL for follow-ups; pipeline-level aggregation already tolerates
    NULL).

All other CSVs (observed betas, observed effects, perm p-values, the
TOST table, FDR aggregations, pipeline summary) are unchanged.

## What did NOT change

  - Q1 pooled in A: full bootstrap, full diagnostics, full sensitivity
  - Per-muscle 2-way in A: full bootstrap, full diagnostics, full sensitivity
  - The TOST decision rule: still upper 90% of bootstrap eta^2_p < SESOI
  - The bootstrap n_boot, the permutation n_perm, the FDR families,
    or any of the headline inferential decisions.
