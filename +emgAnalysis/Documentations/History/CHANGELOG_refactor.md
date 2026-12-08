# Analysis pipeline refactor — changelog

Implements the remaining changes in `analysis_pipeline_change_plan.md` (plan
steps 2–5). The design decisions in the plan were taken as authoritative and
implemented exactly; nothing was re-litigated.

## ⚠️ READ FIRST — verification you must do (no R was run)

There is **no R runtime in the environment these edits were made in**, so none
of this was executed, parse-checked by R, or run against your data. I verified
structure by other means (bracket/string-aware lexer, cross-file filename and
symbol contract checks, orphan-reference scans), but **R-level correctness is
unverified.** Before trusting any numbers:

1. **Re-run your step-1 smoke test** on a small case end-to-end (FIT then MC).
2. **`.perm_condition_specificity` (new, `anova_helpers.R`)** — the directional
   statistic `T = |delta_A| − |delta_X|`, the Freedman-Lane residual
   sign-flip null, and the one-tailed p. Confirm on real data that the null is
   built off the reduced model that drops **only** the target term, and that
   `n_perm_eff` and `p_onetailed` look sane (e.g. p never 0, monotone with T).
3. **Treatment-contrast coefficient names** — `delta` reconstruction assumes
   `lmer` emits level-suffixed coefficients (`group2:visit2`,
   `group2:visit2:conditionB`, …). If your factor coding/labels differ, the
   `grep`-based selection of the `group`/`visit`/`group:visit` betas will miss
   and `.delta_from_fixef` will return `NA`. Print the `fixef()` names once and
   confirm the regexes (`^group[^:]*$`, `^visit[^:]*$`,
   `^group[^:]*:visit[^:]*$`) match exactly the rows you intend.
4. **D8 Term-naming mismatch (handled, but verify)** — within-X betas come from
   `.extract_betas_robust` (level-suffixed names → matched by regex) while
   within-X effects come from `.effects_via_effectsize` (bare ANOVA labels
   `group`/`visit`/`group:visit` → matched by fixed set). Confirm both writers
   produce non-empty rows for a real fit; a silent empty join here is the most
   likely place for a wrong-but-not-erroring result.
5. **Per-muscle runtime** — `.run_per_muscle_spec` does roughly
   `n_muscles × 3 targets × n_perm` `lmer` refits. Budget accordingly before a
   full run.

## What changed, by file

### `anova_helpers.R` (2686 → 3192 lines)
New helpers (all additive):
- `.assert_2x2_design(d, label)` — asserts `group`/`visit` are 2-level (does
  **not** constrain `condition`).
- `.delta_from_fixef(b, target_term, comparator)` — discovers g/v labels by
  grep, returns scalar `T`, `NA` if any required coefficient is absent. **(D-spec stat)**
- `.perm_condition_specificity(...)` — Freedman-Lane residual-permutation null
  for the directional specificity statistic; returns a long data frame
  `Term, comparator, T_obs, p_onetailed, n_perm_eff`. **(Steps 2/4/6/8 core)**
- `.read_spec_contrast(path)` (`check.names = FALSE`) and
  `.spec_family_tbl(df, gate, family_label)` — dual BH (`p_fdr_bh` over gated
  cells only, `p_fdr_bh_all` over all fitted cells). **(Decision 2)**
- Inside `.run_multiple_comparison`: a specificity MC section that builds the
  pooled and per-muscle spec tables and adds them to the written set and the
  invisible return; the "tables written" count is now computed dynamically.
- Header doc updated to list all 9 MC output tables and the dual-BH/hierarchy
  semantics of the 4 spec tables.

### `run_2wayMixedAnova_pipeline.R` (1331 → 1267 lines)
- Header `ANALYSIS FLOW`/`OUTPUTS` rewritten for the two-stage FIT/MC design,
  new filenames, unconditional specificity, and the D8 file-attribution note.
- `.stack_ABC(long_A, comparator_longs, levelA="A")` added (single 3-level
  model so `delta_A` is estimated **once** and shared across A>B and A>C). **(D-stack)**
- `.run_pooled_spec_for_comparator` → **`.run_pooled_spec`** and
  `.run_per_muscle_spec_for_comparator` → **`.run_per_muscle_spec`**: each now
  fits ONE 3-level model, calls `.perm_condition_specificity` over all present
  targets × comparators, relevels+refits-observed for D8, and keeps a
  per-comparator TOST as exploratory equivalence support. **(D2/D3/D8)**
- Specificity now runs **unconditionally** (the FDR/significance gate was
  removed from FIT); the interaction-first hierarchy is applied only in MC via
  `passedGate`.
- Removed the in-FIT pooled and per-muscle FDR/hierarchy blocks and their
  `r_*_perm_fdr_*.csv` writes; FIT now persists raw per-term permutation p's
  only (what MC reads).
- Driver aggregation (§6): dropped the two spec-driver loops (collapsed spec
  fns make no `.run_pooled`/`.run_per_muscle` call, so they emit no
  `driver_summary`); kept the Q1 and per-muscle-2way driver blocks.
- Pipeline summary (§7) rewritten to **raw-only** columns; final banner no
  longer references a removed "primary path" and instead points to STAGE MC.

> **Deviation from the plan, noted explicitly:** the D8 within-X writers live
> in the collapsed pipeline functions rather than in `run_pooled.R` /
> `run_per_muscle.R` as the plan’s file-attribution suggested. This keeps the
> single-fit/relevel logic in one place; the output filenames are unchanged.

### `run_multipleComparison.R` (84 → 94 lines)
- Comments only: documents that STAGE MC now also reads the spec-contrast CSVs
  and writes the 4 specificity tables (the driver call is unchanged — spec
  handling is internal to `.run_multiple_comparison`).

### Unchanged but included for a coherent drop-in set
`run_pooled.R`, `run_per_muscle.R`, `logR2wayMixedAnovaOutput.r`. The generic
workers still write `r_<tag>_perm_<dt>[_<muscle>].csv` exactly as MC expects.
Per the step-1 design, STAGE MC remains a **separate re-runnable script**, so
`logR2wayMixedAnovaOutput.r` was intentionally left without an after-loop MC
call (this differs from one plan note that wanted MC called in-loop).

## Cross-file contract (checked structurally)
- Pooled spec written `r_followup_1_pooled_spec_contrast_<dt>.csv` ↔ MC reads
  the same name.
- Per-muscle spec written `r_followup_2_spec_contrast_<dt>_<muscle>.csv` ↔ MC
  glob `^r_followup_2_spec_contrast_<dt>_(.+)\.csv$`.
- Spec columns `Term, comparator, T_obs, p_onetailed, n_perm_eff`; MC corrects
  `p_onetailed` for spec families and `p_primary` only for main Q1/Q2.
- D8 (`*_within_betas_*`, `*_within_effects_*`) and TOST files are terminal
  researcher outputs and are deliberately **not** read by MC.

## Out of scope
HTML documentation regeneration (last bullet of plan step 5) — the source
document was not provided.
