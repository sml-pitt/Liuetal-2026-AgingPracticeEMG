# Code-Change Plan — aligning the pipeline with `analysis_pipeline.txt`

Status: **proposal for review**. Nothing is implemented yet. This plan was derived
from a verified read of the current code (`logR2wayMixedAnovaOutput.r`,
`run_2wayMixedAnova_pipeline.R`, `run_pooled.R`, `run_per_muscle.R`, `anova_helpers.R`)
and an adversarial review. Line numbers refer to the files as they stand today.

The 3 outcome measures: **emgnorm** (magnitude), **coef_lowvif_x1react** (reactive
direction), **coef_lowvif_x2context** (contextual direction). The other 6 cases in
`dataToComputeList` (R2*, coef_all_*, coef_x2only, cos_y) are sensitivity/auxiliary
(B=C=NULL) and are **excluded** from cross-outcome correction.

---

## The one architectural idea everything hangs on

Today the pipeline runs **once per outcome** in an independent loop; the 3 outcomes are
never in memory together, so no cross-outcome correction is possible, and FDR + gating
are baked into the per-outcome fit. We split it into two stages:

- **STAGE FIT** (expensive, run once per outcome): fit every model, persist **raw**
  per-term permutation p-values + bootstrapped betas/effect-sizes + observed betas/effect-sizes to disk. **No FDR, no
  FDR-dependent gating.** Specificity models are fit **unconditionally** (the gate can't
  be known until cross-outcome FDR exists).
- **STAGE MC** (cheap, re-runnable, reads all 3 outcomes' raw files): apply BH per the
  plan's cross-outcome families, apply sequential gating, emit **4 aggregated tables**
  each with a `passedGate` column. Change your mind on correction → re-run STAGE MC
  only, no refitting. *(This is exactly D7's ask.)*

For the **main questions** (Q1, Q2) the raw store already exists on disk
(`r_q1_pooled_perm_<dataType>.csv`, `r_per_muscle_2way_perm_<dataType>_<muscle>.csv`),
so the FIT change is purely **subtractive** (delete the in-fit FDR blocks). For
**specificity** the FIT change is **additive** (new model + new statistic) — the harder half.

---

## Discrepancy-by-discrepancy

### Cluster A — cross-outcome correction + decoupling (D1, D4, D5, D6, D7) · `[Structural]`

| D | File | Change |
|---|------|--------|
| D1,D4,D5 | `run_2wayMixedAnova_pipeline.R` | **Delete** the in-fit pooled FDR+hierarchy block (lines 889–942) and per-muscle FDR+hierarchy block (999–1058). Keep the `.run_pooled`/`.run_per_muscle` calls that write the raw perm CSVs. |
| D6 | `run_2wayMixedAnova_pipeline.R` | **Remove the gate** on specificity fits (pooled `if (length(pooled_followup_terms)>0L)` at 1076; per-muscle `muscles_with_followup` intersection at 416–426) so spec models fit unconditionally over the full candidate term set and the full common-muscle set. |
| D6 | `run_2wayMixedAnova_pipeline.R` | **Delete** the within-outcome spec FDR write (524–536). |
| D1,D4,D5,D6,D7 | `anova_helpers.R` | **Add** `.run_multiple_comparison()` (STAGE MC core): reads raw `p_primary`/`p_onetailed` across outcomes with `read.csv(check.names=FALSE)`, builds the cross-outcome families, applies sequential gating, writes 4 tables. Reuses `.fdr_family` (2158–2163). Does **not** touch the dead `.fdr_correct`/`.fdr_correct_pooled`. |
| D1,D4,D5,D6,D7 | **NEW** `run_multipleComparison.R` | Thin driver: resolves the 3 outcomes' `out_dir`s via `resolve_case_paths()`, calls `.run_multiple_comparison()`, writes the 4 tables to a shared `crossOutcome_MC/` dir under the Adaptation parent. |
| D1,D4,D5,D6,D7 | `logR2wayMixedAnovaOutput.r` | **Add** an MC driver call after the per-outcome loop (after line 455), with its own top-level sink. |
| D1,D5,D6 | `run_2wayMixedAnova_pipeline.R` | **Reduce** the per-outcome `results` container (833–847) and `r_pipeline_summary_<dataType>.csv` (1251–1313) to **raw-only** columns — their FDR/followup columns become meaningless once gating moves to MC; the cross-outcome summary lives in `r_mc_summary.csv`. |

**The 4 tables** (each gains `passedGate`; cross-outcome rows gain an `outcome` column):
1. `r_mc_main_interaction.csv` — Q1/Q2 interaction, family = 3 outcomes (× n_muscles for Q2). `passedGate=TRUE` (top of hierarchy).
2. `r_mc_main_effects.csv` — group, visit. `passedGate = interaction NOT significant` for that outcome[/muscle].
3. `r_mc_spec_interaction.csv` — A>B and A>C interaction specificity, **separate families per comparator**. `passedGate = interaction significant`. Carries **both** `p_fdr_bh` (gated cells only) and `p_fdr_bh_all` (all fitted cells) per decision 2.
4. `r_mc_main_effect_spec.csv` — group-vs-B, group-vs-C, visit-vs-B, visit-vs-C (four families). `passedGate = that main effect significant AND interaction not significant`. Also carries `p_fdr_bh` + `p_fdr_bh_all`.

### Cluster B — specificity methodology (D2, D3) · `[Structural]`

| D | File | Change |
|---|------|--------|
| D3 | `run_2wayMixedAnova_pipeline.R` | **Add** `.stack_ABC()` beside `.stack_AB` (242–248): stacks A + present comparators into one factor, ref=A. Yields 2 levels (A,B) for emgnorm, 3 levels (A,B,C) for coef. Replace the two independent stacks at 808–812 with one `long_ABC_pooled`. |
| D3 | `run_2wayMixedAnova_pipeline.R` | **Collapse** `.run_pooled_spec_for_comparator` (266–385) and `.run_per_muscle_spec_for_comparator` (402–581) into single-fit functions that fit **one** 3-level model. delta_A is then **shared** across A>B and A>C. Per-muscle set becomes A∩B∩C. |
| D2 | `anova_helpers.R` | **Add** `.perm_condition_specificity()`: reuses the FL machinery of `.perm_freedman_lane_3way` but the extracted statistic is the directional contrast **T = \|delta_A\| − \|delta_X\|** (one-tailed), not the omnibus F. |
| D2 | `anova_helpers.R` | **Add** `.delta_from_fixef()`: builds delta from the **level-suffixed** betas verified to exist: `delta_A = b[group2:visit2]`; `delta_X = b[group2:visit2] + b[group2:visit2:conditionX]`. Main-effect analogs: `session_X = b[visit2] + b[visit2:conditionX]`, `group_X = b[group2] + b[group2:conditionX]`. Each is a **scalar** (2×2 design), so `|·|` is `abs()`. |
| D2 | `anova_helpers.R` | **Add** a `stopifnot(nlevels(group)==2, nlevels(visit)==2)` guard so the scalar-`abs()` assumption fails loudly if the design ever changes (condition level count is *not* asserted). |
| D2 | `run_pooled.R` / `run_per_muscle.R` | Route the 3-way spec perm through `.perm_condition_specificity` (per-muscle: replaces `aovperm`, which only yields a 2-df omnibus row). Keep the existing F-based 3-way path for any non-spec use. |

> **Note (verified empirically):** the plan's pseudonyms `visit:grp:conditionB` are not the
> literal R names — treatment contrasts append the level label (`group2:visit2:conditionB`).
> `delta_X` **adds** delta_A; the bare `conditionX` coefficient is the *difference* from A, not B's effect.

### Satellite — D8 (observed within-B / within-C beta + ES + p) · `[Local]`

| D | File | Change |
|---|------|--------|
| D8 | workers | For each present comparator X, `relevel(condition, ref=X)` and refit once (observed only); the `group:visit` row of `.extract_obs_tables()` gives the within-X interaction **beta + Wald CI + observed Satterthwaite p + η²p/ω²/Cohen's f**. Main-effect analogs read the `visit`/`group` rows. **No permutation** for these cells (decision 4). |
| D8 | `run_pooled.R` / `run_per_muscle.R` | **Add** `outpath()` kinds + writers: `spec_within_betas` (incl. observed `p_value`), `spec_within_effects`, `spec_contrast` (directional `p_onetailed`, with a `comparator` B/C column). |

**New D8 files:** `r_followup_1_pooled_spec_within_betas_<dataType>.csv`,
`..._within_effects_<dataType>.csv`, `r_followup_1_pooled_spec_contrast_<dataType>.csv`,
and per-muscle analogs under `perMs/`.

### D-check — D8 effect-size CI

Already matches the plan (spec stages skip the bootstrap; observed-only). No change needed beyond adding the missing observed outputs above.

---

## Resolving the blocker the review found

The two clusters initially defined **incompatible specificity stores**: Cluster A's MC read
per-stage files keyed by the *omnibus* condition-interaction term (`p_primary`, a two-tailed
F p); Cluster B *deletes* those and produces a *directional* `T` statistic in a new
`p_onetailed` column. If MC read `p_primary` it would silently BH-correct the wrong
(two-tailed, omnibus) statistic.

**Unified contract (resolution):** specificity has exactly one statistic per
`(outcome[, muscle], comparator, target_term)` — the directional `p_onetailed` in the
`*_spec_contrast_*.csv` file. STAGE MC reads `p_onetailed` for spec families (and `p_primary`
only for the main Q1/Q2 families). Single-stage tags (`followup_1`, `followup_2`) replace the
`1_2`/`1_3`/`2_1`/`2_2` stage suffixes; comparator is an **internal column**, not a filename suffix.

---

## Recommended implementation order (pipeline keeps running at every step)

0. **Decisions** (below) — ratify before coding; they change numbers.
1. **MC for main questions only** — add `.run_multiple_comparison` + driver reading the
   *existing* raw Q1/Q2 perm CSVs. Emit tables 1 & 2. Zero FIT changes; fully testable.
   **✅ DONE** — `.read_perm_primary` + `.run_multiple_comparison` added to `anova_helpers.R`
   (FDR section); new driver `run_multipleComparison.R`. Both parse; synthetic smoke test
   passes (cross-outcome BH, sequential gating, per-muscle family, decoy-file exclusion, all
   5 tables). Run with `source("run_multipleComparison.R")` after a real FIT run exists. Tables
   land in `<Adaptation-parent>/crossOutcome_MC/`.
2. **Cluster B spec statistic, gate still ON** — `.stack_ABC`, single 3-level fits,
   `.perm_condition_specificity`, `.delta_from_fixef`, guard, new spec CSVs. Validate the
   directional T on real data while the pipeline still functions. Also supports if file B is not provided, go back to simple 2 condition comparison with A vs C only. If C is not provided, compare A vs B only.
3. **Remove the spec gate (D6)** — fit spec unconditionally; stop writing within-outcome spec FDR.
4. **Point MC at the spec contract** — read `p_onetailed`, emit tables 3 & 4 with `passedGate`.
5. **Subtractive + rename (atomic, last)** — delete the in-fit FDR/hierarchy blocks
   (889–942, 999–1058); reduce the per-outcome summary to raw-only; rename `followup_1_2/1_3`
   → `followup_1` etc.; **regenerate `analysis_pipeline_documentation.html`** (it documents
   filenames this refactor changes).

---

## Decisions (RESOLVED with the user)

1. **Permutation null for specificity → Freedman–Lane residual permutation** (only) on the
   term-dropping reduced model, with the extracted statistic swapped from F to the directional
   `T = |δ_A| − |δ_X|`. *Confirmed after review.*
   **Rationale:** FL-residual constructs exactly the null this question asks about — "the
   group×visit interaction is the **same size across conditions**" (δ_A = δ_X) — because its
   reduced model keeps the condition main effect, condition×group, and condition×visit terms in
   and removes only the three-way term. The literal "permute condition labels within subject"
   wording instead tests the broader null "condition is **completely irrelevant**," so a known
   condition **main effect** (EMG level differs by epoch) would by itself make that null false
   for a reason unrelated to the interaction → inflated specificity hits. FL-residual is also
   valid (a) without assuming B/C are flat — which is what the specificity test is *checking*,
   so assuming it would be circular — and (b) under the per-muscle imbalance that breaks the
   main-effect-vs-interaction orthogonality. The deviation from the literal wording is
   intentional and will be noted in the code. (Label-shuffle sensitivity column declined.)

2. **Specificity BH family → report BOTH.** Emit `p_fdr_bh` = BH **within gated cells only**
   (interaction significant — matches the hierarchy) AND a new column `p_fdr_bh_all` = BH over
   **all fitted cells**. Fit everything once (re-runnability); both corrections are read off the
   same persisted raw p's. Applies to the specificity tables (3 & 4) and their per-muscle analogs.

3. **Main-effect family → always all 3 outcomes** (fixed size 3; gating only sets `passedGate`).

4. **D8 within-X quantities → permutation only for condition-interaction effects.**
   - Permuted (directional `T`) p-value is computed **only** for the *condition-interaction*
     contrasts: `group:visit:condition` (Step 2/6) and `group:condition` / `visit:condition`
     (Step 4/8) — via `.perm_condition_specificity`.
   - The within-B / within-C reconstructed effects (within-X group×visit interaction, and the
     within-X group / visit main effects) are reported as **observed beta + effect size +
     observed-model p-value** read off the releveled 3-level fit (`summary()` Satterthwaite p).
     **No permutation, no reduced-model refit** — this avoids the marginality problem and drops
     the extra within-X permutation loop the review had flagged.

### Consequences of decision 4 (simplifications vs the earlier draft)

- D8 needs **no** extra FL permutation loop; the within-X cells come for free from the same
  releveled observed fits used for their betas/effect sizes. Runtime concern removed.
- The `spec_within_betas` / `spec_within_effects` outputs gain an observed `p_value` column
  (Satterthwaite, from `.extract_betas_robust`'s existing `p_value`) — no new inference machinery.
- `.perm_condition_specificity` scope is unchanged: it still produces the directional
  `p_onetailed` for the condition-interaction contrasts, which STAGE MC corrects.
