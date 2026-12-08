# TODO (later): sub-task 3, review unused code

Status: **pinned, not started.** All existing code was copied into this repo
unchanged so the repo works first. After the repo is verified end-to-end, go
through the lists below and decide, item by item: keep, move to
`exploratory/`, or delete.

- U = no caller found on the paper path (removal candidate)
- I = internal/exploratory, not used for the paper

Source: refactor plan v2, section E (copied verbatim below). It was generated
from Code_NIRS_Automaticity@cceebe3. Line numbers refer to that version;
the refactor shifted a few lines in Step8_2, Step12 and Step15.


Method: I started from the scripts the paper needs (Steps 1, 2, 5_1, 5_2, 6, 8_2, 9, 10–13, 15–17 and R Step14).
I then followed every `emgAnalysis.*`/`utils.*` call down to individual methods inside the helper classes, and every R function call.
Unqualified calls inside a class were checked separately.
Status: **U** = no caller found (removal candidate). **I** = internal/exploratory, not used for the paper (keep in `exploratory/` or drop: your call).

### E1. Whole MATLAB files not reachable from the paper path
| File | Lines | Status | Note |
|---|---|---|---|
| `BatchEMGDataAnalysis.m` | 19 | U | |
| `PlotEMGTracesBATS.m` | 218 | U | other study |
| `PlotEMGTracesNirsProtocol.m` | 451 | U | |
| `computeEMGNormParameters.m` | 376 | U | superseded by labTools `appendEMGNormParameters` |
| `determineX1ReactTimeConstant.m` | 391 | I | justified the 2–5 stride window; only user of `utils.CalcStrides2SS_AltMtd` / `aiutils_fitExponentials` |
| `example_vifchange.m` | 100 | U | |
| `fixMissingEMG.m` | 203 | U | |
| `getBadMusclesManual.m`, `removeBadMusclesFromGroupDataManual.m`, `rmBadMscMtd.m` | 144/154/7 | U | manual Excel-based removal, not on the active path (`rmType='Norm'`) |
| `getNanStats.m` | 35 | U | |
| `plotKeyEpochTraces.m`, `plotKeyEpochTracesGrpOverlay.m` | 282/211 | U (Step7 only, if Step7 kept → I) | `plotKeyEpochTracesHeatmap.m` IS reached |
| `plotSensitivityAnalysis.m`, `plotSensitivityAnalysisBootMean.m`, `runSensitivityAnalysis.m` | 63/107/132 | U | only referenced in commented-out Step15 blocks |
| `quickFormatEpsc.m` | 9 | U | |
| `Step3_findStableNormalizationCond.m`, `Step4_findStableUnbiaseCond.m` | 860/653 | I | justification of TMFast/TMBase choices |
| `Step7_plotTraceOverTime.m` | 765 | I | qualitative |
| `Step8_1_createEmgNormExample.m` | 84 | I | |
| `Step18_AuxVar_calcPercentPreYInSS.m` | 170 | I | is its % cited in Limitations? |
| `Step19_exploratory_ReactContextVisual.m` | 61 | I | |
| `obsolete/` (all), `scratchPad/`, `temp_*.csv`, `Documentations/History/` | | U | |
| `+utils/`: `checkVIF`, `cosine_nan`, `vecnorm_nan`, `visualizeDistributions`, `lmeHelper`, `twoWayMixedAnova`, `prepDataForR`, `rmOutliersAndNansFromTbl`, `compare_distributions`, `plotScatterWith1Y`, `nirsVersion` | | U | only callers are in `obsolete/` |
| `+utils/CalcStrides2SS_AltMtd`, `aiutils_fitExponentials` | | I | via `determineX1ReactTimeConstant` |

The `+utils` functions actually needed are only **`autoStudyConst`, `setupSubIDs`, `plotViolinAndBox`, `ViolinandBoxplot`, `ttestWtAssumptionCheck`** (plus labTools `utils.normalityTestWithFig`).

### E2. Unused methods inside helper classes (no caller anywhere, qualified or not)
- `aiUtils` (67 methods): `fmtScientific`, `plotMainVsSensitivity`, `plotMusclePerLegTost`, `plotReactContextMuscles` (Step19 only), `stackTablesForWord`, `subset_fdr`, plus all `obsolete_*`: `cohens_d`, `ternary`, `perm_fwer`, `print_results_table`, `redblue`, `boxPlotByGroupVisits`, `getEffectSizes_fromR`, `getEMGNormStats_fromR`.
  Methods with only in-file unqualified calls (`bhFDR`, `drawSigBracket`, `drawTOSTRow`, `makeShades`, `plotEarlyLateBox`, `runPairedTest`, …) look like helpers called by used methods. **Keep.**
- `emgRegressionHelper`: `plotEmgNormFitExample` (Step8_1 only), `plotHistAndValByMs`, plus `obsolete_removeBadSridesInGroupData`, `obsolete_performFdr`, `obsolete_rmvOutlierPerMuscleVisitSub`, `obsolete_runRegressionNirs`, `obsolete_plotRegBetas`.
  `resolveMC`/`packTerms`/`readMC`/`assignRows` are nested helpers of `extractFdrFromR`. **Keep.**
- `aiFindBadMuscleHelper`: all 8 methods are used.

### E3. Unused sections inside used scripts
| Script | Section | Status |
|---|---|---|
| `Step5_1` | "Show examples" (L208–234) | I (bad-muscle example figures) |
| `Step6` | 1.3 time courses for 8 suffixes; Step 2 VIF figures; Step 3 R² time courses; Step 4 fit examples | I (you wanted VIF kept for internal use) |
| `Step8_2` | group-level fit examples (L35–120, which is why the 8.3 GB file is loaded); trailing scratch cells (L282–end) | I / U |
| `Step9` | `suffix` entries 3–4 (`coef_all_*`) are never plotted (`sfi = 1:2`) | U |
| `Step11` | 25 of the 29 exported suffixes are not used by R or Step15 (only `coef_lowvif_x1react/x2context`, `R2_lowvif`, `coef_all_x1/x2`, `VIF`, `R2` are needed); Step 2 R² plots | I (exporting extra is harmless, just slower) |
| `Step12` | suffix list beyond what R needs; Step 2 R² adaptation-vs-baseline | I |
| `Step15` | Step 1.5 / 3.3 commented-out TODO blocks; `for biased = 0%:1` scaffolding ("biased not supported"); Step 3 outlier ES-category comparison (keep if the text cites it) | U / I |
| `Step16` | the sections not used for Fig 1c (Q-F) | I |
| `Step5_2` | commented-out Step 4 | U |

### E4. R
| Item | Status |
|---|---|
| Not sourced by Step14: `utils.r`, `robustlmehelper.r`, `run_effectsize.R`, `make_pdp_combined.r`, `manualR2forGLMM.r`, `comp_gaussianVsAR1*.r`, `comp_gaussianVsT.r`, `comp_tVsRobust.r`, `diagnoseConverseGLMM.r`, `scratchpad_testEffectSize.r`, `obsolete*`, `*.png`, `heavy_0.38.196.tar` | U (model-selection exploration; could go to `RCode/exploratory/`) |
| `anova_helpers.R`: `.fdr_correct`, `.fdr_correct_pooled` (superseded by `run_multipleComparison.R`), `.tost_equivalence_in_B` (superseded by `.tost_equivalence_multi_terms`) | U |
| `run_2wayMixedAnova_pipeline.R` L185–195: sourcing of the now-merged `anova_helpers_addon_tost_multi.R` | U (dead, the file no longer exists) |
| `Step14` biased path (`useUnbiasedData = FALSE`) and the biased RefBase resolution | I (biased analysis "not supported anymore" in Step15) |
| `brunnermunzel` (optional `requireNamespace`) | keep; document it as optional |

