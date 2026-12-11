# Liuetal-2026-AgingPracticeEMG

Analysis code for Liu et al. (2026): muscle activity (EMG) during split-belt
walking adaptation in younger (YA, n = 21) and older adults (OA, n = 21),
before and after practice. Each participant's EMG response is decomposed per
stride into a **reactive** component (x1, regressor = early-adaptation
pattern, before practice) and a **contextual** component (x2, regressor =
steady-state adaptation pattern, after practice). The resulting regression
coefficients (betas) and the EMG magnitude (‖EMG‖) are compared between age
groups and sessions with 2-way mixed ANOVAs in R.

This repository contains:
- the MATLAB code (`+emgAnalysis`, `+utils`) and R code (`+emgAnalysis/RCode`);
- one entry point, `main_reproducePaper.m`, with one section per figure or table.

The data are in a separate data repository (see [Data](#data)).



# Requirements

- **MATLAB** R2023a or later (uses `combinations`), with the Statistics and
  Machine Learning Toolbox (`ranksum`, `ttest2`, ...).
- **labTools** (https://github.com/Shuqi-Liu/labTools) at
  commit `d00eff3fa63f9c139e297ec85bbbe4c1c73e8cf9`. The code uses the classes
  `adaptationData`, `groupAdaptationData` and `subjectData`, and the functions
  `getEarlyLateData_v2`, `PlotHelper` and `utils.normalityTestWithFig`.
  <!-- TODO(release): re-pin labTools to the final commit (after merging the local PlotHelper changes) and update this line. -->
- **R** ≥ 4.3 (tested with 4.5.1), with packages nlme, lme4, lmerTest,
  effectsize, boot, permuco, scales and jsonlite; brunnermunzel is optional.
  `parallel` multicore is used on macOS/Linux.
- **Hardware**: ≥ 32 GB RAM for the sections that load the 8.3 GB regression file.



# Steps to reproduce every figure and table

1. **Get the software** (see [Requirements](#requirements)): MATLAB, R and the
   required packages, and labTools at the pinned commit.
2. **Download the data repository** to any folder, e.g. `/data/AgingPracticeEMG`.
- File size expected: xx,
- RAM required on the machine to load these files and run the code successfully: xxx
4. **Configure paths**: copy `config/paths.template.json` to
   `config/paths.json` and set the following fields.
   ```json
   {
     "layout": "portable",
     "dataRoot": "/data/AgingPracticeEMG",
     "outputRoot": "",
     "labToolsRoot": "/path/to/labTools",
     "rscript": "Rscript"
   }
   ```
   - `outputRoot` is where results are written. Leave it empty for `<repo>/results`.
   - The downloaded data are never modified.
   - `rscript` is the full path to Rscript if it is not on your `PATH`
     (e.g. `C:\\Program Files\\R\\R-4.5.1\\bin\\Rscript.exe`).
   - `layout` by default use `portable`, unless you are an authorized user with server and raw data acess and want to re-process (re-normalized, re-bias, redo bad muscle removal), set to `legacy`
5. **Run** `main_reproducePaper.m` in MATLAB, either whole or section by section.
   Section 0 must run first. Figures and tables are written next to the
   analysis results, and the last section copies each display element into
   `<outputRoot>/PaperFigures/<Element>/` and `<outputRoot>/PaperTables/<Element>/`.
   - By default the code takes the published data that includes fitted regression coefficients of the EMG (from 1st stage model), and fitted 2nd stage linear mixed effect model from R with bootstrapped CI and permuted p-values. Then the code simply plots the results and generate the table in proper format.
    - Run time estimate: 
   - The user can choose to re-fit the 1st stage EMG linear regression equation by setting 'doRecomputeBetas = true' and then run main_reproducePaper.m.
     - Runtime hers is roughly ~xx and the required storage to save the data is ~
   - Then user can also choose to re-fit the 2nd stage LME to estimate age and session effect from R by setting 'doRunR = true' and then run main_reproducePaper.m
     - The estimated R time here can be several hours because the main outcomes are estimated with 5000 bootstrap/permutation iterations in R.





## Dictionary to see what code generates each display element and where is the output saved? 

| Element | Section in `main_reproducePaper.m` | Script | Output file(s) (under `<outputRoot>/NormByTMFast/`) |
|---|---|---|---|
| Table 1 | Table 1 | `table1_demographics.m` | `../PaperTables/Table1/Table1_demographics.csv` |
| Fig 1b | Figure 1b | `Step8_2_createRegExample` (raw-trace section) | `RmBiasTMBase/fitExample/fitExample_AUC06Pre*` |
| Fig 1c | Figure 1c | `Step16_exploratory_compRegressorsBtwGroups` (Step 1.2) | `RmBiasTMBase/traceOverTime/regressionTerms/regressorBtwGrpStats/` |
| Fig 2a, 3a | Figures 2a, 3a, S8 | `Step9_createRegNormAdaTimecourse` | `RmBiasTMBase/regbeta/react_context_lowvif/early142vsLast40TimeCourse_Adapt_wtStatsStrides_6_30/` |
| Fig S8 | Figures 2a, 3a, S8 | `Step9_createRegNormAdaTimecourse` | `RmBiasTMBase/emgnorm/timecourse_adaptOnly/early142vsLast40TimeCourse_Adapt_wtStatsStrides_6_30/` |
| Fig 2b, S1 | Figures 2b-c … | `Step15_mainAnalysis_2wayMixedAnova` | `anova_RmBiasTMBase_Adaptation6_30/regbeta/coef_lowvif_x1react/anova2wayMixed/rawdata_and_effSize_coef_lowvif_x1react.*` |
| Fig 2c, 4a, 5a | 〃 | 〃 | `…/coef_lowvif_x1react/anova2wayMixed/effectsize_observed_and_boot_coef_lowvif_x1react.*` |
| Fig S2 | 〃 | 〃 | `…/coef_lowvif_x1react/anova2wayMixed/followup_rawdata_and_effSize_and_tost_coef_lowvif_x1react_*` |
| Fig 3b, S3 | 〃 | 〃 | `…/regbeta/coef_lowvif_x2context/anova2wayMixed/rawdata_and_effSize_coef_lowvif_x2context.*` |
| Fig 3c, 4b, 5b | 〃 | 〃 | `…/coef_lowvif_x2context/anova2wayMixed/effectsize_observed_and_boot_coef_lowvif_x2context.*` |
| Fig S4 | 〃 | 〃 | `…/coef_lowvif_x2context/anova2wayMixed/followup_rawdata_and_effSize_and_tost_coef_lowvif_x2context_*` |
| Fig S5 | 〃 | 〃 | `…/emgnorm/anova2wayMixed/effectsize_observed_and_boot_emgnorm*` |
| Fig S6 | 〃 | 〃 | `…/emgnorm/anova2wayMixed/rawdata_and_effSize_emgnorm*` |
| Fig S7 | 〃 | 〃 | `…/regbeta/R2_lowvif/anova2wayMixed/` |
| Table 2 | 〃 | 〃 | `…/coef_lowvif_x1react/ResultGeneratedData/anova2wayMixedResult_coef_lowvif_x1react_Unbiased.csv` |
| Table 3 | 〃 | 〃 | `…/coef_lowvif_x2context/ResultGeneratedData/anova2wayMixedResult_coef_lowvif_x2context_Unbiased.csv` |
| Table S1 | 〃 | 〃 | `specificy_pvalue_coef_lowvif_x{1react,2context}_Unbiased.csv`, also saved the same location as '*_fullPrecision' without rounding |
| Table S2 | 〃 | 〃 | `…/emgnorm/ResultGeneratedData/anova2wayMixedResult_emgnorm_Unbiased.csv`, also saved the same location as '*_fullPrecision' without rounding |
| Table S3 | 〃 | 〃 | `…/emgnorm/ResultGeneratedData/specificy_pvalue_emgnorm_Unbiased.csv`, also saved the same location as '*_fullPrecision' without rounding |
| Outlier sensitivity (text) | `Step15_mainAnalysis_2wayMixedAnova` | file `Step15`, section "Step 3" (original vs outlier-removed data) | printed to the Step15 log |
| Table S4 | Table S4 | `Step17_AuxVar_checkNumSampleNan` | `anova_RmBiasTMBase_Adaptation6_30/sampleSize/*.csv` , also saved the same location as '*_fullPrecision' without rounding|




## Data

The data repository mirrors the analysis folder tree. Point `dataRoot` at
its root; the folder name does not matter.

```
<dataRoot>/
├── NormByTMFast/
│   ├── RmBiasTMBase/
│   │   └── groupAdaptData_normedBy_TMFast_RmdBadMsBy_threeSD_BiasedAndUnbiased_TMBase_regbeta.mat   [Fig 1c, 2a, 3a, S8; recompute R inputs]  (8.3 GB)
│   ├── anova_RmBiasTMBase_Adaptation6_30/                    [Figs 2–5, S1–S7; Tables 2, 3, S1–S4]
│   │   ├── emgnorm/ResultGeneratedData/{Data_*.mat|csv, RInput/, ROutput/}
│   │   ├── emgnorm_outlierRmd/ResultGeneratedData/{…}
│   │   └── regbeta/{coef_lowvif_x1react, coef_lowvif_x2context, R2_lowvif,
│   │                coef_lowvif_x1react_outlierRmd, coef_lowvif_x2context_outlierRmd,
│   │                coef_all_x1react, coef_all_x2context}/ResultGeneratedData/{…}
│   └── RefBaseForSensisitivity/anova_RmBiasTMBase_RefBase-44_-5/      [specificity follow-ups]
│       ├── emgnorm/ResultGeneratedData/{Data_*, RInput/}
│       └── regbeta/{coef_lowvif_x1react, coef_lowvif_x2context, R2_lowvif}/ResultGeneratedData/{Data_*, RInput/}
├── AUC06/V01/AUC06V01.mat, AUC06/V03/AUC06V03.mat            [Fig 1b]
├── Demographics/demographics.mat                             [Table 1]
└── ParamsForGroupPlot/                                       [recompute only]
    ├── YA/{V01,V02,V03}/GroupV0x_Reduced_emg_kin_noDatlog.mat
    └── OA/{V02,V03,V04}/GroupV0x_Reduced_emg_kin_noDatlog.mat
```

- Visits: YA V01–V03 and OA V02–V04 are the Pre, practice and Post sessions.
- `RefBaseForSensisitivity` keeps its historical spelling so that the layout
  matches the original analysis tree.



## Path configuration (`config/paths.json`)

All file locations go through `+emgAnalysis/+io`. `getPaths` reads
`config/paths.json`, and that file is shared by MATLAB and R.

| Field | Meaning |
|---|---|
| `layout` | `portable` (downloaded data) or `legacy` (Sensorimotor Learning Lab server; this is the default when `paths.json` is missing) |
| `dataRoot` | portable: root of the data repository (read-only) |
| `outputRoot` | portable: where results are written (default `<repo>/results`) |
| `labToolsRoot` | labTools folder, added to the path by `setup_paths.m` |
| `rscript` | Rscript executable used by `main_reproducePaper.m` |
| `legacyServerRoot` | legacy: server mount. Default `/Volumes/Research` on macOS and `X:` on Windows, set by `windowsServer` / `macServer` in `+emgAnalysis/+io/getPaths.m`. Also used by `setupDataPath.m`. Changes to either file are picked up automatically, no MATLAB restart needed |
| `rLocalMirror` | legacy: local folder R works in (default `~/Downloads/EMGV5local`) |

In the **legacy** layout the code reads and writes the lab server tree in
place, exactly as before the refactor. R could not read reliably from the
server, so it works on a local mirror instead:
- `emgAnalysis.io.syncForR('push')` copies the `RInput/` folders to the mirror;
- `emgAnalysis.io.syncForR('pull', outcomes)` copies `ROutput/` back. Any
  existing server `ROutput/` is first renamed to `ROutput_backup_<time>`.

`main_reproducePaper.m` makes both copies automatically.

Each step script can still be run on its own (open it and press Run). The
main file runs every script through `emgAnalysis.io.runStep`, which gives
each script a clean workspace. This matters because some scripts reuse
data already in the workspace and remove the bias in place.

---
<details open>
<summary>  If you want to refit the stage 1 and stage 2 model: </summary>

The data repository ships the final results that are ready for plotting as well as pre-processed EMG to refit the 2 stage models.
The default main_reproducePaper.m does not refit any regression. 

To recompute the whole chain from the
pre-processed EMG group files (`ParamsForGroupPlot/`), set both switches in
Section 0 of `main_reproducePaper.m` and run it. Recomputed files are written under `outputRoot` and take precedence over
the downloaded copies, which stay untouched. 

```matlab
doRecomputeBetas  = true;   % Step5_1 + Step6
doRecomputeRInput = true;   % Step10-13
doRunR            = true;   % R Step14 (all three passes)

```

## Recompute the 1st stage's regression betas from pre-processed EMG

### What additional steps are run in this setting: 

| # | Script | What it does | Writes |
|---|---|---|---|
| 1 | `Step5_1_createBadMsRemovedDataAndPlotNorms` | Removes bad muscles. Data of a muscle are set to NaN where its ‖EMG‖ falls outside 3 SD (method `rmOutlierMtd.threeSD`, see the script header). | `NormByTMFast/biasedData/groupAdaptData_RmdBadMs_threeSD_basedOnNorm.mat` |
| 2 | `Step6_createRegBetaAndPlotTimecourse` | Removes the treadmill-baseline bias (mean TMBase EMG) from the data (y) and both regressors. Then fits per stride y = β1·x1 + β2·x2. x1 (reactive) = Pre `Adaptation_{2-5}`. x2 (contextual) = Post adaptation steady state (last 40 strides, excluding the last 5). Strides with VIF ≥ 5 are flagged ("lowvif" outcomes exclude them). | `NormByTMFast/RmBiasTMBase/groupAdaptData_normedBy_TMFast_RmdBadMsBy_threeSD_BiasedAndUnbiased_TMBase_regbeta.mat` |
| 3 | `Step10_createNormDataTable` | Averages ‖EMG‖ over adaptation strides 6–30 into tables. | `anova_*_Adaptation6_30/emgnorm/ResultGeneratedData/{Data_*, RInput/}` |
| 4 | `Step11_createRegBetaTable` | Averages betas and R² over adaptation strides 6–30 into tables. | `anova_*_Adaptation6_30/regbeta/<outcome>/ResultGeneratedData/{Data_*, RInput/}` |
| 5 | `Step12_createBaselineRInputData` | Builds the baseline comparator (strides −44 to −5 of baseline) for the specificity follow-ups. | `RefBaseForSensisitivity/anova_*_RefBase-44_-5/…` |
| 6 | `Step13_createOutlierRmdData` | Builds outlier-removed copies, for the sensitivity analysis. | `…/<outcome>_outlierRmd/…` |
| 7 | `RCode/Step14_logR2wayMixedAnovaOutput.r` | Runs the 2-way mixed ANOVAs (group × session), bootstrap effect sizes, permutation tests, follow-ups with BH correction, and TOST in the comparator condition. | `…/ResultGeneratedData/ROutput/` |
| 8 | Steps 15, 17, 9, 16, 8_2 | Figures and tables, as listed above. | |

### R statistics: passes

All passes use `useUnbiasedData = TRUE` and seed 42. Run them from MATLAB
(`main_reproducePaper.m`) or from a terminal in the repo root:

```sh
Rscript +emgAnalysis/RCode/Step14_logR2wayMixedAnovaOutput.r --pass=main
Rscript +emgAnalysis/RCode/Step14_logR2wayMixedAnovaOutput.r --pass=highVIF
Rscript +emgAnalysis/RCode/Step14_logR2wayMixedAnovaOutput.r --pass=outlier
# options: --config=<paths.json>  --nboot=<N>  --dry-run (list resolved files and stop)
```

| Pass | Outcomes | n_boot = n_perm | Used for |
|---|---|---|---|
| `main` | `coef_lowvif_x1react`, `coef_lowvif_x2context`, `emgnorm`, `R2_lowvif`* | 5000 | Main results (Figs 2–5, S1–S7; Tables 2, 3, S1–S3) |
| `highVIF` | `coef_all_x1react`, `coef_all_x2context` | 3 | Internal check of the impact of excluding high-VIF strides (not reported) |
| `outlier` | `coef_lowvif_x1react_outlierRmd`, `coef_lowvif_x2context_outlierRmd`, `emgnorm_outlierRmd` | 3 | Outlier sensitivity analysis (text) |

\* `resolve_case_paths()` in Step14 fixes `n_boot = 3` for `R2_lowvif`.
R² is only used descriptively, to show fit quality per group and session.

In RStudio, run a pass with `rPass <- "main"; source("…/Step14_logR2wayMixedAnovaOutput.r")`.

---

The pre-processed EMG group files come from: 
- labTools () EMG processing;
- ‖EMG‖ normalization to the fast-treadmill baseline (TMFast);
- `Step1_addNormsForExistingParams`;
- `Step2_makeGroupDataWtEMGParams`.
- `Step5_1_createBadMsRemovedDataAndPlotNorms.m`

If you are interested in access the data without any processing or data that includes other conditions not published in this study, contact the authors. 
These additional steps are included for transparency and only works when `layout` is `legacy` (for authorized users with raw data aceess).

</detail>

<details open>
<summary>  Repository layout </summary>


```
main_reproducePaper.m      entry point, one section per figure/table
table1_demographics.m      Table 1
setup_paths.m              adds the repo + labTools to the path
config/paths.template.json copy to config/paths.json
+emgAnalysis/              analysis steps (StepN_*.m) and helper classes
  +io/                     all path handling (getPaths, runStep, syncForR, ...)
  RCode/                   R statistics (Step14 + pipeline files)
+utils/                    shared helpers (subject IDs, plotting, t-tests)
setupDataPath.m            legacy lab-server path helper (upstream steps only)
docs/                      notes, including pending clean-up (TODO_subtask3_unusedCode.md)
```

The repository still contains exploratory and superseded code from the
original analysis (e.g. `+emgAnalysis/obsolete/`, Steps 3, 4, 7, 18, 19).
These are listed in `docs/TODO_subtask3_unusedCode.md` and are not needed to
reproduce the paper.

</detail>

---

## Transparency notes

- **"fixedBadPerson"** in the result folder name (`EMGV5_norm_reg_fixedBadPerson`)
  refers to a manual fix made during processing. The fix is not needed to
  reproduce the results from the shared data.
  <!-- TODO: describe the fix in one or two sentences. -->

## License

MIT, see `LICENSE`.
