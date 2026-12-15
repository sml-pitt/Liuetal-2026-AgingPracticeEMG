# Analysis code for: Aging limits the reduction of reactive muscle activity to perturbations but spares the retrieval of context-specific patterns with practice
### Shuqi Liu, Andrea M Weinstein, Gelsy Torres-Oviedo, 2026
### Paper: [https://www.biorxiv.org/content/10.64898/2026.11.11.766012v1](https://www.biorxiv.org/content/10.64898/2026.11.11.766012v1)
### Data: [https://doi.org/10.5281/zenodo.24955355](https://doi.org/10.5281/zenodo.24955355)

This repository contains the code to reproduce all display elements shown in the paper.
Briefly, we analyzed muscle activity (EMG) during split-belt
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




# Requirements

- **MATLAB** R2023a or later (uses `combinations`), with the Statistics and
  Machine Learning Toolbox (`ranksum`, `ttest2`, ...).
- **labTools** [https://github.com/PittSMLlab/labTools/releases#release-Liu-aging-practice-emg](https://github.com/PittSMLlab/labTools/releases#release-Liu-aging-practice-emg) at
  commit `d00eff3fa63f9c139e297ec85bbbe4c1c73e8cf9`. The code uses the classes
  `adaptationData`, `groupAdaptationData` and `subjectData`, and the functions
  `getEarlyLateData_v2`, `PlotHelper` and `utils.normalityTestWithFig`.
  <!-- TODO(release): re-pin labTools to the final commit (after merging the local PlotHelper changes) and update this line. -->
- **R** ≥ 4.3 (tested with 4.5.1 on macOS and 4.6.2 on Windows), with packages
  nlme, lme4, lmerTest, effectsize, boot, permuco, scales and jsonlite;
  brunnermunzel is optional.
  `parallel` multicore is used on macOS/Linux; on Windows R runs serially.
- **Hardware**: 24 GB RAM is enough for every section (tested on a Windows PC
  with 24 GB RAM, Intel Xeon E3-1290 V2, 4 cores / 8 threads, MATLAB R2024a).
  MATLAB itself used at most ~6 GB (while the 2.0 GB regression file is
  loaded; 3 GB while refitting the betas). Run one MATLAB session at a time on
  smaller machines.
  About 7 GB of free disk space for the data, plus ~0.2 GB for the default
  results (~2 GB if you also refit the betas).



# Steps to reproduce every figure and table

1. **Get the software** (see [Requirements](#requirements)): MATLAB, R and the
   required packages, and labTools at the pinned commit.
2. **Download the data repository** to any folder, e.g. `/data/AgingPracticeEMG`.
   - Download size: 6.4 GB (1,760 files); see [Data](#data) for what each file is used for.
   - RAM: 24 GB is enough to load these files and run every section (see [Requirements](#requirements)).
3. **Configure paths**: copy `config/paths.template.json` to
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
   - **Windows: keep `dataRoot` and `outputRoot` short** (e.g. `C:\aging\data`,
     `C:\aging\results`). Some file paths below them are ~200 characters long,
     and R cannot open files whose full path exceeds Windows' 260-character
     limit (MATLAB can). Alternatively, enable long paths in Windows
     (`LongPathsEnabled`). macOS and Linux are not affected.
   - The downloaded data are never modified.
   - `rscript` is the full path to Rscript if it is not on your `PATH`
     (e.g. `C:\\Program Files\\R\\R-4.5.1\\bin\\Rscript.exe`).
   - `layout` by default use `portable`, unless you are an authorized user with server and raw data acess and want to re-process (re-normalized, re-bias, redo bad muscle removal), set to `legacy`
4. **Run** `main_reproducePaper.m` in MATLAB, either whole or section by section.
   Section 0 must run first. Each display element is saved in its own folder,
   `<outputRoot>/<Element>/` (e.g. `results/Fig2a_Fig3a/`, `results/Table2/`).
   - By default the code takes the published data that includes fitted regression coefficients of the EMG (from 1st stage model), and fitted 2nd stage linear mixed effect model from R with bootstrapped CI and permuted p-values. Then the code simply plots the results and generate the table in proper format.
     - Run time: ~12 min in total with `figureMode = 'paper'` (~30 min with
       `'all'`). Results take ~0.2 GB.
   - The user can choose to re-fit the 1st stage EMG linear regression equation by setting 'doRecomputeBetas = true' and then run main_reproducePaper.m.
     - It starts from the published file with bad muscles already removed
       (`biasedData/groupAdaptData_RmdBadMs_threeSD_basedOnNorm.mat`).
       Identifying the bad muscles (Step5_1) needs the raw group files, which
       are available on request.
     - Run time: the regression fit itself (Step6) takes ~22 min (11 min per age group)
       and Step6 takes ~26 min in total. It writes a 1.4 GB regression file.
   - The user can also choose to re-fit the 2nd stage LME to estimate age and session effect from R by setting 'doRunR = true' and then run main_reproducePaper.m
     - First recreate the R input table from matlab data, by setting 'doRecomputeRInput = true' (Step10–13).
       - Run time: ~20–30 min (Step10 1 min, Step11 2 min, Step12 (the baseline
       comparator) 14–26 min, Step13 3 min). 
     - Then proceed to run R (Step14)
       - estimated R time here can be several hours because the main outcomes are estimated with 5000 bootstrap/permutation iterations in R.
       On macOS with 7 cores each main outcome took 9–13 h (`emgnorm` 8.7 h,
       `coef_lowvif_x1react` 11 h, `coef_lowvif_x2context` 12.7 h), i.e. ~1.5 days
       for the `main` pass. On Windows R runs on one core, so expect several times longer.
       The `highVIF` and `outlier` passes use 3 iterations and take minutes
       (3 and 4 min on Windows).
   - <details><summary>OPTIONAL, Section0 Parameters to set:</summary>
     
     - `figureMode` (Section 0) chooses which figures are made.
     
     - `'paper'` (default): only the display elements in the paper. The
       sections each script needs are listed in
       [Which parts of each script make the paper elements](#which-parts-of-each-script-make-the-paper-elements).
       
     - 'all'`: also every exploratory and sensitivity comparison the
       analysis scripts make (the legacy behavior). See
       [What figureMode = 'all' adds](#what-figuremode--all-adds).
     - `exploratoryRegParams` (Section 0, default `false`): also compute the
     exploratory regression parameters (x1-/x2-only fits, F-tests, partial
     correlations, ...) in Step6 and tabulate them in Step11/Step12. None is
     in the paper. Step6, Step11 and Step12 all read this one setting
     (`emgAnalysis.io.exploratoryRegParams()`), so they always agree. It is
     forced to `false` with `figureMode = 'paper'` or the `portable` layout,
     because the published regbeta file does not contain these parameters.
     </details>





## Dictionary to see what code generates each display element and where is the output saved? 

With `figureMode = 'paper'` (default) every element is saved in
`<outputRoot>/<Folder>/` under its usual file name. With `figureMode = 'all'`
the files are first written in the analysis tree (`<outputRoot>/NormByTMFast/…`)
and the last section of `main_reproducePaper.m` copies them to the same folders.

| Element | Section in `main_reproducePaper.m` | Script | Folder | File(s) |
|---|---|---|---|---|
| Table 1 | Table 1 | `table1_demographics.m` | `Table1/` | `Table1_demographics.csv` |
| Fig 1b | Figure 1b | `Step8_2_createRegExample` (raw-trace section) | `Fig1b/` | `fitExample_AUC06Pre*` |
| Fig 1c | Figure 1c | `Step16_exploratory_compRegressorsBtwGroups` (Step 1.2) | `Fig1c/` | `Heatmap_OA_YA.*` |
| Fig 2a, 3a | Figures 2a, 3a, S8 | `Step9_createRegNormAdaTimecourse` | `Fig2a_Fig3a/` | `TimeCourse_Set1-4.*` (reactive and contextual betas, muscles in sets) |
| Fig S8 | 〃 | 〃 | `FigS8/` | `TimeCourse_Set1-2.*` (EMG norm) |
| Fig 2b, S1 | Figures 2b-c … | `Step15_mainAnalysis_2wayMixedAnova` | `Fig2b_FigS1/` | `rawdata_and_effSize_coef_lowvif_x1react.*` |
| Fig 2c, 4a, 5a | 〃 | 〃 | `Fig2c_Fig4a_Fig5a/` | `effectsize_observed_and_boot_coef_lowvif_x1react.*` |
| Fig S3 | 〃 | 〃 | `FigS3/` | `followup_rawdata_and_effSize_and_tost_coef_lowvif_x1react_*` |
| Fig 3b, S2 | 〃 | 〃 | `Fig3b_FigS2/` | `rawdata_and_effSize_coef_lowvif_x2context.*` |
| Fig 3c, 4b, 5b | 〃 | 〃 | `Fig3c_Fig4b_Fig5b/` | `effectsize_observed_and_boot_coef_lowvif_x2context.*` |
| Fig S4 | 〃 | 〃 | `FigS4/` | `followup_rawdata_and_effSize_and_tost_coef_lowvif_x2context_*` |
| Fig S5 | 〃 | 〃 | `FigS5/` | `effectsize_observed_and_boot_emgnorm*` |
| Fig S6 | 〃 | 〃 | `FigS6/` | `rawdata_and_effSize_emgnorm*` |
| Fig S7 | 〃 | 〃 | `FigS7/` | `rawdata_and_effSize_R2_lowvif.*`, `effectsize_observed_and_boot_R2_lowvif.*` |
| Table 2 | 〃 | 〃 | `Table2/` | `anova2wayMixedResult_coef_lowvif_x1react_Unbiased.csv` in display format (rounded) and `anova2wayMixedResult_coef_lowvif_x1react_Unbiased_fullPrecision.csv` (without rounding)|
| Table 3 | 〃 | 〃 | `Table3/` | `anova2wayMixedResult_coef_lowvif_x2context_Unbiased.csv` in display format (rounded) and `anova2wayMixedResult_coef_lowvif_x2context_Unbiased_fullPrecision.csv` (without rounding)|
| Table S1 | 〃 | 〃 | `TableS1/` | `specificy_pvalue_coef_lowvif_x{1react,2context}_Unbiased.csv` in display format (rounded) and `specificy_pvalue_coef_lowvif_x{1react,2context}_Unbiased_fullPrecision.csv` (without rounding)|
| Table S2 | 〃 | 〃 | `TableS2/` | `anova2wayMixedResult_emgnorm_Unbiased.csv`  in display format (rounded) and `anova2wayMixedResult_emgnorm_Unbiased_fullPrecision.csv` (without rounding)|
| Table S3 | 〃 | 〃 | `TableS3/` | `specificy_pvalue_emgnorm_Unbiased.csv` in display format (rounded) and `specificy_pvalue_emgnorm_Unbiased_fullPrecision.csv` (without rounding) |
| Table S4 | Table S4 | `Step17_AuxVar_checkNumSampleNan` | `TableS4/` | `highVIFSubNum*.csv`, `nanVIFSubNum*.csv`, `totalRmvSubNum*.csv` |
| Outlier sensitivity (text) | Figures 2b-c … | `Step15_mainAnalysis_2wayMixedAnova`, section "Step 3" (original vs outlier-removed data) | – | printed to the Step15 log |

Each table is also saved without rounding as `*_fullPrecision.csv/.mat` in
the same folder. The Step15 tables are also kept in the analysis tree
(`<outputRoot>/NormByTMFast/anova_RmBiasTMBase_Adaptation6_30/<outcome>/ResultGeneratedData/`),
where later steps read them.




## Data

The data can be downloaded from: [https://doi.org/10.5281/zenodo.24955355](https://doi.org/10.5281/zenodo.24955355)
Download the data at desired location and set the `dataRoot` at the root location (see below)
The downloaded data will follow the following structure:

```
<dataRoot>/                                                    (6.4 GB in total)
├── NormByTMFast/
│   ├── biasedData/
│   │   └── groupAdaptData_RmdBadMs_threeSD_basedOnNorm.mat   [recompute the betas (Step6)]  (1.4 GB)
│   ├── RmBiasTMBase/
│   │   └── groupAdaptData_normedBy_TMFast_RmdBadMsBy_threeSD_BiasedAndUnbiased_TMBase_regbeta.mat   [Fig 1c, 2a, 3a, S8; recompute R inputs]  (2.0 GB)
│   ├── anova_RmBiasTMBase_Adaptation6_30/                    [Figs 2–5, S1–S7; Tables 2, 3, S1–S4]
│   │   ├── emgnorm/ResultGeneratedData/{Data_*.mat|csv, RInput/, ROutput/}
│   │   ├── emgnorm_outlierRmd/ResultGeneratedData/{…}
│   │   └── regbeta/{coef_lowvif_x1react, coef_lowvif_x2context, R2_lowvif,
│   │                coef_lowvif_x1react_outlierRmd, coef_lowvif_x2context_outlierRmd,
│   │                coef_all_x1react, coef_all_x2context}/ResultGeneratedData/{…}
│   └── RefBaseForSensisitivity/anova_RmBiasTMBase_RefBase-44_-5/      [specificity follow-ups]
│       ├── emgnorm/ResultGeneratedData/{Data_*, RInput/}
│       └── regbeta/{coef_lowvif_x1react, coef_lowvif_x2context, R2_lowvif}/ResultGeneratedData/{Data_*, RInput/}
│   (anova_* and RefBaseForSensisitivity: 1,753 small tables, 39 MB in total)
├── AUC06/V01/AUC06V01.mat, AUC06/V03/AUC06V03.mat            [Fig 1b]  (3.1 GB)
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
place. R could not read reliably from the
server, so it works on a local mirror instead. 
The legacy mode `main_reproducePaper.m` makes both of the following copies automatically.:
- `emgAnalysis.io.syncForR('push')` copies the `RInput/` folders to the mirror;
- `emgAnalysis.io.syncForR('pull', outcomes)` copies `ROutput/` back. Any
  existing server `ROutput/` is first renamed to `ROutput_backup_<time>`.



<details>
<summary><h2> Running the figureMode = 'all' </h2></summary>


## Which parts of each script make the paper elements

The scripts are in `+emgAnalysis/`. Section names are the `%%` cell titles in
each file. With `figureMode = 'paper'` only the sections in the second column
run; the third column runs only with `figureMode = 'all'`.

| Script | Sections needed for the paper (element) | Runs only with `figureMode = 'all'` |
|---|---|---|
| `table1_demographics.m` (repo root) | whole file (Table 1) | – |
| `Step6_createRegBetaAndPlotTimecourse` (only with `doRecomputeBetas`) | "Step0", "Step0.1", "Step1" (writes the regbeta file used by every element below) | "Step 1.3" time courses, "Step2" VIF figures, "Step 3" R² time courses, "Step 4" fit examples (quality control; they contain additional conditions that are not relevant for this paper) |
| `Step8_2_createRegExample` | "Plot example with the raw … data (Figure 1b, right side)", "First do AUC06Pre fMG …", "save the figure" (Fig 1b) | "Get example of the regression fitting" (group-level fit examples; loads the regbeta file) |
| `Step16_exploratory_compRegressorsBtwGroups` | "Step0", "Step1", "Step 1.2. Plot checkerboards with tests" (Fig 1c) | "Step2" (contextual vs baseline), "Step3" (are the Ys different) |
| `Step9_createRegNormAdaTimecourse` | "Step1" (Fig S8) and "Step2", "Step2.2" (Figs 2a, 3a): the time-course-only figures `TimeCourse_Set*` | the per-muscle early-vs-late summary figures with statistics (`plotMuscleAdaptationSummary`), in "Step1" and "Step2.2" |
| `Step15_mainAnalysis_2wayMixedAnova` | "Step0"; "Section 1. EMGNorm" (Figs S5, S6; Tables S2, S3); "Section 2. Regression betas" (Figs 2b–c, 3b–c, 4, 5, S1–S4, S7; Tables 2, 3, S1); "Step 3" (outlier sensitivity, text) | In "Section 1", the "Step 1.4" follow-up plot; "Step1.5" (EMG norm, outlier removed); in "Section 2", the pooled all-muscle model plots (`allMs`), the R² follow-up plot; "Step 2.2" (betas, outlier removed); the beta bar charts (`betas_observed_and_boot_*`) of every outcome |
| `Step17_AuxVar_checkNumSampleNan` | "Step 0", "Step1" (Table S4) | – |
| `+io/collectPaperOutputs` | – (not needed: each section saves its element in `<outputRoot>/<Element>/`) | whole file (copies every element from the analysis tree to `<outputRoot>/<Element>/`) |

## What figureMode = 'all' adds

These outputs are for authors and legacy users. None of them is in the paper.
They are written in the analysis tree (paths under `<outputRoot>/NormByTMFast/`).

| Script | Output | What it shows |
|---|---|---|
| `Step6_createRegBetaAndPlotTimecourse` | `RmBiasTMBase/regbeta/<outcome>/timecourse/`, VIF and R² figures, `RmBiasTMBase/fitExample/` (AUC02) | Quality control of the stage 1 fit. Needs the full group file which contains additional conditions that are not relevant for this paper and can be available by request|
| `Step8_2_createRegExample` | `RmBiasTMBase/fitExample/` (group-level panels, with and without heatmaps; `fitExample_AUC06Post*`) | Regression fit examples for whole groups and more muscles, from the regbeta file; the AUC06 example for the Post session |
| `Step9_createRegNormAdaTimecourse` | `RmBiasTMBase/{regbeta/react_context_lowvif,emgnorm/timecourse_adaptOnly}/early142vsLast40TimeCourse_Adapt_wtStatsStrides_6_30/<muscle>.*`, `Data/*_pvalues.mat` | Per muscle: time course plus early-vs-late box plots with within- and between-group tests |
| `Step16_exploratory_compRegressorsBtwGroups` | `RmBiasTMBase/traceOverTime/regressionTerms/contextVsBaseWithinGrpStats/` | Checkerboards: is the contextual regressor different from baseline (0), per group |
| 〃 | `RmBiasTMBase/traceOverTime/regressionTerms/Ys/` | Checkerboards of the EMG (y) between groups within a session, and between sessions within a group |
| `Step15_mainAnalysis_2wayMixedAnova` | `anova_…/emgnorm/anova2wayMixed/followup_rawdata_and_effSize_and_tost_emgnorm_*` | Follow-up (specificity vs baseline) plots for the EMG norm |
| 〃 | `anova_…/regbeta/R2_lowvif/anova2wayMixed/followup_*` | Follow-up plots for R² |
| 〃 | `anova_…/emgnorm_outlierRmd/`, `anova_…/regbeta/coef_lowvif_x{1react,2context}_outlierRmd/` (`anova2wayMixed/` figures and `ResultGeneratedData/anova2wayMixedResult_*` tables) | The same plots and tables as the main outcomes, after outlier removal (observed CIs; the numbers compared in the text come from "Step 3", which runs in both modes) |
| 〃 | `…/anova2wayMixed/betas_observed_and_boot_*`, `beta_observed_and_boot_emgnorm_avgNormBothLegs*` | Model betas (instead of effect sizes) with CIs, for every outcome |
| 〃 | `anova_…/regbeta/<outcome>/anova2wayMixed/*_allMs*`, and the pooled panel of the follow-ups (`followup_…_perM0`) | Results of the pooled model over all muscles (muscle as a random effect) |

Two kinds of outputs are made in both modes even though they are not display
elements: the `ResultGeneratedData/*_DataTableStructInPlot.mat` data behind
each figure, and the stage-2 assumption check tables
(`anova2wayMixed/stage2AssumptionChecks/`).

</details>





<details>
<summary><h2>If you want to refit the stage 1 and stage 2 model</h2></summary>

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

**Expected differences from the published `ROutput/`.** The published R output was
made on macOS with parallel processing (7 cores). On Windows R runs serially,
and parallel and serial runs draw different random numbers even with the same
seed. Re-running R in another environment (Windows vs macOS, or a different
number of cores) can therefore give slightly different bootstrap CIs and
permutation p-values, because both depend on random resampling. The observed
model estimates, effect sizes and Satterthwaite p-values do not depend on
random numbers and match the published files (to ~1e-8 relative precision).
With 5,000 iterations the bootstrap and permutation results differ only by
Monte Carlo noise, and the overall conclusions are expected remain the same.

---

The pre-processed EMG group files come from: 
- labTools () EMG processing;
- ‖EMG‖ normalization to the fast-treadmill baseline (TMFast);
- `Step1_addNormsForExistingParams`;
- `Step2_makeGroupDataWtEMGParams`.
- `Step5_1_createBadMsRemovedDataAndPlotNorms.m`

If you are interested in access the data without any processing or data that includes other conditions not published in this study, contact the authors. 
These additional steps are included for transparency and only works when `layout` is `legacy` (for authorized users with raw data aceess).

</details>

<details>
<summary><h2>Repository layout</h2></summary>


```
main_reproducePaper.m      entry point, one section per figure/table
table1_demographics.m      Table 1
setup_paths.m              adds the repo + labTools to the path
config/paths.template.json copy to config/paths.json
+emgAnalysis/              analysis steps (StepN_*.m) and helper classes
  +io/                     path handling and run settings (getPaths, runStep, runConfig, paperOnly, exploratoryRegParams, syncForR, ...)
  RCode/                   R statistics (Step14 + pipeline files)
+utils/                    shared helpers (subject IDs, plotting, t-tests)
setupDataPath.m            legacy lab-server path helper (upstream steps only)
docs/                      notes, including pending clean-up (TODO_subtask3_unusedCode.md)
```

The repository still contains exploratory and superseded code from the
original analysis (e.g. `+emgAnalysis/obsolete/`, Steps 3, 4, 7, 18, 19).
These are listed in `docs/TODO_subtask3_unusedCode.md` and are not needed to
reproduce the paper.

</details>

