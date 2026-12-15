# Data for Aging limits the reduction of reactive muscle activity to perturbations but spares the retrieval of context-specific patterns with practice
### Shuqi Liu, Andrea M Weinstein, Gelsy Torres-Oviedo, 2026

### Paper: [https://www.biorxiv.org/content/10.64898/2026.11.11.766012v1](https://www.biorxiv.org/content/10.64898/2026.11.11.766012v1)
### Code: [https://github.com/sml-pitt/Liuetal-2026-AgingPracticeEMG/releases/tag/Liu-aging-practice-emg](https://github.com/sml-pitt/Liuetal-2026-AgingPracticeEMG/releases/tag/Liu-aging-practice-emg)

This folder holds the data needed to reproduce every figure and table of the
paper with the code repository.

- 21 younger adults (YA) and 21 older adults (OA), two sessions each: Pre and
  Post (83 subject-sessions: OA Pre 21, OA Post 21, YA Pre 20, YA Post 21).
- EMG of 10 muscles per leg (20 in total, fast and slow leg), normalized to fast treadmill walking (TMFast),
  bad muscles removed (three-SD rule).
- Total: 6.4 GB, 1,760 files.

## What to expect

1. Download the whole folder and keep its structure.
2. In the code repository, copy `config/paths.template.json` to
   `config/paths.json` and set
   - `"layout": "portable"`
   - `"dataRoot"`: this folder
   - `"outputRoot"`: an empty folder of your choise where results will be written
3. Run `main_reproducePaper.m` in MATLAB. With the default settings it
   re-creates all paper figures and tables in about 12 min, in one folder per
   display element (`<outputRoot>/Fig2a_Fig3a/`, `<outputRoot>/Table2/`, ...).

The code never writes into this folder. Results go to `outputRoot` only.

Requirements to open the `.mat` files:

- MATLAB (tested with R2024a).
- [labTools](https://github.com/PittSMLlab/labTools/releases#release-Liu-aging-practice-emg) on the MATLAB path. The group files store labTools objects
  (`groupAdaptationData`, `experimentData`). Without labTools, MATLAB loads
  them as array or empty data structure if labTools is not on the path.
- 24 GB of RAM is enough for every step. MATLAB itself used at most ~6 GB.

Long paths on Windows: some table paths are over 200 characters. Put this
folder close to the drive root (e.g. `C:\data\AgingPracticeEMG`). R cannot
open paths over 260 characters unless Windows long paths are enabled.

## Data structure

```
<this folder>/                                                       6.4 GB, 1,760 files
├── Demographics/
│   └── demographics.mat                                             1 KB      [Table 1]
├── AUC06/                                                           3.1 GB    [Fig 1b]
│   ├── V01/AUC06V01.mat                                             1.6 GB
│   └── V03/AUC06V03.mat                                             1.5 GB
└── NormByTMFast/
    ├── biasedData/                                                            [Only needed if want to re-fit stage1 and 2 models]
    │   ├── groupAdaptData_RmdBadMs_threeSD_basedOnNorm.mat          1.3 GB
    ├── RmBiasTMBase/                                                          [Figs 1c, 2a, 3a, S8; Table S4]
    │   ├── groupAdaptData_normedBy_TMFast_RmdBadMsBy_threeSD_BiasedAndUnbiased_TMBase_regbeta.mat   2.0 GB
    ├── anova_RmBiasTMBase_Adaptation6_30/                           38 MB, 1,702 files   [Figs 2–5, S1–S7; Tables 2, 3, S1–S3]
    │   ├── emgnorm/ResultGeneratedData/
    │   ├── emgnorm_outlierRmd/ResultGeneratedData/
    │   └── regbeta/
    │       ├── coef_lowvif_x1react/ResultGeneratedData/             reactive regressor (main outcome)
    │       ├── coef_lowvif_x2context/ResultGeneratedData/           contextual regressor (main outcome)
    │       ├── R2_lowvif/ResultGeneratedData/                       model fit (R²)
    │       ├── coef_lowvif_x1react_outlierRmd/, coef_lowvif_x2context_outlierRmd/   outliers removed
    │       └── coef_all_x1react/, coef_all_x2context/               all strides, incl. high VIF (sensitivity)
    └── RefBaseForSensisitivity/anova_RmBiasTMBase_RefBase-44_-5/    1.2 MB, 51 files   [specificity follow-ups: Figs S2, S4; Tables S1, S3]
        ├── emgnorm/ResultGeneratedData/
        └── regbeta/{coef_lowvif_x1react, coef_lowvif_x2context, R2_lowvif}/ResultGeneratedData/
```

Visits: YA V01–V03 and OA V02–V04 are the Pre, practice and Post sessions.
Only Pre and Post are published. `RefBaseForSensisitivity` keeps its historical
spelling so the layout matches the original analysis tree.

### Large files: size, memory and load time

Load times were measured with MATLAB R2024a from a local SSD on a 24 GB
Windows PC (Xeon E3-1290 V2). They are slower from a network drive.

| File | On disk | In memory | Load time | Contents |
|---|---|---|---|---|
| `RmBiasTMBase/…_regbeta.mat` | 2.0 GB | 1.4 GB | ~20 s | `dataOA`, `dataYA`: structs with fields `Pre`, `Post`, each a `groupAdaptationData` (one `adaptationData` per subject). EMG and the stage 1 regression results per stride: coefficients, SE and p-values (all strides and low-VIF strides), R² and VIF, biased and bias-removed (`_unbiasedByTMBase`) |
| `biasedData/groupAdaptData_RmdBadMs_threeSD_basedOnNorm.mat` | 1.3 GB | 0.8 GB | ~14 s | `dataOA`, `dataYA`, same structure: normalized EMG with bad muscles removed, before the regression. Input of Step6 |
| `AUC06/V01/AUC06V01.mat`, `AUC06/V03/AUC06V03.mat` | 1.6 / 1.5 GB | 4.7 / 4.4 GB | ~16 s each | `expData` (`experimentData`): one example participant (AUC06), Pre and Post, with the EMG traces shown in Fig 1b |
| `Demographics/demographics.mat` | 1 KB | – | < 1 s | `demographics`: table, one row per group (YA, OA), with per-participant values of age, sex, BMI, dominant leg, overground speed, MoCA, FGA and race |

The two group files keep only the strides of the conditions OGBase, TMSlow,
TMFast, TMBase and Adaptation, and only the parameters the paper uses.

### Tables (`anova_*` and `RefBaseForSensisitivity`)

Small text and MATLAB files (39 MB in total): 1,471 `.csv`, 39 `.mat`,
147 `.png`, 63 `.txt`, 33 `.log`. Each outcome folder `<outcome>/ResultGeneratedData/` holds:

| Files | What |
|---|---|
| `Data_Adaptation_6_30Strides_<outcome>_unbiasedByTMBase.{csv,mat}` | the outcome per subject, session and muscle (average of adaptation strides 6–30) |
| `RInput/matlab_to_r_data_*.csv` | the same data in long format, the input of the R models (Step14) |
| `ROutput/perMs/` | R results per muscle: `r_per_muscle_2way_{betas,effects,boot_*,perm}_*` (2-way mixed model, bootstrap CIs, permutation tests), `r_followup_2_*` (specificity follow-ups), `r_mc_*` (multiple-comparison corrected p-values), `descriptive_*` (assumption checks) |
| `ROutput/allMs/` | the same for the model pooled over all muscles (`r_q1_pooled_*`, `r_followup_1_*`) |
| `ROutput/*/sensitivity/` | the same models on all strides (incl. high VIF) |
| `anova2wayMixedResult_<outcome>_Unbiased*.csv`, `specificy_pvalue_*` | formatted ANOVA and specificity tables (Tables 2, 3, S1–S3), also unrounded as `*_fullPrecision` |
| `*_DataTableStructInPlot.mat` | the data behind each figure |

The R output takes ~1.5 days to recompute (5,000 bootstrap and permutation
iterations), so it is included here. Re-running R is optional (see instructions in 
`README.md` of the associated github codebase).

The published R output was made on macOS with parallel processing (7 cores). A
re-run in another environment (e.g. Windows, where R runs serially, or a
different number of cores) draws different random numbers, so bootstrap CIs
and permutation p-values can differ slightly from these files, because both
depend on random resampling. The observed model estimates and effect sizes do
not depend on random numbers and match. With 5,000 iterations the differences
are only Monte Carlo noise, and the overall conclusions are expected remain the same.

## OPTINAL: How these files were made

The scripts that reduced the original analysis files are in the code
repository under `dataUploadPrep/` (`makeLevel1.m`, `makeLevel2.m`,
`copyResultTables.m`). Re-running Step6 on the NormByTMFast/biasedData/groupAdaptData_RmdBadMs_threeSD_basedOnNorm.mat 
file gives back the published regression beta values.
