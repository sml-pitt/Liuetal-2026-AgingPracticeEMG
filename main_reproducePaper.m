%% main_reproducePaper
% Reproduces every figure and table of Liu et al. (2026) from the data
% repository. Each section is labelled with the display element(s) it
% produces. Run the whole script, or one section at a time (Ctrl+Enter)
% after running "Section 0".
%
% Every step script runs in its own clean workspace (emgAnalysis.io.runStep),
% so sections can be run in any order once their inputs exist.
% Inputs/outputs: config/paths.json (see README.md). Collected copies of
% each element are put in <results>/PaperFigures and <results>/PaperTables
% by the last section.
%
% Run time / memory: the sections marked [regbeta file] load the 8.3 GB
% group regression file (needs >= 32 GB RAM, ~10-20 min to load each time).
% The R section with the main pass (5000 bootstrap/permutation iterations)
% takes several hours.

%% Section 0. Setup (always run first)
clc; close all;
run(fullfile(fileparts(mfilename('fullpath')), 'setup_paths.m'));

% What to run. The defaults reproduce all display elements from the
% shipped intermediate data; the two recompute switches regenerate those
% intermediate data first (see README.md, "Recomputing the regression betas").
doRecomputeBetas = false;  % Step5_1 + Step6: group files -> regbeta file (needs ParamsForGroupPlot/, ~hours)
doRecomputeRInput = false; % Step10-13: regbeta file -> tables fed to R
doRunR           = false;   % Step14 (R): statistics; set false to use the shipped ROutput/

emgAnalysis.io.runConfig(struct( ...
    'saveFigures', true, ...               % save all figures/tables
    'step8_2_groupFitExamples', false));   % Fig 1b only needs the AUC06 files
emgAnalysis.io.seedOutputs(); % portable layout: copy shipped tables to the output folder (never overwrites)
paths = emgAnalysis.io.getPaths();

%% (Optional) Recompute the regression betas from the pre-processed EMG group files
% Inputs : ParamsForGroupPlot/{YA,OA}/V0x/GroupV0x_Reduced_emg_kin_noDatlog.mat
% Outputs: NormByTMFast/groupAdaptData_RmdBadMs_threeSD_basedOnNorm.mat
%          NormByTMFast/RmBiasTMBase/groupAdaptData_..._BiasedAndUnbiased_TMBase_regbeta.mat
if doRecomputeBetas
    emgAnalysis.io.runStep('Step5_1_createBadMsRemovedDataAndPlotNorms'); % remove bad muscles (3 SD on EMG norm)
    emgAnalysis.io.runStep('Step6_createRegBetaAndPlotTimecourse');       % remove TMBase bias, fit regression betas
end

%% (Optional) Recompute the R input tables [regbeta file]
% Outputs: .../ResultGeneratedData/{Data_*.mat, Data_*.csv, RInput/*.csv}
if doRecomputeRInput
    emgAnalysis.io.runStep('Step10_createNormDataTable');      % EMG norm (Figs S5/S6, Tables S2/S3)
    emgAnalysis.io.runStep('Step11_createRegBetaTable');       % betas, R2 (Figs 2-5, S1-S4, S7; Tables 2, 3, S1)
    emgAnalysis.io.runStep('Step12_createBaselineRInputData'); % baseline comparator for the specificity follow-ups
    emgAnalysis.io.runStep('Step13_createOutlierRmdData');     % outlier-removed sensitivity data
end

%% Table 1. Participant characteristics
table1_demographics();

%% Figure 1b. Example EMG traces and regression fit (participant AUC06)
% Reads AUC06/V01 and AUC06/V03 only.
emgAnalysis.io.runStep('Step8_2_createRegExample');

%% Figure 1c. Regressors compared between groups (checkerboards) [regbeta file]
% Produced by "Step 1.2" of Step16 (the other sections of Step16 are exploratory).
emgAnalysis.io.runStep('Step16_exploratory_compRegressorsBtwGroups');

%% Figures 2a, 3a, S8. Time courses during adaptation [regbeta file]
% 2a: reactive beta, 3a: contextual beta, S8: EMG norm
emgAnalysis.io.runStep('Step9_createRegNormAdaTimecourse');

%% Statistics in R (2-way mixed ANOVA, bootstrap effect sizes, follow-ups)
% Three passes (see RCode/Step14_logR2wayMixedAnovaOutput.r):
%   main    : coef_lowvif_x1react, coef_lowvif_x2context, emgnorm, R2_lowvif (n_boot 5000)
%   highVIF : coef_all_x1react, coef_all_x2context (n_boot 3; internal sensitivity check)
%   outlier : *_outlierRmd (n_boot 3; sensitivity analysis reported in the text)
% Legacy layout: RInput is first copied from the server to the local
% mirror R works in, and ROutput is copied back afterwards.
if doRunR
    emgAnalysis.io.syncForR('push');
    rScript = fullfile(paths.repoRoot, '+emgAnalysis', 'RCode', 'Step14_logR2wayMixedAnovaOutput.r');
    for rPass = {'main', 'highVIF', 'outlier'}
        cmd = sprintf('"%s" "%s" --pass=%s --config="%s"', paths.rscript, rScript, rPass{1}, paths.configFile);
        fprintf('\n>> %s\n', cmd);
        status = system(cmd);
        if status ~= 0
            error('R pass "%s" failed (exit status %d). See the R output above.', rPass{1}, status);
        end
    end
    emgAnalysis.io.syncForR('pull', {'coef_lowvif_x1react', 'coef_lowvif_x2context', 'emgnorm', 'R2_lowvif', ...
        'coef_all_x1react', 'coef_all_x2context', ...
        'coef_lowvif_x1react_outlierRmd', 'coef_lowvif_x2context_outlierRmd', 'emgnorm_outlierRmd'});
end

%% Figures 2b-c, 3b-c, 4, 5, S1-S7; Tables 2, 3, S1-S3; outlier sensitivity (text)
% Reads the R output. Per outcome (<o>), saved in <o>/anova2wayMixed/:
%   effectsize_observed_and_boot_<o>       : Fig 2c/4a/5a (x1react), 3c/4b/5b (x2context), S5 (emgnorm)
%   rawdata_and_effSize_<o>                : Fig 2b + S1 (x1react), 3b + S3 (x2context), S6 (emgnorm), S7 (R2_lowvif)
%   followup_rawdata_and_effSize_and_tost_ : Fig S2 (x1react), S4 (x2context)
% and in <o>/ResultGeneratedData/:
%   anova2wayMixedResult_<o>_Unbiased.csv  : Table 2 (x1react), Table 3 (x2context), Table S2 (emgnorm)
%   specificy_pvalue_<o>_Unbiased.csv      : Table S1 (x1react + x2context), Table S3 (emgnorm)
% "Step 3" of Step15 compares the original vs outlier-removed results
% (sensitivity analysis reported in the text).
emgAnalysis.io.runStep('Step15_mainAnalysis_2wayMixedAnova');

%% Table S4. Participants excluded per muscle (high VIF / missing data)
emgAnalysis.io.runStep('Step17_AuxVar_checkNumSampleNan');

%% Collect all display elements into PaperFigures/ and PaperTables/
emgAnalysis.io.collectPaperOutputs();
fprintf('\nDone. Results in %s\n', paths.resRoot);
