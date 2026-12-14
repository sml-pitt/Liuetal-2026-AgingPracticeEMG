%% Step0. Set up parameters
close all; clc;% clear all;
%variables that can be set by the user
saveResAndFigure = emgAnalysis.io.runConfig().saveFigures; %was hard-coded true; set in main_reproducePaper or emgAnalysis.io.runConfig
normMtd              = emgAnalysis.emgNormMethod.TMFast;
biasRmCond           = emgAnalysis.emgConsts.rmBiasTMBase;
biased               = false; %use unbiased data as the main analyis.
connectSub           = true;
paperOnly            = emgAnalysis.io.paperOnly(); %figureMode 'paper': skip the plots that are not in the paper (see emgAnalysis.io.runConfig)

% Declare and initialize a global variable
crossCorrectedOutcome = {};
%Options: correct for all 3 outcomes: {'emgnorm','coef_lowvif_x1react','coef_lowvif_x2context'};
%Options2: correct for directions only (20 in norm, 40 in direction): {'coef_lowvif_x1react','coef_lowvif_x2context'};
%Options3: correct for within outcome only (20 each): {};

%Define unchanging parameters
resDirCorrection = emgAnalysis.emgRegressionHelper.getCorrectionDir(crossCorrectedOutcome);

%go from proximal to distal
msNames = ([strcat('f',emgAnalysis.emgConsts.yaMuscleOrder(end:-1:1)) ,...
    strcat('s',emgAnalysis.emgConsts.yaMuscleOrder(end:-1:1))]);

adaStartStride = emgAnalysis.emgConsts.startStride;
adaEndStride = emgAnalysis.emgConsts.endStride;
resDirBiasedBase = emgAnalysis.emgRegressionHelper.setupResDir(normMtd,[],'Adaptation',adaStartStride,adaEndStride);
resDirUnbiasedBase = emgAnalysis.emgRegressionHelper.setupResDir(normMtd, biasRmCond,'Adaptation', adaStartStride,adaEndStride);

baseStartStride = -44; baseEndStride = -5; 
%Baseline (RefBase) comparator folders, e.g.
% <root>\NormByTMFast\RefBaseForSensisitivity\anova_biasedData_RefBase-44_-5\
% (previously built by splitting the path on 'anova')
baseBiasedRefDir = emgAnalysis.io.refBaseDir(normMtd, [], baseStartStride, baseEndStride);
baseUnbiasedRefDir = emgAnalysis.io.refBaseDir(normMtd, biasRmCond, baseStartStride, baseEndStride);

logDir = [resDirUnbiasedBase filesep 'Log'];   
if saveResAndFigure
    if ~isfolder(logDir), mkdir(logDir); end
    dateStamp     = char(datetime);
    dateStamp     = regexprep(dateStamp,{' ',':'},{'-','-'});
    diaryFileName = [logDir filesep 'log-mainAnalysis_2wayMixedAnova-withdata'  ...
        '_normedBy_' char(normMtd) '_biased' num2str(biased) '_rmBias_' biasRmCond ...
        dateStamp '.log'];
    diary(diaryFileName)
end

%% Sction 1. EMGNorm
close all; clc; %the figure might be too heavy to keep all on screen
fprintf('\n==========================================================\n');
fprintf('  SECTION: EMG NORM anova for condition %s, startStride: %d, endStide: %d\n',...
    'Adaptation',adaStartStride, adaEndStride);
fprintf('==========================================================\n');
% Step1. Set up EMG specific parameter names
dataName = 'emgnorm';
%EMG norm is in format: NormsRF_s_L2normPercentUnit
bothLegNormParamDisplayName = 'avgNormBothLegs';

%reset variable.
dataTable_norm = {}; f_norm = {}; dataPerM_norm = {}; dataAllM_norm = {};
followupFig_norm = {}; withinVisitStats_allm_norm = {};
withinVisitStats_perm_norm = {};
%do for both unbiased (main) and biased (for sensitivity)
for biased = 0%:1  %biased case not supported anymore (not run in the latest code)
    % Step1.2 get R's output data, plot it, and save results in table.
    if ~biased
        folderTag = 'Unbiased';
        curBiasRmCond = biasRmCond;
        useBootPermData = true; %use bootstrapped CI and permutation p-value
        figTitlePrefix = folderTag;
    else
        folderTag = 'Biased';
        curBiasRmCond = [];
        useBootPermData = false; %biased, bootstrapping was not run, use observed.
        figTitlePrefix = [folderTag ' Observed CI'];
    end

    resDir = [eval(['resDir' folderTag 'Base']) filesep dataName filesep];
    [dataTable_norm{biased+1}, f_norm{biased+1}, dataPerM_norm{biased+1}, ...
        dataAllM_norm{biased+1},withinVisitStats_perm_norm{biased+1},...
        withinVisitStats_allm_norm{biased+1}] = ...
        emgAnalysis.plotRes2WayMixedAnovaFromR(...
        dataName, msNames, bothLegNormParamDisplayName, saveResAndFigure, ...
        resDir, curBiasRmCond, figTitlePrefix, [], useBootPermData, connectSub, ...
        crossCorrectedOutcome);

    % Generate a data table for the paper: need per effect (interaction, 2 main effect), will have 5columns: beta mean, ES observed, ES CI, p-value, specificty p-value
    resultTable{biased+1} = emgAnalysis.emgRegressionHelper.summarize2wayAnovaInTable(dataPerM_norm{biased+1},...
        dataTable_norm{biased+1}, msNames,saveResAndFigure,resDir,[dataName '_' folderTag], useBootPermData);

    % Step 1.3. Report assumption violation stats
    asmpCheckResDir = [eval(['resDir' folderTag 'Base']) filesep dataName filesep 'ResultGeneratedData' filesep 'ROutput' filesep];
    [aspcheck_table_perMs,aspcheck_table_allMs] = emgAnalysis.aiUtils.summarizeAssumptionChecks(msNames, ...
        bothLegNormParamDisplayName, dataName, asmpCheckResDir);
    
    if saveResAndFigure
        %save the table
        resDir = [eval(['resDir' folderTag 'Base']) filesep dataName filesep 'anova2wayMixed' filesep 'stage2AssumptionChecks' filesep];
        if ~isfolder(resDir), mkdir(resDir); end
        save([resDir dataName 'checkResSummaryTable.mat'],...
            'aspcheck_table_perMs','aspcheck_table_allMs')
        writetable(aspcheck_table_allMs,[resDir dataName 'checkRes_allMs.csv'])
        writetable(aspcheck_table_perMs,[resDir dataName 'checkRes_perMs.csv'])

        resDir = [eval(['resDir' folderTag 'Base']) filesep dataName filesep 'ResultGeneratedData' filesep];
        dataTablePerM = dataTable_norm{biased+1};
        dataAllM = dataAllM_norm{biased+1};
        dataPerM = dataPerM_norm{biased+1};
        save([resDir dataName '_DataTableStructInPlot.mat'],"dataTablePerM","dataAllM","dataPerM");
    end

    % Step 1.4. Plot follow-up results (not in the paper: figureMode 'all' only)
    if paperOnly, continue; end
    resDir = [eval(['resDir' folderTag 'Base']) filesep dataName filesep 'anova2wayMixed' filesep resDirCorrection filesep];
    followupFig_norm{biased+1} = emgAnalysis.plotFollowupRawData(dataPerM_norm{biased+1}, dataAllM_norm{biased+1}, ...
        eval(['base' folderTag 'RefDir']), baseStartStride, baseEndStride, ...
        dataName, msNames, bothLegNormParamDisplayName, saveResAndFigure, resDir, curBiasRmCond,[],[], figTitlePrefix);
end

%% Step1.5. Compare against outlier removed data (sensitiivty test to evaluate the robustness of conclusions to outliers)
fprintf('\n Plot outlier removed data for comparisons.\n');
% Step1. Set up EMG specific parameter names
dataName = 'emgnorm_outlierRmd';%'emgnorm';
bothLegNormParamDisplayName = 'avgNormBothLegs';

%reset variable.
dataTable_outlierRmd = {}; f_outlierRmd = {}; dataPerM_outlierRmd = {}; 
dataAllM_outlierRmd = {}; 
withinVisitStats_perm_normOutlierRmd = {}; withinVisitStats_allm_normOutlierRmd = {};
%do for both unbiased (main) and biased (for sensitivity)
%The plots of the outlier-removed data are not in the paper (figureMode
%'all' only); the comparison reported in the text is Step 3 below, which
%reads the R output directly.
sensitivityCases = 0; %0 = unbiased; biased case not supported anymore (not run in the latest code)
if paperOnly, sensitivityCases = []; end %skip the loop
for biased = sensitivityCases
    % Step1.2 get R's output data and plot it.
    if ~biased
        folderTag = 'Unbiased';
        curBiasRmCond = biasRmCond;
        figTitlePrefix = folderTag;
    else
        folderTag = 'Biased';
        curBiasRmCond = [];
        figTitlePrefix = [folderTag ' Observed CI'];
    end

    %always used observed data
    useBootPermData = false; %sensitivity, bootstrapping was not run, use observed.
        
    resDir = [eval(['resDir' folderTag 'Base']) filesep dataName filesep];
    [dataTable_outlierRmd{biased+1}, f_outlierRmd{biased+1}, ...
        dataPerM_outlierRmd{biased+1}, dataAllM_outlierRmd{biased+1},...
        withinVisitStats_perm_normOutlierRmd{biased+1}, withinVisitStats_allm_normOutlierRmd{biased+1}] = ...
            emgAnalysis.plotRes2WayMixedAnovaFromR(...
            dataName, msNames, bothLegNormParamDisplayName, saveResAndFigure, ...
            resDir, curBiasRmCond, figTitlePrefix, [], useBootPermData, connectSub, ...
            crossCorrectedOutcome);
    % Generate a data table for easy writing: need per effect (interaction, 2 main effect), will have for each effect: beta mean, ES observed, ES CI, p-value, specificty p-value
    copyToClip = false;
    resultTable_outlierRmd{biased+1} = emgAnalysis.emgRegressionHelper.summarize2wayAnovaInTable(dataPerM_outlierRmd{biased+1},...
        dataTable_outlierRmd{biased+1}, msNames,saveResAndFigure,resDir,[dataName '_' folderTag], useBootPermData, [], copyToClip);
end

%% Step1.5 Sensitivity analysis ------ TODO
% % 1.3.2. get the other data that don't have additional plots
% % 1st get per cell var model
% sensiDataName = emgAnalysis.emgConsts.sensiVarPerCellName; %'varPerCell' (have to use exact name)
% plotRawAnovaBar = false;  %no new data to plot, this ran the same data as main just with variable variance per cell
% sensiDataDir = [resDir filesep 'ResultGeneratedData'...
%                 filesep 'ROutput' filesep];
% [f_sens_vs_varPerCell, dataTable_sens_vs_varPerCell, f_sens_vs_varPerCell, dataPerM_sens_vs_varPerCell, dataAllM_sens_vs_varPerCell] = emgAnalysis.obsolete_runSensitivityAnalysis(dataPerM, dataAllM, ...
%     sensiDataDir, dataName, msNames, bothLegNormParamDisplayName, ...
%     saveResAndFigure, resDir, sensiDataName,...
%     plotRawAnovaBar);
% 
% %1.3.3. next get bootstrapped mean vs observed
% f_sens_vs_btstrp = emgAnalysis.obsolete_plotSensitivityAnalysisBootMean(dataPerM, dataAllM,...
%     dataName, msNames, saveResAndFigure, resDir);
% 
% %TODO: verify the results make sense against the raw data plotted and verify the
% %raw data makese sense

%% Section 2. Regression betas.
close all; clc; %the figure might be too heavy to keep all on screen
fprintf('\n==========================================================\n');
fprintf('  SECTION: REG BETA anov for condition %s, startStride: %d, endStide: %d\n',...
    'Adaptation',adaStartStride, adaEndStride);
fprintf('==========================================================\n');
% Step3.1. Set up parameters
dataGeneralName = 'regbeta';
suffix = {'coef_lowvif_x1react','coef_lowvif_x2context','R2_lowvif'};
% ,'coef_x2only_x2context',...
    % 'cos_y_x2context','R2','R2_x2contextonly'};

%Step3.2. Get ANOVA results and plot. pass [] for both legs there is
% only per muscle parameters here.

%reset variables
dataTablePerM_reg = {}; dataTableAllM_reg = {}; 
DataAllM_reg = {}; DataPerM_reg = {};
fAllM_reg  = {}; fPerM_reg  = {}; 
followupFig_reg = {};
withinVisitStats_perm_reg = {};
withinVisitStats_allm_reg = {};
resultTable_reg = {};

%do for both unbiased (main) and biased (for sensitivity)
for biased = 0%:1  %biased case not supported anymore (not run in the latest code)
    for sfi = 1:numel(suffix)
        close all; clc
        if ismember(suffix{sfi},{'R2','R2_x2contextonly','coef_all_x1react','coef_all_x2context','coef_lowvif_x1react_outlierRmd', 'coef_lowvif_x2context_outlierRmd'})
            useBootPermData = false; %these are sensitivity analysis only, no boot perm done.
            if ~biased
                curBiasRmCond = biasRmCond;
                folderTag = 'Unbiased';
            else
                curBiasRmCond = [];
                folderTag = 'Biased';
            end
            figTitlePrefix = [folderTag ' Observed CI'];
            
            if ismember(suffix{sfi},{'coef_lowvif_x1react_outlierRmd', 'coef_lowvif_x2context_outlierRmd'})
                plotFollowUp = false;
            else
                plotFollowUp = true;
            end
        else
            if ~biased
                useBootPermData = true; %Unbiased, and main analysis, use boot CI and perm p-value
                curBiasRmCond = biasRmCond;
                folderTag = 'Unbiased';
                figTitlePrefix = folderTag;
            else
                useBootPermData = false; %biased no bootstrapping done
                curBiasRmCond = [];
                folderTag = 'Biased';
                figTitlePrefix = [folderTag ' Observed CI'];
            end
            plotFollowUp = true;
        end
        if paperOnly && ~ismember(suffix{sfi}, {'coef_lowvif_x1react','coef_lowvif_x2context'})
            plotFollowUp = false; %only the x1react/x2context follow-ups are in the paper (Figs S2, S4)
        end
        resDir = [eval(['resDir' folderTag 'Base']) filesep dataGeneralName filesep suffix{sfi} filesep];

        % Step1.2 get R's output data and plot it.
        %figureMode 'paper': per-muscle models only (the pooled all-muscle
        %model plots are not in the paper; without them the follow-up
        %figures show the per-muscle panels only)
        allMsCases = 0:1; if paperOnly, allMsCases = 0; end
        dataTableAllM_reg{biased+1, sfi} = []; DataAllM_reg{biased+1, sfi} = []; %stay empty when paperOnly
        for allMs = allMsCases %first do per m, then do all Ms               
            if allMs 
                %needs work ,this one also has no data to plot individually 
                %This script loads the raw data from 1st arg, and muscleName or
                %both leg names were used as the ending sufffix to load R data
               [dataTableAllM_reg{biased+1, sfi}, fAllM_reg{biased+1, sfi}, ...
                   DataAllM_reg{biased+1, sfi}, withinVisitStats_allm_reg{biased+1, sfi}] = ...
                    emgAnalysis.plotRes2WayMixedAnovaFromR_msRandEffMdl(...
                        suffix{sfi}, msNames, saveResAndFigure, ...
                        resDir, curBiasRmCond, useBootPermData, connectSub, ...
                        figTitlePrefix, crossCorrectedOutcome);
               %TODO: add support for table output
            else
                [dataTablePerM_reg{biased+1, sfi}, fPerM_reg{biased+1, sfi}, ...
                    DataPerM_reg{biased+1, sfi}, withinVisitStats_perm_reg{biased+1, sfi}] = ...
                    emgAnalysis.plotRes2WayMixedAnovaFromR(...
                        suffix{sfi}, msNames, [], saveResAndFigure, ...
                        resDir, curBiasRmCond, figTitlePrefix, [], ...
                        useBootPermData,connectSub, crossCorrectedOutcome);

                %write data to table, for now support per M only
                % Generate a data table for easy writing: need per effect (interaction, 2 main effect), will have for each effect: beta mean, ES observed, ES CI, p-value, specificty p-value
                copyToClip = false;
                resultTable_reg{biased+1, sfi} = emgAnalysis.emgRegressionHelper.summarize2wayAnovaInTable(...
                    DataPerM_reg{biased+1, sfi}, dataTablePerM_reg{biased+1, sfi},...
                    msNames,saveResAndFigure,resDir,[suffix{sfi} '_' folderTag], useBootPermData, [], copyToClip);
            end

            % Step 1.3. Report assumption violation stats
            asmpCheckResDir = [eval(['resDir' folderTag 'Base']) filesep dataGeneralName filesep suffix{sfi} filesep 'ResultGeneratedData' filesep 'ROutput' filesep];
            %pass a space holder string to bothLegs to trigger the check,
            %but the check for both legs will not use the leg name, will
            %load descriptive_q1_pooled_<dataName>_assumption_checks.csv
            %instead.
            [aspcheck_table_perMs,aspcheck_table_allMs] = emgAnalysis.aiUtils.summarizeAssumptionChecks(msNames, ...
                'allMs', suffix{sfi}, asmpCheckResDir);
            
            if saveResAndFigure
                %save the table
                curResDir = [resDir filesep 'anova2wayMixed' filesep 'stage2AssumptionChecks' filesep];
                if ~isfolder(curResDir), mkdir(curResDir); end
                save([curResDir suffix{sfi} 'checkResSummaryTable_' folderTag '.mat'],...
                    'aspcheck_table_perMs','aspcheck_table_allMs')
                writetable(aspcheck_table_allMs,[curResDir suffix{sfi} 'checkRes_allMs_' folderTag '.csv'])
                writetable(aspcheck_table_perMs,[curResDir suffix{sfi} 'checkRes_perMs_' folderTag '.csv'])
            end
        end

        % Step 1.4. Plot follow-up results
        if plotFollowUp
            curResDir = [resDir filesep 'anova2wayMixed' filesep resDirCorrection filesep];
            if paperOnly %save straight to <outputRoot>/<element>/ (Figs S3, S4)
                curResDir = emgAnalysis.io.paperDir(emgAnalysis.io.paperElement(suffix{sfi}, 'followup'));
            end
            followupFig_reg{biased+1, sfi} = emgAnalysis.plotFollowupRawData(DataPerM_reg{biased+1, sfi}, ...
                DataAllM_reg{biased+1, sfi}, [eval(['base' folderTag 'RefDir']) filesep dataGeneralName], ...
                baseStartStride, baseEndStride, ...
                suffix{sfi}, msNames, [], saveResAndFigure, curResDir, curBiasRmCond,[],[], figTitlePrefix);
        end

        if saveResAndFigure
            curResDir = [resDir filesep filesep 'ResultGeneratedData' filesep];
            dataTableAllM = dataTableAllM_reg{biased+1, sfi};
            dataTablePerM = dataTablePerM_reg{biased+1, sfi};
            dataAllM = DataAllM_reg{biased+1, sfi};
            dataPerM = DataPerM_reg{biased+1, sfi};
            save([curResDir suffix{sfi} '_DataTableStructInPlot.mat'],'dataTableAllM',"dataTablePerM","dataAllM","dataPerM");
        end
    end
end

%% Step 2.2. Regression betas sensitivity to outlier analysis.
close all; clc; %the figure might be too heavy to keep all on screen
fprintf('\n Plot regbeta outlier removed data for comparisons.\n');
% Step3.1. Set up parameters
dataGeneralName = 'regbeta';
suffix = {'coef_lowvif_x1react_outlierRmd', 'coef_lowvif_x2context_outlierRmd'};

%Step3.2. Get ANOVA results and plot. pass [] for both legs there is
% only per muscle parameters here.

%reset variables
dataTablePerM_reg_outlierRmd = {}; dataTableAllM_reg_outlierRmd = {}; 
DataAllM_reg_outlierRmd = {}; DataPerM_reg_outlierRmd = {};
fAllM_reg_outlierRmd  = {}; fPerM_reg_outlierRmd  = {}; 

%do for both unbiased (main) and biased (for sensitivity)
%Not in the paper (figureMode 'all' only); see Step 3 for the comparison
%reported in the text.
sensitivityCases = 0; %0 = unbiased; biased case not supported anymore (not run in the latest code)
if paperOnly, sensitivityCases = []; end %skip the loop
for biased = sensitivityCases
    for sfi = 1:numel(suffix)
        close all; clc
        useBootPermData = false; %these are sensitivity analysis only, no boot perm done.
        if ismember(suffix{sfi},{'R2','R2_x2contextonly','coef_all_x1react','coef_all_x2context'})
            if ~biased
                curBiasRmCond = biasRmCond;
                folderTag = 'Unbiased';
            else
                curBiasRmCond = [];
                folderTag = 'Biased';
            end
            figTitlePrefix = [folderTag ' Observed CI'];
        else
            if ~biased
                curBiasRmCond = biasRmCond;
                folderTag = 'Unbiased';
                figTitlePrefix = folderTag;
            else
                curBiasRmCond = [];
                folderTag = 'Biased';
                figTitlePrefix = [folderTag ' Observed CI'];
            end
        end
        resDir = [eval(['resDir' folderTag 'Base']) filesep dataGeneralName filesep suffix{sfi} filesep];

        % Step1.2 get R's output data and plot it.
        for allMs = 0:1 %first do per m, then do all Ms               
            if allMs 
                %needs work ,this one also has no data to plot individually 
                %This script loads the raw data from 1st arg, and muscleName or
                %both leg names were used as the ending sufffix to load R data
               [dataTableAllM_reg_outlierRmd{biased+1, sfi}, fAllM_reg_outlierRmd{biased+1, sfi}, ...
                   DataAllM_reg_outlierRmd{biased+1, sfi}] = ...
                        emgAnalysis.plotRes2WayMixedAnovaFromR_msRandEffMdl(...
                            suffix{sfi}, msNames, saveResAndFigure, ...
                            resDir, curBiasRmCond, useBootPermData, connectSub, ...
                            figTitlePrefix, crossCorrectedOutcome);
            else
                [dataTablePerM_reg_outlierRmd{biased+1, sfi}, fPerM_reg_outlierRmd{biased+1, sfi}, ...
                    DataPerM_reg_outlierRmd{biased+1, sfi}] = ...
                        emgAnalysis.plotRes2WayMixedAnovaFromR(...
                            suffix{sfi}, msNames, [], saveResAndFigure, ...
                            resDir, curBiasRmCond, figTitlePrefix, [], ...
                            useBootPermData,connectSub, crossCorrectedOutcome);

                                %write data to table, for now support per M only
                % Generate a data table for easy writing: need per effect (interaction, 2 main effect), will have for each effect: beta mean, ES observed, ES CI, p-value, specificty p-value
                copyToClip = false;
                resultTable_reg_outlierRmd{biased+1, sfi} = emgAnalysis.emgRegressionHelper.summarize2wayAnovaInTable(...
                    DataPerM_reg_outlierRmd{biased+1, sfi}, dataTablePerM_reg_outlierRmd{biased+1, sfi},...
                    msNames,saveResAndFigure,resDir,[suffix{sfi} '_' folderTag], useBootPermData, [], copyToClip);
            end
        end
    end
end
 
%% Step 3. Print out sensitivity results to see how much ES changed and how does the categories changed for all outcomes (EMGnorm and regbeta)
close all; clc
datCategories = {'emgnorm','regbeta'};
for dIdx = 1:numel(datCategories)
    if strcmpi(datCategories{dIdx},'emgnorm')
        curDataName = {datCategories{dIdx}};
        additionalDir = '';
        bothLegNormParamDisplayName = 'avgNormBothLegs';
    else
        curDataName = {'coef_lowvif_x1react','coef_lowvif_x2context'};
        additionalDir = ['regbeta' filesep];
        bothLegNormParamDisplayName = '';
    end
    for d = curDataName
        dataName = d{1};
        for biased = 0%:1  %biased case not supported anymore (not run in the latest code)
            % build the root directory to load data
            if ~biased
                folderTag = 'Unbiased';
                curBiasRmCond = biasRmCond;
            else
                folderTag = 'Biased';
                curBiasRmCond = [];
            end    
            resDir = [eval(['resDir' folderTag 'Base']) filesep additionalDir dataName filesep 'ResultGeneratedData' filesep 'ROutput' filesep];
            resDirOutlierRmd = strrep(resDir, dataName, [dataName '_outlierRmd']);

            %reset the cell array of paths to load csv from.
            origESPath = {}; outlierRmdESPath = {};
            for m = msNames
                origESPath{end+1} = sprintf('%s%s%sr_per_muscle_2way_effects_%s_%s.csv',resDir, 'perMs', filesep, dataName,m{1});
                outlierRmdESPath{end+1} = sprintf('%s%s%sr_per_muscle_2way_effects_%s_%s.csv',resDirOutlierRmd, 'perMs', filesep, [dataName '_outlierRmd'],m{1});
            end
            %now add the allms path.
            origESPath{end+1} = sprintf('%s%s%sr_q1_pooled_effects_%s.csv',resDir, 'allMs', filesep, dataName);
            outlierRmdESPath{end+1} = sprintf('%s%s%sr_q1_pooled_effects_%s.csv',resDirOutlierRmd, 'allMs', filesep, [dataName '_outlierRmd']);    

            fprintf('\n ES category comparisons for: %s', dataName)
            results = emgAnalysis.aiUtils.compareEta2Categories(origESPath, outlierRmdESPath,...
                [msNames,'pooled'],[msNames,'pooled'],'original','outlierRmd');
            eval(['cmpES_origVsOutlierRmd_' dataName '= results;']);
            clear results

            %TODO: get the sign.
        %     useBootPermData = false;
        %     [effect_size_mean_interaction,effect_size_mean_grp,effect_size_mean_vis,...
        %     effect_size_ci_interaction,effect_size_ci_grp,effect_size_ci_vis] = ...
        %             emgAnalysis.emgRegressionHelper.setupEffctSizeForPlotting(effectSizeToPlot, ...
        %             nMuscle, DataPerM_reg_outlierRmd.effect_sizes, DataPerM_reg_outlierRmd.betas,useBootPermData);
        end
    end
end
%% Step 3.3. Sensitivity analysis --- TODO
% close all; 
% bothLegName = 'RESERVED_regbeta'; %reserved string to let helper to know to get regbeta allM data with the 1|muscle + 1|sub model
% %regbeta needs special handling becuase the emgnorm and cos22 both legs
% %were done exactly the same way as a perM parameter, it uses a new
% %parameter called avgNormBothLegs which has its own timecoureses (raw data)
% %and model fitting results (1model per parameter)
% %Vs in regbeta, it used the same raw data like perM parameter except all
% %muscles data were used and combined into 1 model with 1|muscle + 1|sub,
% %here the raw data comes from per muscle but the fitted data comes from 
% % results in allM (1 model combining 20 parameters
% %where 20 = # of muscles). The output figure we want is slightly different
% %where I want to differentiate the raw data by muscle vs just scatter them
% %with random jitter.
% for sfi = 1:numel(suffix)
% 
%     % 3.3.2. contrast the full models with high or low vif
%     % X:\Shuqi\YANirsAutomaticityStudy\OAvsYAResults\Group_21YA_21OA\EMG\EMGV4_norm_cos\NormByTMFast\regbeta_anova_earlyAdapt6_30\
%     % coef_lowvif_x2context\ResultGeneratedData\ROutput\allMs\sensitivity
%     cursuffix = regexprep(suffix{sfi},'lowvif','all');
%     resDir = [resDirBaseCur filesep suffix{sfi} filesep];
%     sensiresDir = [resDirBaseCur filesep cursuffix filesep];
%     plotRawAnovaBar = true; 
%     sensiDataName = cursuffix; %'varPerCell' (have to use exact name)
%     [f_sens_vsnull, dataTable_sens_vsnull, f_sens_vsnull, dataPerM_sens_vsnull, ...
%         dataAllM_sens_vsnull]  = emgAnalysis.obsolete_runSensitivityAnalysis(DataPerM{sfi}, DataAllM{sfi}, ...
%         sensiresDir, cursuffix, msNames, bothLegName, ...
%         saveResAndFigure, resDir, sensiDataName,...
%         plotRawAnovaBar);
% 
%     % 3.3.3. contrast the variable variance per cell model
%     sensiDataName = emgAnalysis.emgConsts.sensiVarPerCellName; %'varPerCell' (have to use exact name)
%     plotRawAnovaBar = false;  %no new data to plot, this ran the same data as main just with variable variance per cell
%     resDir = [resDirBaseCur filesep suffix{sfi} filesep];
% 
%     sensiDataDir = [resDir filesep 'ResultGeneratedData'...
%                     filesep 'ROutput' filesep];
%     [f_sens_vs_varPerCell, dataTable_sens_vs_varPerCell, f_sens_vs_varPerCell, ...
%         dataPerM_sens_vs_varPerCell, dataAllM_sens_vs_varPerCell] = ...
%         emgAnalysis.obsolete_runSensitivityAnalysis(DataPerM{sfi}, DataAllM{sfi}, ...
%             sensiDataDir, suffix{sfi}, msNames, bothLegName, ...
%             saveResAndFigure, resDir, sensiDataName,...
%             plotRawAnovaBar);
% 
%     % 3.3.4 vs bootstrapping mean
%     resDir = [resDirBaseCur filesep suffix{sfi} filesep];
%     f_sens_vs_btstrp = emgAnalysis.obsolete_plotSensitivityAnalysisBootMean(DataPerM{sfi}, ...
%         DataAllM{sfi}, suffix{sfi}, msNames, saveResAndFigure, resDir);
% end

%% 
diary off

