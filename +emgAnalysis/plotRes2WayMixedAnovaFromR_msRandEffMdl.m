function [dataTable, f, rDataAllM, withinVisitStat] = plotRes2WayMixedAnovaFromR_msRandEffMdl(...
    dataName, msNames, saveResAndFigure, resDir, biasRmCond,...
    useBootPermData, connectSub, figTitlePrefix, crossCorrectedOutcome, ...
    condToGet, strideStart, strideEnd,effectSizeToPlot, n_boot_perm, ...
    printRes, plotRes, alpha)
    % very similar to plotRes2WayMixedAnovaFromR but focusing on plotting
    % the model with all muscles and random effect as 1|muscle + 1|sub
    %
    % [OUTPUT]
    % Return the figure handle as well as the data loaded   
    %
    %[INPUT]
    % - dataName: the specific name used in file name to load data, will
    % also be used in figure titles to identify the figure. If want to use
    % more identifiers in the title, pass them in the figTitlePrefix
    %OPTIONAL: bothLegName, if not provided will not plot figure for both
    %legs.
    %if msNames is empty will not run the per muscle plot
    %set up default parameters if not given
    % - linkYs: boolean whether or not link the raw data boxplot's yaxis
    
    % set up default params
     if nargin < 5|| isempty(biasRmCond)
        biased = true; %default load unbiased.
        biasRmCond = [];
    else
        biased = false; %unbias cond provided, not biased
    end
    if nargin < 6 || isempty(useBootPermData)
        useBootPermData = true; %default use bootstrapped CI and permutated p-value, and mean from observed value
    end
    if nargin < 7 || isempty(connectSub)
        subjectCol = '';
    else
        %connect, so provided subject ID column name
        subjectCol = 'subID';
    end
    if nargin < 8|| isempty(figTitlePrefix)
        figTitlePrefix = '';
    end
    if nargin < 9|| isempty(crossCorrectedOutcome)
        crossCorrectedOutcome = {}; %default no cross outcome correction
    end
    if nargin < 10 || isempty(condToGet)|| isempty(strideStart)|| isempty(strideEnd)
        condToGet = 'Adaptation'; % by default get adaptation stride 6-30
        strideStart = 6;
        strideEnd = 30;
    end
    if nargin < 13 || isempty(effectSizeToPlot)
        effectSizeToPlot = 'eta_sq';
    end
    %number of iterations in bootstrapping and permutation, link them for
    %simplicity
    if nargin < 14 || isempty(n_boot_perm) 
        n_boot_perm = 5000;
    end
    if nargin < 15 || isempty(printRes)
        printRes = true; 
    end
    if nargin < 16 || isempty(plotRes)
        plotRes = false;
    end
    if nargin < 17 || isempty(alpha)
        alpha = utils.autoStudyConst.alpha_val;
    end

    % setup constants that do not change
    grpLabels = {'YA','OA'};
    %this will not really be used, reserved to indicate it's pooled and
    %trigger entering the allM if condition
    bothLegName = 'allMs';  %in/out file format is dataName_bothlegName (e.g., x1_lowvif_react_allM)
    
    %% Set up directory to load save data and figures
    %data to load previous step's results.
    prevResDataDir = [resDir filesep 'ResultGeneratedData' filesep];
    
    %directory to save current step's output figure.
    resDirCorrection = emgAnalysis.emgRegressionHelper.getCorrectionDir(crossCorrectedOutcome);
    figSaveDir = [resDir filesep 'anova2wayMixed' filesep resDirCorrection filesep];
    rDataDir = [prevResDataDir 'ROutput' filesep];   
    if saveResAndFigure
        if ~isfolder(resDir), mkdir(resDir); end
        if ~isfolder(prevResDataDir), mkdir(prevResDataDir); end
        if ~isfolder(rDataDir), mkdir(rDataDir); end
        if ~isfolder(figSaveDir), mkdir(figSaveDir); end
        % dateStamp     = char(datetime);
        % dateStamp     = regexprep(dateStamp,{' ',':'},{'-','-'});
        % diaryFileName = [figSaveDir filesep 'log-2waymixedanova-muscleRandEfectMdl-with-boot-perm-fromR-withdata-' dataName ...
        %     '_normedBy_' char(normMtd) '_rmBadMs_' char(badMsRemoveMethod) ...
        %     condToGet num2str(strideStart) '_' num2str(strideEnd) 'strides' dateStamp '.log'];
        % diary(diaryFileName)
    end
    
    %% Load data table created from previous steps (to plot raw data)
    %load the raw data for plotting the raw data bar plots (load the per M
    %data)
    if biased
        dataTable = load(sprintf('%s%sData_%s_%d_%dStrides_%s.mat',prevResDataDir, ...
            filesep, condToGet, strideStart, strideEnd, dataName));
    else
        dataTable = load(sprintf('%s%sData_%s_%d_%dStrides_%s_unbiasedBy%s.mat',prevResDataDir, ...
            filesep, condToGet, strideStart, strideEnd, dataName, biasRmCond));
    end
    dataTable = dataTable.dataTable;
    
    %change it to long format with muscle stacked 
    newtable = array2table(repmat([dataTable.group, dataTable.visit, dataTable.subID],numel(msNames),1));
    newtable.Properties.VariableNames = {'group','visit','subID'};
    newtable.muscles = reshape(repmat(msNames,height(dataTable),1),[],1);
    newtable.([dataName ' ' bothLegName]) = reshape(dataTable{:,msNames},[],1);
    dataTable = newtable; clear newtable
    
    %% Step 1. Get results from R's ANOVA and visualize them.
    %initialize return parameter
    rDataAllM= struct();

    % Step 1.1. Read R output back
    allMRDataDir = [rDataDir filesep 'allMs' filesep];
    plotPooled = true;
    %Now load the allms results from R load .csv files in format: 
    % r_q1_pooled_boot_betas_coef_lowvif_x1react where muscle_name is the
    % 1st arg into the function and emgnorm is the 2nd arg
    fprintf('\nGetting data from R for all muscles running the 1|muscle + 1|sub model');
    [rDataAllM.betas_allMs, rDataAllM.effect_sizes_allMs, ...
        rDataAllM.perm_pvals_allMs, rDataAllM.boot_results_allMs, rDataAllM.followups] = ...
            emgAnalysis.aiUtils.getEMGNormStats_fromR([], dataName, ...
                allMRDataDir, biased, plotPooled, crossCorrectedOutcome, ...
                n_boot_perm, n_boot_perm, printRes, plotRes);
   
    %read Multiple correction result back from R
    %reserved values to indicate plot only 1 leg in the helper plotting
    %functions.
    perMs = false; msPerLeg = 'both'; nMuscles = 1;
    [rDataAllM.main_fdr, rDataAllM.followup_fdr] = ...
        emgAnalysis.emgRegressionHelper.extractFdrFromR(allMRDataDir, dataName, ...
            perMs, alpha, msNames, crossCorrectedOutcome);
    
    %get threshold string and value to use as reference lines on the figure
    [~,~, esThresh,esThreshLbl,esLabel]=...
        emgAnalysis.emgRegressionHelper.setupEffectSizePlotParams(effectSizeToPlot);

    % extract interaction effectsize, then main effect size, for plotting, using the same effect size type        
    [effect_size_mean_interaction,effect_size_mean_grp,effect_size_mean_vis,...
        effect_size_ci_interaction,effect_size_ci_grp,effect_size_ci_vis,...
        betas_interaction, betas_grp, betas_vis,...
        betas_ci_interaction, betas_ci_grp, betas_ci_vis] = ...
            emgAnalysis.emgRegressionHelper.setupEffctSizeForPlotting(effectSizeToPlot, ...
            nMuscles, rDataAllM.effect_sizes_allMs, rDataAllM.betas_allMs,useBootPermData);

    % get # of samples in OAPre, OAPost, YAPre, YAPost to display on the figure
    %use column name convention created above.
    n_pergrp_allms = [sum(~isnan(dataTable.([dataName ' ' bothLegName])(dataTable.group =='OA' & dataTable.visit == 'Pre')));...
        sum(~isnan(dataTable.([dataName ' ' bothLegName])(dataTable.group =='OA' & dataTable.visit == 'Post')));...
        sum(~isnan(dataTable.([dataName ' ' bothLegName])(dataTable.group =='YA' & dataTable.visit == 'Pre')));...
        sum(~isnan(dataTable.([dataName ' ' bothLegName])(dataTable.group =='YA' & dataTable.visit == 'Post')));];

    %% Step 1.2. Plot the effect size and raw data for the overall model with all muscles
    fprintf('  Generate figure for parameter with bothlegs. Perform multiple comparison correction using p-values permutation? %s — data for all Ms\n',string(useBootPermData));
    
    horizontalBar = true; %effect bar do horiziontal.
    % plot the main and interaction effect size
    f(1) = emgAnalysis.aiUtils.plotEffectSizeBars([dataName ' ' bothLegName], msPerLeg, ...
            rDataAllM.main_fdr, rDataAllM.followup_fdr, ...
            effect_size_mean_grp, effect_size_mean_vis, effect_size_mean_interaction, ...
            effect_size_ci_grp, effect_size_ci_vis, effect_size_ci_interaction, ...
            {bothLegName}, n_pergrp_allms,esThresh, esThreshLbl, esLabel, grpLabels,...
            n_boot_perm, useBootPermData, horizontalBar, figTitlePrefix);

    if saveResAndFigure
        set(gcf,'renderer','painters')
        saveas(f(1),[figSaveDir 'effectsize_observed_and_boot_' dataName '_' bothLegName])
        delete(findall(gcf, 'Type', 'Legend'));
        saveas(f(1),[figSaveDir 'effectsize_observed_and_boot_' dataName '_' bothLegName '.png'])
        saveas(f(1),[figSaveDir 'effectsize_observed_and_boot_' dataName '_' bothLegName], 'epsc')
    end

    % plot the main and interaction betas (not in the paper: figureMode 'all' only)
    if ~emgAnalysis.io.paperOnly()
        f(2) = emgAnalysis.aiUtils.plotBetaBars([dataName ' ' bothLegName], msPerLeg, ...
                rDataAllM.main_fdr, rDataAllM.followup_fdr, ...
                betas_grp, betas_vis, betas_interaction, ...
                betas_ci_grp, betas_ci_vis, betas_ci_interaction, ...
                {bothLegName}, n_pergrp_allms,[], grpLabels,...
                n_boot_perm, useBootPermData, horizontalBar, figTitlePrefix);

        if saveResAndFigure
            set(gcf,'renderer','painters')
            saveas(f(2),[figSaveDir 'betas_observed_and_boot_' dataName '_' bothLegName])
            delete(findall(gcf, 'Type', 'Legend'));
            saveas(f(2),[figSaveDir 'betas_observed_and_boot_' dataName '_' bothLegName '.png'])
            saveas(f(2),[figSaveDir 'betas_observed_and_boot_' dataName '_' bothLegName], 'epsc')
        end
    end
    
    horizontalBar = false;
    [f(3), withinVisitStat] = emgAnalysis.aiUtils.plotMusclePerLegSummaryPooled( ...
        [dataName ' ' bothLegName], numel(msNames)/2, dataTable, ...
        rDataAllM.main_fdr, rDataAllM.followup_fdr, ...
        effect_size_mean_grp, effect_size_mean_vis, effect_size_mean_interaction, ...
        effect_size_ci_grp,   effect_size_ci_vis,   effect_size_ci_interaction, ...
        msNames, esThresh, esThreshLbl, esLabel, grpLabels, ...
        horizontalBar, figTitlePrefix, []); %too many data points to connect

    if saveResAndFigure
        set(gcf,'renderer','painters')
        saveas(f(3),[figSaveDir 'rawdata_and_effSize_' dataName '_' bothLegName 'alignedByMs'])
        delete(findall(gcf, 'Type', 'Legend'));
        saveas(f(3),[figSaveDir 'rawdata_and_effSize_' dataName '_' bothLegName 'alignedByMs.png'])
        saveas(f(3),[figSaveDir 'rawdata_and_effSize_' dataName '_' bothLegName 'alignedByMs'],'epsc')
    end
    
    %% Turn off logging
    % diary off 
end