function [dataTable, f, rDataPerM,rDataAllM, withinVisitStats_perm, withinVisitStats_allm] = plotRes2WayMixedAnovaFromR(...
    dataName, msNames,bothLegName,saveResAndFigure, resDir, biasRmCond, ...
    figTitlePrefix, linkYs, useBootPermData, connectSub, crossCorrectedOutcome, ...
    condToGet, strideStart,strideEnd, effectSizeToPlot, n_boot_perm, printRes, plotRes, alpha)
    %set up data, saving folders, etc, 
    % then get data from R, and plot the results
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
    
    % set up default params
    if nargin < 6|| isempty(biasRmCond)
        biased = true; %default load unbiased.
        biasRmCond = [];
    else
        biased = false; %unbias cond provided, not biased
    end
    if nargin < 7|| isempty(figTitlePrefix)
        figTitlePrefix = '';
    end
    if nargin < 8|| isempty(linkYs)
        linkYs = []; %use default
    end
    if nargin < 9 || isempty(useBootPermData)
        useBootPermData = true; %default use bootstrapped CI and permutated p-value, and mean from observed value
    end
    if nargin < 10 || isempty(connectSub)
        subjectCol = '';
    else
        %connect, so provided subject ID column name
        subjectCol = 'subID';
    end
    if nargin < 11 || isempty(crossCorrectedOutcome)
        crossCorrectedOutcome = {}; %default no cross correction
    end
    if nargin < 12|| isempty(condToGet)|| isempty(strideStart)|| isempty(strideEnd)
        condToGet = 'Adaptation'; % by default get adaptation stride 6-30
        strideStart = 6;
        strideEnd = 30; %new default
    end
    if nargin < 15 || isempty(effectSizeToPlot)
        effectSizeToPlot = 'eta_sq';
    end
    %number of iterations in bootstrapping and permutation, link them for
    %simplicity
    if nargin < 16 || isempty(n_boot_perm) 
        n_boot_perm = 5000;
    end
    if nargin < 17 || isempty(printRes)
        printRes = true; 
    end
    if nargin < 18 || isempty(plotRes)
        plotRes = false;
    end
    if nargin < 19 || isempty(alpha)
        alpha = utils.autoStudyConst.alpha_val;
    end

    % setup constants that do not change
    grpLabels = {'YA','OA'};
        
    %% Set up directory to load save data and figures
    %data to load previous step's results.
    prevResDataDir = [resDir filesep 'ResultGeneratedData' filesep];

    %directory to save current step's output figure.
    resDirCorrection = emgAnalysis.emgRegressionHelper.getCorrectionDir(crossCorrectedOutcome);
    figSaveDir = [resDir filesep 'anova2wayMixed' filesep resDirCorrection filesep];
    %With figureMode 'paper', save the paper figures straight into their
    %element folders (<outputRoot>/<element>/, see emgAnalysis.io.paperDir).
    esSaveDir = figSaveDir; rawSaveDir = figSaveDir;
    if emgAnalysis.io.paperOnly()
        el = emgAnalysis.io.paperElement(dataName, 'effectsize');
        if ~isempty(el), esSaveDir = emgAnalysis.io.paperDir(el); end
        el = emgAnalysis.io.paperElement(dataName, 'rawdata');
        if ~isempty(el), rawSaveDir = emgAnalysis.io.paperDir(el); end
    end
    rDataDir = [prevResDataDir 'ROutput' filesep];   
    if saveResAndFigure
        if ~isfolder(resDir), mkdir(resDir); end
        if ~isfolder(prevResDataDir), mkdir(prevResDataDir); end
        if ~isfolder(rDataDir), mkdir(rDataDir); end
        if ~isfolder(figSaveDir), mkdir(figSaveDir); end
    end
    
    %% Load bad muscle removed data with updated norms
    %load raw data to plot the raw data bar plots
    if biased
        dataTable = load(sprintf('%s%sData_%s_%d_%dStrides_%s.mat',prevResDataDir, ...
            filesep, condToGet, strideStart, strideEnd, dataName));
    else
        dataTable = load(sprintf('%s%sData_%s_%d_%dStrides_%s_unbiasedBy%s.mat',prevResDataDir, ...
            filesep, condToGet, strideStart, strideEnd, dataName, biasRmCond));
    end
    dataTable = dataTable.dataTable;
    
    %% Step 3. Get results from R after ANOVA and visualize them
    %initialize return parameter
    rDataPerM = struct(); rDataAllM= struct();

    %% Step 3.1. When done from R, now read the output back
    %run perM if msName is not empty
    if ~isempty(msNames)
        nMuscle = numel(msNames);
        perMRDataDir = [rDataDir filesep 'perMs' filesep];
        plotPooled = false;
        for m = 1:nMuscle 
            fprintf('\nGetting data from R for ms %s, %d/%d',msNames{m},m,nMuscle);
            [rDataPerM.betas(m), rDataPerM.effect_sizes(m), rDataPerM.perm_pvals(m),...
                 rDataPerM.boot_results(m),rDataPerM.followups(m), rDataPerM.posthoc(m)]= ...
                emgAnalysis.aiUtils.getEMGNormStats_fromR(msNames{m}, dataName, ...
                perMRDataDir, biased, plotPooled, crossCorrectedOutcome, ...
                n_boot_perm, n_boot_perm, printRes, plotRes);
        end
    end
    
    if ~isempty(bothLegName) 
        plotPooled = true;
        allMRDataDir = [rDataDir filesep 'allMs' filesep];
        %Now load the allms, load .csv files in format: 
        % ('r_betas_emgnorm_%s.csv', muscle_name)) where muscle_name is the
        % 1st arg into the function and emgnorm is the 2nd arg
        fprintf('\nGetting data from R for all muscles with dataTable column name: %s',bothLegName);
        [rDataAllM.betas_allMs, rDataAllM.effect_sizes_allMs, ...
            rDataAllM.perm_pvals_allMs, rDataAllM.boot_results_allMs, rDataAllM.followups, ...
            rDataAllM.posthoc_allMs] = ...
            emgAnalysis.aiUtils.getEMGNormStats_fromR(bothLegName, dataName, ...
            allMRDataDir, biased, plotPooled, crossCorrectedOutcome, ...
            n_boot_perm, n_boot_perm, printRes, plotRes);
    end
    
    %% Step 3.2. Prepare data to plot the key effect size (interaction and main effect)
    %3.2.1. Get # of samples per muscle
    if ~isempty(msNames)
        % Step3. Run or extract multiple comparison corrected results.
        perMs = true;
        [rDataPerM.main_fdr, rDataPerM.followup_fdr] = emgAnalysis.emgRegressionHelper.extractFdrFromR(perMRDataDir, dataName, ...
            perMs, alpha, msNames, crossCorrectedOutcome);

        n_per_ms = nan(4,nMuscle);
        for m = 1:nMuscle
            n_per_ms(:,m) = [sum(~isnan(dataTable.(msNames{m})(dataTable.group =='OA' & dataTable.visit == 'Pre')));...
                sum(~isnan(dataTable.(msNames{m})(dataTable.group =='OA' & dataTable.visit == 'Post')));...
                sum(~isnan(dataTable.(msNames{m})(dataTable.group =='YA' & dataTable.visit == 'Pre')));...
                sum(~isnan(dataTable.(msNames{m})(dataTable.group =='YA' & dataTable.visit == 'Post')));];
        end
        
        %Step 3.2.2 Extract the effect size into proper format
        [~,~, esThresh,esThreshLbl,esLabel]=...
            emgAnalysis.emgRegressionHelper.setupEffectSizePlotParams(effectSizeToPlot);
        [effect_size_mean_interaction,effect_size_mean_grp,effect_size_mean_vis,...
            effect_size_ci_interaction,effect_size_ci_grp,effect_size_ci_vis,...
            betas_interaction, betas_grp, betas_vis,...
            betas_ci_interaction, betas_ci_grp, betas_ci_vis] = ...
                    emgAnalysis.emgRegressionHelper.setupEffctSizeForPlotting(effectSizeToPlot, ...
                    nMuscle, rDataPerM.effect_sizes, rDataPerM.betas,useBootPermData);
                
        %% Step 3.3. Plot the effect size with CI
        msPerLeg = numel(msNames) / 2;
        horizontalBar = true;
        f(1) = emgAnalysis.aiUtils.plotEffectSizeBars(dataName,msPerLeg, ...
                    rDataPerM.main_fdr, rDataPerM.followup_fdr, ...
                    effect_size_mean_grp, effect_size_mean_vis, effect_size_mean_interaction, ...
                    effect_size_ci_grp, effect_size_ci_vis, effect_size_ci_interaction, ...
                    msNames, n_per_ms,esThresh, esThreshLbl, esLabel, grpLabels,n_boot_perm, ...
                    useBootPermData, horizontalBar, figTitlePrefix);
        
        if saveResAndFigure
            set(gcf,'renderer','painters')
            saveas(f(1),[esSaveDir 'effectsize_observed_and_boot_' dataName])
            delete(findall(gcf, 'Type', 'Legend'));
            saveas(f(1),[esSaveDir 'effectsize_observed_and_boot_' dataName '.png'])
            saveas(f(1),[esSaveDir 'effectsize_observed_and_boot_' dataName '.epsc'])
        end

        %plot the betas with CI too to better understand the ES.
        %(not in the paper: figureMode 'all' only)
        if ~emgAnalysis.io.paperOnly()
            f(2) = emgAnalysis.aiUtils.plotBetaBars(dataName,msPerLeg, ...
                        rDataPerM.main_fdr, rDataPerM.followup_fdr, ...
                        betas_grp, betas_vis, betas_interaction, ...
                        betas_ci_grp, betas_ci_vis, betas_ci_interaction, ...
                        msNames, n_per_ms,[], grpLabels,n_boot_perm, ...
                        useBootPermData, horizontalBar, figTitlePrefix);

            if saveResAndFigure
                set(gcf,'renderer','painters')
                saveas(f(2),[figSaveDir 'betas_observed_and_boot_' dataName])
                delete(findall(gcf, 'Type', 'Legend'));
                saveas(f(2),[figSaveDir 'betas_observed_and_boot_' dataName '.png'])
                saveas(f(2),[figSaveDir 'betas_observed_and_boot_' dataName '.epsc'])
            end
        end
        
        %% Step 3.3. Plot the results with data, vertical bar graph with effect size in the middle, and sample size in the figure text.
        % Within-visit between-group brackets come from the R post-hoc
        % (Brunner-Munzel + Cliff's delta). If the post-hoc data is missing,
        % warn and DO NOT run any test in MATLAB (brackets simply omitted).
        posthocPerM = [];
        if isfield(rDataPerM, 'posthoc')
            posthocPerM = rDataPerM.posthoc;
        end
        if isempty(posthocPerM) || ~any(arrayfun(@(s) isfield(s,'available') && s.available, posthocPerM))
            warning(['plotRes2WayMixedAnovaFromR: per-muscle within-visit ' ...
                     'between-group post-hoc not available for "%s". Brackets ' ...
                     'will be omitted; no test is run in MATLAB.'], dataName);
        end
        horizontalBar = false; %plot 2 rows layout 1 row per leg.
        [f(3), withinVisitStats_perm]  = emgAnalysis.aiUtils.plotMusclePerLegSummary(dataName,msPerLeg, dataTable, ...
                rDataPerM.main_fdr, rDataPerM.followup_fdr, ...
                effect_size_mean_grp, effect_size_mean_vis, effect_size_mean_interaction, ...
                effect_size_ci_grp, effect_size_ci_vis, effect_size_ci_interaction, ...
                msNames, esThresh, esThreshLbl, esLabel, grpLabels, horizontalBar, ...
                figTitlePrefix, linkYs, subjectCol, [], [], posthocPerM);
        
        if saveResAndFigure
            set(gcf,'renderer','painters')
            saveas(f(3),[rawSaveDir 'rawdata_and_effSize_' dataName])
            delete(findall(gcf, 'Type', 'Legend'));
            saveas(f(3),[rawSaveDir 'rawdata_and_effSize_' dataName '.png'])
            saveas(f(3),[rawSaveDir 'rawdata_and_effSize_' dataName '.epsc'])
        end
    end

    %% Step 3.6. Plot the same results for the overall metric for both legs
    if ~isempty(bothLegName)
        msPerLeg = 'both'; nMuscles = 1;
        fprintf('  Generate figure for parameter with bothlegs. Plot data from permuted? (if 0 = plot observed data)? %s\n',string(useBootPermData));
        %Multiple correction in R was saved in the same perm file for the allMs model with
        %1|sub + 1|visit
        perMs = false;
        %TODO: check the return, might be wrong here
        [rDataAllM.main_fdr, rDataAllM.followup_fdr] = ...
            emgAnalysis.emgRegressionHelper.extractFdrFromR(allMRDataDir, dataName, ...
                perMs, alpha, msNames, crossCorrectedOutcome);

        % 5.2. extract interaction effectsize, then main effect size, for plotting, using the same effect size type        
        [effect_size_mean_interaction,effect_size_mean_grp,effect_size_mean_vis,...
            effect_size_ci_interaction,effect_size_ci_grp,effect_size_ci_vis,...
            betas_interaction, betas_grp, betas_vis,...
            betas_ci_interaction, betas_ci_grp, betas_ci_vis] = ...
                    emgAnalysis.emgRegressionHelper.setupEffctSizeForPlotting(effectSizeToPlot, ...
                    nMuscles, rDataAllM.effect_sizes_allMs, rDataAllM.betas_allMs,useBootPermData);

        % 5.3get # of samples in OAPre, OAPost, YAPre, YAPost to display on the figure
        n_pergrp_allms = [sum(~isnan(dataTable.(bothLegName)(dataTable.group =='OA' & dataTable.visit == 'Pre')));...
            sum(~isnan(dataTable.(bothLegName)(dataTable.group =='OA' & dataTable.visit == 'Post')));...
            sum(~isnan(dataTable.(bothLegName)(dataTable.group =='YA' & dataTable.visit == 'Pre')));...
            sum(~isnan(dataTable.(bothLegName)(dataTable.group =='YA' & dataTable.visit == 'Post')));];

        % 5.4 now plot the main and interaction effect size
        horizontalBar = true;
        f(3) = emgAnalysis.aiUtils.plotEffectSizeBars(dataName, msPerLeg, ...
                rDataAllM.main_fdr, rDataAllM.followup_fdr, ...
                effect_size_mean_grp, effect_size_mean_vis, effect_size_mean_interaction, ...
                effect_size_ci_grp, effect_size_ci_vis, effect_size_ci_interaction, ...
                {bothLegName}, n_pergrp_allms,esThresh, esThreshLbl, esLabel, grpLabels,...
                n_boot_perm, useBootPermData,horizontalBar,figTitlePrefix);

        if saveResAndFigure
            set(gcf,'renderer','painters')
            saveas(f(3),[esSaveDir 'effectsize_observed_and_boot_' dataName '_' bothLegName])
            delete(findall(gcf, 'Type', 'Legend'));
            saveas(f(3),[esSaveDir 'effectsize_observed_and_boot_' dataName '_' bothLegName '.png'])
            saveas(f(3),[esSaveDir 'effectsize_observed_and_boot_' dataName '_' bothLegName '.epsc'])
        end

        %plot the betas with CI too to better understand the ES.
        %(not in the paper: figureMode 'all' only)
        if ~emgAnalysis.io.paperOnly()
            f(4) = emgAnalysis.aiUtils.plotBetaBars(dataName, msPerLeg, ...
                    rDataAllM.main_fdr, rDataAllM.followup_fdr, ...
                    betas_grp, betas_vis, betas_interaction, ...
                    betas_ci_grp, betas_ci_vis, betas_ci_interaction, ...
                    {bothLegName}, n_pergrp_allms,[], grpLabels,...
                    n_boot_perm, useBootPermData,horizontalBar,figTitlePrefix);

            if saveResAndFigure
                set(gcf,'renderer','painters')
                saveas(f(4),[figSaveDir 'beta_observed_and_boot_' dataName '_' bothLegName])
                delete(findall(gcf, 'Type', 'Legend'));
                saveas(f(4),[figSaveDir 'beta_observed_and_boot_' dataName '_' bothLegName '.png'])
                saveas(f(4),[figSaveDir 'beta_observed_and_boot_' dataName '_' bothLegName '.epsc'])
            end
        end

        % 5.5 plot the raw data bar graph with effect size next to it
        % Within-visit between-group brackets come from the R post-hoc for the
        % pooled/bothLeg composite (only produced for emgnorm/bothLeg). If
        % missing, warn and DO NOT run any test in MATLAB.
        posthocAllM = [];
        if isfield(rDataAllM, 'posthoc_allMs')
            posthocAllM = rDataAllM.posthoc_allMs;
        end
        if isempty(posthocAllM) || ~(isfield(posthocAllM,'available') && posthocAllM.available)
            warning(['plotRes2WayMixedAnovaFromR: pooled (allMs) within-visit ' ...
                     'between-group post-hoc not available for "%s" (%s). Brackets ' ...
                     'will be omitted; no test is run in MATLAB. Note the pooled ' ...
                     'post-hoc is only generated for the emgnorm/bothLeg case.'], ...
                     dataName, bothLegName);
        end
        horizontalBar = false;
        [f(5), withinVisitStats_allm]  = emgAnalysis.aiUtils.plotMusclePerLegSummary(dataName, msPerLeg, dataTable, ...
                rDataAllM.main_fdr, rDataAllM.followup_fdr, ...
                effect_size_mean_grp, effect_size_mean_vis, effect_size_mean_interaction, ...
                effect_size_ci_grp, effect_size_ci_vis, effect_size_ci_interaction, ...
                {bothLegName}, esThresh, esThreshLbl, esLabel, grpLabels,horizontalBar,...
                figTitlePrefix, linkYs, subjectCol, [], [], posthocAllM);

        if saveResAndFigure
            set(gcf,'renderer','painters')
            saveas(f(5),[rawSaveDir 'rawdata_and_effSize_' dataName '_' bothLegName])
            delete(findall(gcf, 'Type', 'Legend'));
            saveas(f(5),[rawSaveDir 'rawdata_and_effSize_' dataName '_' bothLegName '.png'])
            saveas(f(5),[rawSaveDir 'rawdata_and_effSize_' dataName '_' bothLegName '.epsc'])
        end
    end
    
    %% Turn off logging
    % diary off 
end