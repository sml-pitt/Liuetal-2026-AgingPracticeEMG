function fig = plotFollowupRawData(dataPerM, dataAllM, baseRootDir, baseStartStride, ...
    baseEndStride, dataName, msNames, bothLegParamName, saveResAndFigure, resDir, ...
    biasRmCond, effectSizeToPlot, horizontalBar, figTitlePrefix,linkYs, alpha)
    %
    %[INPUT]
    %- dataAllM: can be empty, if so, will skip plotting the all data base
    %reference figures. 
    %[OUTPUT]
    %- return a cell array of figure handles in size 2x2 =  stages x [perm, allm]
    %
    %1) first load the data table, get the fdr values, tost values;
    %2) then call the plotting without effect size. 
    %3) then plot effect size bar with the main data, next to it plot the
    %follow up eta2P_obs, and fdr-pvalue
    
    % set up default params
    if nargin < 11|| isempty(biasRmCond)
        biased = true; %default load unbiased.
        biasRmCond = [];
    else
        biased = false; %unbias cond provided, not biased
    end
    if nargin < 12 || isempty(effectSizeToPlot)
        effectSizeToPlot = 'eta_sq';
    end
    if nargin < 13|| isempty(horizontalBar)
        horizontalBar = false; %default vertical layout
    end
    if nargin < 14|| isempty(figTitlePrefix)
        figTitlePrefix = '';
    end
    if nargin < 15|| isempty(linkYs)
        linkYs = []; %use default
    end
    if nargin < 16|| isempty(alpha)
        alpha = utils.autoStudyConst.alpha_val;
    end

    %set up unchanging params.
    grpLabels = {'YA','OA'};
    [~,~, esThresh,esThreshLbl,esLabel]=...
                emgAnalysis.emgRegressionHelper.setupEffectSizePlotParams(effectSizeToPlot);
    useBootPermData = false; %observed for follow up
    horizontalBar = false; %plot 2 rows layout 1 row per leg.
    %connect, so provided subject ID column name
    subjectCol = 'subID';
                
    if biased
        fileNameSuffix = '';
    else
        fileNameSuffix = ['_unbiasedBy' biasRmCond];
    end
    prevResDataDir = [baseRootDir filesep  dataName filesep 'ResultGeneratedData' filesep];
    followupStages = {'vsBase','vsSpeedSpecificBase'};

    %now plot.
    %set up return cell
    fig = {};
    for stage = 1:2
        if strcmpi(stage, followupStages{1})
            dataTableRef = load(sprintf('%s%sData_%s_%d_%dStrides_%s%s.mat',prevResDataDir, ...
                filesep, 'TMBase', baseStartStride, baseEndStride, dataName, fileNameSuffix));
        else
            dataTableRef = load(sprintf('%s%sData_%s_%d_%dStrides_%s%s.mat',prevResDataDir, ...
                filesep, 'RefBaseByLegSpeed', baseStartStride, baseEndStride, dataName, fileNameSuffix));
        end
        dataTableRef = dataTableRef.dataTable;
        
        %TODO: plot the effect size of the observed within specificity
        %model, * for its own significance, the color = significant
        %condition interaction, tost = within 0 equivalence
        for perMs = 0:1
            if perMs
                %  extract within specficity model betas and effects set up
                %  into struct arrays to call the
                %  emgAnalysis.aiUtils.plotMusclePerLegSummary function
                withinEffectSize = []; withinBetas = [];
                for m = 1:numel(dataPerM.followups)
                    withinEffectSize = [withinEffectSize,...
                        dataPerM.followups(m).(followupStages{stage}).withinEffects];
                    withinBetas = [withinBetas,...
                        dataPerM.followups(m).(followupStages{stage}).withinBetas];
                end
                [withinPTable, dataPresent] = getCombinedPTable(dataPerM, followupStages, stage, msNames);
                [tost_res, ~] = getCombinedPTable(dataPerM, followupStages, stage, msNames, true); %give tost = true
                
                if ~dataPresent
                    continue %no data skip
                end

                suffix = 'perM';
                [effect_size_mean_interaction,effect_size_mean_grp,effect_size_mean_vis,...
                    effect_size_ci_interaction,effect_size_ci_grp,effect_size_ci_vis,...
                    betas_interaction, betas_grp, betas_vis,...
                    betas_ci_interaction, betas_ci_grp, betas_ci_vis] = ...
                        emgAnalysis.emgRegressionHelper.setupEffctSizeForPlotting(effectSizeToPlot, ...
                            numel(msNames), withinEffectSize, withinBetas, useBootPermData);
                
                msPerLeg = numel(msNames) / 2;
                fig{stage, perMs+1}= emgAnalysis.aiUtils.plotMusclePerLegSummary(dataName,msPerLeg, dataTableRef, ...
                    withinPTable, dataPerM.followup_fdr, ...
                    effect_size_mean_grp, effect_size_mean_vis, effect_size_mean_interaction, ...
                    effect_size_ci_grp, effect_size_ci_vis, effect_size_ci_interaction, ...
                    msNames, esThresh, esThreshLbl, esLabel, grpLabels, horizontalBar, ...
                    [figTitlePrefix ' ' followupStages{stage} ' ' suffix], linkYs, ...
                    subjectCol,[],tost_res); 

                %TODO: add tost results, fix the allM case, delete unused
                %code below here.                
                % tosts = dataPerM.followups(stage).(followupStages{stage}).tost_agg_tbl; 
                % fdr_table = dataPerM.followups(stage).(followupStages{stage}).spec_fdr_tbl;
                
            else
                if isempty(dataAllM)
                    continue; %skip
                end

                %  extract within specficity model betas and effects set up
                %  into struct arrays to call the
                %  emgAnalysis.aiUtils.plotMusclePerLegSummary function
                suffix = 'allM';nMuscles = 1; 
                %pass MsName as reserved strings representing both legs.
                [withinPTable, dataPresent] = getCombinedPTable(dataAllM, followupStages, stage, {'both'});
                [tost_res, ~] = getCombinedPTable(dataAllM, followupStages, stage, {'both'}, true); %give tost = true

                if ~dataPresent
                    continue %no data skip
                end

                % 5.2. extract interaction effectsize, then main effect size, for plotting, using the same effect size type        
                [effect_size_mean_interaction,effect_size_mean_grp,effect_size_mean_vis,...
                    effect_size_ci_interaction,effect_size_ci_grp,effect_size_ci_vis,...
                    betas_interaction, betas_grp, betas_vis,...
                    betas_ci_interaction, betas_ci_grp, betas_ci_vis] = ...
                            emgAnalysis.emgRegressionHelper.setupEffctSizeForPlotting(effectSizeToPlot, ...
                            nMuscles, dataAllM.followups.(followupStages{stage}).withinEffects,...
                            dataAllM.followups.(followupStages{stage}).withinBetas,useBootPermData);
                
                if isempty(bothLegParamName)
                    %plot pooledf rom indiv muscle data just modelled
                    %1|muscle
                    msPerLeg = numel(msNames)/2;
                    %change it to long format with muscle stacked 
                    longTable = array2table(repmat([dataTableRef.group, dataTableRef.visit, dataTableRef.subID],numel(msNames),1));
                    longTable.Properties.VariableNames = {'group','visit','subID'};
                    longTable.muscles = reshape(repmat(msNames,height(dataTableRef),1),[],1);
                    longTable.([dataName]) = reshape(dataTableRef{:,msNames},[],1);
                    fig{stage, perMs+1} = emgAnalysis.aiUtils.plotMusclePerLegSummaryPooled(dataName,...
                        msPerLeg, longTable, withinPTable, dataAllM.followup_fdr, ...
                        effect_size_mean_grp, effect_size_mean_vis, effect_size_mean_interaction, ...
                        effect_size_ci_grp, effect_size_ci_vis, effect_size_ci_interaction, ...
                        msNames, esThresh, esThreshLbl, esLabel, grpLabels, horizontalBar,...
                        [figTitlePrefix ' ' followupStages{stage} ' ' suffix],...
                        [],tost_res);%too many data points to connect
                else
                    %plot the both leg param figure
                    msPerLeg = 'both'; 
                    fig{stage, perMs+1} = emgAnalysis.aiUtils.plotMusclePerLegSummaryPooled(dataName,...
                        msPerLeg, dataTableRef, withinPTable, dataAllM.followup_fdr, ...
                        effect_size_mean_grp, effect_size_mean_vis, effect_size_mean_interaction, ...
                        effect_size_ci_grp, effect_size_ci_vis, effect_size_ci_interaction, ...
                        {bothLegParamName}, esThresh, esThreshLbl, esLabel, grpLabels, horizontalBar,...
                        [figTitlePrefix ' ' followupStages{stage} ' ' suffix], linkYs, ...
                        subjectCol, [], tost_res);
                end

            end
            
            if saveResAndFigure
                if ~isfolder(resDir), mkdir(resDir); end
                figure(fig{stage, perMs+1}); %bring to focus
                set(gcf,'renderer','painters');
                saveas(gcf,[resDir 'followup_rawdata_and_effSize_and_tost_' dataName '_stage_' followupStages{stage} '_perM' num2str(perMs)])
                delete(findall(gcf, 'Type', 'Legend'));
                saveas(gcf,[resDir 'followup_rawdata_and_effSize_and_tost_' dataName '_stage_' followupStages{stage} '_perM' num2str(perMs)], 'png')
                saveas(gcf,[resDir 'followup_rawdata_and_effSize_and_tost_' dataName '_stage_' followupStages{stage} '_perM' num2str(perMs)], 'epsc')
            end
        end
    end

    % local function to assit load the p-value for the within test results
    function [res, dataPresent] = getCombinedPTable(data, followupStages, stage, msNames, tost, alpha) %follow the same format as dataPerM.main_fdr
        if nargin < 5 || isempty(tost)
            tost = false; %default process withinBeta instead of tost.
        end

        if nargin < 6 || isempty(alpha)
            alpha = utils.autoStudyConst.alpha_val;
        end
        
        nMs = numel(msNames);
        if ~tost
            res.fdr_grp.p_adj                   = nan(nMs,1);
            res.fdr_grp.p_raw                   = nan(nMs,1);
            res.fdr_grp.sig_correctedPassedGate           = nan(nMs,1);
            res.fdr_grp.sig_rawPassedGate                 = nan(nMs,1);
            res.fdr_vis.p_adj                   = nan(nMs,1);
            res.fdr_vis.p_raw                   = nan(nMs,1);
            res.fdr_vis.sig_correctedPassedGate           = nan(nMs,1);
            res.fdr_vis.sig_rawPassedGate                 = nan(nMs,1);
            res.fdr_interaction.p_adj           = nan(nMs,1);
            res.fdr_interaction.p_raw           = nan(nMs,1);
            res.fdr_interaction.sig_correctedPassedGate   = nan(nMs,1);
            res.fdr_interaction.sig_rawPassedGate        = nan(nMs,1);
        else
            res.interaction.sigAndPassedGate  = nan(nMs,1);
            res.grp.sigAndPassedGate          = nan(nMs,1);
            res.vis.sigAndPassedGate          = nan(nMs,1);
        end
        
        %insert value in order of msNames so that they are always matched
        followupMs = {}; %use this so if none is run the cell is empty
        dataPresent = false;
        for m = 1:nMs
            if data.followups(m).(followupStages{stage}).ran
                dataPresent = true; %at least one ran
                if ~tost
                    followupMs{m} = data.followups(m).(followupStages{stage}).withinBetas.muscle;    
                else
                    %muscles are all the same for each row in the tost
                    %table, take the first row.
                    if ~isequal(msNames,{'both'}) %if allms, no muscle column
                        followupMs{m} = data.followups(m).(followupStages{stage}).tost_cur_m.table.muscle{1};    
                    end
                end
            end
        end
        if ~dataPresent
            return
        else
            if isequal(msNames,{'both'})
                %allmuscles parameter  hard-code first valid as 1 bc the followups is just
                %1 struct no an arrays.
                firstValidIdx = 1;
            else
                firstValidIdx = find(~cellfun(@isempty, followupMs),1);
            end
            %in line function to help find index of a effect term
            findTerm = @(terms, name) find(strcmp(terms, name), 1, 'first');
            
            if ~tost
                terms = data.followups(firstValidIdx).(followupStages{stage}).withinBetas.term;
                interIdx = findTerm(terms,'group2:visit2'); %assume same order of terms
                grpIdx = findTerm(terms,'group2');
                visIdx = findTerm(terms,'visit2');
            else
                terms = data.followups(firstValidIdx).(followupStages{stage}).tost_cur_m.term;
                interIdx = findTerm(terms,'group:visit'); %assume same order of terms
                grpIdx = findTerm(terms,'group');
                visIdx = findTerm(terms,'visit');
            end
                
            for m = 1:nMs
                %this is being extra cautious likely the followup is in order
                %of msNames
                if isequal(msNames,{'both'})
                     %allmuscles parameter hard-code first valid as 1 bc the followups is just
                    %1 struct no an arrays.
                    followupIdx = 1;
                else
                    followupIdx = ismember(followupMs,msNames{m});
                    if ~any(followupIdx)
                        continue %this muscle now run skip. 
                    end
                end
                if ~tost
                    pvals = data.followups(followupIdx).(followupStages{stage}).withinBetas.p_val;
                    %set adj and raw to be the same (no correction here)
                    res.fdr_grp.p_adj(m) = pvals(grpIdx);
                    res.fdr_grp.p_raw(m) = pvals(grpIdx);
                    res.fdr_vis.p_adj(m) = pvals(visIdx);
                    res.fdr_vis.p_raw(m) = pvals(visIdx);
                    res.fdr_interaction.p_adj(m) = pvals(interIdx);
                    res.fdr_interaction.p_raw(m) = pvals(interIdx);
        
                    res.fdr_grp.sig_correctedPassedGate(m) = data.followups(followupIdx).(followupStages{stage}).passedGate(grpIdx) &...
                        res.fdr_grp.p_adj(m) < alpha;
                    res.fdr_grp.sig_rawPassedGate(m) = data.followups(followupIdx).(followupStages{stage}).passedGate(grpIdx) &...
                        res.fdr_grp.p_raw(m) < alpha;
                    res.fdr_vis.sig_correctedPassedGate(m) = data.followups(followupIdx).(followupStages{stage}).passedGate(visIdx) &...
                        res.fdr_vis.p_adj(m) < alpha;
                    res.fdr_vis.sig_rawPassedGate(m) = data.followups(followupIdx).(followupStages{stage}).passedGate(visIdx) &...
                        res.fdr_vis.p_raw(m) < alpha;
                    res.fdr_interaction.sig_correctedPassedGate(m) = data.followups(followupIdx).(followupStages{stage}).passedGate(interIdx) &...
                        res.fdr_interaction.p_adj(m) < alpha;
                    res.fdr_interaction.sig_rawPassedGate(m) = data.followups(followupIdx).(followupStages{stage}).passedGate(interIdx) &...
                        res.fdr_interaction.p_raw(m) < alpha;
                else
                    res.interaction.sigAndPassedGate(m) = data.followups(followupIdx).(followupStages{stage}).tost_cur_m.sigAndPassGate(interIdx);
                    res.grp.sigAndPassedGate(m) = data.followups(followupIdx).(followupStages{stage}).tost_cur_m.sigAndPassGate(grpIdx);
                    res.vis.sigAndPassedGate(m) = data.followups(followupIdx).(followupStages{stage}).tost_cur_m.sigAndPassGate(visIdx);
                end
            end
        end
    end
end