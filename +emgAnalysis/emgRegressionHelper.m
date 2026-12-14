classdef emgRegressionHelper
    methods(Static)

        function [avg, indiv, avg_allMs, indiv_allMs] = plotParamsAllMsAndByMs_AdaOnly(...
                dataOA, dataYA, byMsParams, allMsParam,...
                dataName, saveResAndFigure, resDir, titleSuffix, msNames)
            %PLOTPARAMSALLMSANDBYMS Plot group-average time courses across the main
            %session (OGBase/TMBase/TMFast/Adaptation/OGPost/TMPost) and, separately,
            %across the Practice session, both for the pooled all-muscle parameter
            %and for each muscle broken into 4 subgroups of 5, in both group-mean
            %and individual-subject flavors. Optionally saves each figure.
            %
            % Examples:
            % [avg, indiv] = aiFindBadMuscleHelper.plotParamsAllMsAndByMs(dataOA, dataYA, ...
            %   normalizedNormParams, 'BothLegEMGL2normPercentUnitAvg', 'emgnorm', true, ...
            %   resDir, 'rmd_none', msName)
            %
            % [OUTPUTARGS]
            %   - avg: cell array accumulating the average-time-course outputs
            %       of adaptationData.plotAvgTimeCourse for each call
            %       (all-muscle param, then 4 muscle subgroups), for the main
            %       session and then again for Practice. Only reflects the
            %       last indivFlag pass, though this is
            %       ok because the data should be the same regardless of
            %       the indivFlag
            %   - indiv: same accumulation pattern as avg, but for
            %       individual-subject outputs.
            %
            % [INPUTARGS]
            %   - dataOA: struct with .Pre/.Practice/.Post (and similar)
            %       fields, each with .adaptData.
            %   - dataYA: same shape as dataOA.
            %   - byMsParams: cell array of per-muscle parameter names,
            %       assumed to have exactly 20 entries grouped into 4
            %       subgroups of 5 in a fixed order (hardcoded "for subgrp =
            %       1:4" / "[1:5] + 5*(subgrp-1)" indexing).
            %   - allMsParam: single parameter name string for the
            %       pooled/all-muscle plot, or [] to skip it.
            %   - dataName: string tag included in figure titles.
            %   - saveResAndFigure: logical, whether to save each figure (as
            %       .fig and .png) into resDir.
            %   - resDir: destination directory for saved figures.
            %   - titleSuffix: string appended to figure titles/filenames.
            %   - msNames: OPTIONAL cell array parallel to byMsParams, used
            %       for prettier filenames; defaults to byMsParams itself.
            %
            % See also: adaptationData.plotAvgTimeCourse
            
            %set up default arg
            if nargin < 9 
                msNames = [];
            end
            
            indivFlag = 0;
            binwidth=5; %Window of the running average
            trialMarkerFlag=0; %1 if you want to separete the time course by trial 0 to separece by condition 
            % indivFRlag=1; %0 to plot group mean 1 to plot indiv subjects
            indivSubs=[]; %Use when you want to plot a specidfic subject in a group 
            colorOrder=[]; %Let the function take care of this at least you wanted in a specific set of color then by my guess and add the list here
            biofeedback= 0; % At least that you are providing with biofeedback to the subject
            removeBiasFlag=0; %if you want to remove bias 
            filterFlag=[];
            plotHandles=[];
            alignIni=150;% 100 %forAdapt1st100 and AdaptPost_1st100Last40; %0 %for AllConds_exceptShort
            alignEnd=50;  %40 %for AdaptPost_1st100Last40; %0 %for Adapt1st100 and AllConds_exceptShort
            conditions = {'Adaptation'};%,'OGPost'};%{'Adaptation'};
            condSaveTag = ['AdaptOGPost ' dataName];
            adaptData=cellfun(@(x) x.adaptData,{dataOA.Pre,dataOA.Post,...
                dataYA.Pre,dataYA.Post},'UniformOutput',false); %Notice that adaptDataGroups(1) decide that I only want to plot the CG group 
            labels={'OAPre','OAPost','YAPre','YAPost'}; %Groups names alignIni=100; %  # strides align at the beginning of the trial (PLAY with it as see what happens) 
                
            avg = {}; indiv = {}; 
            avg_allMs = {}; indiv_allMs = {};
            byMsParams = reshape(byMsParams,1,[]); %maek sure it's row vector other wise all will be plotted in 1 figure.

            %These figures are never saved (see the commented saveas below);
            %they are only drawn to get the binned data, which Step9 plots
            %again in its own layout. With figureMode 'paper', get the same
            %data without drawing (faster, identical numbers).
            if emgAnalysis.io.paperOnly()
                if ~isempty(allMsParam)
                    [avg_allMs{end+1}, indiv_allMs{end+1}] = emgAnalysis.emgRegressionHelper.avgTimeCourseData( ...
                        adaptData, {allMsParam}, conditions, binwidth, alignEnd);
                end
                for subgrp = 1:4
                    [avg{end+1}, indiv{end+1}] = emgAnalysis.emgRegressionHelper.avgTimeCourseData( ...
                        adaptData, byMsParams([1:5] + 5*(subgrp-1)), conditions, binwidth, alignEnd);
                end
                return
            end

            %this is reset after each indivFlag loop, but this is ok because whether or not indiv flag is on/off the data returned is the same.
            if ~isempty(allMsParam)
                [f,avg_allMs{end+1},indiv_allMs{end+1}] = adaptationData.plotAvgTimeCourse(adaptData,{allMsParam},...
                        conditions,binwidth,trialMarkerFlag,indivFlag,indivSubs,colorOrder,biofeedback,removeBiasFlag,...
                        labels,filterFlag,plotHandles,alignEnd,alignIni);
                sgtitle([condSaveTag ' BiasRemove' num2str(removeBiasFlag) ' ' titleSuffix])
                yline(0)
                if saveResAndFigure
                    set(gcf,'renderer','painters')
                    %avoid saving for performance
                    % saveas(f,[resDir 'bothlegs_TimeCourse_Bin_' num2str(binwidth) '_removebias_' num2str(removeBiasFlag) condSaveTag '_bothlegs_' titleSuffix '_indiv' num2str(indivFlag)])
                    % saveas(f,[resDir 'bothlegs_TimeCourse_Bin_' num2str(binwidth) '_removebias_' num2str(removeBiasFlag) condSaveTag '_bothlegs_' titleSuffix '_indiv' num2str(indivFlag)],'png')
                    % saveas(f,[resDir 'bothlegs_TimeCourse_Bin_' num2str(binwidth) '_removebias_' num2str(removeBiasFlag) condSaveTag '_bothlegs_' titleSuffix '_indiv' num2str(indivFlag)],'epsc')
                end
            end
            
            % plot by muscle
            for subgrp = 1:4
                %if params is in a column will overlay in 1 figure, if it's in a row
                %will be in subplots
                [f,avg{end+1},indiv{end+1}] = adaptationData.plotAvgTimeCourse(adaptData,byMsParams([1:5] + 5*(subgrp-1)),...
                    conditions,binwidth,trialMarkerFlag,indivFlag,indivSubs,colorOrder,biofeedback,removeBiasFlag,...
                    labels,filterFlag,plotHandles,alignEnd,alignIni);
                if ~isempty(msNames)
                    ax = findall(gcf, 'Type', 'axes');
                    for aidx = 1:numel(ax)
                        %the axis gets the latest figure in position 1, so assign the
                        %name from position (end) back to 1.
                        ylabel(ax(numel(ax) - aidx+1), msNames(5*(subgrp-1) + aidx))
                    end
                end
                sgtitle([condSaveTag ' BiasRemove' num2str(removeBiasFlag) ' ' titleSuffix])
                yline(0)
                if saveResAndFigure
                    set(gcf,'renderer','painters')
                    if ~isempty(msNames)
                        labelsuffx = strjoin(msNames([1:5] + 5*(subgrp-1))');
                    else
                        labelsuffx = strjoin(byMsParams([1:5] + 5*(subgrp-1))');
                    end
                    labelsuffx = regexprep(regexprep(labelsuffx,'_s_L2normPercentUnit',''),'Norm','');
                    %don't save for now, for performance
                    % set(gcf,'renderer','painters')
                    % saveas(f,[resDir 'TimeCourse_Bin_' num2str(binwidth) '_removebias_' num2str(removeBiasFlag) condSaveTag '_' labelsuffx '_' titleSuffix '_indiv' num2str(indivFlag)])
                    % saveas(f,[resDir 'TimeCourse_Bin_' num2str(binwidth) '_removebias_' num2str(removeBiasFlag) condSaveTag '_' labelsuffx '_' titleSuffix '_indiv' num2str(indivFlag)],'png')
                    % saveas(f,[resDir 'TimeCourse_Bin_' num2str(binwidth) '_removebias_' num2str(removeBiasFlag) condSaveTag '_' labelsuffx '_' titleSuffix '_indiv' num2str(indivFlag)],'epsc')
                end
            end
        end

        function [avg, indiv] = avgTimeCourseData(adaptDataList, params, conditions, binwidth, alignEnd)
            %AVGTIMECOURSEDATA The data part of adaptationData.plotAvgTimeCourse
            %(labTools), without drawing anything. Returns the same avg and
            %indiv structs, for the options used by
            %plotParamsAllMsAndByMs_AdaOnly: conditions are not split by
            %trial (trialMarkerFlag 0), running mean over binwidth strides,
            %no median filter, no bias removal, no perceptual tasks, and the
            %last alignEnd strides of each condition added as condition
            %"<cond>End" (padded with 50 NaN in front). Bad strides are
            %removed first, as in plotAvgTimeCourse.
            %
            % [INPUTARGS]
            %   - adaptDataList: cell (groups) of cells of adaptationData
            %   - params: cell array (row) of parameter names
            %   - conditions: cell array of condition names
            %   - binwidth: window of the running average (strides)
            %   - alignEnd: # of strides aligned to the end of each
            %       condition ([] or 0 to skip)
            % [OUTPUTARGS]
            %   - avg: avg(group).(param).(cond).trial1 = 1 x bins group mean
            %   - indiv: indiv(group).(param).(cond).trial1 = subjects x bins
            %
            % See also: adaptationData.plotAvgTimeCourse

            if ischar(params), params = {params}; end
            if ischar(conditions), conditions = {conditions}; end
            if nargin < 5 || isequal(alignEnd, 0), alignEnd = []; end
            Ngroups = numel(adaptDataList);
            cond = cellfun(@(c) c(ismember(c, ['A':'Z' 'a':'z' '0':'9'])), conditions, 'UniformOutput', false);
            nConds = numel(cond);
            M = 5000; %max # of strides in a condition (as in plotAvgTimeCourse)

            % 1) collect each subject's data (one subject counter s across groups, as in plotAvgTimeCourse)
            values = struct([]); numPts = struct(); s = 1;
            for group = 1:Ngroups
                for subject = 1:numel(adaptDataList{group})
                    adaptData = adaptDataList{group}{subject}.removeBadStrides; %as plotAvgTimeCourse does
                    if ~all(adaptData.data.isaParameter(params))
                        error('Not all provided labels are parameters in this subject')
                    end
                    if any(contains(adaptData.data.labels, 'perc'))
                        error('avgTimeCourseData does not support perceptual-task data; use adaptationData.plotAvgTimeCourse.')
                    end
                    for c = 1:nConds
                        if strcmpi(cond{c}, 'catch')
                            error('avgTimeCourseData does not support catch conditions; use adaptationData.plotAvgTimeCourse.')
                        end
                        trials = adaptData.getTrialsInCond({conditions{c}});
                        dataPts = adaptData.getParamInTrial(params, trials);
                        nPoints = size(dataPts, 1);
                        if nPoints == 0
                            numPts.(cond{c}).trial1(s) = NaN;
                        else
                            numPts.(cond{c}).trial1(s) = nPoints;
                            if ~isempty(alignEnd)
                                numPts.([cond{c} 'End']).trial1(s) = alignEnd + 50;
                            end
                        end
                        for p = 1:numel(params)
                            values(group).(params{p}).(cond{c}).trial1(subject,:) = NaN(1, M);
                            values(group).(params{p}).(cond{c}).trial1(subject,1:nPoints) = dataPts(:,p);
                            if ~isempty(alignEnd)
                                values(group).(params{p}).([cond{c} 'End']).trial1(subject,:) = ...
                                    [nan(50,1); dataPts(end-alignEnd+1:end, p)];
                            end
                        end
                    end
                    s = s + 1;
                end
            end
            if ~isempty(alignEnd)
                cond = reshape([cond; strcat(cond, 'End')], 1, []);
            end

            % 2) running average over strides: per subject, then across subjects
            avg = struct([]); indiv = struct([]);
            for group = 1:Ngroups
                for c = 1:numel(cond)
                    %number of strides = fewest strides among subjects,
                    %ignoring a subject with < 75% of the next fewest
                    [maxPts, loc] = nanmin(numPts.(cond{c}).trial1);
                    while maxPts < 0.75*nanmin(numPts.(cond{c}).trial1([1:loc-1 loc+1:end]))
                        numPts.(cond{c}).trial1(loc) = nanmean(numPts.(cond{c}).trial1([1:loc-1 loc+1:end]));
                        [maxPts, loc] = nanmin(numPts.(cond{c}).trial1);
                    end
                    if maxPts == 0
                        continue
                    end
                    for p = 1:numel(params)
                        if ~isnan(maxPts)
                            allValues = values(group).(params{p}).(cond{c}).trial1(:, 1:maxPts);
                        else
                            allValues = NaN;
                        end
                        numVals = size(allValues, 2);
                        binwidthNew = min(binwidth, numVals);
                        start = 1:numVals-(binwidthNew-1);
                        stop = start + (binwidthNew-1);
                        for i = 1:numel(start)
                            bin = allValues(:, start(i):stop(i));
                            if numel(adaptDataList{group}) > 1
                                subBin = nanmean(bin, 2);
                                avg(group).(params{p}).(cond{c}).trial1(i) = nanmean(subBin);
                                indiv(group).(params{p}).(cond{c}).trial1(:,i) = subBin;
                            else
                                avg(group).(params{p}).(cond{c}).trial1(i) = nanmean(reshape(bin, 1, numel(bin)));
                                indiv(group).(params{p}).(cond{c}).trial1(:,i) = nanmean(bin, 2);
                            end
                        end
                    end
                end
            end
        end

        function resultTable = summarize2wayAnovaInTable(dataPerM, dataTable, msNames,...
                saveResAndFigure,resDir,dataName, useBootPermData,effectSizeToPlot, ...
                copyToClipBoard, skipMainWhenSigInt)
            %get the result table that we will include in the paper for the
            %effect size, betas (with sign), CIs and p-values for main
            %2-way anova test and the followup specificity test.
            % [OUTPUT]
            % [INPUT]
            %   - saveResAndFigure: boolean, if true, will also copy the
            %   resultTable into the clipboard so that we can easily paste
            %   into word
            %   - useBootPermData: OPTIONAL
            %   - effectSizeToPlot: OPTIONAL.
            %   - copyToClipBoard: optional, default true
            %   - skipMainWhenSigInt: optional, default false (always plot
            %       main regardless of interaction results)

            if nargin < 7 || isempty(useBootPermData)
                useBootPermData = true; %default
            end
            if nargin < 8 || isempty(effectSizeToPlot)
                effectSizeToPlot = 'eta_sq'; %default
            end
            if nargin < 9 || isempty(copyToClipBoard)
                copyToClipBoard = false; %default false, probably will use the excel instead.
            end
            if nargin < 10 || isempty(skipMainWhenSigInt)
                skipMainWhenSigInt = false; %default false, probably will use the excel instead.
            end

            [meas_prefix,~, ~,~,esLabel]=emgAnalysis.emgRegressionHelper.setupEffectSizePlotParams(effectSizeToPlot);
            
            resultTable = [];
            %in line function to help find index of a effect term
            findTerm = @(terms, name) find(strcmp(terms, name), 1, 'first');
            effnames = {'group:visit','visit','group'};
            betanames = {'group2:visit2','visit2','group2',};
            eff_ = {'interaction','vis','grp'};
            for m = 1:numel(dataPerM.effect_sizes)
                %assume all of them are ordered by the same muscle order
                %just index effect size and betas in the same order, and
                %will assume it's the all in order of {dataPerM.effect_sizes.muscle}'
                es = dataPerM.effect_sizes(m).(meas_prefix);
                if useBootPermData %default true
                    esCI = dataPerM.effect_sizes(m).([meas_prefix '_boot_ci']);
                else %use observed CI
                    esCI = dataPerM.effect_sizes(m).([meas_prefix '_ci']);
                end
                curRow = [];
                for i=1:numel(eff_)
                    esIdx_from_r = findTerm(eval(['dataPerM.effect_sizes(1).terms']), effnames{i});
                    betaIdx_from_r = findTerm(eval(['dataPerM.betas(1).term']), betanames{i});
                    curRow = [curRow,dataPerM.betas(m).estimate(betaIdx_from_r), ...
                        dataPerM.betas(m).boot_ci(betaIdx_from_r,:),...
                        es(esIdx_from_r),esCI(esIdx_from_r,:)];
                    
                end
                resultTable = [resultTable;curRow];
            end
            resultTable = [resultTable, dataPerM.main_fdr.fdr_interaction.p_adj, ...
                dataPerM.main_fdr.fdr_vis.p_adj,...
                dataPerM.main_fdr.fdr_grp.p_adj, dataPerM.main_fdr.fdr_interaction.p_raw, ...
                dataPerM.main_fdr.fdr_vis.p_raw, dataPerM.main_fdr.fdr_grp.p_raw,];

            if useBootPermData
                CIPrefix = 'Bootstrapped ';
            else
                CIPrefix = 'Observed ';
            end

            varNamesPerEf = {'effName observed beta Estimate',...
                [CIPrefix 'effName beta CI Low'],[CIPrefix 'effName beta CI High'],...
                ['Observed effName ' esLabel],[CIPrefix 'effName ES CI Low'],...
                [CIPrefix 'effName ES CI High']};
            tableVarNames = {};fdrName = {}; raw_p_name = {};
            for i=1:numel(eff_)
                tableVarNames = [tableVarNames,strrep(varNamesPerEf,'effName',eff_{i})];
                fdrName = [fdrName,strrep('effName FDR Corrected p-value','effName',eff_{i})];
                raw_p_name = [raw_p_name,strrep('effName uncorrected raw p-value','effName',eff_{i})];
            end
            
            resultTable = array2table(resultTable,'VariableNames',[tableVarNames, fdrName,raw_p_name]);
            resultTable.Muscles = {dataPerM.effect_sizes.muscle}';
            resultTable = movevars(resultTable,{'interaction FDR Corrected p-value'},'After',[CIPrefix 'interaction ES CI High']);
            resultTable = movevars(resultTable,{'vis FDR Corrected p-value'},'After',[CIPrefix 'vis ES CI High']);
            resultTable = movevars(resultTable,{'grp FDR Corrected p-value'},'After',[CIPrefix 'grp ES CI High']);

            %now add uncorrected p-value just to see
            
            %sort according to msNames
            [tf, loc] = ismember(resultTable.Muscles, msNames);
            assert(all(tf), 'Some muscles in T are not in msNames.');
            [~, order] = sort(loc);
            resultTable = resultTable(order, :);
            
            %now add sample size
            sampleSize = nan(numel(msNames),4); %muscles x 4 grp x vis combos
            grps = emgAnalysis.emgConsts.groupNameFormatted; vis = emgAnalysis.emgConsts.visitNameFormatted([1,3]); %pre and post only
            colIdx = 1;
            for g = 1:numel(grps)
                for v = 1:numel(vis)
                    %this will gaurantee the order of the indexed out data
                    %is in msNames
                     sampleSize(:,colIdx) = sum(~isnan(dataTable{dataTable.group == grps(g) & dataTable.visit == vis(v),...
                        msNames}))';
                     colIdx = colIdx + 1;
                end
            end
            colNames = combinations(grps, vis);
            sampleSize = array2table(sampleSize,'VariableNames', strcat('N (',join(colNames{:,:}, "_"),')'));
            resultTable = [sampleSize,resultTable];
            
            %make sure muscles is the first column
            resultTable = movevars(resultTable,'Muscles','before','N (YA_Pre)');

            %now get the follow up table
            hasVsSSB  = isstruct(dataPerM.followup_fdr) ...
                    && isfield(dataPerM.followup_fdr,'vsSpeedSpecificBase') ...
                    && ~isempty(dataPerM.followup_fdr.vsSpeedSpecificBase);
            if hasVsSSB
                specifityTable = [dataPerM.followup_fdr.vsSpeedSpecificBase.fdr_interaction.p_raw,...
                    dataPerM.followup_fdr.vsSpeedSpecificBase.fdr_vis.p_raw,...
                    dataPerM.followup_fdr.vsSpeedSpecificBase.fdr_grp.p_raw];
                %create 3 more columns with the not passing gate value set
                %to nan. 
                % Note: the sig and pass gate flag actually checks for
                % %1) passing gate meaning main effect is only passing if there is no interaction
                % %2) the main effect itself was significant
                % 3) the follow up itself is significant.
                specifityTable(:,end+1) = dataPerM.followup_fdr.vsSpeedSpecificBase.fdr_interaction.p_raw;
                specifityTable(:,end+1) = dataPerM.followup_fdr.vsSpeedSpecificBase.fdr_vis.p_raw;
                specifityTable(:,end+1) = dataPerM.followup_fdr.vsSpeedSpecificBase.fdr_grp.p_raw;
                if skipMainWhenSigInt
                    %the default gate passing behavior, will only test for
                    %main effect if interaction was significant.
                    %1) gatePass = true and will do interaction follow up when interaction is
                    %significant, 2) gatePass = true and will do main effect follow up if
                    %interaction was not significant + main effect was
                    %significant.
                    specifityTable(~dataPerM.followup_fdr.vsSpeedSpecificBase.fdr_interaction.passedGate,end-2) = nan;
                    specifityTable(~dataPerM.followup_fdr.vsSpeedSpecificBase.fdr_vis.passedGate,end-1) = nan;
                    specifityTable(~dataPerM.followup_fdr.vsSpeedSpecificBase.fdr_grp.passedGate,end) = nan;
                else
                    %always check for main effect regardless of interaction
                    %was significant. Here will do follow up for any factor 
                    %as long as the factor was significant (e.g., visit
                    %will be follow up if visit effect was significant
                    %regardless of the interaction effect)
                    specifityTable(resultTable{:,'interaction FDR Corrected p-value'} >= utils.autoStudyConst.alpha_val,end-2) = nan;
                    specifityTable(resultTable{:,'vis FDR Corrected p-value'} >= utils.autoStudyConst.alpha_val,end-1) = nan;
                    specifityTable(resultTable{:,'grp FDR Corrected p-value'} >= utils.autoStudyConst.alpha_val,end) = nan;               
                end
                
                specifityTable = array2table(specifityTable,'VariableNames',...
                    {'Interaction specificity p-value (uncorrected)',...
                    'Visit specificity p-value (uncorrected)','Group specificity p-value (uncorrected)',...
                    'Interaction specificity p-value (uncorrected) gated on main sig',...
                    'Visit specificity p-value (uncorrected) gated on main sig',...
                    'Group specificity p-value (uncorrected) gated on main sig'});
                specifityTable.Muscles = {dataPerM.effect_sizes.muscle}';
                specifityTable = movevars(specifityTable,'Muscles','before','Interaction specificity p-value (uncorrected)');
                specifityTable = movevars(specifityTable,[5:7],Before = 2);
                specifityTable = specifityTable(order, :); %sort it in the same msName order
            end
            
            if saveResAndFigure
                writetable(resultTable,[resDir 'ResultGeneratedData' filesep 'anova2wayMixedResult_' dataName '_fullPrecision.csv']);
                save([resDir 'ResultGeneratedData' filesep 'anova2wayMixedResult_' dataName '_fullPrecision'],'resultTable');
                emgAnalysis.aiUtils.writeTableForWord(resultTable,  ...
                    [resDir 'ResultGeneratedData' filesep 'anova2wayMixedResult_' dataName '.csv'], ...
                    {'Interaction',6,12; 'Visit',13,19; 'Group',20,26}, ...   % each span = eff,lo,hi,p
                    [6:8; 13:15; 20:22], copyToClipBoard,[12,19,26]);                        % the eff/lo/hi triplet per span
                if hasVsSSB
                    writetable(specifityTable,[resDir 'ResultGeneratedData' filesep 'specificy_pvalue_' dataName '_fullPrecision.csv']);
                    save([resDir 'ResultGeneratedData' filesep 'specificy_pvalue_' dataName '_fullPrecision'],'specifityTable');
                    emgAnalysis.aiUtils.writeTable2dpCSV(specifityTable, ...
                        [resDir 'ResultGeneratedData' filesep 'specificy_pvalue_' dataName '.csv'],...
                        2:4); %last arg = p-value columns
                end
                %With figureMode 'paper', also put a copy of the paper tables
                %in their element folders (<outputRoot>/<element>/). The
                %originals stay in ResultGeneratedData/, where later steps
                %(e.g. Step17) read them.
                if emgAnalysis.io.paperOnly()
                    tbl = {'anovaTable', 'anova2wayMixedResult_'; 'specificityTable', 'specificy_pvalue_'};
                    for ti = 1:size(tbl,1)
                        el = emgAnalysis.io.paperElement(dataName, tbl{ti,1});
                        if isempty(el), continue; end
                        hits = dir([resDir 'ResultGeneratedData' filesep tbl{ti,2} dataName '*']);
                        for h = 1:numel(hits)
                            copyfile(fullfile(hits(h).folder, hits(h).name), emgAnalysis.io.paperDir(el));
                        end
                    end
                end
            end
        end

        function resDirCorrection = getCorrectionDir(crossCorrectedOutcomes)
            %based on the # of elements in the crossCorrectedOutcomes
            %decide what sub folder to save results in.

            if numel(crossCorrectedOutcomes) == 3
                resDirCorrection = 'correct60'; %cross 3 outcomes
            elseif numel(crossCorrectedOutcomes) == 2
                resDirCorrection = 'correct40'; %cross 2 outcomes of the dirctions, save results in .../anova2wayMixed/correct40/
            else
                resDirCorrection = ''; %within 1 outcome, no sub folders, like other variables (e.g., R2 or cos, will just deposit results in anova2wayMixed/
            end
        end

        function [f, distributf] = plotHistAndValByMs(curdata, grpLabels, visitLabels,...
                subIDs, msNames, dataDispName, subDataDim, msDataDim, distributf,...
                distributSubFRow,distributSubFCol,distributSubFLoc)
            %generate 2 figures, 1 histogram of all the data with overlay
            %of min,max, 25,75 percentile, median and mean.
            %fig2. value distribution by muscle.
            %[INPUT]
            %- subDataDim: integer indicating which demension is the
            %       subject
            %- msDataDim: integer indicating which dimension the muscles
            %   are in the curdata object (e.g., if it's grpxvisitxsubxms, it
            %   would be at dim = 4)
            %- distributSubFRow,distributSubFCol,distributSubFLoc:
            %OPTIONAL, if not provided will do full frame subplot(1,1,1) of
            %the distributf handle. If distributf is a matlab.ui.Figure
            %object, will plot the violon plot on the subplot(row, col,
            %loc) where loc can be an array, e.g., (2,2,[1 3]) will take
            %the whole first column. If row is provided, all 3 should be
            %provided.

            if nargin < 7 || isempty(distributf) %if not provided create a new frame, otherwise plot on top of the given canvas
                distributf= figure('units','normalized','outerposition',[0 0 0.9 0.9]);
            end

            if nargin < 8 || isempty(distributSubFRow) %if not provided create a new frame, otherwise plot on top of the given canvas
                distributSubFRow = 1;
                distributSubFCol = 1;
                distributSubFLoc = 1;
            end

            if isa(distributSubFLoc,'double')
                distributSubFLoc = {distributSubFLoc}; %the violon fcn requires a cell array
            end

            if size(subIDs,2) > 1 %multiple column exist (row vector), transpose it.
                %make sure it's a column vector
                subIDs = subIDs';
            end

            %Expect % to be high for react bc initially should be full react where react vs full makes no difference.
            %But for contextual should be low % bc initially should have no
            %contextual.
            fprintf('\nOverall min for %s: %.2f. Data has min stride <=5: %d out of %d (non nan) = %.2f%%',...
                dataDispName,min(curdata(:),[],'all','omitnan'),nnz(curdata(:)<=5),nnz(~isnan(curdata(:))),...
                nnz(curdata(:)<=5)/numel(curdata)*100); %nnz = count number of true.
                    
            utils.plotViolinAndBox(curdata(:),{dataDispName},distributSubFRow,...
                distributSubFCol, distributSubFLoc, ...
                '',false,[], dataDispName,[],[],distributf);
            %always false to not save the figure and give empty for sg
            %title
            %plot histogram (old version)
            % histogram(curdata,'binwidth',1); 
            % xlabel(dataDispName); 
            % ylabel(['Count (out of non-nan = ' num2str(sum(~isnan(curdata(:)))) ', max 420 = 21sub x 20 muscles)']);
            % hold on; 
            % xline(mean(curdata,'all','omitnan'),'DisplayName',sprintf('mean = %.2f',mean(curdata,'all','omitnan')));
            % xline(median(curdata,'all','omitnan'),'DisplayName',sprintf('nanmedian = %.2f',median(curdata,'all','omitnan')));
            % xline(min(curdata(:),[],'all','omitnan'),'DisplayName',sprintf('Min = %.2f',min(curdata(:),[],'all','omitnan')));
            % xline(quantile(curdata(:),0.25),'DisplayName',sprintf('25%% = %.2f',quantile(curdata(:),0.25)));
            % xline(quantile(curdata(:),0.75),'DisplayName',sprintf('75%% = %.2f',quantile(curdata(:),0.75)));
            % xline(max(curdata(:),[],'all','omitnan'),'DisplayName',sprintf('Max = %.2f',max(curdata(:),[],'all','omitnan')));
            % legend();
        
            dataTable = emgAnalysis.emgRegressionHelper.reformatDataIntoWide(curdata, grpLabels, ...
                   visitLabels, subIDs, msNames, subDataDim, msDataDim);
            
            linkYs = true;
            f = emgAnalysis.aiUtils.plotMusclePerLegSummary(dataDispName,...
                length(msNames)/2, dataTable, ...
                    [],[],[],[],[],[],[],[],[],msNames,[],[],[],grpLabels,false,[],linkYs); 
            fprintf('\n Min By Ms:');
            minvals = min(dataTable(:,4:end));
            invalid = strings(size(minvals)); %within 5 stride is invalid
            invalid(minvals{1,:}<= 5) = "invalid";
            invalid= array2table((invalid),'VariableNames',msNames);
            minvals = [minvals;invalid]
        end

        function dataTable = reformatDataIntoWide(data, grpLabels, visitLabels, subIDs, msNames, subDataDim, msDataDim)
            %assume  data is in grp x visit x sub x muscles, subIDs is in
            %the order desired: grp1v1, g2v2, g2v1, g2v2 then repeat
            %grpLabels and visitLabels should be column vector
            %return a table with group, visit, subID, and columns =
            %muscles;

            %check input
            if size(grpLabels,2) > 1 %row vector, transpose
                grpLabels = grpLabels'; %want it to be a column vector so that insertion in the table will be a column
            end
            if size(visitLabels, 2) > 1 %row vector, transpose
                visitLabels = visitLabels'; %want it to be a column vector so that insertion in the table will be a column
            end

            dataTable = reshape(data,[],size(data,msDataDim));
            dataTable = array2table(dataTable,'VariableNames',msNames);
            [G, V, S] = ndgrid(1:numel(grpLabels), 1:numel(visitLabels), 1:size(data,subDataDim));
            group = G(:);
            visit = V(:);
            % subID = S(:);
            % subIDs = cell(size(subID));
            % subIDs(1:4:end) = grp1Ids;
            % if numel(grpLabels) >= 2
            %     subIDs(2:4:end) = grp2Ids; %insert OAIds every4
            % end
            % if numel(visitLabels) >=2
            %     subIDs(3:4:end) = grp1Ids;
            % end
            % if numel(visitLabels) >=2 && numel(grpLabels) >= 2
            %     subIDs(4:4:end) = grp2Ids;
            % end
            dataTable = addvars(dataTable, categorical(grpLabels(group)), categorical(visitLabels(visit)),...
                categorical(subIDs), 'Before', 1);
            dataTable.Properties.VariableNames(1:3) = {'group','visit','subID'};
        end

        function [groupData,baseValues] = removeBiasInGroupData(groupData, biasRmCond)
            %return basevalues as a struct with data fields, within each
            %field is cell array of base values where each element = 1
            %subject, per subject there is 3xstrides data where 3 = for
            %each dataType (OG, TM, Mis), for now all will return the same
            %value bc we hard set which baselineCond to removal for all
            %data Types
            baseValues = struct();
            dfs = fields(groupData);
            for dfi=1:numel(dfs)
                for subi = 1:numel(groupData.(dfs{dfi}).ID)
                    [groupData.(dfs{dfi}).adaptData{subi}, baseValues.(dfs{dfi}){subi}] = groupData.(dfs{dfi}).adaptData{subi}.removeBias(biasRmCond);
                end
            end
        end

        function resDir = setupResDir(normMtd, rmBiasMtd, condToGet, startStride, endStride)
            % return a direcotry to save results (centralized so that all
            % results saving reroute to the save directory)
            % Example: 
            % if normMtd = emgAnalysis.emgNormMethod.TMFast and rmBiasMtd =
            %       '', sartStride= [], endStride = [],
            %       will return resDir = 'Research/Shuqi/YANirsAutomaticityStudy/OAvsYAResults/Group_21YA_21OA/EMG/EMGV4_norm_cos/NormByTMFast/biasedData/'
            % if normMtd = emgAnalysis.emgNormMethod.TMFast and rmBiasMtd =
            %       'TMBase', sartStride= [], endStride = [], 
            %       will return resDir = 'Research/Shuqi/YANirsAutomaticityStudy/OAvsYAResults/Group_21YA_21OA/EMG/EMGV4_norm_cos/NormByTMFast/RmBiasTMBase/'
            % if normMtd = emgAnalysis.emgNormMethod.TMFast and rmBiasMtd =
            %       'TMBase', sartStride= 6, endStride = 10,
            %       will return resDir = 'Research/Shuqi/YANirsAutomaticityStudy/OAvsYAResults/Group_21YA_21OA/EMG/EMGV4_norm_cos/NormByTMFast/anovaDataAndResults_RmBiasTMBase_6_10/'
            % if normMtd = '' and rmBiasMtd ='',  (unlikely use case,
            %       should most likelyl use the normalized data)
            %       will return resDir = 'Research/Shuqi/YANirsAutomaticityStudy/OAvsYAResults/Group_21YA_21OA/EMG/EMGV4_norm_cos/biasedData/'
            %
            %[INPUT] 
            %- normMtd: required type emgAnalysis.emgNormMethod, the string rep
            %       will be used to create folders to save data. OPTIONAL,
            %       if not provided will not return a dir containing
            %       NormByXX.
            % - rmBiasMtd: a string, using predefine list from
            %       emgAnalysis.emgConsts.rmBiasMtd
            %       Will honor normMtd first, then rmBiasMtd. If normMtd is empty
            %       rmBiasMtd will be ignored. OPTIONAL, if not provided,
            %       will return NormByXX/ only. If provided, will return
            %       normByXX/rmBiasXX/
            
            if nargin < 1 
                normMtd = '';
            end
            
            if nargin < 2 
                rmBiasMtd = '';
            end

            if nargin < 3 || isempty(condToGet) || isempty(startStride) || isempty(endStride)
                % strideSuffix = '6-30'; %old default.
                prefix = ''; %e.g., X:\Shuqi\YANirsAutomaticityStudy\OAvsYAResults\Group_21YA_21OA\EMG\EMGV4_norm_cos\NormByTMFast\RmBiasTMBase
                strideSuffix = ''; %no stride tag just generic removed or RmBiasTMBase\ or biasedData\
            else
                %if stride provided, will create folder to get and save
                %ANOVA data in format: 
                % 'Research/Shuqi/YANirsAutomaticityStudy/OAvsYAResults/Group_21YA_21OA/EMG/EMGV4_norm_cos/NormByTMFast/anovaDataAndResults_RmBiasTMBase_6_10/'
                prefix = 'anova_';
                strideSuffix = ['_' condToGet num2str(startStride) '_' num2str(endStride)];
            end
            
            % Root that contains NormByXX/. All locations come from
            % emgAnalysis.io.getPaths (config/paths.json): the lab server
            % tree in the "legacy" layout, or outputRoot in the "portable"
            % layout. (Previously built by splitting a server path on 'Data'.)
            rootDir = emgAnalysis.io.getPaths().resRoot;
            if ~isempty(normMtd)
                if ~isempty(rmBiasMtd)
                    resDir = [fullfile(rootDir, ['NormBy' char(normMtd)], ...
                        [prefix 'RmBias' rmBiasMtd strideSuffix]) filesep];
                else
                    resDir = [fullfile(rootDir, ['NormBy' char(normMtd)], ...
                        [prefix 'biasedData' strideSuffix]) filesep];
                end
            else %if empty norm method will just stop at root folder, will ignore all other args.
               if ~isempty(rmBiasMtd)
                   fprintf('\n'); %start warning on a new line
                   warning('rmBiasMtd provided without normMtd, will ignore the rmBiasMtd argument. ')
               end
               resDir = [rootDir filesep];
            end
        end
        
        function [meas_prefix,esShortLbl, esThresh,esThreshLbl,esLabel]=setupEffectSizePlotParams(effectSizeToPlot)
            switch effectSizeToPlot
                case 'cohens_f'
                    meas_prefix = 'cohens_f';
                    esShortLbl  = 'f';
                    esThresh    = [0.10, 0.25, 0.40];   % small / medium / large (Cohen 1988)
                    esThreshLbl = {'Small','Medium','Large'};
                    esLabel     = "Cohen's \itf";
                case 'eta_sq'
                    meas_prefix = 'eta_sq';
                    esShortLbl  = '\eta^2_p';
                    esThresh    = [0.01, 0.06, 0.14];   % small / medium / large (Cohen 1988)
                    esThreshLbl = {'Small','Medium','Large'};
                    esLabel     = 'Partial \eta^2';
                case 'omega_sq'
                    meas_prefix = 'omega_sq';
                    esShortLbl  = '\omega^2_p';
                    esThresh    = [0.01, 0.06, 0.14];   % small / medium / large (Cohen 1988)
                    esThreshLbl = {'Small','Medium','Large'};
                    esLabel     = 'Partial \omega^2';
                otherwise
                    error('effectSizeToPlot must be ''cohens_f'' or ''eta_sq''');
            end
        end
        
        function [effect_size_mean_interaction,effect_size_mean_grp,effect_size_mean_vis,...
                effect_size_ci_interaction,effect_size_ci_grp,effect_size_ci_vis,...
                betas_interaction, betas_grp, betas_vis,...
                betas_ci_interaction, betas_ci_grp, betas_ci_vis] = ...
                setupEffctSizeForPlotting(effectSizeToPlot, nMuscle, effect_sizes, ...
                betas, useBootPermData, signEffectSize)
            %SETUPEFFCTSIZEFORPLOTTING Reshape per-muscle effect-size and beta
            %structs into the flat 1xnMuscle / 2xnMuscle arrays that
            %plotEffectSizeBars and plotBetaBars consume, for the three 2-way
            %ANOVA terms (interaction, group main, visit main).
            %
            % [OUTPUT]
            %   - effect_size_mean_interaction/grp/vis: 1 x nMuscle double, the
            %        SIGNED effect-size point estimate per muscle (observed mean;
            %        given the beta's sign when signEffectSize=true).
            %   - effect_size_ci_interaction/grp/vis: 2 x nMuscle double,
            %        [lower; upper] effect-size CI per muscle. Bootstrap CI when
            %        useBootPermData=true, else observed/parametric CI. The CI is
            %        sign-flipped together with the mean so it brackets the signed
            %        value.
            %   - betas_interaction/grp/vis: 1 x nMuscle double, the fixed-effect
            %        coefficient (beta) point estimate per muscle. Already signed;
            %        NOT multiplied by betaSign.
            %   - betas_ci_interaction/grp/vis: 2 x nMuscle double, [lower; upper]
            %        beta CI per muscle. Bootstrap CI (betas.boot_ci) when
            %        useBootPermData=true, else Wald CI (betas.wald_ci). NOT
            %        sign-flipped: these CIs already bracket the signed beta, so no
            %        betaSign is applied (unlike the effect-size CI). Requires the
            %        corresponding field to exist on the betas struct
            %        (betas.boot_ci is only present when bootstrap outputs were
            %        loaded); if useBootPermData=true but bootstrap was not run,
            %        select useBootPermData=false to fall back to the Wald CI.
            % [INPUT]
            %   - effect_sizes: 1 x nMuscle struct array of effect sizes. Do NOT
            %        remove this argument even if it looks unused: it is referenced
            %        inside eval statements.
            %   - betas: 1 x nMuscle struct array of fixed-effect coefficients,
            %        each with fields .term, .estimate, .wald_ci (Nterm x 2) and,
            %        when bootstrap was run, .boot_ci (Nterm x 2).
            %   - nMuscle: scalar int, number of muscles; sizes the output arrays
            %        and the extraction loop.
            %   - useBootPermData: OPTIONAL, DEFAULT true. Boolean; true gives CI
            %        from bootstrapping. If false, gives CI from observed values
            %        (less accurate under assumption violations; use with caution,
            %        for sensitivity analysis only).
            %   - signEffectSize: OPTIONAL, DEFAULT true. Boolean; when true, the
            %        (unsigned) effect size and its CI are given the sign of the
            %        corresponding beta. The betas themselves and their CIs are
            %        always returned signed regardless of this flag.
            %
            %   Steps:
            %   1) extract the effect size based on the type of effectSizeToPlot
            %      (e.g., effect_sizes.eta_sq) and the raw betas,
            %   2) reshape into generic variables such as
            %      effect_size_mean_interaction / betas_ci_interaction to use later.
            %   Effect-size signs are grafted from the beta signs; beta CIs are
            %   left as-is because they already carry the sign.
            %
            % See also: emgAnalysis.aiUtils.plotEffectSizeBars,
            %   emgAnalysis.aiUtils.plotBetaBars,
            %   emgAnalysis.emgRegressionHelper.setupEffectSizePlotParams

            % $Author: Shuqi Liu $	$Date: 2026/07/21 $	$Revision: 0.2 $
            % Copyright: Sensorimotor Learning Laboratory 2026

            if nargin < 5 || isempty(useBootPermData)
                useBootPermData = true; %default use bootstrapped CI and permutated p-value, and mean from observed value
            end

            if nargin < 6 || isempty(signEffectSize)
                signEffectSize = true; %default use to give effect size the sign of the beta
            end

            fprintf('\n=== Selected effect size to plot figures: %s ===\n', effectSizeToPlot);
            [meas_prefix,~, ~,~,~] = ...
                emgAnalysis.emgRegressionHelper.setupEffectSizePlotParams(effectSizeToPlot);
            
            effect_size_mean_interaction = nan(1,nMuscle);
            effect_size_mean_grp = nan(1,nMuscle);
            effect_size_mean_vis = nan(1,nMuscle);
            effect_size_ci_interaction = nan(2,nMuscle);
            effect_size_ci_grp = nan(2,nMuscle);
            effect_size_ci_vis = nan(2,nMuscle);
            betas_interaction = nan(1,nMuscle);
            betas_grp = nan(1,nMuscle);
            betas_vis = nan(1,nMuscle);
            betas_ci_interaction = nan(2,nMuscle);
            betas_ci_grp = nan(2,nMuscle);
            betas_ci_vis = nan(2,nMuscle);

            %in line function to help find index of a effect term
            findTerm = @(terms, name) find(strcmp(terms, name), 1, 'first');
                        
            effnames = {'group:visit','group','visit'};
            betanames = {'group2:visit2','group2','visit2'};
            eff_ = {'interaction','grp','vis'};
            for i=1:numel(eff_)
                idx_from_r = findTerm(eval(['effect_sizes(1).terms']), effnames{i});
                betaIdx_from_r = findTerm(eval(['betas(1).term']), betanames{i});
                for m = 1:nMuscle
                    if signEffectSize
                        betaSign = sign(betas(m).estimate(betaIdx_from_r));
                    else
                        betaSign = 1; %dont change effect size signs
                    end
                    %get beta (already signed; no betaSign applied)
                    eval(['betas_' eff_{i} '(m) = betas(m).estimate(betaIdx_from_r);']);

                    %get beta CI. NOT sign-flipped: the beta and its CI are
                    %already on the signed scale, so applying betaSign would be
                    %wrong (it would force the estimate positive). Bootstrap CI
                    %when useBootPermData, else the observed Wald CI.
                    if useBootPermData
                        eval(['betas_ci_' eff_{i} '(:,m) = betas(m).boot_ci(betaIdx_from_r,:)'';']);
                    else
                        eval(['betas_ci_' eff_{i} '(:,m) = betas(m).wald_ci(betaIdx_from_r,:)'';']);
                    end
                    
                    %make the effect_size_mean a signed effect size and CI,
                    %the CI by default is around a positive effect size
                    %note here the mean is the observed mean and CI is
                    %bootstrapped CI (both are stroed in effect size)
                    eval(['effect_size_mean_' eff_{i} '(m) = betaSign * effect_sizes(m).' meas_prefix '(idx_from_r);']);
                    if useBootPermData
                        eval(['effect_size_ci_' eff_{i} '(:,m) = betaSign * effect_sizes(m).' meas_prefix '_boot_ci(idx_from_r,:)'';']);
                    else %if not, populate the observed effect size CI
                        eval(['effect_size_ci_' eff_{i} '(:,m) = betaSign * effect_sizes(m).' meas_prefix '_ci(idx_from_r,:)'';']);
                    end
                end
            end
        end

        function [mainData, followups] = extractFdrFromR(RfileDir, dataType, perMs, alpha, msNames, crossCorrectedOutcome)
            %EXTRACTFDRFROMR  Load BH-FDR-corrected p-values for the main 2-way
            %  analysis and the follow-up specificity stages, reading the
            %  STAGE-MC output files (r_mc_*.csv) produced by the latest
            %  pipeline (run_multipleComparison.R), as documented in
            %  RCode/Documentations/pipeline_technical_reference.html.
            %
            %  msNames sizes the returned vectors so they line up with the
            %  caller's muscle order. For per-muscle calls (perMs == true)
            %  each row in msNames is filled by matching the file's
            %  `muscle` column; missing muscles stay NaN. For pooled calls
            %  the vectors are length 1.
            %
            %  ===== Source files (new pipeline layout) =====
            %  Main analysis BH tables:
            %    pooled (allMs):     r_mc_main_interaction.csv          -> Term == group:visit
            %                        r_mc_main_effects.csv              -> Term == group / visit
            %    per-muscle (perMs): r_mc_per_muscle_main_interaction.csv
            %                        r_mc_per_muscle_main_effects.csv
            %
            %  Follow-up specificity BH tables -- BOTH comparators (B and C)
            %  live in the same file, separated by a `comparator` column
            %  (this differs from the previous pipeline, which used separate
            %  followup_*_2_ vs followup_*_3_ files):
            %    pooled (allMs):     r_mc_spec_interaction.csv          -> Term == group:visit:condition
            %                        r_mc_main_effect_spec.csv          -> Term == group:condition / visit:condition
            %    per-muscle (perMs): r_mc_per_muscle_spec_interaction.csv
            %                        r_mc_per_muscle_main_effect_spec.csv
            %
            %  ===== Directory resolution =====
            %  Each file is read from RfileDir first. If the file is ABSENT
            %  there AND dataType is one of the three cross-outcome plan
            %  outcomes (emgnorm, coef_lowvif_x1react, coef_lowvif_x2context),
            %  the function falls back to a sibling crossOutcome_MC/
            %  directory at the bias-subdir root
            %  (anova_RmBiasTMBase_Adaptation6_10/crossOutcome_MC or
            %  anova_biasedData_Adaptation6_10/crossOutcome_MC). Sensitivity
            %  dataTypes (R2, coef_all_*) are not part of the cross-outcome
            %  family and never fall back.
            %
            %  ===== Columns read from r_mc_*.csv =====
            %    Term         fixed-effect term name (e.g. group, visit,
            %                 group:visit, group:condition, visit:condition,
            %                 group:visit:condition)
            %    outcome      dataType identifier (only in cross-outcome MC
            %                 tables; absent in within-variable MC tables)
            %    muscle       muscle name (per-muscle tables only)
            %    comparator   "B" or "C" (spec follow-up tables only)
            %    p_primary    raw permutation p-value
            %                 (`p_onetailed` is accepted as a fallback for
            %                 spec tables, mirroring the column name used
            %                 by the underlying r_followup_*_spec_contrast_*
            %                 contrast files)
            %    p_fdr_bh     BH-corrected p-value
            %
            %  ===== Return shape (unchanged from previous version) =====
            %    mainData
            %      .fdr_grp / .fdr_vis / .fdr_interaction      each with
            %         .p_adj / .p_raw / .sig                   (nMs x 1)
            %    followups
            %      .vsBase                  follow-up A vs B; same shape
            %      .vsSpeedSpecificBase     follow-up A vs C; same shape
            %    A follow-up field is OMITTED when neither MC file exists
            %    for that stage, or when no rows match the requested
            %    comparator (e.g. C was not run). Callers should test
            %    presence with isfield().

            BIAS_SUBDIRS   = {'anova_RmBiasTMBase_Adaptation6_10', ...
                              'anova_biasedData_Adaptation6_10'};
            
            if perMs
                nMs = numel(msNames);
                mainIntName = 'r_mc_per_muscle_main_interaction.csv';
                mainEffName = 'r_mc_per_muscle_main_effects.csv';
                specIntName = 'r_mc_per_muscle_spec_interaction.csv';
                specEffName = 'r_mc_per_muscle_spec_main_effect.csv';
            else
                nMs = 1;
                mainIntName = 'r_mc_main_interaction.csv';
                mainEffName = 'r_mc_main_effects.csv';
                specIntName = 'r_mc_spec_interaction.csv';
                specEffName = 'r_mc_spec_main_effect.csv';
            end

            % Locate sibling crossOutcome_MC/ directory (best-effort).
            crossOutcomeMCDir = '';
            for kk = 1:numel(BIAS_SUBDIRS)
                if contains(RfileDir, BIAS_SUBDIRS{kk})
                    ix = strfind(RfileDir, BIAS_SUBDIRS{kk});
                    biasRoot = RfileDir(1 : ix(end) + length(BIAS_SUBDIRS{kk}) - 1);
                    dirSuffixCorrection = emgAnalysis.emgRegressionHelper.getCorrectionDir(crossCorrectedOutcome);
                    cand = fullfile(biasRoot, ['crossOutcome_MC_' dirSuffixCorrection]);
                    if isfolder(cand)
                        crossOutcomeMCDir = cand;
                    end
                    break;
                end
            end
            isCrossCorrectedDataType   = ismember(dataType, crossCorrectedOutcome);
            haveCrossOutcome = ~isempty(crossOutcomeMCDir);

            % ---- Stage 1: Main analysis (terms group, visit, group:visit) ----
            mainIntPath = resolveMC(mainIntName);
            mainEffPath = resolveMC(mainEffName);
            if isfile(mainIntPath) || isfile(mainEffPath)
                mainData = packTerms(mainIntPath, mainEffPath, '', '');
            else
                mainData = struct();
            end

            % ---- Stages 2 & 3: Follow-up specificity (per comparator B / C) ----
            followUpStageDpName = {'vsBase','vsSpeedSpecificBase'};
            comparators         = {'B','C'};
            followups = struct();
            specIntPath = resolveMC(specIntName);
            specEffPath = resolveMC(specEffName);
            if isfile(specIntPath) || isfile(specEffPath)
                for s = 1:numel(followUpStageDpName)
                    res = packTerms(specIntPath, specEffPath, ':condition', comparators{s});
                    % Omit this follow-up if no rows came back for this
                    % comparator (e.g. C was not run, or the file exists
                    % but contains only the other comparator's rows).
                    allNaN = all(isnan(res.fdr_grp.p_adj))         && ...
                             all(isnan(res.fdr_vis.p_adj))         && ...
                             all(isnan(res.fdr_interaction.p_adj));
                    if ~allNaN
                        followups.(followUpStageDpName{s}) = res;
                    end
                end
            end

            % ===== Nested helpers =====
            function fp = resolveMC(name)
                %Current dir first; crossOutcome_MC fallback for trio dataTypes.
                if isCrossCorrectedDataType && haveCrossOutcome
                    fp = fullfile(crossOutcomeMCDir, name);
                else
                    %load per outcome corrected value
                    fp = fullfile(RfileDir, name);
                end
            end

            function res = packTerms(intPath, effPath, termSuffix, comparator)
                %Build the {fdr_grp, fdr_vis, fdr_interaction} struct from the
                %two MC files of this stage. termSuffix == '' for main
                %analysis (terms group / visit / group:visit); ':condition'
                %for spec follow-up (group:condition / visit:condition /
                %group:visit:condition). comparator '' or 'B'/'C'.
                res.fdr_grp.p_adj                  = nan(nMs,1);
                res.fdr_grp.p_raw                   = nan(nMs,1);
                res.fdr_grp.sig_correctedPassedGate           = nan(nMs,1);
                res.fdr_grp.sig_rawPassedGate                 = nan(nMs,1);
                res.fdr_vis.p_adj                   = nan(nMs,1);
                res.fdr_vis.p_raw                   = nan(nMs,1);
                res.fdr_vis.sig_correctedPassedGate           = nan(nMs,1);
                res.fdr_vis.sig_rawPassedGate                 = nan(nMs,1);
                res.fdr_interaction.p_adj                     = nan(nMs,1);
                res.fdr_interaction.p_raw                     = nan(nMs,1);
                res.fdr_interaction.sig_correctedPassedGate   = nan(nMs,1);
                res.fdr_interaction.sig_rawPassedGate         = nan(nMs,1);

                if isfile(intPath)
                    tInt = readMC(intPath, comparator);
                    res  = assignRows(res, tInt, ['group:visit' termSuffix], 'fdr_interaction');
                end
                if isfile(effPath)
                    tEff = readMC(effPath, comparator);
                    res  = assignRows(res, tEff, ['group' termSuffix], 'fdr_grp');
                    res  = assignRows(res, tEff, ['visit' termSuffix], 'fdr_vis');
                end
            end

            function t = readMC(path, comparator)
                %Read one r_mc_*.csv (honoring R-style NAs) and filter by
                %outcome (when present) and comparator (spec only).
                t = readtable(path, ...
                    'TreatAsMissing', {'NA','N/A','#N/A','NaN','NULL','<NA>'});
                if ismember('outcome', t.Properties.VariableNames)
                    t = t(strcmp(string(t.outcome), dataType), :);
                end
                if ~isempty(comparator) && ismember('comparator', t.Properties.VariableNames)
                    t = t(strcmp(string(t.comparator), comparator), :);
                end
            end

            function res = assignRows(res, t, termName, fdrField)
                %Fill res.(fdrField).{p_adj,p_raw,sig} from the rows of t
                %whose Term column equals termName. For per-muscle, rows
                %are matched against msNames by the file's `muscle`
                %column; for pooled, the single matching row is used.
                if isempty(t) || height(t)==0, return; end
                rowMask = strcmp(string(t.Term), termName);
                if ~any(rowMask), return; end
                sub = t(rowMask, :);

                % Raw-p column varies by stage:
                %   main analysis MC tables -> p_primary
                %   spec follow-up MC tables -> p_primary (or p_onetailed)
                vn = sub.Properties.VariableNames;
                if ismember('p_primary', vn)
                    rawCol = 'p_primary';
                elseif ismember('p_onetailed', vn)
                    rawCol = 'p_onetailed';
                else
                    rawCol = '';
                end

                if perMs
                    if ~ismember('muscle', sub.Properties.VariableNames), return; end
                    muscleCol = string(sub.muscle);
                    for m = 1:nMs
                        %filter out current muscle & passed gate
                        ridx = muscleCol == string(msNames{m});
                        if any(ridx)
                            res.(fdrField).p_adj(m) = sub.p_fdr_bh(ridx);
                            if ~isempty(rawCol)
                                res.(fdrField).p_raw(m) = sub.(rawCol)(ridx);
                                res.(fdrField).sig_rawPassedGate(m)   = sub.(rawCol)(ridx) < alpha & ...
                                    ismember(sub.passedGate(ridx),'TRUE');
                            end
                            res.(fdrField).sig_correctedPassedGate(m)   = sub.p_fdr_bh(ridx) < alpha & ...
                                    ismember(sub.passedGate(ridx),'TRUE');
                            res.(fdrField).passedGate(m) = ...
                                    ismember(sub.passedGate(ridx),'TRUE');
                            %This flag from the data passedGate checks for:
                            %1) if it's interaction, passing if the
                            %interaction was significant
                            %2) if it's main effect: passing if
                            % there is no interaction + the main effect itself was significant
                        end
                    end
                else
                    % Pooled: one row expected after outcome+comparator filtering.
                    res.(fdrField).p_adj(1) = sub.p_fdr_bh(1);
                    if ~isempty(rawCol)
                        res.(fdrField).p_raw(1) = sub.(rawCol)(1);
                        res.(fdrField).sig_rawPassedGate(1)   = sub.(rawCol)(1) < alpha & ismember(sub.passedGate,'TRUE');
                    end
                    res.(fdrField).sig_correctedPassedGate(1)   = sub.p_fdr_bh(1) < alpha & ismember(sub.passedGate,'TRUE');
                    res.(fdrField).passedGate(1)   = ismember(sub.passedGate,'TRUE');
                end
            end
        end

        function map = setupColormap()
            ex2 = [0.2314    0.2980    0.7529];
            ex1 = [0.7255    0.0863    0.1608];
            gamma = 0.5;
            map = [bsxfun(@plus, ex1.^(1 / gamma), bsxfun(@times, ...
                1 - ex1.^(1 / gamma), [0:0.01:1]')); ...
                bsxfun(@plus, ex2.^(1 / gamma), bsxfun(@times, ...
                1 - ex2.^(1 / gamma), [1:-0.01:0]'))].^gamma;
            map = flipud(map);
        end

        function setupCheckerBoardColor(ph)
            %set up color bar in the figure
            set(ph(:,1),'CLim',[-1 1]);
            set(ph(:,2:end),'YTickLabels',{},'CLim',[-1 1]);
            set(ph,'FontSize',8)
            pos=get(ph(1,end),'Position');
            axes(ph(1,end))
            colorbar
            set(ph(1,end),'Position',pos);
            set(gcf,'color','w');
        end

        function [ep, lateAdaEp, earlyAdaEp,refEp,OGBaseEp,OGPostEarlyEp, TMPostEarlyEp] = getEpochs(studyID, visitNum)
            %frequently called function
            % Step1.4. Set up epochs
            for vIdx = 1:numel(visitNum)
                %set up the epochs
                intervention = utils.DetermineProtocol(studyID, str2double(strrep(visitNum{vIdx},'V0','')));
                ep{vIdx}=emgAnalysis.defineEpochNirs(intervention, 'nanmean'); %avg across strides, and groupSummMethod across subjects
                if intervention
                    lateAdaEp{vIdx} = ep{vIdx}(strcmp(ep{vIdx}.Properties.ObsNames,'Adapt5_{Late}'),:);
                    earlyAdaEp{vIdx} = ep{vIdx}(strcmp(ep{vIdx}.Properties.ObsNames,'Adapt1_{Early}'),:);
                else
                    lateAdaEp{vIdx} = ep{vIdx}(strcmp(ep{vIdx}.Properties.ObsNames,'Adaptation_{SS}'),:);
                    earlyAdaEp{vIdx} = ep{vIdx}(strcmp(ep{vIdx}.Properties.ObsNames,'Adaptation_{ea}'),:);
                end
                %visit3 and 1 are going to be the same, but easier to keep adding it so
                %that later on can just do for loop and indexing without worring about
                %the loop.
            end
            refEp=ep{1}(strcmp(ep{1}.Properties.ObsNames,'TMBase'),:); 
            refEp.Properties.ObsNames{1}=['Ref: ' refEp.Properties.ObsNames{1}];
            OGBaseEp = ep{1}(strcmp(ep{1}.Properties.ObsNames,'OGBase'),:);
            OGBaseEp.Properties.ObsNames{1}=['Ref: ' OGBaseEp.Properties.ObsNames{1}];
            OGPostEarlyEp = ep{1}(strcmp(ep{1}.Properties.ObsNames,'OGPost_{Early}'),:);
            TMPostEarlyEp = ep{1}(strcmp(ep{1}.Properties.ObsNames,'TMPost_{Early}'),:);

            %sanity check, none of the output should be empty
            epCheck = whos('*ep*');
            epCheck = [epCheck; whos('*Ep*')];
            for epc = 1:numel(epCheck)
                if (any(epCheck(epc).size == 0))
                    warning(['\nFound empty epoch. Please fix epoch: ', epCheck(epc).name])
                end
            end
        end
        
        function f = plotFitExample(dataOA, dataYA, grpLabels, visitLabels, ...
                msNames, g, v, subIdWithoutVisit, m, strideIdx, condName,...
                epContext, epReact, unbiasCond, saveResAndFigure, resDir, plotHeatMap)
            %if both unbiasCond provided, plot 
            % row 1 = y, x1, x2 biased with fitting results
            %2 row1, row1 = baseline for y,x1,x2
            % row 3 = y, x1, x2 unbiased with fitting results.
            %If unbiasedCond not provided, just plot row1
            %[INPUT]
            %  - unbiasCond: OPTIONAL, if provided and is not empty (i.e., emgAnalysis.emgConsts.rmBiasNone)
            %           will plot bias removed data.
            
            %subject need to search for a name match bc missing data
            curgrp = eval(['data' grpLabels{g} '.' visitLabels{v}]);
            subIdx = contains(curgrp.ID, subIdWithoutVisit);
            curdataOrig = curgrp.adaptData{subIdx}; 

            %normalized data format is : NormsTA_s 1
            params = strcat('Norm', msNames{m}, '_s');
            %create the data 1:12 format
            params = arrayfun(@(k) sprintf('%s%s%d',params, repmat(' ', 1, k<10), k), 1:12, ...
                         'UniformOutput', false);
           
            if ~strcmpi(unbiasCond, emgAnalysis.emgConsts.rmBiasNone)
                %a valid remove bias condition provided, remove bias first.
                biasedToPlot = 1:2; %plot both biased and unbiased
                totalRows = 3; %1 biased, 1 baseline, 1 unbiased rows
            else
                biasedToPlot = 1; %plot biased only
                totalRows = 1; %biased only
            end

            f = figure('units','normalized','outerposition',[0 0 1 1]);
            subpIdx = 0;

            for biasIdx = biasedToPlot
                if biasIdx == 2
                    %a valid remove bias condition provided, remove bias first.
                    [curdata, baseValue] = curdataOrig.removeBias(unbiasCond);
                    %get the baseline data corresponding to the current y.
                    paramIdx = ismember(curdata.data.labels,params);
                    %get baseline for the 12 interval locations. row2 =
                    %itype = TM (though any row should return the same
                    %value becuase we only provided 1 unbias cond to remove
                    %bias, will remove same bias for all condition types.
                    curbaseY = baseValue(2, paramIdx);
                    subplot(totalRows, 3, subpIdx + 1); 
                    if ~plotHeatMap
                        plot(curbaseY); 
                    else
                        imagesc(curbaseY);clim([-1 1]);
                    end
                    title('y baseline that was removed'); 
                    ylabel('Normalized EMG (%)'); xlabel('Sub Interval within Stride');
                    subpIdx = subpIdx + 1;
                else
                    curdata = curdataOrig; %no bias removal, same as orig
                end
                ydata = curdata.getParamInCond(params,condName);
                ydata = ydata(strideIdx,:);
                
                %get regressors, first locate the subject index in the corresponding visit.               
                subIdx = contains(eval(['data' grpLabels{g} '.Pre.ID']), subIdWithoutVisit);
                predata = eval(['data' grpLabels{g} '.Pre']).adaptData{subIdx};
                if biasIdx == 2
                    %a valid remove bias condition provided, remove bias first.
                    [predata, baseValue] = predata.removeBias(unbiasCond);
                    paramIdx = ismember(predata.data.labels,params);
                    prebaseY = baseValue(2, paramIdx);
                    subplot(totalRows, 3, subpIdx + 1); 
                    if ~plotHeatMap
                        plot(prebaseY);
                    else
                        imagesc(prebaseY);clim([-1 1]);
                    end
                    title('X1 React baseline removed'); 
                    ylabel('Normalized EMG (%)'); xlabel('Sub Interval within Stride');
                    subpIdx = subpIdx + 1;
                end
                [x1_react, ~, ~] = predata.getPrefixedEpochData(...
                    strcat('Norm',msNames{m},'_s'), epReact,true); %pad with nans

                subIdx = contains(eval(['data' grpLabels{g} '.Post.ID']), subIdWithoutVisit);
                postdata = eval(['data' grpLabels{g} '.Post']).adaptData{subIdx};
                if biasIdx == 2
                    %a valid remove bias condition provided, remove bias first.
                    [postdata, baseValue] = postdata.removeBias(unbiasCond);
                    paramIdx = ismember(postdata.data.labels,params);
                    postbaseY = baseValue(2, paramIdx);
                    subplot(totalRows, 3, subpIdx + 1); 
                    if ~plotHeatMap
                        plot(postbaseY);
                    else
                        imagesc(postbaseY);clim([-1 1]);
                    end
                    title('X2 Context baseline removed'); 
                    ylabel('Normalized EMG (%)'); xlabel('Sub Interval within Stride');
                    subpIdx = subpIdx + 1;
                end
                % raw data prefix : strcat('Norm',msNames,'_s');
                [x2_context, ~, ~] = postdata.getPrefixedEpochData(...
                    strcat('Norm',msNames{m},'_s'), epContext,true); %pad with nans

                %print out R2 and fit results in the title.
                %R2 format is NormsLG_s_R2, VIF is NormsLG_s_VIF
                if biasIdx == 2
                    %a valid remove bias condition provided, remove bias first.
                    paramSuffix = ['_unbiasedBy' unbiasCond];
                else
                    paramSuffix = '';
                end
                %all fit parameter should come from the original data (e.g., no need
                %to remove bias on R2_unbiased again)
                paramsR2 = strcat('Norm', msNames{m},'_s_',{'R2','R2_x1reactonly','R2_x2contextonly'},paramSuffix);
                r2data = curdataOrig.getParamInCond(paramsR2,condName);
                r2data = r2data(strideIdx,:);
    
                paramsVIF = strcat('Norm', msNames{m},'_s_VIF',paramSuffix);
                vifdata = curdataOrig.getParamInCond(paramsVIF,condName);
                vifdata = vifdata(strideIdx);
                
                paramsCoef = strcat('Norm', msNames{m},'_s_',{'coef_lowvif_intercept',...
                    'coef_lowvif_x1react','coef_lowvif_x2context','coef_x1only_intercept',...
                    'coef_x1only_x1react','coef_x2only_intercept','coef_x2only_x2context'},paramSuffix);
                coefdata = curdataOrig.getParamInCond(paramsCoef,condName); %strides x 3(params)
                coefdata = coefdata(strideIdx,:);
                subplot(numel(biasedToPlot)+1, 3, 2 + subpIdx); 
                fitResStr = (sprintf(['Example %s %s %s %s %s Stride:%d, VIF = %.2f, '...
                    'y = %.2f + %.2f*react + %.2f*context (R^2 = %.2f)',...
                    '\n OR y = %.2f + %.2f*react (R^2 = %.2f)',...
                    ' OR y = %.2f + %.2f*context (R^2 = %.2f)'],...
                    paramSuffix,subIdWithoutVisit, visitLabels{v}, msNames{m}, condName, strideIdx, vifdata, ...
                    coefdata(1),coefdata(2),coefdata(3),r2data(1),...
                    coefdata(4),coefdata(5),r2data(2),...
                    coefdata(6),coefdata(7),r2data(3)));
    
                %plot the results, plot y, x1, x2, and printout the fit
                %results.
                subplot(totalRows, 3, 1 + subpIdx); 
                if ~plotHeatMap
                    plot(ydata); 
                else
                    imagesc(ydata);clim([-1 1]);
                end
                title('y'); ylabel('Normalized EMG (%)'); xlabel('Sub Interval within Stride')
                subplot(totalRows, 3, 2 + subpIdx); 
                if ~plotHeatMap
                    plot(x1_react); 
                else
                    imagesc(reshape(x1_react,1,[]));clim([-1 1]); %need to be row vector to work
                end

                subtitle('Reactive');
                title(fitResStr); %add the fit result in the midel
                subplot(totalRows, 3, 3 + subpIdx); 
                if ~plotHeatMap
                    plot(x2_context);
                else
                    imagesc(reshape(x2_context,1,[]));clim([-1 1]);
                end
                title('Contextual');
                subpIdx = subpIdx + 3;

                %check fitting against fitlm
                mdl = fitlm([x1_react,x2_context],ydata); %default will have intercept
                refR2(1) = mdl.Rsquared.Ordinary;
                refCoefs = [mdl.Coefficients{'(Intercept)','Estimate'},mdl.Coefficients{'x1','Estimate'},...
                    mdl.Coefficients{'x2','Estimate'}];

                mdl = fitlm([x1_react],ydata);
                refR2(2) = mdl.Rsquared.Ordinary;
                refCoefs(4:5) = [mdl.Coefficients{'(Intercept)','Estimate'},mdl.Coefficients{'x1','Estimate'}];

                mdl = fitlm([x2_context],ydata);
                refR2(3) = mdl.Rsquared.Ordinary;
                refCoefs(6:7) = [mdl.Coefficients{'(Intercept)','Estimate'},mdl.Coefficients{'x1','Estimate'}];
                
                if ~ (all(refCoefs-coefdata < 1e-14) && all(refR2 - r2data < 1e-14))
                    error(['Fitting did not match fitlm. Check results. ' ...
                        '\nExtracted R2 %s. \nFitlm R2: %s\nExtracted coef %s. \nFitlm coef: %s'],...
                        strjoin(string(r2data)),strjoin(string(refR2)),...
                        strjoin(string(coefdata)),strjoin(string(refCoefs)))
                end
            end

            if plotHeatMap
                % linkaxes
                map = emgAnalysis.emgRegressionHelper.setupColormap();
                colormap(map);
                colorbar
            end

            if saveResAndFigure
                if ~isfolder(resDir), mkdir(resDir); end
                set(gcf,'renderer','painters')
                if plotHeatMap
                   suffix='heatmap';
                else
                    suffix = '';
                end
                saveas(f,[resDir sprintf('fitExample_%s%s%s%sStirde%d%s%s',subIdWithoutVisit,visitLabels{v}, msNames{m}, condName, strideIdx, paramSuffix,suffix)])
                saveas(f,[resDir sprintf('fitExample_%s%s%s%sStirde%d%s%s',subIdWithoutVisit,visitLabels{v}, msNames{m}, condName, strideIdx, paramSuffix,suffix)], 'png')
                saveas(f,[resDir sprintf('fitExample_%s%s%s%sStirde%d%s%s',subIdWithoutVisit,visitLabels{v}, msNames{m}, condName, strideIdx, paramSuffix,suffix)], 'epsc')
            end
        end

        function f = plotEmgNormFitExample(dataOA, dataYA, grpLabels, visitLabels, ...
                msNames, g, v, subIdWithoutVisit, m, strideIdx, condName,...
                unbiasCond, saveResAndFigure, resDir)
            %if both unbiasCond provided, plot 
            % row 1 = y curve, y norm in a bar plot
            % 2 = baseline for y and the ynorm in a bar plot
            % row 3 = skip col1, col2 = bar plot of the unbiased norm
            %If unbiasedCond not provided, just plot row1
            %[INPUT]
            %  - unbiasCond: OPTIONAL, if provided and is not empty (i.e., emgAnalysis.emgConsts.rmBiasNone)
            %           will plot bias removed data.
            
            %subject need to search for a name match bc missing data
            curgrp = eval(['data' grpLabels{g} '.' visitLabels{v}]);
            subIdx = contains(curgrp.ID, subIdWithoutVisit);
            curdataOrig = curgrp.adaptData{subIdx}; 

            %normalized data format is : NormsTA_s 1
            params = strcat('Norm', msNames{m}, '_s');
            %create the data 1:12 format
            params = arrayfun(@(k) sprintf('%s%s%d',params, repmat(' ', 1, k<10), k), 1:12, ...
                         'UniformOutput', false);
           
            if ~strcmpi(unbiasCond, emgAnalysis.emgConsts.rmBiasNone)
                %a valid remove bias condition provided, remove bias first.
                biasedToPlot = 1:2; %plot both biased and unbiased
                totalRows = 3; %1 biased, 1 baseline, 1 unbiased rows
            else
                biasedToPlot = 1; %plot biased only
                totalRows = 1; %biased only
            end
            
            f = figure('units','normalized','outerposition',[0 0 1 1]);
            subpIdx = 0;

            for biasIdx = biasedToPlot
                if biasIdx == 2
                    %a valid remove bias condition provided, remove bias first.
                    [curdata, baseValue] = curdataOrig.removeBias(unbiasCond);
                    %get the baseline data corresponding to the current y.
                    paramIdx = ismember(curdata.data.labels,params);
                    %get baseline for the 12 interval locations. row2 =
                    %itype = TM (though any row should return the same
                    %value becuase we only provided 1 unbias cond to remove
                    %bias, will remove same bias for all condition types.
                    curbaseY = baseValue(2, paramIdx);
                    subplot(totalRows, 1, subpIdx + 1); plot(curbaseY);
                    normParamIdx = ismember(curdata.data.labels,normParams);
                    normcurbaseY = baseValue(2, normParamIdx);
                    title(sprintf('y baseline that was removed, ||EMG|| = %.2f', normcurbaseY)); 
                    ylabel('Normalized EMG (%)'); xlabel('Sub Interval within Stride');
                    subpIdx = subpIdx + 1;
                else
                    curdata = curdataOrig; %no bias removal, same as orig
                end
                ydata = curdata.getParamInCond(params,condName);
                ydata = ydata(strideIdx,:);
                
                %get norm value, print it.
                %all fit parameter should come from the original data (e.g., no need
                %to remove bias on R2_unbiased again)
                normParams = strcat('Norm', msNames{m},'_s_',{'L2normPercentUnit'});
                normData = curdata.getParamInCond(normParams,condName);
                normData = normData(strideIdx,:);
    
                fitResStr = (sprintf('Example emgL2 norm %s %s %s %s Stride:%d, ||EMG|| = %.2f',...
                    subIdWithoutVisit, visitLabels{v}, msNames{m}, condName, strideIdx, normData));
    
                %plot the results, plot y, x1, x2, and printout the fit
                %results.
                subplot(totalRows, 1, 1 + subpIdx); plot(ydata); 
                if biasIdx == 2
                    title('y biase removed'); 
                else
                    title('y'); 
                end
                ylabel('Normalized EMG (%)'); xlabel('Sub Interval within Stride')
                title(fitResStr); %add the fit result in the midel
                subpIdx = subpIdx + 1;
            end

            linkaxes

            if saveResAndFigure
                if ~isfolder(resDir), mkdir(resDir); end
                set(gcf,'renderer','painters')
                saveas(f,[resDir sprintf('normExample_%s%s%s%sStirde%d',subIdWithoutVisit,visitLabels{v}, msNames{m}, condName, strideIdx)])
                saveas(f,[resDir sprintf('normExample_%s%s%s%sStirde%d',subIdWithoutVisit,visitLabels{v}, msNames{m}, condName, strideIdx)], 'png')
            end
        end

        %obsolete- could remove, not used
        function [groupData] = obsolete_removeBadSridesInGroupData(groupData)
            %return basevalues as a struct with data fields, within each
            %field is cell array of base values where each element = 1
            %subject, per subject there is 3xstrides data where 3 = for
            %each dataType (OG, TM, Mis), for now all will return the same
            %value bc we hard set which baselineCond to removal for all
            %data Types
            dfs = fields(groupData);
            for dfi=1:numel(dfs)
                for subi = 1:numel(groupData.(dfs{dfi}).ID)
                    [groupData.(dfs{dfi}).adaptData{subi}] = groupData.(dfs{dfi}).adaptData{subi}.removeBadStrides;
                end
            end
        end

        %obsolete- could remove, not used
        function [fdr_grp,fdr_vis,fdr_interaction] = obsolete_performFdr(pvalStruct, nMuscle, alpha, useBootPermData)
            % if use bootpermdata, expected to be passed in a perm_pvals
            % structure; otherwsie, expected to receive a betas structure
            %correct for all the possible comparisons (20 muscles x 3 factors
            findTerm = @(terms, name) find(strcmp(terms, name), 1, 'first');

            ps_grp = nan(nMuscle,1); 
            ps_visit = nan(nMuscle,1); 
            ps_interact = nan(nMuscle,1); 

            if useBootPermData
                %find row index of each variable, this helps when parameter
                %location shift (better than hard code)
                grp_idx_from_r = findTerm(pvalStruct(1).terms, 'group');
                vis_idx_from_r = findTerm(pvalStruct(1).terms, 'visit');
                interaction_idx_from_r = findTerm(pvalStruct(1).terms, 'group:visit');
                %then get the corresponding p value for each variable
                for m = 1:nMuscle
                    ps_grp(m) = pvalStruct(m).p_perm(grp_idx_from_r);
                    ps_visit(m) = pvalStruct(m).p_perm(vis_idx_from_r);
                    ps_interact(m) = pvalStruct(m).p_perm(interaction_idx_from_r);
                end
            else
                %if not boot, the passed in arg should be beta, look for
                %different names
                grp_idx_from_r = findTerm(pvalStruct(1).term, 'group2');
                vis_idx_from_r = findTerm(pvalStruct(1).term, 'visit2');
                interaction_idx_from_r = findTerm(pvalStruct(1).term, 'group2:visit2');
                %then get the corresponding p value for each variable
                for m = 1:nMuscle
                    ps_grp(m) = pvalStruct(m).p_val(grp_idx_from_r);
                    ps_visit(m) = pvalStruct(m).p_val(vis_idx_from_r);
                    ps_interact(m) = pvalStruct(m).p_val(interaction_idx_from_r);
                end
                %shift the idx from r by -1 to use to index out the
                %corrected p-values, because they are concatenated, there
                %won't be a gap for intercept
                grp_idx_from_r = grp_idx_from_r-1;
                vis_idx_from_r = vis_idx_from_r-1;
                interaction_idx_from_r = interaction_idx_from_r-1;
            end

            fdr_corrected_p = emgAnalysis.aiUtils.bh_fdr([ps_grp;ps_visit;ps_interact], alpha);

            %extract corrected p-values per variable
            fdr_grp   = emgAnalysis.aiUtils.obsolete_subset_fdr(fdr_corrected_p, [1:nMuscle] + nMuscle * (grp_idx_from_r-1));
            fdr_vis = emgAnalysis.aiUtils.obsolete_subset_fdr(fdr_corrected_p, [1:nMuscle] + nMuscle * (vis_idx_from_r-1));
            fdr_interaction = emgAnalysis.aiUtils.obsolete_subset_fdr(fdr_corrected_p, [1:nMuscle] + nMuscle * (interaction_idx_from_r-1));
        end

        function Data = obsolete_rmvOutlierPerMuscleVisitSub(Data, varToCheck, ...
                muscleOrder,subjects, subColName, muscleColName, visitColName)
            %varToCheck includes both ID and DP
            %they are not flat, just values so high than all other values
            %so that it's hard to see the flucuations
            
            %mark outliers directly seems the easiest, then go through each
            %person, each session, each muscle, if there is nan in a window
            %of the muscle, mark the whole muscle as nan.
            outlierLoc = isoutlier(Data{:,varToCheck},'mean'); %the MAD window is very narrow for some reason.
            muscleLabel=([strcat('f',muscleOrder) strcat('s',muscleOrder)]); %To display fast and slow
            muscleLabel = strcat(muscleLabel,'_s');   
            muscleLabel = regexprep(muscleLabel,'_s','s');
            
            visits = unique(Data.(visitColName));
            for s = 1:numel(subjects)
                for v = 1:numel(visits)
                    for m = 1:numel(muscleLabel)
                        rowIdx = ismember(Data.(subColName),subjects{s}) & ...
                            startsWith(Data.(muscleColName),muscleLabel{m}) & ...
                            Data.(visitColName)==visits(v);
                        for i = 1:numel(varToCheck)
                            if any(outlierLoc(rowIdx,i)) %there is an outlier
                                %temp for inspection purpose.
                                outlierData = Data(rowIdx & outlierLoc(:,i),varToCheck{i}); 
                                Data{rowIdx,varToCheck{i}} = nan; %set the whole muscle in this this person, this session to nan
                            end
                        end
                    end
                end
            end
        end
        
        function [models,beta_Idxs,relNoms, f] = obsolete_runRegressionNirs(Data, ...
                modelEqns, normalizeData, saveResAndFigure, resDir, figSaveNamePrefix, figTitlePrefix) 
            % perform regression anlysis V2 (see grant one note: Regression discussion (two transitions)
            % printout the regression results and save the results to destination
            % folders (if saveResAndFigure flag is on)
            % 
            % [OUTPUTARGS] 
            %   - models: cell array of the fitted regression models
            %   - beta_Idxs: cell array of vectors where each vector
            %       represents the beta for that model as a % of sum of all
            %       betas for that model
            %   - relNoms: cell array of vectors where each vector is the
            %       EMG norm of each variable in the model (y, then regressors)
            %       relative to the sum of magnitude of all variables in the
            %       model, to get a sense of the size of each variable (i.e.,
            %       is one regressor overpowering, or is the y variable too
            %       small such that no regressor can be fitted)
            %   - f: fingure handle to the beta plots
            % 
            % [InputArgs]: 
            %   - Data: a table that contains data to run the regression.
            %       Each row = 1 data point, in this case 1 muscle at a time
            %       window, eeach column = one variable (regressor or outcome),
            %       the table might contain more data than needed for
            %       regression.
            %   - modelEqns: cell array of regression model equations to
            %       fit. The equations' fitted beta will be plotted in the
            %       same figure, each equation will have its own subplot
            %   - normalizeData: boolean flag of whether or not to normalize the vector
            %       (regressor) by the length
            %   - figSaveNamePrefix: a string that will be used as a prefix to save the figures
            %       should include keywords that will identify what's being plotted.
            %   - resDir: String, the directory to save the results figures, OPTIONAL if
            %       saveResAndFigure is false.
            %   - saveResAndFigure: a boolean flag to indicate if the results should be
            %       saved
            %
            % See also: EMGDataAnalysis.m
            %
            % $Author: Shuqi Liu $	$Date: 2026/01/14 11:01:20 $
            
            if nargin < 7 || isempty(figTitlePrefix)
                figTitlePrefix = '';
            end
            fprintf('\nRunning the EMG regression for %s\n', figSaveNamePrefix)
            if normalizeData
                fprintf('Normalizing the EMG data by the vector length, i.e., making each variable a unit length vector.\n')
                for i = 1:size(Data,2)
                    Data{:,i} = Data{:,i}/norm(Data{:,i});
                end
                figTitlePrefix = [figTitlePrefix ' DataUnitVec = 1'];
            else
                figTitlePrefix = [figTitlePrefix ' DataUnitVec = 0'];
            end
        
            % Run regression 
            models = cell(length(modelEqns),1);
            beta_Idxs = cell(length(modelEqns),1);
            relNoms =  cell(length(modelEqns),1);
            for eqnIdx = 1:numel(modelEqns)
                mdl = fitlm(Data,modelEqns{eqnIdx})
                models{eqnIdx} = mdl;
                Rsquared = mdl.Rsquared
                beta_Idxs{eqnIdx} = emgAnalysis.computeBetaIndex(mdl); %represent beta as a % of all the betas
                fprintf('\n')

                %compute and print out relative vector norm to assess the length
                %difference between regressors (i.e., is one regressor
                %overpowering the other, or is the variable to fit too small
                %for any regressor to fit)
                vec_norm = vecnorm(mdl.Variables{:,[mdl.Formula.ResponseName,mdl.Formula.PredictorNames]});
                relNoms{eqnIdx} = normalize(vec_norm,'norm',1); %percentage of each norm relative to the sum of all norms of the variables involved (regressors and independent variables)
            end
           
            f = emgAnalysis.emgRegressionHelper.obsolete_plotRegBetas(models, figTitlePrefix, relNoms, saveResAndFigure, resDir, [figSaveNamePrefix '_norm_' num2str(normalizeData) '_Betas']);
                   
            if saveResAndFigure
                if not(isfolder(resDir))
                    mkdir(resDir)
                end
                %save the data
                save([resDir figSaveNamePrefix '_norm_' num2str(normalizeData)], '-regexp','models','beta_Idxs','relNoms');
            end
        end
    end

    methods (Static, Access = private)
        function f = obsolete_plotRegBetas(models, sgtitleStr, relNoms, saveResAndFigure, resDir, figSaveName)
            % Plot the fitted regression coefficients as a bar plot, if
            % more than 1 model is given, plot each model's output as a
            % subplot. The figure will be laied out as 1x# models.
            %
            % [OUTPUTARGS] 
            %   - f = figure handle
            % 
            % [InputArgs]: 
            %   - models: cell arrays of models, can be a list of 1 or multiple models
            %   - sgtitleStr: string to be displayed on the group figure
            %       title
            %   - relNoms: cell array of vector of doubles, each cell contains the relative norm
            %       of each variable for a given model, i.e., the norm of each variable as a
            %       relative to the sum of all norms of all
            %       variables in the model (norm/sum(norm)). will be
            %       printed out on the figure, to see if any regressor or
            %       independent var is overpowering the others or too small
            %       so that nothing can be fitted. 
            %   - saveResAndFigure: boolean whether or not to save the
            %       figure
            %   - resDir: string, directory (folder) to save the results.
            %       OPTIONAL if saveResAndFigure is false
            %   - figSaveName: string, the file name to save the figure.
            %       OPTIONAL if saveResAndFigure is false
          
            colorOrder=colororder;
            ylimRange = [-1.5,2.5]; %hard-coded for now, worse for most cases
            pThreshold = utils.autoStudyConst.alpha_val;
            f = figure('units','normalized','outerposition',[0 0 1 1]);
            annotationSpace = 0.05; %shrink the figure to leave space for figure annotations that will display R^2 and relative norm of coefficients
            annotationStrs= cell(1,numel(models));
            annotationLocs = nan(numel(models),2); %each column: x and y loc
            for modelIdx = 1:numel(models)
                sf = subplot(1,numel(models),modelIdx);
                originalPos = sf.Position;
                sf.Position = [originalPos(1) originalPos(2) + annotationSpace originalPos(3) originalPos(4)-annotationSpace];
                model = models{modelIdx};
                hold on;
                % sigMarkOffset = range(ylimRange) * 0.03;
                for varIdx = 1:length(model.Coefficients.Estimate)
                    beta = model.Coefficients.Estimate(varIdx);
                    bar(varIdx, beta,'FaceColor',colorOrder(varIdx,:),'DisplayName',model.CoefficientNames{varIdx});
                    er = errorbar(varIdx,model.Coefficients.Estimate(varIdx),model.Coefficients.SE(varIdx),model.Coefficients.SE(varIdx),'LineStyle','none','Color',[0 0 0],'LineWidth',3,'DisplayName','SE');
                    if model.Coefficients.pValue(varIdx) <= pThreshold
        %                 sigSc = scatter(varIdx,sign(beta) .* (abs(beta) + model.Coefficients.SE(varIdx) + sigMarkOffset),180, '*','k','HandleVisibility','off'); %the sign helps to put the * to be above pos value and below neg value
                        sigSc = scatter(varIdx,sign(beta) .* (abs(beta) + model.Coefficients.SE(varIdx) + 0.1),180, '*','k','DisplayName',['p<=' num2str(pThreshold)]); %the sign helps to put the * to be above pos value and below neg value
                    end
                end
                xticks(1:varIdx);
                xticklabels(model.CoefficientNames)
                xlim([0.5,varIdx+0.5])
                ylim(ylimRange)
                title([model.ResponseName]);
                if (modelIdx == 1) %only have y label for the left most (1st) subplot
                    ylabel('Coefficient Value')
                end
                if numel(models) > 1 %more than 1 element, write things in multiple lines
                    annotationStrs{modelIdx} = {['Adjusted R^2=' num2str(model.Rsquared.Adjusted,4) '; Ordinary R^2=' num2str(model.Rsquared.Ordinary,4)]};
                    %print size of each regressor relative to each other as it as [a,b,c]
                    annotationStrs{modelIdx}{end+1}= ['Norm percent (y, regressors): ' strrep(mat2str(relNoms{modelIdx},2),' ',',')];
                else %otherwise in 1 line
                    annotationStrs{modelIdx} = {['Adjusted R^2=' num2str(model.Rsquared.Adjusted,4) '; Ordinary R^2=' num2str(model.Rsquared.Ordinary,4) '. Norm percent (y, regressors): ' strrep(mat2str(relNoms{modelIdx},2),' ',',')]};
                end
                annotationLocs(modelIdx,:) = [originalPos(1),originalPos(2)];
            end
            sgtitle(sgtitleStr)
            linkaxes  %make subplots same access

            legendItems = findall(gcf,'type','bar');
            if numel(models) > 1
                legendItems = legendItems(1:length(model.Coefficients.Estimate));
            end
            legendItems = [flipud(legendItems); er]; %reverse order to first plotted item appear first since by default last item is listed first
            if (exist('sigSc','var'))
                legendItems(end+1) = sigSc;
            end
            if numel(models) > 1
                legend(legendItems) %TODO: this would sometimes require manually moving legend around before saving, not ideal, but ok for now.
            else %if only 1 figure, can place legend outside (space is enough)
                legend(legendItems,'Location','bestoutside'); 
            end
        
            delete(findall(gcf,'type','annotation'));
            for modelIdx = 1:numel(models)
                annotation('textbox', [annotationLocs(modelIdx,1),annotationLocs(modelIdx,2)*0.9, 0, 0], 'string', annotationStrs{modelIdx},'fitBoxToText','on','FontSize',30,'EdgeColor','none')
            end
            
            set(findall(gcf,'-property','FontSize'),'FontSize',20)
            
            if saveResAndFigure
                if not(isfolder(resDir))
                    mkdir(resDir)
                end
                saveas(f, [resDir figSaveName])
                saveas(f, [resDir figSaveName '.png'])
            end
        end
    end
end