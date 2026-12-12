%% Step 0. Load data + set up logs
close all; clc; 
saveResAndFigure = emgAnalysis.io.runConfig().saveFigures; %was hard-coded true; set in main_reproducePaper or emgAnalysis.io.runConfig
loadRegData = true;
normMtd  = emgAnalysis.emgNormMethod.TMFast;
badMsRemoveMethod    = emgAnalysis.rmOutlierMtd.threeSD;
biasRmCond            = emgAnalysis.emgConsts.rmBiasTMBase;
loadBadMsRemovedData = true;
rmvBadStrides = false;
%figureMode 'paper' (see emgAnalysis.io.runConfig): make only the
%time-course figures in the paper (TimeCourse_Set*, Figs 2a, 3a, S8) and
%save them straight to <outputRoot>/<element>/; skip the per-muscle
%early-vs-late summary figures with statistics.
paperOnly = emgAnalysis.io.paperOnly();
    
if ~exist('dataOA','var')  %assume no variable defined, start from scartch define them
    clearvars -except saveResAndFigure loadRegData normMtd badMsRemoveMethod biasRmCond loadBadMsRemovedData rmvBadStrides paperOnly
    [OAIds, YAIds,dataPath, dataOA, dataYA, resDirRmdBiasRoot, resDirBiasedRoot, biasRmCond] = ...
        emgAnalysis.loadDataStartLog(true, 'create-timecourse-adaptOnly-earlyLateWtBtwVisitGrpStats-', ...
        saveResAndFigure, [],[],[], loadRegData, ...
        normMtd, badMsRemoveMethod, biasRmCond, loadBadMsRemovedData, rmvBadStrides);
else
    clearvars -except saveResAndFigure OAIds YAIds dataPath dataOA dataYA resDirRmdBiasRoot loadRegData normMtd badMsRemoveMethod biasRmCond loadBadMsRemovedData rmvBadStrides paperOnly
    %if dataOA exists, assume the correct data is loaded (run this right after createRegBeta)
    %don't load again for speed.
    %don't take any output variables since they were set, skip them and
    %only get the resDir, calling the function to just start the log.
    [~, ~,~, ~, ~, resDirRmdBiasRoot, resDirBiasedRoot, biasRmCond] = ...
        emgAnalysis.loadDataStartLog(false, 'create-timecourse-adaptOnly-earlyLateWtBtwVisitGrpStats-',...
        saveResAndFigure, [],[],[], loadRegData, ...
        normMtd, badMsRemoveMethod, biasRmCond, loadBadMsRemovedData, rmvBadStrides);
end

%set up parameters to plot the early vs late figures during adaptataion per
%muscle, to see if the reactive/context parameters actually adapt and get a
%sense of adaptation speed for each parameter.
earlyNumStrides = 142; iniStrides2Ignore = 0; lateNumStrides = 40; 
lastStrides2Ignore = 0; 
startStride = emgAnalysis.emgConsts.startStride;
endStride = emgAnalysis.emgConsts.endStride;
lateBoxAvgStride2Ignore = 0; lateBoxAvgWidth = 40;

%% Step1. Plot the time course for EMG norm, 
% these start up template is basically the same as Step10_createNormDataTable only change is in the last call to create timecourse
dataName = 'emgnorm';

%set up common parameter name prefix and muscle name
%proximal to distal
paramByMsBase = ([strcat('Normf',emgAnalysis.emgConsts.yaMuscleOrder(end:-1:1)) ,...
    strcat('Norms',emgAnalysis.emgConsts.yaMuscleOrder(end:-1:1))]);
msNames = strrep(paramByMsBase,'Norm',''); %include f and s, in the same order

suffix = {'L2normPercentUnit'};
bothLegParam = 'BothLegEMGL2normPercentUnitAvg';
bothLegNormParamDisplayName = 'avgNormBothLegs';
consoleDpStr = '||EMG||';

%set up unbiased data as the orig so that we can return to the biased data
%in the end
dataOAOrig = dataOA; dataYAOrig = dataYA;

for unbias = 1%0:1
    if unbias %bias removed data
        if ~strcmpi(emgAnalysis.emgConsts.rmBiasNone,biasRmCond)
            resDir = [resDirRmdBiasRoot filesep dataName filesep 'timecourse_adaptOnly' filesep];
            dataNameSuffix = ['_unbiasedBy' biasRmCond];
            %remove the bias in the data first.
            dataOA = emgAnalysis.emgRegressionHelper.removeBiasInGroupData(dataOAOrig, biasRmCond); 
            dataYA = emgAnalysis.emgRegressionHelper.removeBiasInGroupData(dataYAOrig, biasRmCond);
        else
            continue; %no unbiased condition provided, skip
        end
    else
        resDir = [resDirBiasedRoot filesep dataName filesep  'timecourse_adaptOnly' filesep];
        dataNameSuffix = '';
        dataOA = dataOAOrig; dataYA = dataYAOrig;
    end
    if ~isfolder(resDir); mkdir(resDir); end

    %now plot
    paramByMs = strcat(paramByMsBase, '_s_L2normPercentUnit'); %e.g., NormfGlu_s_sL2normPercentUnit
        
    [avg_norm{unbias + 1}, indiv_norm{unbias + 1}, ...
        avg_allMs_norm{unbias + 1}, indiv_allMs_norm{unbias + 1}] = ...
        emgAnalysis.emgRegressionHelper.plotParamsAllMsAndByMs_AdaOnly(...
            dataOA, dataYA, paramByMs, bothLegParam,...
            dataName, saveResAndFigure, resDir, ['L2normPercentUnit' dataNameSuffix], msNames);

    %% Add the new layout, for each muscle, plot reactive (top) vs context (bottom) with 2group x 2visits
    %followed by the early vs late box plot comparison in the right. Using
    %the standard color scheme (blue for OA, orange for young, open for
    %pre, filled for post).

    %first organize the data, put all muscles into 1 strucut. 
    %note that here the box plot is not ncessarily comparing the exact same
    %thing as the data we used for regression, or the data that was used
    %for the context-specific pattern (last 40 excluding last 5). Here we
    %are just looking at the last 40 (aligned), the data used for
    %statistics do not have alignment built in, here we made it such that
    %the timecourse and the box plot visual has a 1to1 correspondence which
    %is not exactly the same as data being used for regression but close in
    %enough. 
    datanorm=cell2struct([struct2cell(indiv_norm{unbias+1}{1}); struct2cell(indiv_norm{unbias+1}{2});...
        struct2cell(indiv_norm{unbias+1}{3}); struct2cell(indiv_norm{unbias+1}{4})],...
        [fieldnames(indiv_norm{unbias+1}{1});fieldnames(indiv_norm{unbias+1}{2});...
            fieldnames(indiv_norm{unbias+1}{3}); fieldnames(indiv_norm{unbias+1}{4})]);
    %this is the order of 1-4 in the indiv_norm, as how it was coded in emgAnalysis.emgRegressionHelper.plotParamsAllMsAndByMs_AdaOnly
    dataGrpOrder={'OAPre','OAPost','YAPre','YAPost'}; 
        
    %insert nan for AUC05Pre with matching size at position AUC05 to avoid later stats
    %sample mismatch issues.
 
    YAPretemp = datanorm(3);
    fns = fieldnames(YAPretemp);
    for f = 1:numel(fns)
        dataFns = fieldnames(YAPretemp.(fns{f}));
        for df = 1:numel(dataFns)
            YAPretemp.(fns{f}).(dataFns{df}).trial1 = [YAPretemp.(fns{f}).(dataFns{df}).trial1(1:4,:); nan(1,size(YAPretemp.(fns{f}).(dataFns{df}).trial1,2));...
                YAPretemp.(fns{f}).(dataFns{df}).trial1(5:end,:)];
        end
    end
    datanorm(3) = YAPretemp;

    if paperOnly
        %Figure S8: time courses only, Set1-2
        figTimecourseOnly = emgAnalysis.aiUtils.plotMuscleTimeCourseSummary({datanorm}, ...
            {dataName}, dataGrpOrder, earlyNumStrides,...
            iniStrides2Ignore, lateNumStrides, lastStrides2Ignore, msNames);
        if saveResAndFigure
            resDir = emgAnalysis.io.paperDir('FigS8');
            for f = 1:numel(figTimecourseOnly)
                figure(figTimecourseOnly(f)); set(gcf,'renderer','painters');
                saveas(figTimecourseOnly(f), [resDir 'TimeCourse_Set' num2str(f)]);
                saveas(figTimecourseOnly(f), [resDir 'TimeCourse_Set' num2str(f)],'png');
                saveas(figTimecourseOnly(f), [resDir 'TimeCourse_Set' num2str(f)],'epsc');
            end
        end
        continue
    end

    %early strides choose [1,142] bc 142 is the max with good data that
    %awas before the break (so the trace is clean without the jump from the
    %break, use last 40 without exclusion bc that's the aligned data we
    %grabbed. 
    pvalues = struct();
    [figHandles, pvalues.pvalsWithin, pvalues.betweenPvals,~,...
        pvalues.withinFDRAdjusted,pvalues.btwFDRAdjusted] = emgAnalysis.aiUtils.plotMuscleAdaptationSummary({datanorm},...
        {dataName}, dataGrpOrder, earlyNumStrides,...
        iniStrides2Ignore, lateNumStrides, lastStrides2Ignore, ...
        startStride, endStride, lateBoxAvgStride2Ignore, ...
        lateBoxAvgWidth, msNames);

    %add a pvalues label
    pvalues.withinLabels = ['dataType x muscles x pairs, where pairs is in order: ' ...
        '1-4 = early-vs-ate in OAPre, OAPost, YAPre, YAPost ' ...
        '5-8 = OA earlyPre - earlyPost, OA earlyPre - latePost, OA latePre - latePost, OA latePre - earlyPost' ...
        '9-12 = same as 5-8 but for YA'];
    pvalues.btwLabels = ['dataType x muscles x pairs, where pairs is in order: ' ...
        'OA-YA in 1-4 = PreEarly, PreLate, PostEarly, PostLate'];
    pvalues.fdrCorrection = ['Corrected for all within per dataType together (e.g., 12*20). ' ...
        'Then correct for all between ps per dataType together (e.g., 4*20'];

    figTimecourseOnly = emgAnalysis.aiUtils.plotMuscleTimeCourseSummary({datanorm}, ...
        {dataName}, dataGrpOrder, earlyNumStrides,...
        iniStrides2Ignore, lateNumStrides, lastStrides2Ignore, msNames);

    if saveResAndFigure
        resDir = [resDir filesep 'early142vsLast40TimeCourse_Adapt_wtStatsStrides_' ...
            num2str(startStride) '_' num2str(endStride) filesep];
        if ~isfolder(resDir); mkdir(resDir); end
        for f = 1:numel(figHandles)
            figure(figHandles(f)); set(gcf,'renderer','painters');
            saveas(figHandles(f), [resDir msNames{f}]);
            saveas(figHandles(f), [resDir msNames{f}],'png');
            saveas(figHandles(f), [resDir msNames{f}],'epsc');
        end
        if ~isfolder([resDir filesep 'Data' filesep]); mkdir([resDir filesep 'Data' filesep]); end
        save([resDir filesep 'Data' filesep dataName '_pvalues.mat'],"pvalues");
        for f = 1:numel(figTimecourseOnly)
            figure(figTimecourseOnly(f)); set(gcf,'renderer','painters');
            saveas(figTimecourseOnly(f), [resDir 'TimeCourse_Set' num2str(f)]);
            saveas(figTimecourseOnly(f), [resDir 'TimeCourse_Set' num2str(f)],'png');
            saveas(figTimecourseOnly(f), [resDir 'TimeCourse_Set' num2str(f)],'epsc');
        end
    end
end

%% Step2. Plot the same for reg betas , these start up template is basically the same as Step11_createRegBetaDataTable only change is in the last call to create timecourse
close all; clc
genericDataName = 'regbeta';

suffix = {'coef_lowvif_x1react','coef_lowvif_x2context'};%exploratory: {'coef_all_x1react','coef_all_x2context'};
%proximal to distal, parameter name format: NormfVM_s_coef_all_x1react
paramByMsBase = ([strcat('Normf',emgAnalysis.emgConsts.yaMuscleOrder(end:-1:1)) ,...
    strcat('Norms',emgAnalysis.emgConsts.yaMuscleOrder(end:-1:1))]);
msNames = strrep(paramByMsBase,'Norm',''); %include f and s, in the same order

for unbiasData = 1%0:1 %first do biased, then unbiased
    for sfi = 1:2%1:numel(suffix)
        if unbiasData
            if ~strcmpi(emgAnalysis.emgConsts.rmBiasNone,biasRmCond)
                paramByMs = strcat(paramByMsBase, '_s_',suffix{sfi},'_unbiasedBy', biasRmCond);    
                % resDir = [resDirRmdBiasRoot filesep genericDataName filesep suffix{sfi} filesep 'timecourse_adaptOnly' filesep];
                resDir = [resDirRmdBiasRoot filesep genericDataName filesep suffix{sfi} filesep 'timecourse_adaptOGPost_ini150_end40' filesep];
                dataNameSuffix = ['_unbiasedBy' biasRmCond];
            else
                continue; %no unbiased condition provided, skip
            end
        else
            paramByMs = strcat(paramByMsBase, '_s_',suffix{sfi});
            % resDir = [resDirBiasedRoot filesep genericDataName filesep suffix{sfi} filesep 'timecourse_adaptOnly' filesep];
            resDir = [resDirBiasedRoot filesep genericDataName filesep suffix{sfi} filesep 'timecourse_adaptOGPost_ini150_end40' filesep];
            dataNameSuffix = '';
        end

        if ~isfolder(resDir), mkdir(resDir); end
        [avg_reg{sfi,unbiasData + 1}, indiv_reg{sfi,unbiasData + 1}, ...
            avg_allMs_reg{sfi,unbiasData + 1}, indiv_allMs_reg{sfi,unbiasData + 1}] = ...
            emgAnalysis.emgRegressionHelper.plotParamsAllMsAndByMs_AdaOnly(...
                dataOA, dataYA, paramByMs, [],...
                suffix{sfi}, saveResAndFigure, resDir, [suffix{sfi} ' ' dataNameSuffix], msNames);
    end
end

%% Step2.2 plot react vs context together
%Add the new layout, for each muscle, plot reactive (top) vs context (bottom) with 2group x 2visits
%followed by the early vs late box plot comparison in the right. Using
%the standard color scheme (blue for OA, orange for young, open for
%pre, filled for post).

%first organize the data, put all muscles into 1 strucut. 
%note that here the box plot is not ncessarily comparing the exact same
%thing as the data we used for regression, or the data that was used
%for the context-specific pattern (last 40 excluding last 5). Here we
%are just looking at the last 40 (aligned), the data used for
%statistics do not have alignment built in, here we made it such that
%the timecourse and the box plot visual has a 1to1 correspondence which
%is not exactly the same as data being used for regression but close in
%enough. 
close all; clc
data_rea_cont_lowvif = {};
for sfi = 1:2 %1 and 2 are low-vif react and context
    data_rea_cont_lowvif{sfi}=cell2struct([struct2cell(indiv_reg{sfi,unbiasData + 1}{1});...
        struct2cell(indiv_reg{sfi,unbiasData + 1}{2});...
        struct2cell(indiv_reg{sfi,unbiasData + 1}{3});...
        struct2cell(indiv_reg{sfi,unbiasData + 1}{4})],...
        [fieldnames(indiv_reg{sfi,unbiasData + 1}{1});...
        fieldnames(indiv_reg{sfi,unbiasData + 1}{2});...
            fieldnames(indiv_reg{sfi,unbiasData + 1}{3}); ...
            fieldnames(indiv_reg{sfi,unbiasData + 1}{4})]);
end
%this is the order of 1-4 in the indiv_norm, as how it was coded in emgAnalysis.emgRegressionHelper.plotParamsAllMsAndByMs_AdaOnly
dataGrpOrder={'OAPre','OAPost','YAPre','YAPost'}; 

%pad in nan for AUC05Pre.
for i = 1:numel(data_rea_cont_lowvif)
    YAPretemp = data_rea_cont_lowvif{i}(3);
    fns = fieldnames(YAPretemp);
    for f = 1:numel(fns)
        dataFns = fieldnames(YAPretemp.(fns{f}));
        for df = 1:numel(dataFns)
            YAPretemp.(fns{f}).(dataFns{df}).trial1 = [YAPretemp.(fns{f}).(dataFns{df}).trial1(1:4,:); nan(1,size(YAPretemp.(fns{f}).(dataFns{df}).trial1,2));...
                YAPretemp.(fns{f}).(dataFns{df}).trial1(5:end,:)];
        end
    end
    data_rea_cont_lowvif{i}(3) = YAPretemp;
end

if paperOnly
    %Figures 2a (reactive) and 3a (contextual): time courses only, Set1-4
    figTimecourseOnly = emgAnalysis.aiUtils.plotMuscleTimeCourseSummary(data_rea_cont_lowvif, ...
        {'React LowVIF', 'Context LowVIF'}, dataGrpOrder, earlyNumStrides,...
        iniStrides2Ignore, lateNumStrides, lastStrides2Ignore, msNames);
    if saveResAndFigure
        resDir = emgAnalysis.io.paperDir('Fig2a_Fig3a');
        for f = 1:numel(figTimecourseOnly)
            figure(figTimecourseOnly(f)); set(gcf,'renderer','painters');
            saveas(figTimecourseOnly(f), [resDir 'TimeCourse_Set' num2str(f)]);
            saveas(figTimecourseOnly(f), [resDir 'TimeCourse_Set' num2str(f)],'png');
            saveas(figTimecourseOnly(f), [resDir 'TimeCourse_Set' num2str(f)],'epsc');
        end
    end
    diary off
    return
end

%early strides choose [1,142] bc 142 is the max with good data that
%awas before the break (so the trace is clean without the jump from the
%break, use last 40 without exclusion bc that's the aligned data we
%grabbed. 
pvalues = struct();
[figHandles, pvalues.pvalsWithin, pvalues.betweenPvals,~,...
        pvalues.withinFDRAdjusted,pvalues.btwFDRAdjusted] = emgAnalysis.aiUtils.plotMuscleAdaptationSummary(data_rea_cont_lowvif,...
    {'React LowVIF', 'Context LowVIF'}, dataGrpOrder, earlyNumStrides,...
    iniStrides2Ignore, lateNumStrides, lastStrides2Ignore, ...
    startStride, endStride, lateBoxAvgStride2Ignore, ...
    lateBoxAvgWidth, msNames);

%add p value labels
pvalues.withinLabels = ['dataType x muscles x pairs, where pairs is in order: ' ...
    '1-4 = early-vs-ate in OAPre, OAPost, YAPre, YAPost ' ...
    '5-8 = OA earlyPre - earlyPost, OA earlyPre - latePost, OA latePre - latePost, OA latePre - earlyPost' ...
    '9-12 = same as 5-8 but for YA'];
pvalues.btwLabels = ['dataType x muscles x pairs, where pairs is in order: ' ...
    'OA-YA in 1-4 = PreEarly, PreLate, PostEarly, PostLate'];
pvalues.fdrCorrection = ['Corrected for all within per dataType together (e.g., 12*20 for reactive, then 12*20 for contextual). ' ...
    'Then correct for all between ps per dataType together (e.g., 4*20 for reactive,  4*20 for contextual'];

figTimecourseOnly = emgAnalysis.aiUtils.plotMuscleTimeCourseSummary(data_rea_cont_lowvif, ...
    {'React LowVIF', 'Context LowVIF'}, dataGrpOrder, earlyNumStrides,...
    iniStrides2Ignore, lateNumStrides, lastStrides2Ignore, msNames);

if saveResAndFigure
    if unbiasData
        if ~strcmpi(emgAnalysis.emgConsts.rmBiasNone,biasRmCond)
            resDir = [resDirRmdBiasRoot filesep genericDataName filesep ...
                'react_context_lowvif' filesep 'early142vsLast40TimeCourse_Adapt_wtStatsStrides_' ...
                num2str(startStride) '_' num2str(endStride) filesep];
        else
            error('No unbias cond provided but want to unbias data.') %no unbiased condition provided, skip
        end
    else
        resDir = [resDirBiasedRoot filesep genericDataName filesep ...
            'react_context_lowvif' filesep 'early142vsLast40TimeCourse_Adapt_wtStatsStrides_' ...
                num2str(startStride) '_' num2str(endStride) filesep];
    end
    if ~isfolder(resDir); mkdir(resDir); end
    for f = 1:numel(figHandles)
        figure(figHandles(f)); set(gcf,'renderer','painters');
        saveas(figHandles(f), [resDir msNames{f}]);
        saveas(figHandles(f), [resDir msNames{f}],'png');
        saveas(figHandles(f), [resDir msNames{f}],'epsc');
    end
    if ~isfolder([resDir filesep 'Data' filesep]); mkdir([resDir filesep 'Data' filesep]); end
    save([resDir filesep 'Data' filesep genericDataName '_pvalues.mat'],"pvalues");
    for f = 1:numel(figTimecourseOnly)
        figure(figTimecourseOnly(f)); set(gcf,'renderer','painters');
        saveas(figTimecourseOnly(f), [resDir 'TimeCourse_Set' num2str(f)]);
        saveas(figTimecourseOnly(f), [resDir 'TimeCourse_Set' num2str(f)],'png');
        saveas(figTimecourseOnly(f), [resDir 'TimeCourse_Set' num2str(f)],'epsc');
    end
end

%%
diary off     