%% Step 0. Set up path to load and save data
close all; clear all; clc

saveResAndFigure     = false;
byLegOrAsym          = emgAnalysis.legDatType.bothLegs;
rmBadMuscleMethod    = emgAnalysis.obsolete_rmBadMscMtd.conservative;
rmquartileOutlierMtd = emgAnalysis.rmQuartOutlierMtd.y;

%% Step 1.1. Load data with bad muscle removed
[OAIds, YAIds,studies,groupNameFormatted,visitNameFormatted,groupResDirByVist, resDir,dataPath, dataOA, dataYA]=emgAnalysis.loadGroupData();
dataYAOrig = dataYA; dataOAOrig = dataOA;

%Remove bad muscles 
[dataYA, dataOA, muscleRemoved]=emgAnalysis.obsolete_removeBadMusclesFromGroupDataManual(dataYAOrig, dataOAOrig, groupNameFormatted, visitNameFormatted, rmBadMuscleMethod, rmquartileOutlierMtd,dataPath);

%% Step 1.2. Set up log + create result foldes if not exist already
if saveResAndFigure
    if ~isfolder(resDir), mkdir(resDir); end
    for i = 1:numel(groupResDirByVist)
        if ~isfolder(groupResDirByVist{i})
            mkdir(groupResDirByVist{i});
        end
    end
    dateStamp     = char(datetime);
    dateStamp     = regexprep(dateStamp,{' ',':'},{'-','-'});
    diaryFileName = [resDir filesep 'log-norm_cos_analysis-' ...
        dateStamp '.log'];
    diary(diaryFileName)
end

%% TODO: check if the raw unit similar for a same muscle across participants and across days.
%if they are assuming good sensors, then perhaps better to not normalize
%since we are introducing more noise. 
tic
cond = 'OGBase';
types = {'Raw','Percent'};
for typeIdx = 1:2
    for rmBias = 0:1
        params = dataYA.Pre.adaptData{1}.data.labels(endsWith(dataYA.Pre.adaptData{1}.data.labels,{['_L2norm' types{typeIdx} 'Unit']}));
        meanOverSessions = nan(numel(studies),numel(visitNameFormatted),numel(YAIds), numel(params)); %2x3x21x20 = study x visits x sub x muscles
        for s = 1:numel(studies)
            fullids = eval([groupNameFormatted{s} 'Ids;']);
            for v = 1:numel(visitNameFormatted)
                subNames = eval(['data' groupNameFormatted{s} '.' visitNameFormatted{v} '.ID;']);
                
                for i = 1:numel(subNames)
                    %search for the ID location without the visits, then put them
                    %in the corresponding array location, so that AUC05 will be
                    %skipped and have nan. if just looping through subNAmes will
                    %have aucv01 order messed up (AUC06 will have data saved at
                    %position 5)
                    subloc = contains(fullids,subNames{i}(1:end-3)); 
                    if any(subloc)
                        curdata = eval(['data' groupNameFormatted{s} '.' visitNameFormatted{v} '.adaptData{i};']);
                        if rmBias
                            curdata = curdata.removeBias;
                        end
                        data = curdata.getParamInCond(params,cond);
                        meanOverSessions(s,v,subloc,:) = mean(data,1,'omitnan'); %per muscle
                        if any(isnan(meanOverSessions(s,v,subloc,:)))
                            warning('no data for OGBase for %s %s.',subNames{i},strjoin(params(squeeze(isnan(meanOverSessions(s,v,subloc,:)))),','))
                        end
                    end
                end
            end
        end
        if rmBias
            eval([cond types{typeIdx} 'meanUnbiased = meanOverSessions;'])
        else
            eval([cond types{typeIdx} 'mean = meanOverSessions;'])
        end
        clear meanOverSessions
    end
end
toc

%% Visualize it to see if for a given muscle if there is any consistency across days.
close all; clc
group_labels  = studies;
visit_labels  = visitNameFormatted;
muscle_labels = regexprep(params,'_L2normRawUnit','');
fig1 = emgAnalysis.aiUtils.obsolete_boxPlotByGroupVisits(OGBaseRawmeanUnbiased, group_labels, visit_labels, muscle_labels, 'OGBaseRawmeanUnbiased');
fig2 = emgAnalysis.aiUtils.obsolete_boxPlotByGroupVisits(OGBasePercentmeanUnbiased, group_labels, visit_labels, muscle_labels, 'OGBasePercentmeanUnbiased');
linkaxes
%Results: the mean magnitude of OGBase is somewhat consistent across
%sessions within the samge group, after baseline removal it's also somewhat
%consistent between groups. Whether the norm is compued from percent unit
%or raw unit, the trend is similar. The precent unit does not further
%improve the stability of the emg magnitude between sessions or group. 
%The value itself is variable across muscles, especially in the raw unit,
%arguing for muscle specific analysis.

%% Step 2. Plot time course of norm 
%1. plot norm for pre vs post with both groups like the SLA for both legs
%avg, then for per muscle.
%2. per group, pre vs train vs post for both legs avg then for per muscle
%3. make any observations or anything weird.
%4. Focus on the key epochs (1-30 strides), normalized diff (saving index)
% 4.1. check normality and homoscedasticity for all. Then pick a consistent test to run
% 4.2. Run the test for all muscles, generate a figure like the EMG
% regression with multiple comparison correction to identify muscles that
% show the saving pattern like in SLA.
%% Analysis 3.1. Plot norm for all conditions, inspect data for quality and make notes
% close all; clc
binwidth=5; %Window of the running average
trialMarkerFlag=0; %1 if you want to separete the time course by trial 0 to separece by condition 
indivFlag=1; %0 to plot group mean 1 to plot indiv subjects
indivSubs=[]; %Use when you want to plot a specidfic subject in a group 
colorOrder=[]; %Let the function take care of this at least you wanted in a specific set of color then by my guess and add the list here
biofeedback= 0; % At least that you are providing with biofeedback to the subject
removeBiasFlag=0; %if you want to remove bias 
filterFlag=[];
plotHandles=[];
alignIni=0;% 100 %forAdapt1st100 and AdaptPost_1st100Last40; %0 %for AllConds_exceptShort
alignEnd=0;  %40 %for AdaptPost_1st100Last40; %0 %for Adapt1st100 and AllConds_exceptShort
% conditions = {'OGBase','TMBase','Adaptation'};%{'OGBase','TMBase','Adaptation','OGPost','TMPost'};%{'Adaptation'};{'OGPost'};{'Adaptation','OGPost','TMPost'};
% conditions = dataYA.Pre.adaptData{1}.metaData.conditionName(1:end-1) %OGPost3 had missing data
conditions = {'OGBase','TMBase','Adaptation','OGPost','TMPost'};
condSaveTag = 'allbutshorts_';
adaptData=cellfun(@(x) x.adaptData,{dataOA.Pre, dataOA.Post,dataYA.Pre, dataYA.Post},'UniformOutput',false); %Notice that adaptDataGroups(1) decide that I only want to plot the CG group 
adaptData=cellfun(@(x) x.adaptData,{dataOA.Pre},'UniformOutput',false); %Notice that adaptDataGroups(1) decide that I only want to plot the CG group 
% adaptData=cellfun(@(x) x.adaptData,{dataOAOrig.Pre, dataOAOrig.Post,dataYAOrig.Pre, dataYAOrig.Post},'UniformOutput',false); %Notice that adaptDataGroups(1) decide that I only want to plot the CG group 
labels={'OAPre','OAPost','YAPre','YAPost'}; %Groups names alignIni=100; %  # strides align at the beginning of the trial (PLAY with it as see what happens) 
%first plot the overall
[f,avg,indiv] = adaptationData.plotAvgTimeCourse(adaptData,{'BothLegEMGL2normRawUnitAvg','BothLegEMGL2normPercentUnitAvg',},...
        conditions,binwidth,trialMarkerFlag,indivFlag,indivSubs,colorOrder,biofeedback,removeBiasFlag,...
        labels,filterFlag,plotHandles,alignEnd,alignIni);
sgtitle([condSaveTag ' BiasRemove' num2str(removeBiasFlag)])
yline(0)
if saveResAndFigure
    set(gcf,'renderer','painters')
    saveas(f,[resDir 'TimeCourse_Bin_' num2str(binwidth) '_removebias_' num2str(removeBiasFlag) condSaveTag '_bothlegs'])
    saveas(f,[resDir 'TimeCourse_Bin_' num2str(binwidth) '_removebias_' num2str(removeBiasFlag) condSaveTag '_bothlegs'],'png')
    close all; %the figure might make matlab slow, clean them up and look at the png instead
end

%%
for type = {'Raw','Percent'}
    params = dataYA.Pre.adaptData{1}.data.labels(endsWith(dataYA.Pre.adaptData{1}.data.labels,{['_L2norm' type{1} 'Unit']}));
    condSaveTag = ['allbutshorts_' type{1}];%'Adapt1st100';%'AdaptPost_1st100Last40'; 'AllConds_exceptShort';'OGPost1st100';
    
    for subgrp = 1:4
        %if params is in a column will overlay in 1 figure, if it's in a row
        %will be in subplots
        [f,avg,indiv] = adaptationData.plotAvgTimeCourse(adaptData,params([1:5] + 4*(subgrp-1))',...
            conditions,binwidth,trialMarkerFlag,indivFlag,indivSubs,colorOrder,biofeedback,removeBiasFlag,...
            labels,filterFlag,plotHandles,alignEnd,alignIni);
        sgtitle([condSaveTag ' ' type{1} ' BiasRemove' num2str(removeBiasFlag)])
        yline(0)
        if saveResAndFigure
            set(gcf,'renderer','painters')
            labelsuffx = strjoin(params([1:5] + 4*(subgrp-1))');
            labelsuffx = regexprep(labelsuffx,'_L2normRawUnit','');
            saveas(f,[resDir 'TimeCourse_Bin_' num2str(binwidth) '_removebias_' num2str(removeBiasFlag) condSaveTag  '_' type{1} '_' labelsuffx])
            saveas(f,[resDir 'TimeCourse_Bin_' num2str(binwidth) '_removebias_' num2str(removeBiasFlag) condSaveTag  '_' type{1} '_' labelsuffx],'png')
            close all; %the figure might make matlab slow, clean them up and look at the png instead
        end
    end
end

%Results: 

