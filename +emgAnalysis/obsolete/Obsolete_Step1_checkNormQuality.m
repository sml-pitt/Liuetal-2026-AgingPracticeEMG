%% Step 0. Set up path to load and save data
close all; clear all; clc

saveResAndFigure     = false;
byLegOrAsym          = emgAnalysis.legDatType.bothLegs;
rmBadMuscleMethod    = emgAnalysis.obsolete_rmBadMscMtd.conservative;
rmquartileOutlierMtd = emgAnalysis.rmQuartOutlierMtd.y;
rmDatasheetBadOnly = true;

%% Load data
[OAIds, YAIds,studies,groupNameFormatted,visitNameFormatted,groupResDirByVist, resDir,dataPath, dataOAOrig, dataYAOrig]=emgAnalysis.loadGroupData();

%% Step 0.1. Set up log + create result foldes if not exist already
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

%% Step 2. Remove bad muscles 
[dataYA, dataOA, muscleRemoved, rmStats]=emgAnalysis.removeBadMusclesFromGroupData(dataYAOrig,...
    dataOAOrig, groupNameFormatted, visitNameFormatted, rmBadMuscleMethod, rmquartileOutlierMtd,...
    rmDatasheetBadOnly, dataPath);

%recompute norm for common muscles
dataOA = emgAnalysis.recalculateCommonMuscleNorms(dataOA, strcat(emgAnalysis.emgConsts.commonMuscles,'_s'));

%% Analysis 3.1. Plot norm for all conditions, inspect data for quality and make notes
% close all; clc
binwidth=5; %Window of the running average
trialMarkerFlag=0; %1 if you want to separete the time course by trial 0 to separece by condition 
indivFlag=0; %0 to plot group mean 1 to plot indiv subjects
indivSubs=[]; %Use when you want to plot a specidfic subject in a group 
colorOrder=[]; %Let the function take care of this at least you wanted in a specific set of color then by my guess and add the list here
biofeedback= 0; % At least that you are providing with biofeedback to the subject
removeBiasFlag=1; %if you want to remove bias 
filterFlag=[];
plotHandles=[];
alignIni=0;% 100 %forAdapt1st100 and AdaptPost_1st100Last40; %0 %for AllConds_exceptShort
alignEnd=0;  %40 %for AdaptPost_1st100Last40; %0 %for Adapt1st100 and AllConds_exceptShort
% conditions = {'OGBase','TMBase','Adaptation'};%{'OGBase','TMBase','Adaptation','OGPost','TMPost'};%{'Adaptation'};{'OGPost'};{'Adaptation','OGPost','TMPost'};
% conditions = dataYA.Pre.adaptData{1}.metaData.conditionName(1:end-1) %OGPost3 had missing data
conditions = {'OGBase','TMBase','Adaptation','OGPost','TMPost'};
condSaveTag = 'allbutshorts_';
adaptData=cellfun(@(x) x.adaptData,{dataOA.Pre, dataOA.Post,dataYA.Pre, dataYA.Post},'UniformOutput',false); %Notice that adaptDataGroups(1) decide that I only want to plot the CG group 
% adaptData=cellfun(@(x) x.adaptData,{dataYA.Post},'UniformOutput',false); %Notice that adaptDataGroups(1) decide that I only want to plot the CG group 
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
end

%% plot by muscle
for type = {'Raw','Percent'}
    params = dataYA.Pre.adaptData{1}.data.labels(endsWith(dataYA.Pre.adaptData{1}.data.labels,{['_L2norm' type{1} 'Unit']}));
    condSaveTag = ['allbutshorts_' type{1}];%'Adapt1st100';%'AdaptPost_1st100Last40'; 'AllConds_exceptShort';'OGPost1st100';
    
    for subgrp = 1:4
        %if params is in a column will overlay in 1 figure, if it's in a row
        %will be in subplots
        [f,avg,indiv] = adaptationData.plotAvgTimeCourse(adaptData,params([1:5] + 5*(subgrp-1))',...
            conditions,binwidth,trialMarkerFlag,indivFlag,indivSubs,colorOrder,biofeedback,removeBiasFlag,...
            labels,filterFlag,plotHandles,alignEnd,alignIni);
        sgtitle([condSaveTag ' ' type{1} ' BiasRemove' num2str(removeBiasFlag)])
        yline(0)
        if saveResAndFigure
            set(gcf,'renderer','painters')
            labelsuffx = strjoin(params([1:5] + 5*(subgrp-1))');
            labelsuffx = regexprep(labelsuffx,'_L2normRawUnit','');
            saveas(f,[resDir 'TimeCourse_Bin_' num2str(binwidth) '_removebias_' num2str(removeBiasFlag) condSaveTag  '_' type{1} '_' labelsuffx])
            saveas(f,[resDir 'TimeCourse_Bin_' num2str(binwidth) '_removebias_' num2str(removeBiasFlag) condSaveTag  '_' type{1} '_' labelsuffx],'png')
        end
    end
end

%% Analysis 3.1.2. Focus on the muscles with issues to see who was creating the issue.
indivFlag=1; %0 to plot group mean 1 to plot indiv subjects
counter = 1;
outlierIdx = {};
for gp = 1:2    
    if gp == 1
        adaptData=cellfun(@(x) x.adaptData,{dataYA.Post},'UniformOutput',false); %Notice that adaptDataGroups(1) decide that I only want to plot the CG group 
        labels={'YAPost'}; %Groups names alignIni=100; %  # strides align at the beginning of the trial (PLAY with it as see what happens) 
        params = {'fSEMT_s_L2normRawUnit','sBF_s_L2normRawUnit','sSEMT_s_L2normRawUnit'};
    else %OAPre
        adaptData=cellfun(@(x) x.adaptData,{dataOA.Pre},'UniformOutput',false); %Notice that adaptDataGroups(1) decide that I only want to plot the CG group 
        labels={'OAPre'}; %Groups names alignIni=100; %  # strides align at the beginning of the trial (PLAY with it as see what happens) 
        params = {'sBF_s_L2normRawUnit','sSEMT_s_L2normRawUnit'};
    end
    for p = 1:numel(params)
        %if params is in a column will overlay in 1 figure, if it's in a row
        %will be in subplots
        [f,avg,indiv] = adaptationData.plotAvgTimeCourse(adaptData,params{p},...
            conditions,binwidth,trialMarkerFlag,indivFlag,indivSubs,colorOrder,biofeedback,removeBiasFlag,...
            labels,filterFlag,plotHandles,alignEnd,alignIni);
        sgtitle([condSaveTag ' BiasRemove' num2str(removeBiasFlag)])
        if counter == 1
            [~,idx] = max(indiv.(params{p}).Adaptation.trial1,[],'all');
            [outlierIdx{counter}(1),~]=ind2sub(size(indiv.(params{p}).Adaptation.trial1),idx);
        elseif counter == 2
            [~,idx] = max(indiv.(params{p}).Adaptation.trial1,[],'all');
            [outlierIdx{counter}(1),~]=ind2sub(size(indiv.(params{p}).Adaptation.trial1),idx);
            [~,idx] = max(indiv.(params{p}).OGPost.trial1,[],'all');
            [outlierIdx{counter}(2),~]=ind2sub(size(indiv.(params{p}).OGPost.trial1),idx);
        elseif counter == 3
            [~,idx] = max(indiv.(params{p}).OGPost.trial1,[],'all');
            [outlierIdx{counter}(1),~]=ind2sub(size(indiv.(params{p}).OGPost.trial1),idx);
            [~,idx] = max(indiv.(params{p}).TMPost.trial1,[],'all'); %in case it's two different people, add both
            [outlierIdx{counter}(2),~]=ind2sub(size(indiv.(params{p}).TMPost.trial1),idx);
        elseif counter == 4 || counter == 5
            [~,idx] = max(indiv.(params{p}).OGPost.trial1,[],'all');
            [outlierIdx{counter}(1),~]=ind2sub(size(indiv.(params{p}).OGPost.trial1),idx);
            %there seems to be flat values too
            [~,idx] = min(indiv.(params{p}).TMBase.trial1,[],'all');
            [outlierIdx{counter}(2),~]=ind2sub(size(indiv.(params{p}).TMBase.trial1),idx);
            [~,idx] = min(indiv.(params{p}).Adaptation.trial1,[],'all');
            [outlierIdx{counter}(3),~]=ind2sub(size(indiv.(params{p}).Adaptation.trial1),idx);
        end
        outlierIdx{counter} = unique(outlierIdx{counter}); %keep only unique people
        counter= counter +1;
        yline(0)
        if saveResAndFigure
            set(gcf,'renderer','painters')
            labelsuffx = params{9};
            labelsuffx = regexprep(labelsuffx,'_L2normRawUnit','')
            saveas(f,[resDir 'Indiv_inspection_timeCourse_Bin_' num2str(binwidth) '_removebias_' num2str(removeBiasFlag) condSaveTag labelsuffx ])
            saveas(f,[resDir 'Indiv_inspection_timeCourse_Bin_' num2str(binwidth) '_removebias_' num2str(removeBiasFlag) condSaveTag labelsuffx],'.png')
        end
    end
end
%sSEMT_s_L2normRawUnit, AUF10V02 (idx = 9) had 1 point outlier during
%OGPost middle, checked notes because sensor fell off, simply exclude that
%stride. stride 1771


%% Examine individuals that had outlier EMG norms, try to identify why
ms = {'fSEMT','sBF','sSEMT','sBF','sSEMT'};
for m = 1:numel(ms)
    for s = 1:numel(outlierIdx{m})
        if m <= 3
            curdata = dataYA.Post;
        else
            curdata = dataOA.Pre;
        end
        labelIdx = startsWith(curdata.adaptData{outlierIdx{m}(s)}.data.labels,strcat(ms{m},'_s')) & ...
            ~contains(curdata.adaptData{outlierIdx{m}(s)}.data.labels,'L2norm');
        curdata.adaptData{outlierIdx{m}(s)}.data.labels(labelIdx); %get muscle raw data labels only
        %get the data
        data = curdata.adaptData{outlierIdx{m}(s)}.data.Data(:,labelIdx);
        
        [X, Y] = meshgrid(1:size(data,1),1:size(data,2));  %meshgrid y,x
        fh=figure('Units','Normalized','OuterPosition',[0 0 1 1]);
        surf(X, Y, data', 'EdgeColor', 'none');
        
        ex2 = [0.2314    0.2980    0.7529];
        ex1 = [0.7255    0.0863    0.1608];
        gamma = 0.5;
        map = [bsxfun(@plus, ex1.^(1 / gamma), bsxfun(@times, ...
            1 - ex1.^(1 / gamma), [0:0.01:1]')); ...
            bsxfun(@plus, ex2.^(1 / gamma), bsxfun(@times, ...
            1 - ex2.^(1 / gamma), [1:-0.01:0]'))].^gamma;
        colormap(flipud(map));
        caxis([-1 1] * max(abs(data),[],'all')); % Fails if plotted data is NaN
            colorbar;
        xlabel('stride interval (1:12)');
        ylabel('Strides');
        zlabel([ms{m} 'rawunit']);
        title([curdata.adaptData{outlierIdx{m}(s)}.subData.ID ' ' ms{m} 'raw activation overtime']);
        view(0, 90); 
        set(gca, 'XDir', 'normal', 'YDir', 'normal');
        fprintf('Outlier: %s %s \n',curdata.adaptData{outlierIdx{m}(s)}.subData.ID,ms{m})
    end
end

%% Identify bad strides, For counter == 1
figure(); subplot(1,3,1); plot(dataYA.Post.adaptData{16}.data.Data(dataYA.Post.adaptData{16}.data.Data(:,4) ==10,ismember(dataYA.Post.adaptData{16}.data.labels,'fSEMT_s_L2normRawUnit')))
subplot(1,3,2); plot(dataYA.Post.adaptData{16}.data.Data(dataYA.Post.adaptData{16}.data.Data(:,4) >=11,ismember(dataYA.Post.adaptData{16}.data.labels,'fSEMT_s_L2normRawUnit')))
subplot(1,3,3); plot(dataYA.Post.adaptData{16}.data.Data(dataYA.Post.adaptData{16}.data.Data(:,4) <=9,ismember(dataYA.Post.adaptData{16}.data.labels,'fSEMT_s_L2normRawUnit')))

%% for counter == 2
sid = 13;
adaptationData.plotAvgTimeCourse(dataYA.Post.adaptData{sid},{'sBF_s_L2normRawUnit'});
figure(); subplot(1,5,1); plot(dataYA.Post.adaptData{sid}.data.Data(ismember(dataYA.Post.adaptData{sid}.data.Data(:,4),[13,14]),ismember(dataYA.Post.adaptData{sid}.data.labels,'sBF_s_L2normRawUnit')))
subplot(1,5,2); plot(dataYA.Post.adaptData{sid}.data.Data(ismember(dataYA.Post.adaptData{sid}.data.Data(:,4),[15,16]),ismember(dataYA.Post.adaptData{sid}.data.labels,'sBF_s_L2normRawUnit')))
subplot(1,5,4); plot(dataYA.Post.adaptData{sid}.data.Data(dataYA.Post.adaptData{sid}.data.Data(:,4) <=12,ismember(dataYA.Post.adaptData{sid}.data.labels,'sBF_s_L2normRawUnit')))
subplot(1,5,5); plot(dataYA.Post.adaptData{sid}.data.Data(dataYA.Post.adaptData{sid}.data.Data(:,4) >=17,ismember(dataYA.Post.adaptData{sid}.data.labels,'sBF_s_L2normRawUnit')))

%% counter == 3
figure();subplot(1,9,1); plot(dataYA.Post.adaptData{sid}.data.Data(dataYA.Post.adaptData{sid}.data.Data(:,4) <=12,ismember(dataYA.Post.adaptData{sid}.data.labels,'sSEMT_s_L2normRawUnit'))) %ok
subplot(1,9,2); plot(dataYA.Post.adaptData{sid}.data.Data(ismember(dataYA.Post.adaptData{sid}.data.Data(:,4),[13]),ismember(dataYA.Post.adaptData{sid}.data.labels,'sSEMT_s_L2normRawUnit'))) %questionable
subplot(1,9,3); plot(dataYA.Post.adaptData{sid}.data.Data(ismember(dataYA.Post.adaptData{sid}.data.Data(:,4),[14]),ismember(dataYA.Post.adaptData{sid}.data.labels,'sSEMT_s_L2normRawUnit'))) %bad
subplot(1,9,4); plot(dataYA.Post.adaptData{sid}.data.Data(ismember(dataYA.Post.adaptData{sid}.data.Data(:,4),[15]),ismember(dataYA.Post.adaptData{sid}.data.labels,'sSEMT_s_L2normRawUnit'))) %bad in a few strides only
subplot(1,9,5); plot(dataYA.Post.adaptData{sid}.data.Data(ismember(dataYA.Post.adaptData{sid}.data.Data(:,4),[16]),ismember(dataYA.Post.adaptData{sid}.data.labels,'sSEMT_s_L2normRawUnit'))) %bad in a few strides only in the end
subplot(1,9,6); plot(dataYA.Post.adaptData{sid}.data.Data(dataYA.Post.adaptData{sid}.data.Data(:,4) ==17,ismember(dataYA.Post.adaptData{sid}.data.labels,'sSEMT_s_L2normRawUnit'))) %ok
subplot(1,9,7); plot(dataYA.Post.adaptData{sid}.data.Data(dataYA.Post.adaptData{sid}.data.Data(:,4) ==18,ismember(dataYA.Post.adaptData{sid}.data.labels,'sSEMT_s_L2normRawUnit'))) %ok
subplot(1,9,8); plot(dataYA.Post.adaptData{sid}.data.Data(dataYA.Post.adaptData{sid}.data.Data(:,4) ==19,ismember(dataYA.Post.adaptData{sid}.data.labels,'sSEMT_s_L2normRawUnit'))) %bad
subplot(1,9,9); plot(dataYA.Post.adaptData{sid}.data.Data(dataYA.Post.adaptData{sid}.data.Data(:,4) ==20,ismember(dataYA.Post.adaptData{sid}.data.labels,'sSEMT_s_L2normRawUnit'))) %bad

%% for counter == 4 and 5
sid = 7;
adaptationData.plotAvgTimeCourse(dataOA.Pre.adaptData{sid},{'sSEMT_s_L2normRawUnit'});
adaptationData.plotAvgTimeCourse(dataOA.Pre.adaptData{sid},{'sBF_s_L2normRawUnit','singleStanceSpeedFastAbsANK','singleStanceSpeedSlowAbsANK','trial'});
%slow side data loss for TMBaseAndAdaptation (150 tied, 150 split), and the 1st full split (300)
%after 

%% for counter == 4, and 5
sid = 9;
adaptationData.plotAvgTimeCourse(dataOA.Pre.adaptData{sid},{'sSEMT_s_L2normRawUnit'}); %1 stride off because sensor came off, noted in datasheet
hold on; yline(1e-3)
nonBadTrialBadStrides = dataOA.Pre.adaptData{sid}.data.Data(:,ismember(dataOA.Pre.adaptData{sid}.data.labels,'sSEMT_s_L2normRawUnit')) >= 1e-3;
find(nonBadTrialBadStrides)

adaptationData.plotAvgTimeCourse(dataOA.Pre.adaptData{sid},{'sBF_s_L2normRawUnit'}); %no mention of sensor in the datasheet, all OGPost (2 traisl in long OGPost + the 2 after pos/neg shorts are bad)
hold on; yline(1e-4)
% find bad strides in non OGPost trials
nonBadTrialBadStrides = ismember(dataOA.Pre.adaptData{sid}.data.Data(:,4),[1:9,13,14,15,17,18]) & (dataOA.Pre.adaptData{sid}.data.Data(:,ismember(dataOA.Pre.adaptData{sid}.data.labels,'sBF_s_L2normRawUnit')) >= 1e-4);
find(nonBadTrialBadStrides)
%this finds start of trials, so decide to leave them in, it might be
%typical to have higher values in the 1st strides.


%% a comparison
sid = 13;
adaptationData.plotAvgTimeCourse(dataOA.Pre.adaptData{sid},{'fBF_s_L2normRawUnit'}); %1 stride off because sensor came off, noted in datasheet

%% Normalized EMG still had problems. Try to diagnose
adaptData=cellfun(@(x) x.adaptData,{dataOA.Pre, dataOA.Post,dataYA.Pre, dataYA.Post},'UniformOutput',false); %Notice that adaptDataGroups(1) decide that I only want to plot the CG group 
% adaptData=cellfun(@(x) x.adaptData,{dataYA.Post},'UniformOutput',false); %Notice that adaptDataGroups(1) decide that I only want to plot the CG group 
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
end

%% still had issues in OApre, YAPost (in normalized data only)
i = 4; 
%Results: diagnose YAPost AUC16V03, the issue is in every muscle during start of each trial in adaptation
%observed in normalized data only, and not as bad at the start of the 1st
%trial of adaptation; with or without normalization is the same thing.
maxsubs = [];
[~,maxidx] = max(indiv(i).BothLegEMGL2normPercentUnitAvg.Adaptation.trial1,[],'all');
[maxsubs(1),~] = ind2sub(size(indiv(i).BothLegEMGL2normPercentUnitAvg.Adaptation.trial1),maxidx);
[~,maxidx] = max(indiv(i).BothLegEMGL2normRawUnitAvg.Adaptation.trial1,[],'all');
maxsubs = unique(maxsubs);
dataYA.Post.ID(maxsubs)

%% Plot the specific participant's by muscle Norm and total norm to see which one was the issue.
binwidth = 1;
for i = 1:numel(maxsubs)
    sub = maxsubs(i);
    adaptationData.plotAvgTimeCourse(dataYA.Post.adaptData{sub},{'BothLegEMGL2normRawUnitAvg','slowLegEMGL2normRawUnitAvg',...
        'fastLegEMGL2normRawUnitAvg'},...
            conditions,binwidth,trialMarkerFlag,indivFlag,indivSubs,colorOrder,biofeedback,removeBiasFlag,...
            labels,filterFlag,plotHandles,alignEnd,alignIni);
    params = dataYA.Post.adaptData{sub}.data.labels(endsWith(dataYA.Post.adaptData{sub}.data.labels,{['_L2normRawUnit']}));
    for subgrp = 1:4
        %if params is in a column will overlay in 1 figure, if it's in a row
        %will be in subplots
        [f,avg,indiv] = adaptationData.plotAvgTimeCourse(dataYA.Post.adaptData{sub},params([1:5] + 5*(subgrp-1))',...
            conditions,binwidth,trialMarkerFlag,indivFlag,indivSubs,colorOrder,biofeedback,removeBiasFlag,...
            labels,filterFlag,plotHandles,alignEnd,alignIni);
        sgtitle([' BiasRemove' num2str(removeBiasFlag)])
        yline(0)
        
        adaptationData.plotAvgTimeCourse(dataYA.Post.adaptData{sub},strcat('Norm',regexprep(params([1:5] + 5*(subgrp-1))','Raw','Percent')),...
            conditions,binwidth,trialMarkerFlag,indivFlag,indivSubs,colorOrder,biofeedback,removeBiasFlag,...
            labels,filterFlag,plotHandles,alignEnd,alignIni);
        sgtitle([' BiasRemove' num2str(removeBiasFlag)])
        yline(0)
    end
end

%% Look at the raw data for an example muscle to see from the raw time series is anything wrong
labelIdx = startsWith(dataYA.Post.adaptData{sub}.data.labels,strcat('sSEMT','_s')) & ...
        ~contains(dataYA.Post.adaptData{sub}.data.labels,'L2norm');
dataYA.Post.adaptData{sub}.data.labels(labelIdx); %get muscle raw data labels only
%get the data
data = dataYA.Post.adaptData{sub}.data.Data(:,labelIdx);

[X, Y] = meshgrid(1:size(data,1),1:size(data,2));  %meshgrid y,x
fh=figure('Units','Normalized','OuterPosition',[0 0 1 1]);
surf(X, Y, data', 'EdgeColor', 'none');
ex2 = [0.2314    0.2980    0.7529];
ex1 = [0.7255    0.0863    0.1608];
gamma = 0.5;
map = [bsxfun(@plus, ex1.^(1 / gamma), bsxfun(@times, ...
    1 - ex1.^(1 / gamma), [0:0.01:1]')); ...
    bsxfun(@plus, ex2.^(1 / gamma), bsxfun(@times, ...
    1 - ex2.^(1 / gamma), [1:-0.01:0]'))].^gamma;
colormap(flipud(map));
caxis([-1 1] * max(abs(data),[],'all')); % Fails if plotted data is NaN
    colorbar;
xlabel('stride interval (1:12)');
ylabel('Strides');
zlabel(['sSEMTrawunit']);
title([dataYA.Post.adaptData{sub}.subData.ID ' ' 'sSEMT' 'raw activation overtime']);
view(0, 90); 
set(gca, 'XDir', 'normal', 'YDir', 'normal');
fprintf('Outlier: %s %s \n',dataYA.Post.adaptData{sub}.subData.ID,'sSEMT');

adaptationData.plotAvgTimeCourse(dataYA.Post.adaptData{sub},'sSEMT_s_L2normRawUnit',...
    conditions,binwidth,trialMarkerFlag,indivFlag,indivSubs,colorOrder,biofeedback,removeBiasFlag,...
    labels,filterFlag,plotHandles,alignEnd,alignIni);

%% still had issues in OApre, YAPost (in normalized data only)
i = 1;
%Results: diagnosed OAPre, AUF01V02 fRF side adaptation and OGPost issue.
% AUF09V02 had issues in fSEMB during OGbase,
%Both do not need to handled when comparing young vs old because the RF and
%fSEMT are not common muscles.
maxsubs = [];
[~,maxidx] = max(indiv(i).BothLegEMGL2normRawUnitAvg.OGBase.trial1,[],'all');
[maxsubs(1),~] = ind2sub(size(indiv(i).BothLegEMGL2normRawUnitAvg.OGBase.trial1),maxidx);
[~,maxidx] = max(indiv(i).BothLegEMGL2normRawUnitAvg.Adaptation.trial1,[],'all');
[maxsubs(2),~] = ind2sub(size(indiv(i).BothLegEMGL2normRawUnitAvg.Adaptation.trial1),maxidx);
[~,maxidx] = max(indiv(i).BothLegEMGL2normRawUnitAvg.OGPost.trial1,[],'all');
[maxsubs(3),~] = ind2sub(size(indiv(i).BothLegEMGL2normRawUnitAvg.OGPost.trial1),maxidx);
maxsubs = unique(maxsubs);
dataOA.Pre.ID(maxsubs)

%% Plot the specific participant's by muscle Norm and total norm to see which one was the issue.
for i = 1:numel(maxsubs)
    sub = maxsubs(i);
    adaptationData.plotAvgTimeCourse(dataOA.Pre.adaptData{sub},{'BothLegEMGL2normRawUnitAvg','slowLegEMGL2normRawUnitAvg',...
        'fastLegEMGL2normRawUnitAvg'},...
            conditions,binwidth,trialMarkerFlag,indivFlag,indivSubs,colorOrder,biofeedback,removeBiasFlag,...
            labels,filterFlag,plotHandles,alignEnd,alignIni);
    params = dataOA.Pre.adaptData{sub}.data.labels(endsWith(dataOA.Pre.adaptData{sub}.data.labels,{['_L2normRawUnit']}));
    for subgrp = 1:4
        %if params is in a column will overlay in 1 figure, if it's in a row
        %will be in subplots
        adaptationData.plotAvgTimeCourse(dataOA.Pre.adaptData{sub},params([1:5] + 5*(subgrp-1))',...
            conditions,binwidth,trialMarkerFlag,indivFlag,indivSubs,colorOrder,biofeedback,removeBiasFlag,...
            labels,filterFlag,plotHandles,alignEnd,alignIni);
        sgtitle([' BiasRemove' num2str(removeBiasFlag)])
        yline(0)
    end
end
%AUF01V02 fast side adaptation and OGPost issue.
%fRF issue in adaptation and OGPost
%This does not need to handled when comparing young vs old because the RF
%is not a common muscle.

%% Let's look at one muscle at a time, raw vs normalized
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
conditions = {'OGBase','TMBase','Adaptation','OGPost','TMPost'};
% adaptData=cellfun(@(x) x.adaptData,{dataOA.Pre, dataOA.Post,dataYA.Pre, dataYA.Post},'UniformOutput',false); 
% labels={'OAPre','OAPost','YAPre','YAPost'}; %Groups names alignIni=100; %  # strides align at the beginning of the trial (PLAY with it as see what happens) 
adaptData=cellfun(@(x) x.adaptData,{dataOA.Pre},'UniformOutput',false); 
labels={'OAPre'}; 

params = dataYA.Pre.adaptData{1}.data.labels(endsWith(dataYA.Pre.adaptData{1}.data.labels,{['_L2normRawUnit']}));
paramsNorm = dataYA.Pre.adaptData{1}.data.labels(endsWith(dataYA.Pre.adaptData{1}.data.labels,{['_L2normPercentUnit']}));
commonMuscles = regexprep(params,'_L2normRawUnit','');
% i = 1;
% condSaveTag = ['allbutshorts_' commonMuscles{i}];
% curparam = [params(contains(params,commonMuscles{i})),paramsNorm(contains(paramsNorm,commonMuscles{i}))];
%if params is in a column will overlay in 1 figure, if it's in a row

[f,avg,indiv] = adaptationData.plotAvgTimeCourse(adaptData,{'BothLegEMGL2normRawUnitAvg',...
    'BothLegEMGL2normPercentUnitAvg'},...
    conditions,binwidth,trialMarkerFlag,indivFlag,indivSubs,colorOrder,biofeedback,removeBiasFlag,...
    labels,filterFlag,plotHandles,alignEnd,alignIni);
sgtitle([condSaveTag  ' BiasRemove' num2str(removeBiasFlag)])
yline(0)
if saveResAndFigure
    set(gcf,'renderer','painters')
    saveas(f,[resDir 'TimeCourse_Bin_' num2str(binwidth) '_removebias_' num2str(removeBiasFlag) condSaveTag ])
    saveas(f,[resDir 'TimeCourse_Bin_' num2str(binwidth) '_removebias_' num2str(removeBiasFlag) condSaveTag ],'png')
end

%%
if strcmpi(labels{1},'OAPre')
    [~,maxidx] = max(indiv.BothLegEMGL2normPercentUnitAvg.OGPost.trial1,[],'all');
    [maxsubs(1),~] = ind2sub(size(indiv.BothLegEMGL2normPercentUnitAvg.OGPost.trial1),maxidx);
    [~,maxidx] = max(indiv.BothLegEMGL2normPercentUnitAvg.TMPost.trial1,[],'all');
    [maxsubs(2),~] = ind2sub(size(indiv.BothLegEMGL2normPercentUnitAvg.TMPost.trial1),maxidx);
    adaptData{1}{maxsubs(1)}.subData.ID %AUF10V02
    adaptData{1}{maxsubs(2)}.subData.ID %AUF04V02
elseif strcmpi(labels{1},'OAPost')
    [~,maxidx] = max(indiv.BothLegEMGL2normPercentUnitAvg.OGPost.trial1,[],'all');
    [maxsubs(1),~] = ind2sub(size(indiv.BothLegEMGL2normPercentUnitAvg.OGPost.trial1),maxidx);
    [~,maxidx] = max(indiv.BothLegEMGL2normPercentUnitAvg.TMPost.trial1,[],'all');
    [maxsubs(2),~] = ind2sub(size(indiv.BothLegEMGL2normPercentUnitAvg.TMPost.trial1),maxidx);
    adaptData{1}{maxsubs(1)}.subData.ID %AUF09V04, fGLU during TMpost, sGLU during OGPost
    adaptData{1}{maxsubs(2)}.subData.ID %AUF19V04, sGLU during TMpost
elseif strcmpi(labels{1},'YAPre')
    [~,maxidx] = max(indiv.BothLegEMGL2normPercentUnitAvg.Adaptation.trial1,[],'all');
    [maxsubs(1),~] = ind2sub(size(indiv.BothLegEMGL2normPercentUnitAvg.Adaptation.trial1),maxidx);
    [~,maxidx] = max(indiv.BothLegEMGL2normPercentUnitAvg.OGPost.trial1,[],'all');
    [maxsubs(2),~] = ind2sub(size(indiv.BothLegEMGL2normPercentUnitAvg.OGPost.trial1),maxidx);
    %checked OG a nd TMPost outlier is the same person
    % [~,maxidx] = max(indiv.BothLegEMGL2normPercentUnitAvg.TMPost.trial1,[],'all');
    % [maxsubs(3),~] = ind2sub(size(indiv.BothLegEMGL2normPercentUnitAvg.TMPost.trial1),maxidx);
    maxsubs = unique(maxsubs);
    adaptData{1}{maxsubs(1)}.subData.ID %AUC16V01, fPER, fVM; bad normalization sVL, sVM
    adaptData{1}{maxsubs(2)}.subData.ID %AUC07V01, sVM, sVL bad normalization
elseif strcmpi(labels{1},'YAPost')
    [~,maxidx] = max(indiv.BothLegEMGL2normPercentUnitAvg.TMBase.trial1,[],'all');
    [maxsubs(1),~] = ind2sub(size(indiv.BothLegEMGL2normPercentUnitAvg.TMBase.trial1),maxidx);
    [~,maxidx] = max(indiv.BothLegEMGL2normPercentUnitAvg.Adaptation.trial1,[],'all');
    [maxsubs(2),~] = ind2sub(size(indiv.BothLegEMGL2normPercentUnitAvg.Adaptation.trial1),maxidx);
    [~,maxidx] = max(indiv.BothLegEMGL2normPercentUnitAvg.OGPost.trial1,[],'all');
    [maxsubs(3),~] = ind2sub(size(indiv.BothLegEMGL2normPercentUnitAvg.OGPost.trial1),maxidx);
    [~,maxidx] = max(indiv.BothLegEMGL2normPercentUnitAvg.TMPost.trial1,[],'all');
    [maxsubs(4),~] = ind2sub(size(indiv.BothLegEMGL2normPercentUnitAvg.TMPost.trial1),maxidx);
    maxsubs = unique(maxsubs);
    %checked TMBase, Adapt and TMPost is the same person
    adaptData{1}{maxsubs(1)}.subData.ID %AUC16V03
    adaptData{1}{maxsubs(2)}.subData.ID %AUC17V03
end


%% Look at the outlier participant one by one
% close all; clc
for subIdx = 1%1:numel(maxsubs)
    adaptationData.plotAvgTimeCourse(adaptData{1}{maxsubs(subIdx)},{'BothLegEMGL2normRawUnitAvg',...
        'BothLegEMGL2normPercentUnitAvg'})
    for subgrp = 1:4
        adaptationData.plotAvgTimeCourse(adaptData{1}{maxsubs(subIdx)},paramsNorm([1:5] + 5*(subgrp-1))',...
            conditions,binwidth,trialMarkerFlag,indivFlag,indivSubs,colorOrder,biofeedback,removeBiasFlag,...
            labels,filterFlag,plotHandles,alignEnd,alignIni);
        sgtitle([' BiasRemove' num2str(removeBiasFlag) ' ' adaptData{1}{maxsubs(subIdx)}.subData.ID])
        adaptationData.plotAvgTimeCourse(adaptData{1}{maxsubs(subIdx)},params([1:5] + 5*(subgrp-1))',...
            conditions,binwidth,trialMarkerFlag,indivFlag,indivSubs,colorOrder,biofeedback,removeBiasFlag,...
            labels,filterFlag,plotHandles,alignEnd,alignIni);
        sgtitle([' BiasRemove' num2str(removeBiasFlag) ' ' adaptData{1}{maxsubs(subIdx)}.subData.ID])
    end
    pause %take a break, observe, then close all figures before movingon.
end


%% check quick if common muscle norm is the same as each norm ^2 sum
testData = 1; %AUF01V02
params = dataOA.Pre.adaptData{testData}.data.labels(endsWith(dataOA.Pre.adaptData{testData}.data.labels,{['_L2normRawUnit']}))
labelCol = ismember(dataOA.Pre.adaptData{testData}.data.labels,params);
temp = dataOA.Pre.adaptData{testData}.data.Data(1,labelCol);
sqrt(sum(temp.^2)) %yes, we can recompute common norm this way, while the denominator wiill be #nans in the temp.
totalNormCol = ismember(dataOA.Pre.adaptData{testData}.data.labels,'BothLegEMGL2normRawUnit');
totalNorm = dataOA.Pre.adaptData{testData}.data.Data(1,totalNormCol)

rawDataCol = startsWith(dataOA.Pre.adaptData{testData}.data.labels,'fBF_s') & (~contains(dataOA.Pre.adaptData{testData}.data.labels,'L2norm'));
rawData = dataOA.Pre.adaptData{testData}.data.Data(1,rawDataCol)
vecnorm(rawData) == temp(1)
temp(1).^2 - sum(rawData.^2) < 1e-15

numMuscleCol = ismember(dataOA.Pre.adaptData{testData}.data.labels,'BothLegEMGL2normNumMuscles');
unique(dataOA.Pre.adaptData{testData}.data.Data(:,numMuscleCol))
row = find(dataOA.Pre.adaptData{testData}.data.Data(:,numMuscleCol)==27,1)

temp = dataOA.Pre.adaptData{testData}.data.Data(row,labelCol);
sqrt(nansum(temp.^2)) %yes, we can recompute common norm this way, while the denominator wiill be #nans in the temp.
totalNorm = dataOA.Pre.adaptData{testData}.data.Data(row,totalNormCol)
%now test the avg, yes you can do the following equation to recreate the
%norm for fewer muscles.
sqrt(nansum(temp.^2))./sum(~isnan(temp))
normAvg = dataOA.Pre.adaptData{testData}.data.Data(row,ismember(dataOA.Pre.adaptData{testData}.data.labels,'BothLegEMGL2normRawUnitAvg'))

%TODO: have a script to recreate norms for both, each leg, asym x biased vs
%unbiased x total, avg, #muscles; use the same name and replace the old
%name to append Full