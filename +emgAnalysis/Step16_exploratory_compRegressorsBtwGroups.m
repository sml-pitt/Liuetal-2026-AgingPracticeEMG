%% Step0. set up variables and load data
close all; clc
saveResAndFigure = emgAnalysis.io.runConfig().saveFigures; %was hard-coded true; set in main_reproducePaper or emgAnalysis.io.runConfig
normMtd  = emgAnalysis.emgNormMethod.TMFast;
badMsRemoveMethod = emgAnalysis.rmOutlierMtd.threeSD;
%Load data unbiased, this just means the regression data were calculated
% on unbiased EMG timecourse. The norm value such as
% NormfGlu_s_sL2normPercentUnit or BothLegEMGL2normPercentUnitAvg or the
% raw data itself NormfSEMT still had bias in them. and user can call
% removebias on the data to take a flat baseline bias (single value) out.
biasRmCond = emgAnalysis.emgConsts.rmBiasTMBase;
loadBadMsRemovedData = true;
rmvBadStrides = false; %TODO: this should be fixed for V5/ for now always assume don't do extra bad strides removal?
loadRegData = true;

if ~exist('dataOA','var')  %assume no variable defined, start from scartch define them
    clearvars -except saveResAndFigure removeBias normMtd badMsRemoveMethod biasRmCond loadBadMsRemovedData rmvBadStrides rawDataBiasRmvCond loadRegData
    [OAIds, YAIds,~, dataOA, dataYA, resDirRmdBiasRoot, resDirBiasedRoot, ~, ~] = ...
        emgAnalysis.loadDataStartLog(true, 'explore-regressor-checkboard-comp', ...
        saveResAndFigure, [], [], [], loadRegData, normMtd, badMsRemoveMethod, ...
        biasRmCond, loadBadMsRemovedData, rmvBadStrides);
else
    clearvars -except saveResAndFigure OAIds YAIds dataOA dataYA removeBias normMtd badMsRemoveMethod biasRmCond loadBadMsRemovedData rmvBadStrides rawDataBiasRmvCond loadRegData
    %if dataOA exists, assume the correct data is loaded (run this right after createRegBeta)
    %don't load again for speed.
    %don't take any output variables since they were set, skip them and
    %only get the resDir, calling the function to just start the log.
    [OAIds, YAIds,~, ~, ~, resDirRmdBiasRoot, resDirBiasedRoot, ~, ~] = ...
        emgAnalysis.loadDataStartLog(false, 'explore-regressor-checkboard-comp', ...
        saveResAndFigure, [], [], [], loadRegData, normMtd, badMsRemoveMethod, ...
        biasRmCond, loadBadMsRemovedData, rmvBadStrides);
end

dataOAOrig = dataOA; dataYAOrig = dataYA;
%create a new directory to save data with bias removed, and use TMBase
resDirRmdBias = emgAnalysis.emgRegressionHelper.setupResDir(normMtd, biasRmCond);

groupNamesFormatted = emgAnalysis.emgConsts.groupNameFormatted;
visitNamesFormatted = emgAnalysis.emgConsts.visitNameFormatted;

%the loaded data (raw EMG data, like NormfSEMT still has bias in them, the
% loading unbiased data just means the regression beta is calcualted with
% the bias removed y, x1 and x2 and we have biased and unbiased betas and norms caclulated).
% But the data itself which is what we want to plot here such as NormfSEMT 1 NormfSEMT 2 etc.
% still has bias, so first call removebias.
if ~isempty(biasRmCond) && ~strcmpi(biasRmCond,emgAnalysis.emgConsts.rmBiasNone)
    dataOABiased = dataOAOrig;
    dataYABiased = dataYAOrig;
    fds = fieldnames(dataOAOrig);
    for f=1:numel(fds)
        dataOAOrig.(fds{f}) = dataOABiased.(fds{f}).removeBias(biasRmCond);
        dataYAOrig.(fds{f}) = dataYABiased.(fds{f}).removeBias(biasRmCond);
    end
end

%% Step1. Are the regressors themselves different between groups? If so, then older and younger adults are reaching different goals to begin with.
% This is to test if the lack of interaction and group effect in contextual recruitment
% is related to the fact each group is trying to reach a very different goal. 
% Granted we are assuming each person has their own goal, but we are
% curious at a group level how different is that goal (contextual) and at a
% group level how different is their initial reactive response?

% Step 1.1. Get react and context data
normEMGPrefix=([strcat('Normf',emgAnalysis.emgConsts.yaMuscleOrder) strcat('Norms',emgAnalysis.emgConsts.yaMuscleOrder)]);
%all fast labels have alignment messed up. 
fastIdx = startsWith(normEMGPrefix,'Normf');
normEMGPrefix = strcat(normEMGPrefix,'_s');

msNames = regexprep(regexprep(normEMGPrefix,'_s',''),'Norm','');

[ep, ~, ~,~,~,~, ~] = ...
    emgAnalysis.emgRegressionHelper.getEpochs(emgAnalysis.emgConsts.studyIDYA, emgAnalysis.emgConsts.visitNumYA);
epochNames = cell(1,3);

data = cell(2,3); %group x sessions
for gp = 1:2
    for v = [1, 3]
        relevantEps= [ep{v}(strcmp(ep{v}.Properties.ObsNames,'EarlyChangeAdapt_{6-30}'),:)];
        if v == 1
            relevantEps(2,:) = [ep{v}(strcmp(ep{v}.Properties.ObsNames,'Adaptation_{2-5}'),:)];
            epochNames{v} = {'Reactive(EarlyAda2:5)'}; %first name use epoch name but get rid of underline for easier visual on the figure
        elseif v == 3
            relevantEps(2,:) = [ep{v}(strcmp(ep{v}.Properties.ObsNames,'Adaptation_{SS}'),:)];
            epochNames{v} = {'Contextual(LateAda-40:-5)'};
        end
        
        %labels is 12x20 (intervals x 20 muscles), dataE is 240x1x20 (240 labels x
        %1 epoch x 20 people), allData is a cell of epochs, each cell contains
        %40x240x20 (40 strides, 240 labels, and 20 people)  the dataE is summarized
        %over strides (using method defined in ep, often is nanmean)
        [data{gp,v},labels,~]=eval(['data' groupNamesFormatted{gp} 'Orig.' , ...
            visitNamesFormatted{v} ...
            '.getPrefixedEpochData(normEMGPrefix,relevantEps,true);']); %Padding with NaNs
        Np=size(labels,1);
        %now change dataE to 12x20x1x20 = intervals x muscles x epoch x subjects
        data{gp,v}=reshape(data{gp,v},Np,length(normEMGPrefix),size(data{gp,v},2),size(data{gp,v},3));
        %flip around interval to align all at HS of that side, by default
        %everything is lined up to slow HS so the fast side trace will look
        %odd.
        data{gp,v}(:,fastIdx,:,:)=fftshift(data{gp,v}(:,fastIdx,:,:),1); 
    end
end
% insert a fake row of nan in data{1,1} for AUC05V01 for easier manipulation
%later
data{1,1} = cat(4, data{1,1}(:,:, :, 1:4), nan(size(data{1,1},1:3)), data{1,1}(:, :, :, 5:end));
cellfun(@size, data, 'UniformOutput', false)
toc

dataRegressorPrePost = cell(1,2);  %reset the data variable, cell is per group, then each cell is interval x muscles x (pre, post) x subjects
dataYPrePost = cell(1,2);
for gp = 1:2
    predata = data{gp,1}; postdata = data{gp,3};
    %get reactive, contextual (regressor is in position 2)
    dataRegressorPrePost{gp} = cat(3,predata(:,:,2,:),postdata(:,:,2,:)); 
    %now get the Ys
    dataYPrePost{gp} = cat(3,predata(:,:,1,:),postdata(:,:,1,:)); 
end
epochNamesCurr = [epochNames{1},epochNames{3}];

%% Step 1.2. Plot checkerboards with tests
%for reactive, unpaired t-test or non-parametric to compare between 2 group
%for each muscle x stride window, plot checkerboard of the difference? put
%a dot for sig, and big dog for surviving correction
resDirHeat = [resDirRmdBiasRoot filesep 'traceOverTime' filesep 'regressionTerms' filesep 'regressorBtwGrpStats' filesep];
if emgAnalysis.io.paperOnly()
    resDirHeat = emgAnalysis.io.paperDir('Fig1c'); %figureMode 'paper': save straight to <outputRoot>/Fig1c/
end
if saveResAndFigure && (~isfolder(resDirHeat))
    mkdir(resDirHeat)
end
%reorder this to do fast on top from proximal to distal, slow then fast
msNamesProx2Dis = msNames([20:-1:11,10:-1:1]);
%reorganize the data to also be in this order.

%cell array of group, within each cell is 12x20x4x21 double for 
% 12 intervals, 20 muscles, 4 epoch, 21 subjects.
dataKeyPrePostProx2Dis = dataRegressorPrePost; 
dataYPrePostProx2Distal = dataYPrePost;
for i = 1:numel(dataKeyPrePostProx2Dis)
    %reorder the muscle dimension to go from proximal to distal, slow then
    %fast
    dataKeyPrePostProx2Dis{i} = dataKeyPrePostProx2Dis{i}(:,[20:-1:11,10:-1:1],:,:); 
    dataYPrePostProx2Distal{i} = dataYPrePostProx2Distal{i}(:,[20:-1:11,10:-1:1],:,:); 
end
performtest = 'betweengroup';
emgAnalysis.plotKeyEpochTracesHeatmap(dataKeyPrePostProx2Dis, msNamesProx2Dis, ...
    epochNamesCurr, groupNamesFormatted, saveResAndFigure, resDirHeat, [2 1],...
    [],[],[],[],performtest);

%% Steps 2-3 are exploratory (not in the paper): figureMode 'all' only
if emgAnalysis.io.paperOnly()
    fprintf('figureMode is ''paper'': skipping the exploratory Steps 2-3 of Step16.\n');
    diary off
    return
end

%% Step2. Does contextual differ from baseline (do people actually learn something new?)
%baseline removed contextual, for each muscle and time window, every person
%from the group, is it sig different from 0? Multiple comparison correction
%for 12*20 comparisons within a group, 
%plot checkerboard, with red-blue color, and plot a dot in the middle of
%the heatmap for a datapoint if it is significantly different from 0, and
%make the dot big/bolded if it survived correction.

resDirHeat = [resDirRmdBiasRoot filesep 'traceOverTime' filesep 'regressionTerms' filesep 'contextVsBaseWithinGrpStats' filesep];
if saveResAndFigure && (~isfolder(resDirHeat))
    mkdir(resDirHeat)
end
%give input as context only (position 2 )
performtest = 'withingroup';
saveNameSuffix = 'contextVsBaseline(0)';
contextOnly{1} = dataKeyPrePostProx2Dis{1}(:,:,2,:);
contextOnly{2} =  dataKeyPrePostProx2Dis{2}(:,:,2,:);
emgAnalysis.plotKeyEpochTracesHeatmap(contextOnly, msNamesProx2Dis, ...
    epochNamesCurr(2), groupNamesFormatted, saveResAndFigure, resDirHeat, [2 1],...
    [],[],[],[],performtest,saveNameSuffix);

%TODO: this is not good enough, to account for any changes due to speed
%alone, we should remove fast baseline from fast side, and slow baseline
%from the slow side. 

%% Step3. Is the Y themselves different? 
% Possible scenarios: 
% 1) Y is different because the regressors are the same, but the activation (recruitment, or betas) differed which caused the difference in Y
% ---- we did not test this scenario because our regressors are different,
% especially the reactive regressor
% 2) Y is different because the regressors are different, but the
% recruitment is the same.
% ---- we saw recruitment differed between visits for all muscles, some showed group differences and some showed interactions too. 
% 3) Y is different because the regressors are different, recruitment is also different.
% 4) Y is actually the same, everything we observed is an artefact with different regressors, different recruitment, but the same Y.

% Here let's differentiate between 3 and 4
resDirHeat = [resDirRmdBiasRoot filesep 'traceOverTime' filesep 'regressionTerms' filesep 'Ys' filesep];
if saveResAndFigure && (~isfolder(resDirHeat))
    mkdir(resDirHeat)
end
%give input as context only (position 2 )
%TODO: test if OA vs YA differed between group within visit, but also within
%group between visits.
%always give arg between group, this just tells the code to compute a
%difference between data{1} and data{2} and do stats on the difference
performtest = 'betweenGroup';
saveNameSuffix = 'contextVsBaseline(0)';
% dataYPrePostProx2Distal: 1 cell per group, then within each cell is
% interval x muscles x (pre, post) x subjects

%first compare between group within visits
emgAnalysis.plotKeyEpochTracesHeatmap(dataYPrePostProx2Distal, msNamesProx2Dis, ...
    {'PreY','PostY'}, groupNamesFormatted, saveResAndFigure, resDirHeat, [2 1],...
    [],[],[],[],performtest,'diffBtwGrpWithinVisit');

%now compare within groups between visits, reformat the data
preYData = cat(3,dataYPrePostProx2Distal{1}(:,:,1,:),...
    dataYPrePostProx2Distal{2}(:,:,1,:));
postYData = cat(3,dataYPrePostProx2Distal{1}(:,:,2,:),...
    dataYPrePostProx2Distal{2}(:,:,2,:));
emgAnalysis.plotKeyEpochTracesHeatmap({preYData, postYData}, msNamesProx2Dis, ...
    groupNamesFormatted, {'PreY','PostY'}, saveResAndFigure, resDirHeat, [2 1],...
    [],[],[],[],performtest,'diffBtwVisitWithinGroup');
%TODO: Within group should run a paired test, needs to be implemented in emgAnalysis.plotKeyEpochTracesHeatmap
%to have an additional flag to support paired vs unpaired analysis.

%%
diary off