% Expect to have no bad strides in the windows of interest, if there is,
% need to decide do we want to report data from good strides that are
% within stride 6-30 (tood stride index with bad strides, then average the
% good ones within them, e.g., data being averaged could be less than 25
% data points)
% or do we want to report data from 6-30th good strides (remove bad strides
% then average)
%% Step1. Set up data path and load data
close all; clc
saveResAndFigure = emgAnalysis.io.runConfig().saveFigures; %was hard-coded false; set in main_reproducePaper or emgAnalysis.io.runConfig
normMtd  = emgAnalysis.emgNormMethod.TMFast;
badMsRemoveMethod = emgAnalysis.rmOutlierMtd.threeSD;
biasRmCond = emgAnalysis.emgConsts.rmBiasNone;
loadBadMsRemovedData = true;
rmvBadStrides = false;

if ~exist('dataOA','var')  %assume no variable defined, start from scartch define them
    clearvars -except saveResAndFigure removeBias normMtd badMsRemoveMethod biasRmCond loadBadMsRemovedData rmvBadStrides
    [OAIds, YAIds,~, dataOA, dataYA, resDirRmdBiasRoot, resDirBiasedRoot, biasRmCond, normMtd] = ...
        emgAnalysis.loadDataStartLog(true, 'check-and-fix-badStrides', ...
        saveResAndFigure, [], [], [], false, normMtd, badMsRemoveMethod, ...
        biasRmCond, loadBadMsRemovedData, rmvBadStrides);
else
    clearvars -except saveResAndFigure OAIds YAIds dataOA dataYA removeBias normMtd badMsRemoveMethod biasRmCond loadBadMsRemovedData rmvBadStrides
    %if dataOA exists, assume the correct data is loaded (run this right after createRegBeta)
    %don't load again for speed.
    %don't take any output variables since they were set, skip them and
    %only get the resDir, calling the function to just start the log.
    [OAIds, YAIds,~, ~, ~, resDirRmdBiasRoot, resDirBiasedRoot, biasRmCond, normMtd] = ...
        emgAnalysis.loadDataStartLog(false, 'check-and-fix-badStrides', ...
        saveResAndFigure, [], [], [], false, normMtd, badMsRemoveMethod, ...
        biasRmCond, loadBadMsRemovedData, rmvBadStrides);
end

%% Step2. Check in the reactive, context and earlyAda epoch, how many bad strides are there
reactBad = nan(2,21,4); %2 grp x 21ppl x 4 strides
contextBad = nan(2,21,40); %2 grp x 21ppl x 40 strides
% early6_10bad = nan(2,2,21,5); %2 grp x 2 visits x 21ppl x 5 strides
earlyYbad = nan(2,2,21,25); %2 grp x 2 visits x 21ppl x 25 strides

grpLabels = emgAnalysis.emgConsts.groupNameFormatted;
visLabels = emgAnalysis.emgConsts.visitNameFormatted([1,3]);

for gp = 1:2 %YA, then OA
    for v = 1:2 %pre and post only
        curgrp = eval(['data' grpLabels{gp} '.' visLabels{v}]);
        for sub = 1:numel(curgrp.ID)
            data = curgrp.adaptData{sub}.getParamInCond('bad','Adaptation');
            if v == 1
                reactBad(gp,sub,:) = data(2:5);
            elseif v == 2
                contextBad(gp,sub,:) = data(end-44:end-5); %last 40 preceeding last 5
            end
            % early6_10bad(gp,v,sub,:) = data(6:10);
            earlyYbad(gp,v,sub,:) = data(6:30);
        end
    end
end

%fix the data for AUC05V01, 1-4 has data, 5should have no data, 6-end
%should have data, the way it was inserted end will have no data, so swap
%end to position 5.
earlyYbad(1,1,:,:) = earlyYbad(1,1,[1:4, end, 5:end-1],:,:);
contextBad(1,:,:) = contextBad(1,[1:4, end, 5:end-1],:);
reactBad(1,:,:) = reactBad(1,[1:4, end, 5:end-1],:);

%% Step3. summarize the bad strides
[rows_reactBad, cols_reactBad] = find(any(reactBad,3));
if ~isempty(rows_reactBad)
    warning('Bad stride found in react')
    rows_reactBad
    cols_reactBad
end
[rows_contextBad, cols_contextBad] = find(any(contextBad,3));
if ~isempty(rows_contextBad)
    warning('Bad stride found in context')
    rows_contextBad
    cols_contextBad
end
[rows_earlyYbad, cols_earlyYbad] = find(reshape(any(earlyYbad,4),[],21));
if ~isempty(rows_earlyYbad)
    warning('Bad stride found in early ada Y strides')
    rows_earlyYbad
    cols_earlyYbad
end

% %% Step4.
% %We only have one bad which is context, so handle it
% curdata = dataOA.Post.adaptData{4};
% condNum=curdata.metaData.getConditionIdxsFromName('Adaptation');
% trials=cell2mat(curdata.metaData.trialsInCondition(condNum));
% inds=cell2mat(curdata.data.indsInTrial(15));
% contextInds = inds(end-44:end-5);
% badContextStrides = contextInds(logical(squeeze(contextBad(2,4,:))));
% %set all parameters starting from 7 (velContribution, muscles, etc.) to nan
% %but leave eventType, good/bad, trial intact, which currently has some
% %data in some muscles
% curdata.data.Data(badContextStrides,7:end) = nan;

            
