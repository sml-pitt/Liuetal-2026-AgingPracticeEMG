%% Step 0. Load data + set up logs
close all; clc; 
saveResAndFigure     = false;
condToGet = emgAnalysis.emgConsts.condition_adaptation;
startStride = emgAnalysis.emgConsts.startStride;
endStride = emgAnalysis.emgConsts.endStride;
loadRegData = true;
normMtd  = emgAnalysis.emgNormMethod.TMFast;
badMsRemoveMethod    = emgAnalysis.rmOutlierMtd.threeSD;
biasRmCond            = emgAnalysis.emgConsts.rmBiasTMBase;
loadBadMsRemovedData = true;
rmvBadStrides = false;
if ~exist('dataOA','var')  %assume no variable defined, start from scartch define them
    clearvars -except saveResAndFigure startStride endStride condToGet loadRegData normMtd badMsRemoveMethod biasRmCond loadBadMsRemovedData rmvBadStrides
    [OAIds, YAIds,dataPath, dataOA, dataYA, resDirRmdBiasRoot, resDirBiasedRoot,...
        biasRmCond, normMtd] = ...
        emgAnalysis.loadDataStartLog(true, 'create-emgnorm-example', ...
        saveResAndFigure, condToGet, startStride, endStride, loadRegData, ...
        normMtd, badMsRemoveMethod, biasRmCond, loadBadMsRemovedData, rmvBadStrides);
else
    clearvars -except saveResAndFigure OAIds YAIds dataPath dataOA dataYA resDirRmdBiasRoot startStride endStride condToGet loadRegData normMtd badMsRemoveMethod biasRmCond loadBadMsRemovedData rmvBadStrides
    %if dataOA exists, assume the correct data is loaded (run this right after createRegBeta)
    %don't load again for speed.
    %don't take any output variables since they were set, skip them and
    %only get the resDir, calling the function to just start the log.
    [~, ~,~, ~, ~, resDirRmdBiasRoot, resDirBiasedRoot, biasRmCond, normMtd] = ...
        emgAnalysis.loadDataStartLog(false, 'create-emgnorm-example',...
        saveResAndFigure, condToGet, startStride, endStride, loadRegData, ...
        normMtd, badMsRemoveMethod, biasRmCond, loadBadMsRemovedData, rmvBadStrides);
end

%% Step 4. Get a few example fitting results comparison.
close all; clc;
%plot both biased, unbiased and baseline removed
biasCondCur = biasRmCond;
grpLabels = emgAnalysis.emgConsts.groupNameFormatted;
visitLabels = emgAnalysis.emgConsts.visitNameFormatted([1,3]);
%proximal to distal
paramByMsBase = ([strcat('Normf',emgAnalysis.emgConsts.yaMuscleOrder(end:-1:1)) ,...
    strcat('Norms',emgAnalysis.emgConsts.yaMuscleOrder(end:-1:1))]);
msNames = strrep(paramByMsBase,'Norm',''); %include f and s, in the same order

resDirRmdBias = emgAnalysis.emgRegressionHelper.setupResDir(normMtd, biasRmCond);
resDir = [resDirRmdBias filesep 'fitExample' filesep];
g = 1; v= 1; subID = 'AUC02'; m = 5; strideIdx = 15; condName = 'Adaptation';
emgAnalysis.emgRegressionHelper.plotEmgNormFitExample(dataOA, dataYA, grpLabels, ...
    visitLabels, msNames, g, v, subID, m, strideIdx, condName, ...
    biasCondCur, saveResAndFigure, resDir);

g = 1; v= 1; subID = 'AUC21'; m = 13; strideIdx = 45; condName = 'Adaptation';
emgAnalysis.emgRegressionHelper.plotEmgNormFitExample(dataOA, dataYA, grpLabels, ...
    visitLabels, msNames, g, v, subID, m, strideIdx, condName, ...
    biasCondCur, saveResAndFigure, resDir);

g = 2; v= 1; subID = 'AUF01'; m = 20; strideIdx = 25; condName = 'Adaptation';
emgAnalysis.emgRegressionHelper.plotEmgNormFitExample(dataOA, dataYA, grpLabels, ...
    visitLabels, msNames, g, v, subID, m, strideIdx, condName, ...
    biasCondCur, saveResAndFigure, resDir);

g = 2; v= 1; subID = 'AUF17'; m = 2; strideIdx = 200; condName = 'Adaptation';
emgAnalysis.emgRegressionHelper.plotEmgNormFitExample(dataOA, dataYA, grpLabels, ...
    visitLabels, msNames, g, v, subID, m, strideIdx, condName, ...
    biasCondCur, saveResAndFigure, resDir);

g = 2; v= 1; subID = 'AUF17'; m = 20; strideIdx = 115; condName = 'TMFast';
emgAnalysis.emgRegressionHelper.plotEmgNormFitExample(dataOA, dataYA, grpLabels, ...
    visitLabels, msNames, g, v, subID, m, strideIdx, condName, ...
    biasCondCur, saveResAndFigure, resDir);

%check an example of TMBase, with baseline removal there should be very
%close to no data left and the fit should be poor (no data to fit),
%pick 130 in TMBase which is within the data used for baseline removal
%window.
g = 1; v= 1; subID = 'AUC21'; m = 8; strideIdx = 130; condName = 'TMBase';
emgAnalysis.emgRegressionHelper.plotEmgNormFitExample(dataOA, dataYA, grpLabels, ...
    visitLabels, msNames, g, v, subID, m, strideIdx, condName, ...
    biasCondCur, saveResAndFigure, resDir);

g = 2; v= 2; subID = 'AUF19'; m = 8; strideIdx = 140; condName = 'TMBase';
emgAnalysis.emgRegressionHelper.plotEmgNormFitExample(dataOA, dataYA, grpLabels, ...
    visitLabels, msNames, g, v, subID, m, strideIdx, condName, ...
    biasCondCur, saveResAndFigure, resDir);

%%
diary off   