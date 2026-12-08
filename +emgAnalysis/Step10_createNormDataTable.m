%This script simply extracts EMGNorm data to write in R input style 

%% Step 0. Load data + set up logs
close all; clc; 
saveResAndFigure = emgAnalysis.io.runConfig().saveFigures; %was hard-coded true; set in main_reproducePaper or emgAnalysis.io.runConfig
condToGet = emgAnalysis.emgConsts.condition_adaptation;
startStride = emgAnalysis.emgConsts.startStride;
endStride = emgAnalysis.emgConsts.endStride;
%determined from previous step (determineX1ReactTimeConst)
loadRegData = true;
normMtd  = emgAnalysis.emgNormMethod.TMFast;
badMsRemoveMethod    = emgAnalysis.rmOutlierMtd.threeSD;
biasRmCond            = emgAnalysis.emgConsts.rmBiasTMBase;
loadBadMsRemovedData = true;
rmvBadStrides = false;
    
if ~exist('dataOA','var')  %assume no variable defined, start from scartch define them
    clearvars -except saveResAndFigure startStride endStride condToGet loadRegData normMtd badMsRemoveMethod biasRmCond loadBadMsRemovedData rmvBadStrides
    [OAIds, YAIds,dataPath, dataOA, dataYA, resDirRmdBiasRoot, resDirBiasedRoot, biasRmCond] = ...
        emgAnalysis.loadDataStartLog(true, 'create-anovaRtable-for-emgnorm', ...
        saveResAndFigure, condToGet, startStride, endStride, loadRegData, ...
        normMtd, badMsRemoveMethod, biasRmCond, loadBadMsRemovedData, rmvBadStrides);
else
    clearvars -except saveResAndFigure OAIds YAIds dataPath dataOA dataYA resDirRmdBiasRoot startStride endStride condToGet loadRegData normMtd badMsRemoveMethod biasRmCond loadBadMsRemovedData rmvBadStrides
    %if dataOA exists, assume the correct data is loaded (run this right after createRegBeta)
    %don't load again for speed.
    %don't take any output variables since they were set, skip them and
    %only get the resDir, calling the function to just start the log.
    [~, ~,~, ~, ~, resDirRmdBiasRoot, resDirBiasedRoot, biasRmCond] = ...
        emgAnalysis.loadDataStartLog(false, 'create-anovaRtable-for-emgnorm',...
        saveResAndFigure, condToGet, startStride, endStride, loadRegData, ...
        normMtd, badMsRemoveMethod, biasRmCond, loadBadMsRemovedData, rmvBadStrides);
end

%% Define parameters that are not changing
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

%% extract data and write to a log
for unbias = 0:1
    if unbias %bias removed data
        if ~strcmpi(emgAnalysis.emgConsts.rmBiasNone,biasRmCond)
            resDir = [resDirRmdBiasRoot filesep dataName filesep];
            dataNameSuffix = ['_unbiasedBy' biasRmCond];
            %remove the bias in the data first.
            dataOA = emgAnalysis.emgRegressionHelper.removeBiasInGroupData(dataOAOrig, biasRmCond); 
            dataYA = emgAnalysis.emgRegressionHelper.removeBiasInGroupData(dataYAOrig, biasRmCond);
        else
            continue; %no unbiased condition provided, skip
        end
    else
        resDir = [resDirBiasedRoot filesep dataName filesep];
        dataNameSuffix = '';
        dataOA = dataOAOrig; dataYA = dataYAOrig;
    end
    
    %set up log and start console printout
    if ~isfolder(resDir), mkdir(resDir); end

    fprintf('\n==========================================================\n');
    fprintf('  GET Rinput data to run sensitivity ANOVA for\n: %s\n',consoleDpStr);
    fprintf('==========================================================\n');

    % Call the function to set up the data table save it, and save the R data table
    for sfi = 1:numel(suffix)
        paramByMs = strcat(paramByMsBase, '_s_',suffix{sfi}); %e.g., NormfGlu_s_sL2normPercentUnit
        % e.g.:
        % ...\cos2ss_anova_earlyAdapt6_30\ResultGeneratedData\RInput\
        fileSaveDataName = [dataName dataNameSuffix];
        resDataDir = [resDir 'ResultGeneratedData' filesep]; %save the matlab data
        rDataDir = [resDataDir filesep 'RInput' filesep]; %save the r data
        if ~isfolder(resDataDir), mkdir(resDataDir); end
        if ~isfolder(rDataDir), mkdir(rDataDir); end

        %pass [] for groupDataName, not plot both leg. write data in mat format
        %for use later and also write for R, save the data as
        %coef_all_x1react_matlatb_to_r.csv
        dataTable = emgAnalysis.writeEarlyChangeDataTable(dataOA, dataYA, ...
            paramByMs, bothLegParam, msNames, bothLegNormParamDisplayName, ...
            fileSaveDataName, resDataDir, rDataDir, condToGet,startStride,endStride);
    end
end

%return data to original incase files are run immediately after this
dataOA = dataOAOrig; dataYA = dataYAOrig;
diary off