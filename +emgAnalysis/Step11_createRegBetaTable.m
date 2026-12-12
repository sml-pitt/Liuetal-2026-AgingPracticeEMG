%% Step 0. Load data + set up logs
close all; clc; 
saveResAndFigure = emgAnalysis.io.runConfig().saveFigures; %was hard-coded true; set in main_reproducePaper or emgAnalysis.io.runConfig
condToGet = emgAnalysis.emgConsts.condition_adaptation;
startStride = emgAnalysis.emgConsts.startStride;
endStride = emgAnalysis.emgConsts.endStride;%determined from previous step (determineX1ReactTimeConst)
loadRegData = true;
normMtd  = emgAnalysis.emgNormMethod.TMFast;
badMsRemoveMethod    = emgAnalysis.rmOutlierMtd.threeSD;
biasRmCond            = emgAnalysis.emgConsts.rmBiasTMBase;
loadBadMsRemovedData = true;
rmvBadStrides = false; %do not remove, so when we say get stride 6-30 we area lways getting 6-30 instead of 6-30 good strides, this ensures consistent time window.

if ~exist('dataOA','var')  %assume no variable defined, start from scartch define them
    clearvars -except saveResAndFigure startStride endStride condToGet loadRegData normMtd badMsRemoveMethod biasRmCond loadBadMsRemovedData rmvBadStrides
    [OAIds, YAIds,dataPath, dataOA, dataYA, resDirRmdBiasRoot, resDirBiasedRoot, biasRmCond, normMtd] = ...
        emgAnalysis.loadDataStartLog(true, 'create-regbeta-Rtable', ...
        saveResAndFigure, condToGet, startStride, endStride, loadRegData, ...
        normMtd, badMsRemoveMethod, biasRmCond, loadBadMsRemovedData, rmvBadStrides);
else
    clearvars -except saveResAndFigure OAIds YAIds dataPath dataOA dataYA resDirRmdBiasRoot startStride endStride condToGet loadRegData normMtd badMsRemoveMethod biasRmCond loadBadMsRemovedData rmvBadStrides
    %if dataOA exists, assume the correct data is loaded (run this right after createRegBeta)
    %don't load again for speed.
    %don't take any output variables since they were set, skip them and
    %only get the resDir, calling the function to just start the log.
    [~, ~,~, ~, ~, resDirRmdBiasRoot, resDirBiasedRoot, biasRmCond, normMtd] = ...
        emgAnalysis.loadDataStartLog(false, 'create-regbeta-Rtable',...
        saveResAndFigure, condToGet, startStride, endStride, loadRegData, ...
        normMtd, badMsRemoveMethod, biasRmCond, loadBadMsRemovedData, rmvBadStrides);
end

%% Define un changing parameters
genericDataName = 'regbeta';
condToGet = 'Adaptation';

%NOTE ON WHAT IS EXTRACTED (maps to the Level-2 analysis plan):
% - Step 1.1 : coef_lowvif_x1react / coef_lowvif_x2context   (raw coef, low-VIF)
% - Step 1.2 : coef_all_x1react   / coef_all_x2context       (raw coef, full)
% - Step 1.3 : VIF                                           (subject-constant covariate)
% - Step 2   : log|coef| / log|partial_corr| / log M1, exported for BOTH
%              low-VIF and full samples. Level 2 Step 2.1 is run on the low-VIF
%              sample only, but the full-sample copies are exported so the
%              choice can be changed downstream (and for the identity check).
%              These are the PRE-LOGGED per-stride columns; aggregating them
%              by mean (see writeEarlyChangeDataTable) preserves
%              log|coef| = log|partial_corr| + log M1 at the session level.
% - Step 3.1 : z_partial_corr_lowvif_y_x1react / _x2context  (Fisher-z, low-VIF)
% - Step 3.2 : z_partial_corr_y_x1react        / _x2context  (Fisher-z, full)
suffix = {'coef_all_x1react','coef_all_x2context','coef_lowvif_x1react','coef_lowvif_x2context',...
    'R2_lowvif',...
    'coef_x2only_x2context','cos_y_x2context','coef_x1only_x1react','cos_y_x1react',...
    'R2','R2_x2contextonly',... %add cos2SS and single regrssor against x2 or x1 only model
    ... % --- Step 1.3 covariate ---
    'VIF',...
    ... % --- Step 3 shape on Fisher-z scale (low-VIF then full) ---
    'z_partial_corr_lowvif_y_x1react','z_partial_corr_lowvif_y_x2context',...
    'z_partial_corr_y_x1react','z_partial_corr_y_x2context',...
    ... % --- Step 2 decomposition, LOW-VIF sample (beta_total / beta_shape / beta_mag) ---
    'logAbsCoef_lowvif_x1react','logAbsCoef_lowvif_x2context',...
    'logAbsPartialCorr_lowvif_x1react','logAbsPartialCorr_lowvif_x2context',...
    'logM1_lowvif_x1react','logM1_lowvif_x2context',...
    ... % --- Step 2 decomposition, FULL sample (exported so we can switch/verify identity later) ---
    'logAbsCoef_x1react','logAbsCoef_x2context',...
    'logAbsPartialCorr_x1react','logAbsPartialCorr_x2context',...
    'logM1_x1react','logM1_x2context'};
% Same setting as Step6 (runConfig 'exploratoryRegParams', default false):
% when false, appendRegBetas stores only the main regression parameters, so
% the exploratory ones above do not exist in the regbeta file.
computeExploratoryRegParams = emgAnalysis.io.exploratoryRegParams();
if ~computeExploratoryRegParams
    suffix = {'coef_all_x1react','coef_all_x2context','coef_lowvif_x1react','coef_lowvif_x2context',...
        'R2_lowvif','R2','VIF'};
end
%proximal to distal, parameter name format: NormfVM_s_coef_all_x1react
paramByMsBase = ([strcat('Normf',emgAnalysis.emgConsts.yaMuscleOrder(end:-1:1)) ,...
    strcat('Norms',emgAnalysis.emgConsts.yaMuscleOrder(end:-1:1))]);
msNames = strrep(paramByMsBase,'Norm',''); %include f and s, in the same order

%% Step 1. Now write the data table with appropriate strides and beta variables for R
dataTable = {};
for unbiasData = 0:1 %first do biased, then unbiased
    for sfi = 1:numel(suffix)
        if unbiasData
            if ~strcmpi(emgAnalysis.emgConsts.rmBiasNone,biasRmCond)
                paramByMs = strcat(paramByMsBase, '_s_',suffix{sfi},'_unbiasedBy', biasRmCond);    
                resDir = [resDirRmdBiasRoot filesep genericDataName filesep suffix{sfi} filesep];
                dataNameSuffix = ['_unbiasedBy' biasRmCond];
            else
                continue; %no unbiased condition provided, skip
            end
        else
            paramByMs = strcat(paramByMsBase, '_s_',suffix{sfi});
            resDir = [resDirBiasedRoot filesep genericDataName filesep suffix{sfi} filesep];
            dataNameSuffix = '';
        end

        if ~isfolder(resDir), mkdir(resDir); end
        resDataDir = [resDir 'ResultGeneratedData' filesep];
        rDataDir = [resDataDir filesep 'RInput' filesep];
        if ~isfolder(resDataDir), mkdir(resDataDir); end
        if ~isfolder(rDataDir), mkdir(rDataDir); end
    
        %pass [] for groupDataName since there is no both leg parameters here.
        % write data in mat format for use later and also write for R, e.g. the file for suffix
        %'coef_all_x1react' becomes matlab_to_r_data_Adaptation_coef_all_x1react_byMs.csv
        dataTable{sfi,unbiasData+1} = emgAnalysis.writeEarlyChangeDataTable(dataOA, dataYA, ...
            paramByMs, [], ...
            msNames, [], [suffix{sfi} dataNameSuffix], resDataDir, rDataDir,...
            condToGet, startStride, endStride);
    end
end
%select the R2 rows by name instead of hardcoded positional indices
r2RowIdx    = find(strcmp(suffix,'R2'));
r2CtxRowIdx = find(strcmp(suffix,'R2_x2contextonly'));
RdataTable = dataTable([r2RowIdx, r2CtxRowIdx],:); %row1 = R2, row2 = R2_x2contextonly

%% Step2. Analyze R2 to get fit quality
%% Step 2.1. Overview of fitting quality (R2) via violin with histogram for the window of interests
%TODO: plot all strides
% 4 additional for per group combinatio (for all muscles and all strides)
% to see if certain group fits better than the others,
% TODO/improvement: could extract all data for every strides, for now won't
% do.
% [ep, lateAdaEp, earlyAdaEp,refEp,OGBaseEp,OGPostEarlyEp, TMPostEarlyEp] = ...
%     emgAnalysis.emgRegressionHelper.getEpochs(emgAnalysis.emgConsts.studyIDYA, emgAnalysis.emgConsts.visitNumYA);
% relevantEp = ep{1}(strcmp(ep{1}.Properties.ObsNames,'EarlyChangeAdapt_{6-30}'),:);
% 
% for g = 1:numel(grpLabels)
%     for v = 1:numel(visitLabels)
%         [data{g,v},labels,alldata{g,v}]=eval(['data' grpLabels{g} '.' , ...
%                 visitLabels{v} ...
%             '.getPrefixedEpochData(paramByMs,relevantEp,true);']); %Padding with NaNs
%         Np=size(labels,1);
%         %now change dataE to 12x20x1x20 = intervals x muscles x epoch x subjects
%         data{gp,v}=reshape(data{gp,v},Np,length(normEMGPrefix),size(data{gp,v},2),size(data{gp,v},3));
%         %flip around interval to align all at HS of that side, by default
%         %everything is lined up to slow HS so the fast side trace will look
%         %odd.
%         data{gp,v}(:,fastIdx,:,:)=fftshift(data{gp,v}(:,fastIdx,:,:),1); 
%     end
% end
% For now simply plot an overall fit description
%focus on unbiased table (positio n2)
dataName = 'R2';
suffix = {'','_x2contextonly'}; %extract both 2 regressor and x2only R2

dataNames = cellfun(@(x) strcat({dataName,[dataName ' from unbiased mdl']}, x),suffix,'UniformOutput',false);
dataNames = horzcat(dataNames{:});
resDir = [resDirRmdBiasRoot filesep genericDataName filesep dataName filesep];
if computeExploratoryRegParams
    utils.plotViolinAndBox([reshape(RdataTable{1,1}{:,msNames},[],1),...
        reshape(RdataTable{1,2}{:,msNames},[],1),reshape(RdataTable{2,1}{:,msNames},[],1),...
        reshape(RdataTable{2,2}{:,msNames},[],1)
        ],dataNames,2,2, {1,2,3,4}, ...
        sprintf('R2 %s Overall (per person avged %d-%d)',...
        ['_unbiasedBy' biasRmCond], startStride, endStride),...
        saveResAndFigure,...
        resDir, 'R2Overall_distribution');
else % no R2_x2contextonly (exploratory): plot the 2-regressor R2 only
    utils.plotViolinAndBox([reshape(RdataTable{1,1}{:,msNames},[],1),...
        reshape(RdataTable{1,2}{:,msNames},[],1)],dataNames(1:2),1,2, {1,2}, ...
        sprintf('R2 %s Overall (per person avged %d-%d)',...
        ['_unbiasedBy' biasRmCond], startStride, endStride),...
        saveResAndFigure,...
        resDir, 'R2Overall_distribution');
end

%Result: fitting is worse with biase removed. 2 regressor model fits better
%than singel regressor model (reasonable bc we had more parameters, the
%distirbution is also over all higher). Single regressors (x2context) only
%with bias removed, fits way worse.

%% Step 2.2. R2 for the key data epoch used.
%per muscle, OAprepost, YAprepost box plot. 
clc; close all;
for unbiasData = 0:1 %do it for biased and unbiased
    if unbiasData
        if ~strcmpi(emgAnalysis.emgConsts.rmBiasNone,biasRmCond)
            resDir = [resDirRmdBiasRoot filesep genericDataName filesep];
            dataNameSuffix = ['_unbiasedBy' biasRmCond];
        else
            continue; %no unbiased condition provided, skip
        end
    else
        resDir = [resDirBiasedRoot filesep genericDataName filesep];
        dataNameSuffix = '';
    end
    %build filenames from condToGet/startStride/endStride instead of
    %hardcoding 'Data_Adaptation_6_10Strides_...' so the read never drifts
    %from what writeEarlyChangeDataTable actually wrote.
    R2 = readtable([resDir 'R2' filesep 'ResultGeneratedData' filesep ...
        sprintf('Data_%s_%d_%dStrides_R2%s.csv', condToGet, startStride, endStride, dataNameSuffix)]);
    %plot one with all R2, then one with low VIF R2 only to have the same data
    %point matching the coef plots.
    [~,~, esThresh,esThreshLbl,esLabel]=...
                emgAnalysis.emgRegressionHelper.setupEffectSizePlotParams('eta_sq');
    horizontalBar = false; %raw data is vertical layout (1 row per leg)
    linkYs = true; %R2 link axis to have clear view who fits bad.
    
    %pass [] to skip plotting the effect size row.
    fig = emgAnalysis.aiUtils.plotMusclePerLegSummary(['R2' dataNameSuffix], numel(msNames) / 2, ...
                R2, [], [], [], [], [], [], [], [], ...
                msNames, esThresh, esThreshLbl, esLabel, {'YA','OA'}, horizontalBar, ...
                [], linkYs, 'subID');
    
    if saveResAndFigure
        set(gcf,'renderer','painters')
        curResDir = [resDir 'R2' filesep 'anova2wayMixedStylePlot' filesep];
        if ~isfolder(curResDir), mkdir(curResDir); end
        saveas(fig, [curResDir 'rawdata_R2'])
        delete(findall(gcf, 'Type', 'Legend'));
        saveas(fig,[curResDir 'rawdata_R2'], 'png')
        saveas(fig,[curResDir 'rawdata_R2'], 'epsc')
    end
    
    %plot the low VIF data
    lowvif_x1react = readtable([resDir 'coef_lowvif_x1react' ...
        filesep 'ResultGeneratedData' filesep ...
        sprintf('Data_%s_%d_%dStrides_coef_lowvif_x1react%s.csv', condToGet, startStride, endStride, dataNameSuffix)]);
    lowvif_x2context = readtable([resDir 'coef_lowvif_x2context' ...
        filesep 'ResultGeneratedData' filesep ...
        sprintf('Data_%s_%d_%dStrides_coef_lowvif_x2context%s.csv', condToGet, startStride, endStride, dataNameSuffix)]);
    
    %sanity check just to be super sure,
    msCols = ismember(lowvif_x1react.Properties.VariableNames,msNames);
    if ~isequal(isnan(lowvif_x1react{:,msCols}),isnan(lowvif_x2context{:,msCols}))
        error('The low VIF beta for x1 and x2 have different non-nan elements, they should be the same nans because those are missing data that will not be used for level 2 model.')
    end
    
    R2_lowvif = R2;
    nanLoc = isnan(lowvif_x1react{:,msCols});
    R2_lowvif_dataCol = R2_lowvif{:,msCols};
    R2_lowvif_dataCol(nanLoc) = nan;
    R2_lowvif{:,msCols} = R2_lowvif_dataCol;
    fig = emgAnalysis.aiUtils.plotMusclePerLegSummary('R2_lowvif', numel(msNames) / 2, ...
                R2_lowvif, [], [], [], [], [], [], [], [], ...
                msNames, esThresh, esThreshLbl, esLabel, {'YA','OA'}, horizontalBar, ...
                dataNameSuffix, linkYs, 'subID');
    
    if saveResAndFigure
        %save the data too
        curResDir = [resDir 'R2_lowvif' filesep 'anova2wayMixedStylePlot' filesep];
        if ~isfolder(curResDir), mkdir(curResDir); end
        if ~isfolder([resDir 'R2_lowvif' filesep 'ResultGeneratedData']), mkdir([resDir 'R2_lowvif' filesep 'ResultGeneratedData']); end
        writetable(R2_lowvif,[resDir 'R2_lowvif' filesep 'ResultGeneratedData' filesep ...
            sprintf('Data_%s_%d_%dStrides_R2_lowvif%s.csv', condToGet, startStride, endStride, dataNameSuffix)])
        set(gcf,'renderer','painters')
        saveas(fig,[curResDir 'rawdata_R2_lowvif'])
        delete(findall(gcf, 'Type', 'Legend'));
        saveas(fig,[curResDir 'rawdata_R2_lowvif'], 'png')
        saveas(fig,[curResDir 'rawdata_R2_lowvif'], 'epsc')
    end
end

%%
diary off
