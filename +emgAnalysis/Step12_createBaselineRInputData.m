% This script simply extracts data to write in R input style as a control to see if the
%effects we observe is specific to the adaptation window of interests.
%will extract last 40 excluding last 5 strides' baseline data during TMFast
%and TMSlow for fast and slow leg respecitvely after removing baseline
%for EMG norm and regression betas (react and context) for pre and post visit.
%See also: createNormDataTable.m,  createRegBetaTable.m

%% Step 0. Load data + set up logs
close all; clc; 
saveResAndFigure = emgAnalysis.io.runConfig().saveFigures; %was hard-coded true; set in main_reproducePaper or emgAnalysis.io.runConfig
loadRegData = true;
normMtd  = emgAnalysis.emgNormMethod.TMFast;
badMsRemoveMethod    = emgAnalysis.rmOutlierMtd.threeSD;
biasRmCond            = emgAnalysis.emgConsts.rmBiasTMBase;
loadBadMsRemovedData = true;
rmvBadStrides = false;

if ~exist('dataOA','var')  %assume no variable defined, start from scartch define them
    clearvars -except saveResAndFigure startStride endStride loadRegData normMtd badMsRemoveMethod biasRmCond loadBadMsRemovedData rmvBadStrides
    [OAIds, YAIds,dataPath, dataOA, dataYA, resDirRmdBiasRoot, resDirBiasedRoot, biasRmCond, normMtd] = ...
        emgAnalysis.loadDataStartLog(true, 'create-anovaRtable-for-baseline-null-distribution', ...
        saveResAndFigure,[],[],[],loadRegData, ...
        normMtd, badMsRemoveMethod, biasRmCond, loadBadMsRemovedData, rmvBadStrides);
else
    clearvars -except saveResAndFigure OAIds YAIds dataPath dataOA dataYA resDirRmdBiasRoot startStride endStride loadRegData normMtd badMsRemoveMethod biasRmCond loadBadMsRemovedData rmvBadStrides
    %if dataOA exists, assume the correct data is loaded (run this right after createRegBeta)
    %don't load again for speed.
    %don't take any output variables since they were set, skip them and
    %only get the resDir, calling the function to just start the log.
    [~, ~,~, ~, ~, resDirRmdBiasRoot, resDirBiasedRoot, biasRmCond, normMtd] = ...
        emgAnalysis.loadDataStartLog(false, 'create-anovaRtable-for-baseline-null-distribution',...
        saveResAndFigure,[],[],[], loadRegData, ...
        normMtd, badMsRemoveMethod, biasRmCond, loadBadMsRemovedData, rmvBadStrides);
end

%set up unbiased data as the orig so that we can return to the biased data
%in the end
dataOAOrig = dataOA; dataYAOrig = dataYA;

%% Step1. Set up common unchanging parameters
%get total of 40 strides: the last 40 excluding the last 5. The negative
%notation is run as end-44:end-5 (inclusive) = 40 strides, where end = last
%element in the array.
startStride = -44;
endStride = -5;

%set up common parameter name prefix and muscle name
%proximal to distal
paramByMsBase = ([strcat('Normf',emgAnalysis.emgConsts.yaMuscleOrder(end:-1:1)) ,...
    strcat('Norms',emgAnalysis.emgConsts.yaMuscleOrder(end:-1:1))]);
msNames = strrep(paramByMsBase,'Norm',''); %include f and s, in the same order

%root of the baseline comparator folders: <root>/NormByTMFast/RefBaseForSensisitivity
%(previously built by splitting the path on 'biased'); the per-condition
%folders below come from emgAnalysis.io.refBaseDir.
resDirRoot = fileparts(fileparts(emgAnalysis.io.refBaseDir(normMtd, [], startStride, endStride)));
%Goal is to save data in format: EMGV4_norm_cos\NormByTMFast\\RefBaseeForSensitivityAnalysis\\anovaDataAndResults_RmBiasTMBase_RefBase-44_-5\'
%or:  EMGV4_norm_cos\NormByTMFast\\RefBaseeForSensitivityAnalysis\\anovaDataAndResults_biasedData_RefBase-44_-5\'
        
%% Step 1. loop over data types to extract data and write to a log
dataTable = {};
dataNames = {'regbeta','emgnorm'}; %overall data name for this type of data, 
condsToGet = {'TMFast','TMSlow','TMBase'}; %get fast and slow - tmbase to compare if adaptation effect is beyond a speed related change

for unbias = 0:1 %main analysis should really only focus on unbiased. (build null for our main outcome = unbiased)
    %first set up save directory, data name suffix to save unbiased data.
    if unbias %bias removed data
        if ~strcmpi(emgAnalysis.emgConsts.rmBiasNone,biasRmCond)
            resDir = emgAnalysis.io.refBaseDir(normMtd, biasRmCond, startStride, endStride);
            paramNameSuffix = ['_unbiasedBy' biasRmCond];
        else
            continue; %want to unbiased, but no unbiased condition provided, skip
        end
    else
        resDir = emgAnalysis.io.refBaseDir(normMtd, [], startStride, endStride);
        paramNameSuffix = '';
    end
    %resDir is in format: ...\NormByTMFast\RefBaseForSensisitivity\anova_RmBiasTMBase_RefBase-44_-5\
    %or:  ...\NormByTMFast\RefBaseForSensisitivity\anova_biasedData_RefBase-44_-5\ 
    if ~isfolder(resDir), mkdir(resDir); end
     
    for dIdx = 1:numel(dataNames)
        dataName = dataNames{dIdx};

        %set data to be equal to orig to start
        dataOA = dataOAOrig; dataYA = dataYAOrig;
        dataNameSuffix = paramNameSuffix; %save the data into matlab_to_r_data_emgnorm_unbiasedByTMBase_bothlegParam.csv format 
        %where dataname = emgnorm, dataNamSuffix = _unbiasedByTMBase
        %set up parameteres by dataName
        if strcmpi(dataName,'regbeta')
            suffix = {'coef_all_x1react','coef_all_x2context',...
                'coef_lowvif_x1react','coef_lowvif_x2context',...
                    'coef_x2only_x2context','cos_y_x2context','R2','R2_x2contextonly',...
                ... % --- new variables (mirror Step11 so the same R pipeline runs on the baseline null) ---
                ... % Step 1.3 covariate. NOTE: VIF depends only on the fixed x1react/x2context
                ... % design, not on y, so it is condition-invariant; baseline VIF equals
                ... % adaptation VIF and the fast/slow merge below is a no-op for it. Extracted
                ... % only so the covariate-adjusted R model can run on the null.
                'R2','R2_x2contextonly','VIF',...
                ... % Step 3 shape on Fisher-z scale (low-VIF then full)
                'z_partial_corr_lowvif_y_x1react','z_partial_corr_lowvif_y_x2context',...
                'z_partial_corr_y_x1react','z_partial_corr_y_x2context',...
                ... % Step 2 decomposition, LOW-VIF sample (beta_total / beta_shape / beta_mag)
                'logAbsCoef_lowvif_x1react','logAbsCoef_lowvif_x2context',...
                'logAbsPartialCorr_lowvif_x1react','logAbsPartialCorr_lowvif_x2context',...
                'logM1_lowvif_x1react','logM1_lowvif_x2context',...
                ... % Step 2 decomposition, FULL sample (exported so the choice can change later)
                'logAbsCoef_x1react','logAbsCoef_x2context',...
                'logAbsPartialCorr_x1react','logAbsPartialCorr_x2context',...
                'logM1_x1react','logM1_x2context'};
            % Same setting as Step6 (runConfig 'exploratoryRegParams', default
            % false): when false the regbeta file has only the main regression
            % parameters. R2_lowvif is needed by "Step 2" below (R2 adaptation vs baseline).
            computeExploratoryRegParams = emgAnalysis.io.exploratoryRegParams();
            if computeExploratoryRegParams
                suffix = [suffix, {'R2_lowvif'}];
            else
                suffix = {'coef_all_x1react','coef_all_x2context',...
                    'coef_lowvif_x1react','coef_lowvif_x2context','R2','R2_lowvif','VIF'};
            end
            %only need to focus on low vif only and x2only bc the all was used for sensitivity analysis only
            %here only need to build null for the main variables of interests
            %which is lowvif only.
            %but for the R code to run with no issue, extract all cases so
            %thatfull R code can run for the all cases too though the
            %specificity result wont' be looked at.
            %Same rationale extends to the new variables: low-VIF log/z columns
            %are the ones of interest, full-sample copies are extracted only so
            %the full R code runs on the null too.
            %The fast/slow leg merge below (fast leg from TMFast, slow leg from
            %TMSlow) is applied per column, so the per-cell decomposition identity
            %log|coef| = log|partial_corr| + log M1 is preserved for the merged
            %null (each merged cell still comes from a single condition's fit).
            bothLegParam = [];
            bothLegNormParamDisplayName = [];
            consoleDpStr = 'REGRESSION COEFFICIENTS (Y~REACT+CONTEXTUAL+INTERCEPT) and X2only model (Y~Context+1) and cos(Y,context)';
        elseif strcmpi(dataName,'emgnorm')
            suffix = {'L2normPercentUnit'};
            bothLegParam = 'BothLegEMGL2normPercentUnitAvg';
            bothLegNormParamDisplayName = 'avgNormBothLegs';
            consoleDpStr = '||EMG||';
            if unbias %first remove bias from the data
                %remove the bias in the data first.
                [dataOA, baseValsOA] = emgAnalysis.emgRegressionHelper.removeBiasInGroupData(dataOAOrig, biasRmCond); 
                [dataYA, baseValsYA] = emgAnalysis.emgRegressionHelper.removeBiasInGroupData(dataYAOrig, biasRmCond);
                paramNameSuffix = ''; %use the same data name just with bias removed from all data (removing a constant value bias)
            end
        end
    
        fprintf('\n==========================================================\n');
        fprintf('  GET Rinput data to run sensitivity ANOVA for\n: %s\n',consoleDpStr);
        fprintf('==========================================================\n');
        
        % Call the function to set up the data table save it, and save the R data table
        for sfi = 1:numel(suffix)
            paramByMs = strcat(paramByMsBase, '_s_',suffix{sfi},paramNameSuffix);
            curResDir = [resDir filesep dataName filesep];

            if strcmpi(dataName,'regbeta') %reg save results into a separate sub folders bc have too many types of results
                curResDir = [curResDir filesep suffix{sfi} filesep];
                fileSaveDataName = [suffix{sfi} dataNameSuffix];
            else %others just save to the current datatype's folder, 
                % e.g.:
                % ...\NormByTMFast\\RefBaseForSensi\\anovaDataAndResults_biasedData_RefBase-44_-5\emgnorm\
                
                %save file as matlab_to_r_data_emgnorm_unbiasedByTMBase_bothlegParam.csv format 
                %where dataname = emgnorm, dataNamSuffix = _unbiasedByTMBase
                fileSaveDataName = [dataName dataNameSuffix];
            end
            resDataDir = [curResDir 'ResultGeneratedData' filesep]; %save the matlab data
            rDataDir = [resDataDir filesep 'RInput' filesep]; %save the r data
            if ~isfolder(curResDir), mkdir(curResDir); end
            if ~isfolder(resDataDir), mkdir(resDataDir); end
            if ~isfolder(rDataDir), mkdir(rDataDir); end
        
            %pass [] for groupDataName, not plot both leg. write data in mat format
            %for use later and also write for R, save the data as
            %coef_all_x1react_matlatb_to_r.csv
            
            %Get data for both TMFast and TMSlow especially for unbiased so
            %that we have 
            for cidx = 1:numel(condsToGet)
                dataTable{unbias+1,dIdx,cidx} = emgAnalysis.writeEarlyChangeDataTable(dataOA, dataYA, ...
                    paramByMs, bothLegParam, msNames, bothLegNormParamDisplayName, ...
                    fileSaveDataName, resDataDir, rDataDir,condsToGet{cidx},startStride,endStride);
            end

            %Create a merged table with fast leg from TMFast and slow leg from TMSlow with bias removed from TMMid
            %this will be our unbiased null distribution (to compare if any
            %adaptaion effect is beyond the speed - baseline spped
            %response)
            %for biased will do TMFast for fast leg and TMSlow for slow leg
            %without bias removal
            fastIdx = startsWith(paramByMs,'Normf');
            fastCondIdx = ismember(condsToGet,'TMFast');
            mergeTable = dataTable{unbias+1,dIdx,fastCondIdx}; %start with the fast.
            %now find the slow column from the slow table data and
            %insert into fast.
            slowCondIdx = ismember(condsToGet,'TMSlow');
            slowTable = dataTable{unbias+1,dIdx,slowCondIdx};
            slowCols = ismember(mergeTable.Properties.VariableNames,msNames) & ...
                startsWith(mergeTable.Properties.VariableNames,'s');
            mergeTable(:,slowCols) = slowTable(:,slowCols);
            
            %% TODO for the allMs if present, also mix match the vector with
            %half from fast-mid, the other half from slow - mid, this
            %was not possible. because the subtraction was done after
            %the norm was computed, and the norm has to be computed
            %either on the per muscle vector, or the whole leg vector.
            %even if we compute on a whole leg vector that's composed of
            %TMfast for fast leg and TMSlow for slow leg, we can only
            %subtract 1 baseline from this new norm value and it's
            %unclear which one to subtract.
            %Therefore decide to do EMGnorm Ada- TMBase vs TMBase -
            %TMBase
            %for reg beta, do Ada-TMbase vs TMBase-TMBase as one
            %option, then another option (additional specificity:
            %Ada-TMBase vs [fast-TMBase, slow-TMBase] because the reg
            %beta parameters are always computed per muscle.
            % if ~isempty(bothLegParam)
            %     bothMixLeg = nan(height(mergeTable),1);
            %     for i = 1:height(mergeTable)
            %         sub = char(mergeTable.subID(i));
            %         vis = char(mergeTable.visit(i));
            %         grp = char(mergeTable.group(i));
            %         curgrp = eval(['data' grp '.' vis]);
            %         subIdx = startsWith(curgrp.ID, sub);
            %         curSub = curgrp.adaptData{subIdx};
            %         %recompute the both leg norm using the raw data
            %         %(biased) but mix fast and slow leg
            %         lblIdx = ismember(curSub.data.labels,bothLegParam);
            %         curbase = eval(['baseVals' grp '.' vis '{subIdx}(2,lblIdx)']); %row = type TM
            %         bothMixLeg(i) = sqrt(sum(slowTable{i,7:end-1}.^2))./20 - curbase;
            %     end
            %     mergeTable(:,bothLegNormParamDisplayName) = bothMixLeg;
            % end
            %% remove the both leg param bc the bias removal for
            % allmuslces have to be slow or fast only.
            mergeTable = removevars(mergeTable,bothLegNormParamDisplayName); %remove both leg param
            %save the table for use later to display the data 
            dataTableBackup = dataTable;
            dataTable = mergeTable;
            %informat: Data_Adaptation_RefBaseByLegSpeed_6_10Strides_emgnorm_unbiasedByTMBase
            writetable(dataTable, sprintf('%s%sData_%s_%d_%dStrides_%s.csv',resDataDir, ...
                filesep, 'RefBaseByLegSpeed', startStride,endStride, fileSaveDataName))
            save(sprintf('%s%sData_%s_%d_%dStrides_%s.mat',resDataDir, ...
                filesep, 'RefBaseByLegSpeed', startStride,endStride, fileSaveDataName),'dataTable')

            %R input data formatting.
            dataTable = removevars(dataTable,{'group', 'visit','subIdx'});
            dataTable = renamevars(dataTable,{'groupIdx','visitIdx'},{'group', 'visit'});
            %save the table for R
            writetable(dataTable,[rDataDir 'matlab_to_r_data_' 'RefBaseByLegSpeed' '_' fileSaveDataName '_byMs.csv']);
            fprintf('\nMerged data table has been written to the R output folder:\n %s', rDataDir);

            %return the datatble variable to original
            dataTable = dataTableBackup;
            clear dataTableBackup mergetable slowTable slowCols   
        end
    end
end
%return data to original incase files are run immediately after this
dataOA = dataOAOrig; dataYA = dataYAOrig;

%% Step 2 Compare R2 in adaptation vs baseline: for all ms all person, R2 during adaptation should be higher than baseline,

% Result: found out even at TMBase which was used for bias removal 
% (end of TMBase - TMBase should be close to 0),
% we are still fitting some values (R2 is not 0 and the betas were not 0
% either).

%define parameters that are not changed
f = {}; %store all figures
grpLabels = emgAnalysis.emgConsts.groupNameFormatted;
visitLabels = emgAnalysis.emgConsts.visitNameFormatted([1,3]); %use pre and post only

close all; clc
adaCondName = emgAnalysis.emgConsts.condition_adaptation;
adaStartStride = emgAnalysis.emgConsts.startStride;
adaEndStride = emgAnalysis.emgConsts.endStride;
suffix = {'R2','R2_lowvif'};
condsToGet = {'TMBase'};  
figIdx = 1;
for sfi = 1:numel(suffix)
    for unbiasData = 0:1 %main analysis should really only focus on unbiasDataed. (build null for our main outcome = unbiased)
        %first set up save directory, data name suffix to save unbiased data.
        if unbias %bias removed data
            if ~strcmpi(emgAnalysis.emgConsts.rmBiasNone,biasRmCond)
                % directory to get baseline data
                baseResDir = emgAnalysis.io.refBaseDir(normMtd, ...
                    biasRmCond, startStride, endStride);
                % directory to get adaptation (key epoch) data
                adaRResDir =  emgAnalysis.emgRegressionHelper.setupResDir(normMtd, ...
                    biasRmCond, adaCondName, adaStartStride, adaEndStride);
                paramNameSuffix = ['_unbiasedBy' biasRmCond];
                paramByMs = strcat(paramByMsBase, '_s_', dataName, suffix{sfi}, paramNameSuffix); 
            else
                continue; %want to unbiased, but no unbiased condition provided, skip
            end
        else
            baseResDir = emgAnalysis.io.refBaseDir(normMtd, [], ...
                startStride, endStride);
            adaRResDir =  emgAnalysis.emgRegressionHelper.setupResDir(normMtd, ...
                    [], adaCondName, adaStartStride, adaEndStride);
            paramNameSuffix = '';
            paramByMs = strcat(paramByMsBase, '_s_', dataName, suffix{sfi}); 
            
        end
        %baseResDir is in format: ...\NormByTMFast\RefBaseForSensisitivity\anova_RmBiasTMBase_RefBase-44_-5\
        baseResDir = [baseResDir 'regbeta' filesep suffix{sfi} filesep]; 
        adaRResDir = [adaRResDir 'regbeta' filesep suffix{sfi} filesep 'ResultGeneratedData' filesep ];
        baseRResDir = [baseResDir 'ResultGeneratedData' filesep];
        
        adaDataTable = load([adaRResDir ...
                sprintf('Data_%s_%d_%dStrides_%s%s.mat', adaCondName, adaStartStride, adaEndStride, suffix{sfi}, paramNameSuffix)]);
        adaDataTable = adaDataTable.dataTable;
        for cIdx = 1:numel(condsToGet)
            condToGet = condsToGet{cIdx};
            %TODO: load the R dataTableBase
            dataTable_base{unbiasData+1,cIdx} = load([baseRResDir ...
                sprintf('Data_%s_%d_%dStrides_%s%s.mat', condToGet, startStride, endStride, suffix{sfi}, paramNameSuffix)]);
            dataTable_base{unbiasData+1,cIdx} = dataTable_base{unbiasData+1,cIdx}.dataTable;
            % 3.3.2 plot bar plot connecting lines per ms contrasting baseline vs adapt
            %TODO/improvement: plot all groups in 1 panel.
            %For now, do 1 figure per group/visit
            for g = 1:numel(grpLabels)
                for v = 1:numel(visitLabels)
                    adaData = adaDataTable(adaDataTable.visit == visitLabels{v} & adaDataTable.group == grpLabels{g},:);
                    baseData = dataTable_base{unbiasData+1,cIdx}(dataTable_base{unbiasData+1,cIdx}.visit == visitLabels{v} & dataTable_base{unbiasData+1,cIdx}.group == grpLabels{g},:);
                    f = figure('units','normalized','outerposition',[0 0 1 1]);
                    for m = 1:numel(msNames)
                        %row1 = fast, row2 = slow; always assume msname is f first then slow
                        % barPlotWithIndiv(dataToPlot, subjectIDs, xlabelStrings, ylabelString, titleString, saveResAndFigure, savePath, f, addJitter, MarkerColor,connectLine,performTtest)

                        %input in group (base vs ada) x sub, do false for
                        %saveResAndFigure bc only doing 1 subplot for now.
                        [~,p,stats,statVal,ps_normal,p_vartest] = utils.ttestWtAssumptionCheck.runttest(...
                            [adaData.(msNames{m}),baseData.(msNames{m})]',...
                            true, {'Ada',[ condToGet '(Null)']}, [msNames{m} ' R2'], false, [],...
                            cellstr(adaData.subID), subplot(2,numel(msNames)/2,m,'Parent',f));
                    end

                    figure(f); %bring to focus
                    s = findobj('type','legend'); 
                    delete(s(1:end-1)); %delete all legend except for 1
                    sgtitle(sprintf('%s %s %s Distribution for %s %s Ada vs %s',...
                        dataName, suffix{sfi}, dataNameSuffix, grpLabels{g},visitLabels{v}, condToGet));
                    set(findall(gcf,'-property','FontSize'),'FontSize',10);

                    if saveResAndFigure
                        %todo svae it.
                        set(gcf,'renderer','painters');
                        saveas(f,[baseResDir filesep dataName suffix{sfi} '_AdaptVsBase_' grpLabels{g} '_' visitLabels{v} '_vs' condToGet '_' paramNameSuffix ]);
                        s = findobj('type','legend'); delete(s)
                        saveas(f,[baseResDir filesep dataName suffix{sfi} '_AdaptVsBase_' grpLabels{g} '_' visitLabels{v} '_vs' condToGet '_' paramNameSuffix],'png');
                    end

                    %clean up the plot
                    % Close all except the first, then except firt 2, first 3, etc.
                    % (keep the main figure stored in f)
                    all_figs = findobj(0, 'type', 'figure');
                    delete(setdiff(all_figs, 1:figIdx));
                    figIdx = figIdx + 1; %keep track of figures to keep, will delete all others.
                end
            end
        end
    end
end
%%
diary off
