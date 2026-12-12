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
        emgAnalysis.loadDataStartLog(true, 'findNumSampleNanCause', ...
        saveResAndFigure, condToGet, startStride, endStride, loadRegData, ...
        normMtd, badMsRemoveMethod, biasRmCond, loadBadMsRemovedData, rmvBadStrides);
else
    clearvars -except saveResAndFigure OAIds YAIds dataPath dataOA dataYA resDirRmdBiasRoot startStride endStride condToGet loadRegData normMtd badMsRemoveMethod biasRmCond loadBadMsRemovedData rmvBadStrides
    %if dataOA exists, assume the correct data is loaded (run this right after createRegBeta)
    %don't load again for speed.
    %don't take any output variables since they were set, skip them and
    %only get the resDir, calling the function to just start the log.
    [~, ~,~, ~, ~, resDirRmdBiasRoot, resDirBiasedRoot, biasRmCond, normMtd] = ...
        emgAnalysis.loadDataStartLog(false, 'findNumSampleNanCause',...
        saveResAndFigure, condToGet, startStride, endStride, loadRegData, ...
        normMtd, badMsRemoveMethod, biasRmCond, loadBadMsRemovedData, rmvBadStrides);
end

%% Step1. Identify how many is not good due to high VIF or VIF nan (results from data not available, which we will use as a proxy for bad recordings)
paramByMsBase = ([strcat('Normf',emgAnalysis.emgConsts.yaMuscleOrder(end:-1:1)) ,...
    strcat('Norms',emgAnalysis.emgConsts.yaMuscleOrder(end:-1:1))]);
msNames = strrep(paramByMsBase,'Norm',''); %include f and s, in the same order
visits = emgAnalysis.emgConsts.visitNameFormatted([1,3]);
for unbiasData = 1 %only do unbiased data
    if unbiasData
        if ~strcmpi(emgAnalysis.emgConsts.rmBiasNone,biasRmCond)
            vifParamByMs = strcat(paramByMsBase, '_s_VIF','_unbiasedBy', biasRmCond);
            reactParamByMs = strcat(paramByMsBase, '_s_coef_all_x1react','_unbiasedBy', biasRmCond);
            contextParamByMs = strcat(paramByMsBase, '_s_coef_all_x2context','_unbiasedBy', biasRmCond);
            resDir = [resDirRmdBiasRoot filesep 'sampleSize' filesep];
            refDataPath = [resDirRmdBiasRoot filesep 'regbeta' filesep 'coef_lowvif_x1react' ...
                filesep 'ResultGeneratedData' filesep ...
                'anova2wayMixedResult_coef_lowvif_x1react_Unbiased_fullPrecision.csv'];
            refDataPathContext = [resDirRmdBiasRoot filesep 'regbeta' filesep 'coef_lowvif_x2context' ...
                filesep 'ResultGeneratedData' filesep ...
                'anova2wayMixedResult_coef_lowvif_x2context_Unbiased_fullPrecision.csv'];

            dataNameSuffix = ['_unbiasedBy' biasRmCond];
        else
            continue; %no unbiased condition provided, skip
        end
    else
        vifParamByMs = strcat(paramByMsBase, '_s_VIF');
        reactParamByMs = strcat(paramByMsBase, '_s_coef_lowvif_x1react');
        contextParamByMs = strcat(paramByMsBase, '_s_coef_lowvif_x2context');
        resDir = [resDirBiasedRoot filesep 'sampleSize' filesep];
        refDataPath = [resDirBiasedRoot filesep 'regbeta' filesep 'coef_lowvif_x1react' ...
                filesep 'ResultGeneratedData' filesep ...
                'anova2wayMixedResult_coef_lowvif_x1react_Unbiased_fullPrecision.csv'];
        refDataPathContext = [resDirBiasedRoot filesep 'regbeta' filesep 'coef_lowvif_x2context' ...
                filesep 'ResultGeneratedData' filesep ...
                'anova2wayMixedResult_coef_lowvif_x2context_Unbiased_fullPrecision.csv'];
        
        dataNameSuffix = '';
    end

    %Step1.2. As a reference, first find how many samples are used in the stage 2
    %model fitting. The total removed due to bad recording or high VIF
    %should account for total missing in the sample not used for stage 2
    %model fitting.
    refData = readtable(refDataPath);
    refData = refData{:,{'N_YA_Pre_','N_YA_Post_','N_OA_Pre_','N_OA_Post_'}}';
    refDataContext = readtable(refDataPathContext);
    refDataContext = refDataContext{:,{'N_YA_Pre_','N_YA_Post_','N_OA_Pre_','N_OA_Post_'}}';
    if isequal(refDataContext, refData)
        fprintf('\nSanity check pass: sample size retained in x1react and x2 context are the same.')
    else
        error('Sanity check FAILED: sample size retained in x1react and x2 context are NOT the same.')
    end
    preRemovedRef = [20 - refData(1,:);21 - refData(3,:)];
    postRemovedRef = [20 - refData(2,:); 21 - refData(4,:)];
    preRemovedRef = array2table(preRemovedRef,'VariableNames',msNames,'RowNames',emgAnalysis.emgConsts.groupNameFormatted);
    postRemovedRef = array2table(postRemovedRef,'VariableNames',msNames,'RowNames',emgAnalysis.emgConsts.groupNameFormatted);

    if isequal(preRemovedRef, postRemovedRef)
        fprintf(['\nSanity check pass: sample size retained in pre and post are the same, ' ...
            'this is expected because the regressors come from visit1, and visit3, with any missing, ' ...
            'the whole regression could not be run.'])
    else
        error(['Sanity check FAILED: sample size retained in pre and post are NOT the same.' ...
            'This should not happen. Check your raw data.'])
    end

    %Step 1.3. Now isolate the total missing into: 1) removed bc of high
    %VIF, 2) missing data, which could result from: data could not be processed, data
    %loss of a leg due to experimental error, or bad muscle identified and removed post hoc;
    %for now, group them all into 1 category: nan VIF, and report them all 
    %as bad recordings in the supplementary table.
    highVIFCount = zeros(2,numel(paramByMsBase)); %group x muscles
    %we will treat nanVIF as data was removed due to poor recording
    %(data could be removed bc the 
    nanVIFCount = zeros(2,numel(paramByMsBase)); %group x muscles
    otherNanCount = zeros(2,2,numel(paramByMsBase)); %group x visit x muscles
    
    for gp = 1:numel(emgAnalysis.emgConsts.groupNameFormatted)
        for v = 1:numel(visits)
            curGrp = eval(['data' emgAnalysis.emgConsts.groupNameFormatted{gp} '.' visits{v}]);
            for s = 1:numel(curGrp.adaptData)
                if v == 1 %do VIF for pre only because pre and post are the same
                    curData = curGrp.adaptData{s}.getParamInCond(vifParamByMs,condToGet);
                    if isempty(curData) %parameter not found, leave the data as nan
                        warning(['Adapt data %s found but parameters %s does not exist. ' ...
                            'Skipping (leave data table rows as nan) ......'], ...
                            curAdapt.subData.ID, strjoin(byMsParams));
                        continue;
                    end
                    highVIFCount(gp,:) = highVIFCount(gp,:) + double(curData(1,:) > emgAnalysis.emgConsts.vif_threshold);
                    nanVIFCount(gp,:) = nanVIFCount(gp,:) + double(isnan(curData(1,:)));
                end
                curData = curGrp.adaptData{s}.getParamInCond(reactParamByMs,condToGet);
                %add 2 row vectors
                otherNanCount(gp,v,:) = squeeze(otherNanCount(gp,v,:))' + double(isnan(mean(curData(startStride:endStride,:),'omitnan')));
            end
        end
    end

    highVIFCount = array2table(highVIFCount,'RowNames',emgAnalysis.emgConsts.groupNameFormatted,...
        'VariableNames',msNames);
    nanVIFCount = array2table(nanVIFCount,'RowNames',emgAnalysis.emgConsts.groupNameFormatted,...
        'VariableNames',msNames);
    
    %Step 1.4. Verify that the total missed from VIF high or nan matches
    %the total removed from fitting in stage 2 model
    totalRmvd = highVIFCount + nanVIFCount;
    if isequal(totalRmvd, preRemovedRef)
        fprintf('\n Success: Nan and high VIF add up to the pre or post total removed in the x1react data.\n')
    else
        error('Mismatch between nan and high VIF vs pre/post total removed in x1react data.')
    end

    if saveResAndFigure
        if ~isfolder(resDir), mkdir(resDir); end
        writetable(highVIFCount, [resDir 'highVIFSubNum' dataNameSuffix '.csv'],'WriteRowNames',true)
        writetable(nanVIFCount, [resDir 'nanVIFSubNum' dataNameSuffix '.csv'],'WriteRowNames',true)
        writetable(totalRmvd, [resDir 'totalRmvSubNum' dataNameSuffix '.csv'],'WriteRowNames',true)
        if emgAnalysis.io.paperOnly() %figureMode 'paper': also copy Table S4 to <outputRoot>/TableS4/
            for fn = {'highVIFSubNum','nanVIFSubNum','totalRmvSubNum'}
                copyfile([resDir fn{1} dataNameSuffix '.csv'], emgAnalysis.io.paperDir('TableS4'));
            end
        end
    end
end

 %% Check a specific example
% relevantEps= [ep{v}(strcmp(ep{v}.Properties.ObsNames,'EarlyChangeAdapt_{6-30}'),:)];
% relevantEps(2,:) = [ep{v}(strcmp(ep{v}.Properties.ObsNames,'Adaptation_{SS}'),:)];
% tempData = dataOA.Pre.adaptData{7}.getPrefixedEpochData(normEMGPrefix,relevantEps,true);
% Np=size(labels,1);
% %now change dataE to 12x20x1x20 = intervals x muscles x epoch x subjects
% tempData=reshape(tempData,Np,length(normEMGPrefix),size(tempData,2),size(tempData,3));
% %flip around interval to align all at HS of that side, by default
% %everything is lined up to slow HS so the fast side trace will look
% %odd.
% tempData(:,fastIdx,:,:)=fftshift(tempData(:,fastIdx,:,:),1); 
% noData = any(all(isnan(tempData),1),3);
% 
% relevantEps= [ep{v}(strcmp(ep{v}.Properties.ObsNames,'EarlyChangeAdapt_{6-30}'),:)];
% relevantEps(2,:) = [ep{v}(strcmp(ep{v}.Properties.ObsNames,'Adaptation_{SS}'),:)];
% tempData = dataOA.Post.adaptData{7}.getPrefixedEpochData(normEMGPrefix,relevantEps,true);
% Np=size(labels,1);
% %now change dataE to 12x20x1x20 = intervals x muscles x epoch x subjects
% tempData=reshape(tempData,Np,length(normEMGPrefix),size(tempData,2),size(tempData,3));
% %flip around interval to align all at HS of that side, by default
% %everything is lined up to slow HS so the fast side trace will look
% %odd.
% tempData(:,fastIdx,:,:)=fftshift(tempData(:,fastIdx,:,:),1); 
% 
% 
% vifdata= dataOA.Pre.adaptData{7}.getParamInCond(vifParamByMs,condToGet);
% highvifdata = vifdata(1,:) > emgAnalysis.emgConsts.vif_threshold
% nanvif = isnan(vifdata(1,:))
% 
% nanInBeta = dataOA.Pre.adaptData{7}.getParamInCond(reactParamByMs,condToGet);
% nanInBeta = nanmean(nanInBeta(startStride:endStride,:))

%%
diary off