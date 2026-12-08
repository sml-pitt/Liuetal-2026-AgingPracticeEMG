% Determine how * check how much data in both old and young during the 6-30 strides
% that are already at SS, so we can add in the limitation, that we have the caveat 
% that we might have missed some transient behavior in that some xx% of data is 
% already in 1SD of SS. 
% Option1 (implemented): Compute 6-30 mean per person and check how many 
% participants’ data is within 1SD of SS per session, do this for OA, YA with pre and post. 
% Option2 - statistical test based instead of strict value cut-off. 
% Use existing data to see how much data I have that have sig different early vs late (evidence of adaptation). 

%% Step 0. Load data + set up logs
close all; clc; 
saveResAndFigure     = true;
loadRegData = true;
normMtd  = emgAnalysis.emgNormMethod.TMFast;
badMsRemoveMethod    = emgAnalysis.rmOutlierMtd.threeSD;
biasRmCond            = emgAnalysis.emgConsts.rmBiasTMBase;
loadBadMsRemovedData = true;
rmvBadStrides = false;
startStride = emgAnalysis.emgConsts.startStride;
endStride = emgAnalysis.emgConsts.endStride;
condToGet = emgAnalysis.emgConsts.condition_adaptation;

if ~exist('dataOA','var')  %assume no variable defined, start from scartch define them
    clearvars -except saveResAndFigure loadRegData normMtd badMsRemoveMethod biasRmCond loadBadMsRemovedData rmvBadStrides condToGet startStride endStride
    [OAIds, YAIds,dataPath, dataOA, dataYA, resDirRmdBiasRoot, resDirBiasedRoot, biasRmCond] = ...
        emgAnalysis.loadDataStartLog(true, 'calcPercentPreYInPostSS-', ...
        saveResAndFigure, [],[],[], loadRegData, ...
        normMtd, badMsRemoveMethod, biasRmCond, loadBadMsRemovedData, rmvBadStrides);
else
    clearvars -except saveResAndFigure OAIds YAIds dataPath dataOA dataYA resDirRmdBiasRoot loadRegData normMtd badMsRemoveMethod biasRmCond loadBadMsRemovedData rmvBadStrides condToGet startStride endStride
    %if dataOA exists, assume the correct data is loaded (run this right after createRegBeta)
    %don't load again for speed.
    %don't take any output variables since they were set, skip them and
    %only get the resDir, calling the function to just start the log.
    [~, ~,~, ~, ~, resDirRmdBiasRoot, resDirBiasedRoot, biasRmCond] = ...
        emgAnalysis.loadDataStartLog(false, 'calcPercentPreYInPostSS-',...
        saveResAndFigure, [],[],[], loadRegData, ...
        normMtd, badMsRemoveMethod, biasRmCond, loadBadMsRemovedData, rmvBadStrides);
end

%% Step1. Check how many data points of Y is already in SS (as defined by contextual)
% Find % sample where the mean Y (beta) is already within [SS+-1SD]
%Ref: Learning the spatial features of a locomotor task is slowed after stroke
% 1) Christine M. Tyrell, Erin Helm, and Darcy S. Reisman
% Journal of Neurophysiology 2014 112:2, 480-489 10.1152/jn.00486.2013 (SS
% = last 30 strides of adaptation and rate = 4 out of 5 bins within +-1SD
% of SS)
% 2) which cited 1: Thompson ED, Reisman DS. Split-Belt Adaptation and Savings in People With Parkinson Disease. J Neurol Phys Ther. 2022 Oct 1;46(4):293-301. doi: 10.1097/NPT.0000000000000411. Epub 2022 Aug 17. PMID: 35980730; PMCID: PMC9529810.
%Modify to define plateau = SS window (last 40 preceding the last 5 and
%looked for stride to reach +-1IQR of SS)
% Another reference: Reisman 2022.
% One paper defined stride to SS as reaching +-1IQR of SS, another defined
% it as +-1SD of SS. Will try both here.
genericDataName = 'regbeta';
%focus on x1react only, if earlyPre is already recruiting contextual like
%the post-visit SS, that's ok? 
suffix = {'coef_lowvif_x1react'}; %,'coef_lowvif_x2context'};
paramByMsBase = ([strcat('Normf',emgAnalysis.emgConsts.yaMuscleOrder(end:-1:1)) ,...
    strcat('Norms',emgAnalysis.emgConsts.yaMuscleOrder(end:-1:1))]);
msNames = strrep(paramByMsBase,'Norm',''); %include f and s, in the same order

[ep, ~, ~,~,~,~, ~] = ...
    emgAnalysis.emgRegressionHelper.getEpochs(emgAnalysis.emgConsts.studyIDYA, ...
    emgAnalysis.emgConsts.visitNumYA);
preYData = ep{1}(strcmp(ep{1}.Properties.ObsNames,'EarlyChangeAdapt_{6-30}'),:);
contextEp = ep{3}(strcmp(ep{3}.Properties.ObsNames,'Adaptation_{SS}'),:);

%suffix (react, context) x groups, each cell is a sub x muscle boolean
%array of when a sub (row) and muscle (column)'s data in pre early adapt (Y) in the IQR of SS or SD of
%SS.
preYInIQR = cell(numel(suffix),numel(emgAnalysis.emgConsts.groupNameFormatted));
preYInSD = cell(numel(suffix),numel(emgAnalysis.emgConsts.groupNameFormatted));

for unbiasData = 1%0:1 %first do biased, then unbiased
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

        for gp = 1:numel(emgAnalysis.emgConsts.groupNameFormatted)
            curGrp = eval(['data' emgAnalysis.emgConsts.groupNameFormatted{gp} '.' , ...
                emgAnalysis.emgConsts.visitNameFormatted{1}]);
            postGrp = eval(['data' emgAnalysis.emgConsts.groupNameFormatted{gp} '.' , ...
                emgAnalysis.emgConsts.visitNameFormatted{3}]);
            
            preYInIQR{sfi,gp} = nan(numel(curGrp.adaptData), numel(msNames));
            preYInSD{sfi,gp} = nan(numel(curGrp.adaptData), numel(msNames));
            for s = 1:numel(curGrp.adaptData)
                dataY = curGrp.adaptData{s}.getParamInCond(paramByMs,condToGet);
                dataY = mean(dataY(startStride:endStride,:),1,'omitnan');
                postIdx = startsWith(postGrp.ID, curGrp.adaptData{s}.subData.ID(1:end-3)); %get rid of the last 3 charcters (V0xx)
                dataSS = postGrp.adaptData{postIdx}.getParamInCond(paramByMs,condToGet);
                dataSS = dataSS(end-44:end-5,:);
                dataSS_mean = mean(dataSS,1,'omitnan');
                dataSS_sd = std(dataSS,1,'omitnan');
                dataSS_iqr = iqr(dataSS,1);

                %find data in IQR or SS (inclusive)
                preYInIQR{sfi,gp}(s,:) = (dataY >= dataSS_mean - dataSS_iqr & dataY <= dataSS_mean + dataSS_iqr);
                preYInSD{sfi,gp}(s,:) = (dataY >= dataSS_mean - dataSS_sd & dataY <= dataSS_mean + dataSS_sd);
            end
            fprintf(['%s Percent participants with pre early adapt (Y) in ' ...
                '1IQR of SS (last 40 preceeding last5 of post-visit adaptation):\n'], ...
                emgAnalysis.emgConsts.groupNameFormatted{gp})
            sum(preYInIQR{sfi,gp},1)./size(preYInIQR{sfi,gp},1)
        end
    end
end

%% Now summarize the data in percent
close all; clc
%get % per muscle per age group: 2 method (SD or IQR) x 2 type of regressors x 2 grp x 20 muscles
percGrpMsc = nan(2, numel(emgAnalysis.emgConsts.groupNameFormatted), numel(suffix), numel(msNames)); 
%then get % total across all muscles per age group (2 method (SD or IQR) x 1 number per regressor and per age group)
percGrpCombMsc = nan(2, numel(emgAnalysis.emgConsts.groupNameFormatted),numel(suffix)); %2 method (SD or IQR) x 2 grp x 1
%then get % total across all muscles and age group (2 method (SD or IQR) x 1 number per regressor)
percOverall = nan(2, numel(suffix), 1);
for method = 1:2
    if method == 1
        curData = preYInIQR;
        mtdStr = 'IQR';
    else
        curData = preYInSD;
        mtdStr = 'SD';
    end
    for sfi = 1:numel(suffix)
        preYInSSAllGrps = 0; totalSampleAllGrps = 0;
        for gp = 1:numel(emgAnalysis.emgConsts.groupNameFormatted)  
            percGrpMsc(method, gp, sfi, :) = sum(curData{sfi,gp},1)./size(curData{sfi,gp},1);
            percGrpCombMsc(method, gp, sfi) = sum(curData{sfi,gp},'all')./numel(curData{sfi,gp});
            preYInSSAllGrps = preYInSSAllGrps + sum(curData{sfi,gp},'all');
            totalSampleAllGrps = totalSampleAllGrps + numel(curData{sfi,gp});
        end
        percOverall(method, sfi) = preYInSSAllGrps/totalSampleAllGrps;
    end
    fprintf(['Total pre-visit %s percent of data within %s of post-visit SS ' ...
        '(beta averaged over last 40 preceeding last 5 strides) averaged beta across both age groups: %.2f\n'], ...
        suffix{sfi}, mtdStr, percOverall(method, sfi));
    fprintf(['Total pre-visit %s percent of data %s within %s of SS ' ...
        '(beta averaged over last 40 preceeding last 5 strides) in %s: %.2f, in %s: %.2f\n'], ...
        suffix{sfi}, mtdStr,  ...
        emgAnalysis.emgConsts.groupNameFormatted{1}, percGrpCombMsc(method,1,sfi), ...
        emgAnalysis.emgConsts.groupNameFormatted{2}, percGrpCombMsc(method,2,sfi));
end

[nMethod, nGp, nSfi, nMuscle] = size(percGrpMsc);   % original dims: (method, gp, sfi, muscle)
% permute so rows = (method, sfi) and cols = (gp, muscle)
percGrpMsc_flat = reshape(permute(percGrpMsc, [2 3 1 4]), nSfi*nMethod*nGp, nMuscle);
fprintf('By muscle\n');
percGrpMsc_flat = array2table(percGrpMsc_flat,'VariableNames',msNames);
[G, R, M] = ndgrid(1:nGp, 1:nSfi, 1:nMethod);   % G fastest, M slowest
mtdsStr = {'IQR','SD'};
percGrpMsc_flat.method = reshape(mtdsStr(M(:)),[],1);
percGrpMsc_flat.regressor = reshape(suffix(R(:)),[],1);
percGrpMsc_flat.group = reshape(emgAnalysis.emgConsts.groupNameFormatted(G(:)),[],1);

percGrpMsc_flat = movevars(percGrpMsc_flat,{'method','regressor','group'},'Before',msNames{1})

%%
diary off
