%% Step0. set up variables and load data
close all; clc

saveResAndFigure = emgAnalysis.io.runConfig().saveFigures; %was hard-coded true; set in main_reproducePaper or emgAnalysis.io.runConfig
normMtd  = emgAnalysis.emgNormMethod.TMFast;
badMsRemoveMethod = emgAnalysis.rmOutlierMtd.threeSD;
%Load data without bias removal.
rawDataBiasRmvCond            = emgAnalysis.emgConsts.rmBiasNone; 
%create data with TMBase removed and save in corresponding directory.
biasRmCond            = emgAnalysis.emgConsts.rmBiasTMBase;
loadBadMsRemovedData = true;
rmvBadStrides = false;
loadRegData = false; %doesn't exist yet.

if ~exist('dataOA','var')  %assume no variable defined, start from scartch define them
    clearvars -except saveResAndFigure removeBias normMtd badMsRemoveMethod biasRmCond loadBadMsRemovedData rmvBadStrides rawDataBiasRmvCond
    [OAIds, YAIds,~, dataOA, dataYA, resDirRmdBiasRoot, resDirBiasedRoot, ~, ~] = ...
        emgAnalysis.loadDataStartLog(true, 'add-reg-beta-data-plottimecourse', ...
        saveResAndFigure, [], [], [], false, normMtd, badMsRemoveMethod, ...
        rawDataBiasRmvCond, loadBadMsRemovedData, rmvBadStrides);
else
    clearvars -except saveResAndFigure OAIds YAIds dataOA dataYA removeBias normMtd badMsRemoveMethod biasRmCond loadBadMsRemovedData rmvBadStrides rawDataBiasRmvCond
    %if dataOA exists, assume the correct data is loaded (run this right after createRegBeta)
    %don't load again for speed.
    %don't take any output variables since they were set, skip them and
    %only get the resDir, calling the function to just start the log.
    [OAIds, YAIds,~, ~, ~, resDirRmdBiasRoot, resDirBiasedRoot, ~, ~] = ...
        emgAnalysis.loadDataStartLog(false, 'add-reg-beta-data-plottimecourse', ...
        saveResAndFigure, [], [], [], false, normMtd, badMsRemoveMethod, ...
        rawDataBiasRmvCond, loadBadMsRemovedData, rmvBadStrides);
end

grpLabels = emgAnalysis.emgConsts.groupNameFormatted;
dataOAOrig = dataOA; dataYAOrig = dataYA;
%create a new directory to save data with bias removed, and use TMBase
resDirRmdBias = emgAnalysis.emgRegressionHelper.setupResDir(normMtd, biasRmCond);

%% Step0.1. Set up logger
fprintf('\n==========================================================\n');
fprintf('  GET REGRESSION COEFFICIENTS (Y~REACT+CONTEXTUAL+INTERCEPT)\n');
fprintf(['  Do so for each stride, append the data into the groupAdaptationData object.\n' ...
    'Write early change epoch data into a table for later, then plot timecourse\n'])
fprintf('==========================================================\n');

%plot timecourse here because we have the groupAdaptationData loaded, later
%the ANOVA can be run with just the data table which is more light weight.
genericDataName = 'regbeta'; %overall data name for this type of data, 

%% Step1. append regression beta parameters (coefficients, R2 VIF), using badms removed data + plot time courses
% first define regression epochs
[ep, lateAdaEp, earlyAdaEp, refEp, OGBaseEp,~, ~] = ...
    emgAnalysis.emgRegressionHelper.getEpochs(emgAnalysis.emgConsts.studyIDYA,...
    emgAnalysis.emgConsts.visitNumYA);
epReact = ep{1}(strcmp(ep{1}.Properties.ObsNames,'Adaptation_{2-5}'),:);
epContext = lateAdaEp{3};
%Exploratory regression parameters (x1-/x2-only fits, F-tests, cosines,
%partial correlations, log decomposition, ...) are not used in the paper.
%Default off: only coef/se/pval (all + lowvif), R2 and VIF are appended.
%Set runConfig field 'exploratoryRegParams' (main_reproducePaper) to true to
%also compute them (needed by the exploratory parts of Step11/Step12 and
%determineX1ReactTimeConstant). Forced false in 'paper' mode / portable layout.
computeExploratoryRegParams = emgAnalysis.io.exploratoryRegParams();
%call the append fcn
tic
[dataYA,vifs_ya] = emgAnalysis.appendRegBetas(dataYA, ...
    emgAnalysis.emgConsts.commonMuscles, epReact, epContext, biasRmCond, computeExploratoryRegParams);
toc
% compute for common muscles only in OA
[dataOA,vifs_oa] = emgAnalysis.appendRegBetas(dataOA, ...
    emgAnalysis.emgConsts.commonMuscles, epReact, epContext, biasRmCond, computeExploratoryRegParams);
toc

% Step1.2. Save data
if saveResAndFigure
    %save to the result root folder (before going into regbeta)
    %it's beneficial to always set a biasRmCond bc the biased parameter
    %will always be computed regardless of biasRmCond was provided.
    if ~strcmpi(emgAnalysis.emgConsts.rmBiasNone,biasRmCond)
        curResDir = resDirRmdBias;
        fileNameTag = ['AndUnbiased_' biasRmCond];
    else
        curResDir = resDirBiasedRoot;
        fileNameTag = '';
        %old save name format
        % save([curResDir 'groupAdaptDataWith' genericDataName '_normedBy_' char(normMtd) '_RmdBadMsBy_' char(badMsRemoveMethod)],'dataOA','dataYA','-v7.3')
        % vifdescp = 'dim1 = (biased), dim2 = subjects, dim3 = muscles';
        % save([curResDir 'stage1VIF_' genericDataName '_normedBy_' char(normMtd) '_RmdBadMsBy_' char(badMsRemoveMethod)],'vifs_ya','vifs_oa','vifdescp','-v7.3')
    end
    if ~isfolder(curResDir), mkdir(curResDir); end % fresh output root (portable): RmBiasTMBase/ may not exist yet
    save([curResDir 'groupAdaptData_normedBy_' char(normMtd) '_RmdBadMsBy_' char(badMsRemoveMethod) '_Biased' fileNameTag ...
            '_' genericDataName],'dataOA','dataYA','-v7.3')
    vifdescp = 'dim1 = (biased, unbiased), dim2 = subjects, dim3 = muscles';
    save([curResDir 'stage1VIF_normedBy_' char(normMtd) '_RmdBadMsBy_' char(badMsRemoveMethod) '_Biased' fileNameTag...
        '_' genericDataName],'vifs_ya','vifs_oa','vifdescp','-v7.3')
end

%% Steps 1.3-4 are quality-control plots (not in the paper): figureMode 'all' only
% They also need the OGPost/TMPost/Practice conditions, which the shipped
% Level 1 file (groupAdaptData_RmdBadMs_threeSD_basedOnNorm.mat) does not keep.
if emgAnalysis.io.paperOnly()
    fprintf('figureMode is ''paper'': regression file saved; skipping the QC plots (Steps 1.3-4) of Step6.\n');
    diary off
    return
end

%% Step 1.3. plot time courses
suffix ={'coef_lowvif_x1react','coef_lowvif_x2context','coef_all_x1react','coef_all_x2context'};
if computeExploratoryRegParams
    suffix = [suffix, {'partial_corr_y_x1react','partial_corr_y_x2context','coef_x2only_x2context'}];
end
%proximal to distal
paramByMsBase = ([strcat('Normf',emgAnalysis.emgConsts.yaMuscleOrder(end:-1:1)) ,...
    strcat('Norms',emgAnalysis.emgConsts.yaMuscleOrder(end:-1:1))]);
msNames = strrep(paramByMsBase,'Norm',''); %include f and s, in the same order

for sfi = 1:numel(suffix)
    for unbiasData = 1%0:1 %first do biased, then unbiased. For now only redo unbiased data
        if unbiasData
            if ~strcmpi(emgAnalysis.emgConsts.rmBiasNone,biasRmCond)
                paramByMs = strcat(paramByMsBase, '_s_',suffix{sfi},'_unbiasedBy', biasRmCond);    
                resDir = [resDirRmdBias filesep genericDataName filesep suffix{sfi} filesep];
                figTitleSuffix = ['normed_' char(normMtd) '_rmv_' char(badMsRemoveMethod) '_unbiasedBy' biasRmCond];
            else
                continue; %no unbiased condition provided, skip
            end
        else
            paramByMs = strcat(paramByMsBase, '_s_',suffix{sfi});
            resDir = [resDirBiasedRoot filesep genericDataName filesep suffix{sfi} filesep];
            figTitleSuffix = ['normed_' char(normMtd) '_rmv_' char(badMsRemoveMethod)];
        end
        
        if ~isfolder(resDir), mkdir(resDir); end
        
        % Step 3 Plot the timecourse for each muscle and for both leg combined, save them
        close all; 
        timecourseDir = [resDir filesep 'timecourse' filesep];
        if saveResAndFigure && ~isfolder(timecourseDir)
            mkdir(timecourseDir)
        end
        emgAnalysis.aiFindBadMuscleHelper.plotParamsAllMsAndByMs(dataOA, dataYA, ...
             paramByMs',[], suffix{sfi}, saveResAndFigure,timecourseDir,...
             figTitleSuffix,msNames);
    end
end

%% Step2. Generate VIF figures
% VIF per group sub panel, within each panel,
% 1st plot overall (all muscles) distribution in a bar, following bars = per muscle, 
% test for groupxsession interaction on VIF to answer if certain group/session systematically have worse VIF.
% printout test results in the console and if signfiicant show it on the
% figure
paramByMsPrefix = ([strcat('Normf',emgAnalysis.emgConsts.yaMuscleOrder(end:-1:1)) ,...
    strcat('Norms',emgAnalysis.emgConsts.yaMuscleOrder(end:-1:1))]);
for unbiasData = 1%0:1 %first biased, then unbiased
    if unbiasData
        if ~strcmpi(emgAnalysis.emgConsts.rmBiasNone,biasRmCond)
            paramByMs = strcat(paramByMsPrefix, '_s_VIF_unbiasedBy', biasRmCond);
            resDir = [resDirRmdBias filesep genericDataName filesep 'VIF' filesep];
            dataNameSuffix = [' unbiasedBy ' biasRmCond];
        else
            continue; %no unbiased condition provided, skip
        end
    else
        paramByMs = strcat(paramByMsPrefix, '_s_VIF');
        resDir = [resDirBiasedRoot filesep genericDataName '_anova_earlyAdapt6_30' filesep 'VIF' filesep];
        dataNameSuffix = '';
    end

    % Step 2.0. First extract data
    close all; 
    dataName = ['regVIF' dataNameSuffix];
    resDataDir = [resDir 'ResultGeneratedData' filesep];
    rDataDir = [resDataDir filesep 'RInput' filesep];
    if ~isfolder(resDataDir), mkdir(resDataDir); end
    if ~isfolder(rDataDir), mkdir(rDataDir); end  
    
    %pass [] for groupDataName, no parameter to write with all Ms. 
    % write data in mat format for use later and also write for R, save the data as
    %regR2_matlatb_to_r.csv. Use default to get data for adaptation 6-10
    [dataTable,~] = emgAnalysis.writeEarlyChangeDataTable(dataOA, dataYA, ...
        paramByMs, [], ...
        msNames, [], dataName, resDataDir, rDataDir);
    
    % Step 2.1. Overall VIF
    %2nd arg: ylabel/dataName, arg6 = sgtitleStr, then last arg = saveFileName
    utils.plotViolinAndBox(reshape(dataTable{:,msNames},[],1),{['VIF' dataNameSuffix]},1,1, {[1,1]}, ...
        ['Overall VIF' dataNameSuffix],saveResAndFigure,...
        resDir, ['VIFOverall_distribution' dataNameSuffix]);
    %TODO: add a reference line.
    
    % Step 2.2. break down OA vs YA per muscle (any systematic bias where VIF is always higher /lower for one group?)
    close all; 
    v = 1; %same VIF across visits.
    visitLabels = emgAnalysis.emgConsts.visitNameFormatted([1,3]);
    grp1Data = dataTable(dataTable.visit == visitLabels{v} & dataTable.group == grpLabels{1},:);
    grp2Data = dataTable(dataTable.visit == visitLabels{v} & dataTable.group == grpLabels{2},:);
    f = figure('units','normalized','outerposition',[0 0 1 1]);
    foutlier = figure('units','normalized','outerposition',[0 0 1 1]);
    for m = 1:numel(msNames)
        %row1 = fast, row2 = slow; always assume msname is f first then slow
        %input in group (base vs ada) x sub, do false for
        %saveResAndFigure bc only doing 1 subplot for now.
        [~,p,stats,statVal,ps_normal,p_vartest] = utils.ttestWtAssumptionCheck.runttest(...
            [grp1Data.(msNames{m}),grp2Data.(msNames{m})]',...
            false, grpLabels, [msNames{m} ' VIF' dataNameSuffix], false, [],...
            [cellstr(grp1Data.subID)';cellstr(grp2Data.subID)'], ...
            subplot(2,numel(msNames)/2,m,'Parent', f),subplot(2,numel(msNames)/2,m,'Parent', foutlier));
        hold on; yline(5,'--','DisplayName','VIFRef')
    end
    %clean up the plot
    % Get handles to all open figures
    figHandles = findall(0, 'Type', 'figure');
    % Sort by creation order (oldest first)
    [~, idx] = sort([figHandles.Number]);
    % Keep the first figure, close the rest
    if numel(figHandles) > 2
        % Close all except the first
        close(figHandles(3:end)); 
    end
    for figs = {f, foutlier}
        figure(figs{1}); %bring to focus
        linkaxes
        s = findobj('type','legend'); 
        delete(s(1:end-1)); %delete all legend except for 1
        sgtitle(['VIF Distribution' dataNameSuffix]);
        set(findall(gcf,'-property','FontSize'),'FontSize',12);
        set(gcf,'renderer','painters')
    end
    figure(foutlier); curTle = sgtitle(); sgtitle([curTle.String ' OutlierRmd']);
    if saveResAndFigure
        saveas(f,[resDir filesep 'VIF_byMs_' grpLabels{1} 'vs' grpLabels{2} dataNameSuffix]);
        saveas(f,[resDir filesep 'VIF_byMs_' grpLabels{1} 'vs' grpLabels{2} dataNameSuffix], 'png');
        saveas(foutlier,[resDir filesep 'VIF_byMs_' grpLabels{1} 'vs' grpLabels{2} dataNameSuffix '_outlierRmd']);
        saveas(foutlier,[resDir filesep 'VIF_byMs_' grpLabels{1} 'vs' grpLabels{2} dataNameSuffix '_outlierRmd'], 'png');
    end
end

%% Step 3. Generate R2 time courses
close all; 
for unbiasData = 1%0:1 %first biased, then unbiased
    if unbiasData
        if ~strcmpi(emgAnalysis.emgConsts.rmBiasNone,biasRmCond)
            paramByMs = strcat(paramByMsPrefix, '_s_R2_unbiasedBy', biasRmCond);
            resDir = [resDirRmdBias filesep genericDataName filesep 'R2' filesep];
            dataNameSuffix = [' unbiasedBy ' biasRmCond];
            figTtlSuffx = ['normed_' char(normMtd) '_rmv_' char(badMsRemoveMethod) dataNameSuffix];
        else
            continue; %no unbiased condition provided, skip
        end
    else
        paramByMs = strcat(paramByMsPrefix, '_s_R2');
        resDir = [resDirBiasedRoot filesep genericDataName '_anova_earlyAdapt6_30' filesep 'R2' filesep];
        dataNameSuffix = '';
        figTtlSuffx = ['normed_' char(normMtd) '_rmv_' char(badMsRemoveMethod)];
    end
    dataName = ['regR2' dataNameSuffix];
    timecourseDir = [resDir filesep 'timecourse' filesep];
    if saveResAndFigure && ~isfolder(timecourseDir)
        mkdir(timecourseDir)
    end
        
    %6.1first plot the timecourse
    %pass in data name used in figure title and save name, skip allMsParam by 
    % passing [] bc the regression was always fitted by ms, only at stage 2
    % they would be combined.
    [avg,indiv] = emgAnalysis.aiFindBadMuscleHelper.plotParamsAllMsAndByMs(dataOA, dataYA, ...
         paramByMs',[], dataName, saveResAndFigure,timecourseDir,...
         figTtlSuffx, msNames);
end

%% Step 4. Get a few example fitting results comparison.
close all;
%plot both biased, unbiased and baseline removed
biasCondCur = biasRmCond;
resDir = [resDirRmdBias filesep 'fitExample' filesep];
g = 1; v= 1; subID = 'AUC02'; m = 5; strideIdx = 15; condName = 'Adaptation';
emgAnalysis.emgRegressionHelper.plotFitExample(dataOA, dataYA, grpLabels, ...
    visitLabels, msNames, g, v, subID, m, strideIdx, condName, epContext,...
    epReact, biasCondCur, saveResAndFigure, resDir);

g = 1; v= 1; subID = 'AUC21'; m = 13; strideIdx = 45; condName = 'Adaptation';
emgAnalysis.emgRegressionHelper.plotFitExample(dataOA, dataYA, grpLabels, ...
    visitLabels, msNames, g, v, subID, m, strideIdx, condName, epContext,...
    epReact, biasCondCur, saveResAndFigure, resDir);

g = 2; v= 1; subID = 'AUF01'; m = 20; strideIdx = 25; condName = 'Adaptation';
emgAnalysis.emgRegressionHelper.plotFitExample(dataOA, dataYA, grpLabels, ...
    visitLabels, msNames, g, v, subID, m, strideIdx, condName, epContext,...
    epReact, biasCondCur, saveResAndFigure, resDir);

g = 2; v= 1; subID = 'AUF17'; m = 2; strideIdx = 200; condName = 'Adaptation';
emgAnalysis.emgRegressionHelper.plotFitExample(dataOA, dataYA, grpLabels, ...
    visitLabels, msNames, g, v, subID, m, strideIdx, condName, epContext,...
    epReact, biasCondCur, saveResAndFigure, resDir);

g = 2; v= 1; subID = 'AUF17'; m = 20; strideIdx = 115; condName = 'TMFast';
emgAnalysis.emgRegressionHelper.plotFitExample(dataOA, dataYA, grpLabels, ...
    visitLabels, msNames, g, v, subID, m, strideIdx, condName, epContext,...
    epReact, biasCondCur, saveResAndFigure, resDir);

%check an example of TMBase, with baseline removal there should be very
%close to no data left and the fit should be poor (no data to fit),
%pick 130 in TMBase which is within the data used for baseline removal
%window.
g = 1; v= 1; subID = 'AUC21'; m = 8; strideIdx = 130; condName = 'TMBase';
emgAnalysis.emgRegressionHelper.plotFitExample(dataOA, dataYA, grpLabels, ...
    visitLabels, msNames, g, v, subID, m, strideIdx, condName, epContext,...
    epReact, biasCondCur, saveResAndFigure, resDir);

g = 2; v= 2; subID = 'AUF19'; m = 8; strideIdx = 140; condName = 'TMBase';
emgAnalysis.emgRegressionHelper.plotFitExample(dataOA, dataYA, grpLabels, ...
    visitLabels, msNames, g, v, subID, m, strideIdx, condName, epContext,...
    epReact, biasCondCur, saveResAndFigure, resDir);

%TODO: check the outlier betax1 and x2 data points' original data.

diary off