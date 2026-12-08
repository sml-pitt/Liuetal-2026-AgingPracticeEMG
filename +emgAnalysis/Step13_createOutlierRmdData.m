% We suspect the results may be influenced by outliers, even though the 95%
% CI is built by bootstrapping and the p-value is from permutation testing,
% but since we are focusing on interpreting ES without interpreting the
% p-value or the CI too much, the observed data point can be influned by
% outliers. A simple first step is to remove the outleirs as a sensitivity
% test to see if the results hold (alterative is to compare main regression
% vs a robust regression where outleir is downweighted which can be done in R).
% For now do the removal test first b/c it's simple to implement. 
% The outlier sensitivity will be performed for all main analys outcomes: 
% EMGnorm (secondary), coef_lowvif_x1 and x2 (both primaries)
% This is not necessary for the baseline variables b/c those are for
% specificity test only (which is a follow up already + we obtain the p-value via permutation
% testing).
%TODO: here no need to plot since we will plot them again in step 15.
%% Step0. Set up parameters
close all; clc; %clear all;
%variables that can be set by the user
saveResAndFigure = emgAnalysis.io.runConfig().saveFigures; %was hard-coded true; set in main_reproducePaper or emgAnalysis.io.runConfig
normMtd              = emgAnalysis.emgNormMethod.TMFast;
biasRmCond           = emgAnalysis.emgConsts.rmBiasTMBase;
biased               = false; %use unbiased data as the main analyis.
connectSub           = true;

%go from proximal to distal
msNames = ([strcat('f',emgAnalysis.emgConsts.yaMuscleOrder(end:-1:1)) ,...
    strcat('s',emgAnalysis.emgConsts.yaMuscleOrder(end:-1:1))]);

condToGet = emgAnalysis.emgConsts.condition_adaptation;
adaStartStride = emgAnalysis.emgConsts.startStride;
adaEndStride = emgAnalysis.emgConsts.endStride;
resDirBiasedBase = emgAnalysis.emgRegressionHelper.setupResDir(normMtd,[], condToGet, adaStartStride,adaEndStride);
resDirUnbiasedBase = emgAnalysis.emgRegressionHelper.setupResDir(normMtd, biasRmCond, condToGet, adaStartStride,adaEndStride);

logDir = [resDirUnbiasedBase filesep 'Log'];   
if saveResAndFigure
    if ~isfolder(logDir), mkdir(logDir); end
    dateStamp     = char(datetime);
    dateStamp     = regexprep(dateStamp,{' ',':'},{'-','-'});
    diaryFileName = [logDir filesep 'create-outlier-rmd-data'  ...
        '_normedBy_' char(normMtd) '_biased' num2str(biased) '_rmBias_' biasRmCond ...
        dateStamp '.log'];
    diary(diaryFileName)
end

%set up plotting parameters
effectSizeToPlot = 'eta_sq';
[~,~, esThresh,esThreshLbl,esLabel]=...
    emgAnalysis.emgRegressionHelper.setupEffectSizePlotParams(effectSizeToPlot);
horizontalBar = false; linkYs = false; subjectCol = 'subID';
msPerLeg = numel(msNames) / 2; 
%%
close all; clc
% Step1. Set up EMG specific parameter names
datCategories = {'emgnorm','regbeta'};
%EMG norm is in format: NormsRF_s_L2normPercentUnit

for dIdx = 1:numel(datCategories)
    if strcmpi(datCategories{dIdx},'emgnorm')
        curDataName = {datCategories{dIdx}};
        additionalDir = '';
        bothLegNormParamDisplayName = 'avgNormBothLegs';
    else
        curDataName = {'coef_lowvif_x1react','coef_lowvif_x2context'};
        additionalDir = ['regbeta' filesep];
        bothLegNormParamDisplayName = '';
    end
    for d = curDataName
        dataName = d{1};
        for biased = 0:1
             if ~biased
                folderTag = 'Unbiased';
                curBiasRmCond = biasRmCond;
                fileSuffix = ['_unbiasedBy' curBiasRmCond];
            else
                folderTag = 'Biased';
                curBiasRmCond = [];
                fileSuffix = '';
             end
            useBootPermData = false; %biased, bootstrapping was not run, use observed.

            dataDir = [eval(['resDir' folderTag 'Base']) filesep additionalDir dataName filesep 'ResultGeneratedData' filesep];
            outlierRmdResDir = [eval(['resDir' folderTag 'Base']) filesep additionalDir dataName filesep];
            newDataName = [dataName '_outlierRmd'];
            outlierRmdResDir = strrep(outlierRmdResDir, dataName, newDataName);
            outlierRmdDataDir = strrep(dataDir, dataName, newDataName);
            
            dataTable = load(sprintf('%sData_%s_%d_%dStrides_%s%s.mat',...
                dataDir, condToGet, adaStartStride, adaEndStride, dataName, fileSuffix));
            dataTable = dataTable.dataTable;

            if ~isempty(bothLegNormParamDisplayName)
                outlierRmdTable = findAndRmvOutliers(dataTable, [msNames, bothLegNormParamDisplayName]);    
            else
                outlierRmdTable = findAndRmvOutliers(dataTable, msNames);    
            end
            %plot the before and after removal raw data
            fig = emgAnalysis.aiUtils.plotMusclePerLegSummary(dataName,...
                msPerLeg, dataTable, [], [],[], [], [], [], [], [], ...
                msNames, esThresh, esThreshLbl, esLabel, ...
                emgAnalysis.emgConsts.groupNameFormatted, horizontalBar, ...
                fileSuffix, linkYs, ...
                subjectCol,[],[]); 

            fig_noOutlier = emgAnalysis.aiUtils.plotMusclePerLegSummary(newDataName,...
                msPerLeg, outlierRmdTable, [], [],[], [], [], [], [], [], ...
                msNames, esThresh, esThreshLbl, esLabel, ...
                emgAnalysis.emgConsts.groupNameFormatted, horizontalBar, ...
                fileSuffix, linkYs, ...
                subjectCol,[],[]); 
            if saveResAndFigure
                if ~isfolder(outlierRmdResDir), mkdir(outlierRmdResDir); end
                set(fig_noOutlier,'renderer','painters')
                saveas(fig_noOutlier,[outlierRmdResDir 'rawdata_' newDataName fileSuffix '_byMS'])
                delete(findall(fig_noOutlier, 'Type', 'Legend'));
                saveas(fig_noOutlier,[outlierRmdResDir 'rawdata_' newDataName fileSuffix '_byMS'], 'png')
                saveas(fig_noOutlier,[outlierRmdResDir 'rawdata_' newDataName fileSuffix '_byMS'], 'epsc')
            end

            if ~isempty(bothLegNormParamDisplayName)
                %plot the before and after removal raw data
                fig = emgAnalysis.aiUtils.plotMusclePerLegSummary(dataName,...
                    'both', dataTable, [], [],[], [], [], [], [], [], ...
                    {bothLegNormParamDisplayName}, esThresh, esThreshLbl, esLabel, ...
                    emgAnalysis.emgConsts.groupNameFormatted, horizontalBar, ...
                    fileSuffix, linkYs, ...
                    subjectCol,[],[]); 

                fig_noOutlier_allMs = emgAnalysis.aiUtils.plotMusclePerLegSummary(newDataName,...
                    'both', outlierRmdTable, [], [],[], [], [], [], [], [], ...
                    {bothLegNormParamDisplayName}, esThresh, esThreshLbl, esLabel, ...
                    emgAnalysis.emgConsts.groupNameFormatted, horizontalBar, ...
                    ['outlierRmd ' fileSuffix], linkYs, ...
                    subjectCol,[],[]); 
                if saveResAndFigure
                    set(fig_noOutlier_allMs,'renderer','painters')
                    saveas(fig_noOutlier_allMs,[outlierRmdResDir 'rawdata_' newDataName fileSuffix '_allMs'])
                    delete(findall(fig_noOutlier_allMs, 'Type', 'Legend'));
                    saveas(fig_noOutlier_allMs,[outlierRmdResDir 'rawdata_' newDataName fileSuffix '_allMs'], 'png')
                    saveas(fig_noOutlier_allMs,[outlierRmdResDir 'rawdata_' newDataName fileSuffix '_allMs'], 'epsc')
                end
            end

            %now save the data for MATLAB and for R
            rdataDir = [outlierRmdDataDir filesep 'RInput' filesep];
            if saveResAndFigure
                dataTable = outlierRmdTable;
                if ~isfolder(rdataDir), mkdir(rdataDir); end
                %save the matlab data
                save(sprintf('%sData_%s_%d_%dStrides_%s%s.mat',...
                    outlierRmdDataDir, condToGet, adaStartStride, adaEndStride, newDataName, fileSuffix),...
                    'dataTable');
                %save also the Rinput data
                my_data = dataTable;
                my_data = removevars(my_data,{'group', 'visit','subIdx'});
                my_data = renamevars(my_data,{'groupIdx','visitIdx'},{'group', 'visit'});

                if ~isempty(bothLegNormParamDisplayName) %check if this parameter exists, if so, save 2 files.
                    %create a new table for the both leg param, keep the both leg param
                    %only, and in my_data, keep by muscle param only.
                    my_data_bothLeg = my_data;
                    my_data_bothLeg = removevars(my_data_bothLeg,msNames); %remove per m param
                    my_data = removevars(my_data,bothLegNormParamDisplayName); %remove both leg param

                    % In R save a separate file for overall both leg params
                    writetable(my_data_bothLeg,[rdataDir 'matlab_to_r_data_' condToGet '_' newDataName fileSuffix '_bothlegParam.csv']);
                end

                % Always save the myMs file, after the manipulation needed
                writetable(my_data,[rdataDir 'matlab_to_r_data_' condToGet '_' newDataName fileSuffix '_byMs.csv']);
            end
        end
    end
end
diary off

%% Helper fcn
function T_clean = findAndRmvOutliers(T, msNames)
    %Find outlier using cell-level, subject-level or residual level union, then
    %mark the data as nan.
    %[INPUT]
    %   - T: the data table with required column group, visit, and subID which
    %       are categorical and subID should be uniquely identifiying (e.g.,
    %       group1sub1 would not have same ID as group2sub1)
    %   - msNames: cell array of the data column name (e.g.,
    %       {'avgNormBothLegs'} for both leg param, or {'fGLU','fTA', ....}
    
    T_clean = T; %a copy which will have outlier data points removed.

    for mIdx = 1:numel(msNames)
        m = msNames{mIdx};
        %% 1. Cell-level outliers, for each groupxvisit combination, outlier = outside of 1.5*IQR (Tukey) / extreme = outside of 3*IQR
        % Matches the logic of R's rstatix::identify_outliers()
        cellGrp = findgroups(T.group, T.visit);
        T.cellOutlier = false(height(T),1);
        T.cellExtreme = false(height(T),1);
        for k = 1:max(cellGrp)
            idx = cellGrp == k;
            x   = T.(m)(idx);
            q   = quantile(x, [0.25 0.75]);        % note: MATLAB's quantile rule
            d   = q(2) - q(1);                     % differs slightly from R's default
            T.cellOutlier(idx) = x < q(1)-1.5*d | x > q(2)+1.5*d;
            T.cellExtreme(idx) = x < q(1)-3.0*d | x > q(2)+3.0*d;
        end

        %% 2. Subject-level outliers (subject mean across visits, flagged within group)
        % Catches a participant who is deviant across all their repeated measures.
        subT = groupsummary(T, {'group','subID'}, 'mean', m); %get mean per person
        sg   = findgroups(subT.group);
        subT.subjOutlier = false(height(subT),1);
        for k = 1:max(sg)
            idx = sg == k;
            x   = subT.(['mean_' m])(idx);
            q   = quantile(x, [0.25 0.75]);
            d   = q(2) - q(1);
            subT.subjOutlier(idx) = x < q(1)-1.5*d | x > q(2)+1.5*d;
        end

        %% 3. Model-residual outliers (standardized residuals from the mixed model)
        % Random intercept per subject = the repeated-measures structure.
        lme = fitlme(T, [m ' ~ group*visit + (1|subID)']);
        T.stdResid    = residuals(lme, 'ResidualType', 'Standardized');
        T.residOutlier = abs(T.stdResid) > 3;   % ~|z|>3 heuristic, not a hard rule

        %% Report which points/subjects were flagged --------------------------------
        disp('Cell-level (mild) outliers:');   disp(T(T.cellOutlier, {'group','visit','subID',m}));
        disp('Cell-level EXTREME outliers:');  disp(T(T.cellExtreme, {'group','visit','subID',m}));
        disp('Subject-level outliers:');       disp(subT(subT.subjOutlier, {'group','subID',['mean_' m]}));
        disp('Residual outliers:');            disp(T(T.residOutlier, {'group','visit','subID',m,'stdResid'}));

        %% Pool all flags, map to subjects, one conservative re-fit -----------------
        flaggedRows   = T.cellOutlier | T.residOutlier;         % single-obs lenses
        flaggedSubjR  = unique(T.subID(flaggedRows));         % subjects owning them
        flaggedSubjS  = subT.subID(subT.subjOutlier);         % subject-level lens
        suspectSubj   = unique([flaggedSubjR; flaggedSubjS]);   % union, oftentimes they are all included in the cell-evel mild outlier already
        fprintf('%s Subjects removed for sensitivity:\n',m); disp(suspectSubj);

        %fo thie specific muscle, remove suspect subjects' data (set them to nan)
        T_clean{ismember(T.subID, suspectSubj),m} = nan;
    end
end

%%
diary off