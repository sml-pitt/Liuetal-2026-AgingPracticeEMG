%% Step0. Set up parameters
close all; clc; clear all;

saveResAndFigure     = false;
localData            = false;
useAutoBadMsRmdData  = true;
normMtd              = emgAnalysis.emgNormMethod.TMFast;
badMsRemoveMethod    = emgAnalysis.rmOutlierMtd.threeSD;
recomputeData        = true;

alpha = utils.autoStudyConst.alpha_val;
n_boot = 1000;
n_perm = n_boot;
printRes = true; 
plotRes = false;
effectSizePlot = 'eta_sq';

[OAIds, YAIds] = utils.setupSubIDs();
grpLabels = {'YA','OA'};
visLabels = {'Pre','Post'}; %pre and post only
nGroup = numel(grpLabels);
nVisits = numel(visLabels);

%EMG norm is in format: NormsRF_s_L2normPercentUnit
bothLegNormParam = 'BothLegEMGL2normPercentUnitAvg';
%do this from proximal to distal
emgNormParamByMs=([strcat('Normf',emgAnalysis.emgConsts.yaMuscleOrder(end:-1:1)) strcat('Norms',emgAnalysis.emgConsts.yaMuscleOrder(end:-1:1))]);
msNames = strrep(emgNormParamByMs,'Norm','');
emgNormParamByMs = strcat(emgNormParamByMs,'_s_L2normPercentUnit'); %get norm per muscle
nMuscle = numel(emgNormParamByMs);

%% Step1. Load bad muscle removed data with updated norms
if recomputeData
    % Load data with bad muscle removed and norm recomputed
    [OAIds, YAIds,studies,grpLabels,~,groupResDirByVist, ...
        resDir,dataPath, dataOA, dataYA] = emgAnalysis.loadGroupData(normMtd, useAutoBadMsRmdData, badMsRemoveMethod);
    resDir = [resDir filesep 'norm_anova_earlyAdapt6_30' filesep];
    resDataDir = [resDir filesep 'ResultGeneratedData' filesep];
    
    % Step2. Extract the data in the earlyChange 6-30 adaptation for pre and post
    tic
    fprintf('........Extracting data............\n');
    [ep, ~, ~,~,~,~, ~] = ...
        emgAnalysis.emgRegressionHelper.getEpochs(emgAnalysis.emgConsts.studyIDYA, emgAnalysis.emgConsts.visitNumYA);
    relevantEps = [ep{1}(strcmp(ep{1}.Properties.ObsNames,'EarlyChangeAdapt_{6-30}'),:)];
    data = nan(numel(visLabels) * (numel(OAIds) + numel(YAIds)),nMuscle); %(subj x vis x grp) x muscles
    gpIdxs = nan(numel(visLabels) * (numel(OAIds) + numel(YAIds)),1);
    visitIdx = nan(numel(visLabels) * (numel(OAIds) + numel(YAIds)),1);
    subLabels = cell(numel(visLabels) * (numel(OAIds) + numel(YAIds)),1); 
    subIdx = nan(numel(visLabels) * (numel(OAIds) + numel(YAIds)),1);
    allMsData = nan(numel(visLabels) * (numel(OAIds) + numel(YAIds)),1);
    rowIdx = 0;
    for gp = 1:numel(grpLabels)
        for v = 1:numel(visLabels)
            curGrp = eval(['data' grpLabels{gp} '.' ...
                visLabels{v}]);
            curIds = eval([grpLabels{gp} 'Ids']);
            for s = 1:numel(curIds) %use this to make sure a row of nan is inserted for AUC05V01
                %always first put in the gp, v, sub idx
                gpIdxs(rowIdx+s) = gp;
                visitIdx(rowIdx+s) = v;
                subIdx(rowIdx+s) = s;
                subLabels{(rowIdx+s)} = curIds{s}; 
    
                %now try to get data, if not exists, skip
                curAdapt = contains(curGrp.ID,curIds{s});
                if ~any(curAdapt)
                    warning('No adapt data for %s %s. Skipping.........', curIds{s},visLabels{v});
                    continue;
                end
                curAdapt = curGrp.adaptData{curAdapt};
                curData = curAdapt.getParamInCond(emgNormParamByMs,'Adaptation');
                data(rowIdx+s,:) = nanmean(curData(6:30,:));
                %get all muscles norm
                curData = curAdapt.getParamInCond(bothLegNormParam,'Adaptation');
                allMsData(rowIdx+s,:) = nanmean(curData(6:30,:));
            end
            rowIdx = rowIdx + s;
        end
    end
    
    dataTable = array2table(data,'VariableNames',msNames);
    dataTable.avgNormBothLegs = allMsData;
    dataTable.groupIdx = categorical(gpIdxs);
    dataTable.group = categorical(grpLabels(gpIdxs)');
    dataTable.visitIdx = categorical(visitIdx);
    dataTable.visit = categorical(visLabels(visitIdx)');
    dataTable.subIdx = categorical(subIdx);
    dataTable.subID = categorical(subLabels);
    dataTable = movevars(dataTable,1:21,'After','subID');
    
    if saveResAndFigure %save this table to run in R later
        writetable(dataTable,[resDataDir 'earlyChangeNormData_6_30Strides.csv'])
        save([resDataDir 'earlyChangeNormData_6_30Strides.mat'],'dataTable')
    end
    toc
else %load previously saved data
    [~, ~,resDir, ~] = setupDataPath('AUC', 'V01', '', '');   
    resDir = split(resDir,'Data');
    if ~isempty(normMtd)
        resDir = [resDir{1} filesep 'OAvsYAResults' filesep 'Group_21YA_21OA' filesep 'EMG' filesep ...
            'EMGV4_norm_cos' filesep ['NormBy' char(normMtd)] filesep];
    else
       resDir = [resDir{1} filesep 'OAvsYAResults' filesep 'Group_21YA_21OA' filesep 'EMG' filesep ...
            'EMGV4_norm_cos' filesep];
    end
    resDir = [resDir filesep 'norm_anova_earlyAdapt6_30' filesep];
    resDataDir = [resDir filesep 'ResultGeneratedData' filesep];
    dataTable = load([resDataDir 'earlyChangeNormData_6_30Strides.mat']);
    dataTable = dataTable.dataTable;
end

%% Set up log.
if saveResAndFigure
    if ~isfolder(resDir), mkdir(resDir); end
    if ~isfolder(resDataDir), mkdir(resDataDir); end
    dateStamp     = char(datetime);
    dateStamp     = regexprep(dateStamp,{' ',':'},{'-','-'});
    diaryFileName = [resDir filesep 'log-earlyChangeNormAnova_fromdata_normedBy_' char(normMtd) ...
        '_rmBadMs_' char(badMsRemoveMethod) dateStamp '.log'];
    diary(diaryFileName)
end

%% Step3. Call R function to run it with linear mixed effect model and run bootstrapping/permutation tests for effect size and p-values
fprintf('\n==========================================================\n');
fprintf(' Running NORM main ANOVA by calling scripts in R\n');
fprintf('==========================================================\n');

tic
my_data = dataTable(:,{'group','visit','subID'});
my_data.data = dataTable.avgNormBothLegs;
[betas_allMs, effect_sizes_allMs, perm_pvals_allMs, boot_results_allMs] = emgAnalysis.aiUtils.getEMGNormStats_fromR(my_data, ...
    n_boot, n_perm, printRes, plotRes);
toc

%% Step 3.1. Run the R anova for each muscle
for m = 1:nMuscle
    fprintf('\n--- R anova: Muscle %d / %d ---\n',m,nMuscle);
    my_data = dataTable(:,{'group','visit','subID'});
    my_data.data = dataTable.(msNames{m});
    [betas(m), effect_sizes(m), perm_pvals(m), boot_results(m)] = emgAnalysis.aiUtils.getEMGNormStats_fromR(my_data, ...
        n_boot, n_perm, printRes, plotRes);
    toc
end

%TODO: check if the R code is correct.
%The output does not match MATLAB at all...
%TODO: it's way faster to run directly in R. do batch export of all data,
%then batch run in R, then import in a batch again
%tODO: n_perm needs to be high for it to work.
%% Step 3.1. Run through MATLAB code to check assumptions
% %re-arrange to have columns for pre, post
% fprintf('\n ............Comparing total norm (group x visits with pre post only) ..............')
% 
% preData = dataTable(dataTable.visit =='Pre',:);
% postData = dataTable(dataTable.visit =='Post',:);
% %double check just to be sure
% if ~isequal(preData.subID,postData.subID)
%     error('Data table format error. The pre and post need to be same height and same order for the code after to work.')
% end
% 
% %1st run on all muscles
% %the table has to be grp, pre, post order
% t = preData(:,'group');
% t.Pre = preData.avgNormBothLegs;
% t.Post = postData.avgNormBothLegs;
% withinVariable = table([1:2]','VariableNames',{'Session'});
% [results, results_rmOutlier] = utils.twoWayMixedAnova.runModelWthSensitivity(t,...
%     'BothLegsNormAvg', [OAIds,YAIds]', withinVariable, 'Pre,Post~group', ...
%     saveResAndFigure, [resDir 'bothLegNormsAvg'],[],false); %don't plot removed outlier results.
% 
% %run it once so that we have records of assumption test results. but will
% %ignore the ANOVA results, will use R's effect size, estimates, and boote
% %strapped pvalue and effect size.

%% Run multiple comparison correction
fprintf('\n==========================================================\n');
fprintf('  MULTIPLE COMPARISON CORRECTION — NORM\n');
fprintf('==========================================================\n');

%correct for all the possible comparisons (20 muscles x 3 factors)
findTerm = @(terms, name) find(strcmp(terms, name), 1, 'first');
%find row index of each variable
grp_idx_from_r = findTerm(perm_pvals(1).terms, 'group');
vis_idx_from_r = findTerm(perm_pvals(1).terms, 'visit');
interaction_idx_from_r = findTerm(perm_pvals(1).terms, 'group:visit');

perm_ps_grp = nan(nMuscle,1); 
perm_ps_visit = nan(nMuscle,1); 
perm_ps_interact = nan(nMuscle,1); 
for m = 1:nMuscle
    perm_ps_grp(m) = perm_pvals(m).p_perm(grp_idx_from_r);
    perm_ps_visit(m) = perm_pvals(m).p_perm(vis_idx_from_r);
    perm_ps_interact(m) = perm_pvals(m).p_perm(interaction_idx_from_r);
end
fdr_corrected_p = emgAnalysis.aiUtils.bh_fdr([perm_ps_grp;perm_ps_visit;perm_ps_interact], alpha);

%extract corrected p-values per variable
fdr_grp   = emgAnalysis.aiUtils.obsolete_subset_fdr(fdr_corrected_p, [1:nMuscle] + nMuscle * (grp_idx_from_r-1));
fdr_vis = emgAnalysis.aiUtils.obsolete_subset_fdr(fdr_corrected_p, [1:nMuscle] + nMuscle * (vis_idx_from_r-1));
fdr_interaction = emgAnalysis.aiUtils.obsolete_subset_fdr(fdr_corrected_p, [1:nMuscle] + nMuscle * (interaction_idx_from_r-1));

%% Plot the results, key effect size
%sample size + interaction, then per main effect.
%first decide what effect size to plot
fprintf('\n=== Selecting effect size for figures: %s ===\n', effectSizePlot);

switch effectSizePlot
    case 'cohens_f'
        meas_prefix = 'cohens_f';
        esShortLbl  = 'f';
        esThresh    = [0.10, 0.25, 0.40];   % small / medium / large (Cohen 1988)
        esThreshLbl = {'Small','Medium','Large'};
        esLabel     = "Cohen's \itf";
    case 'eta_sq'
        meas_prefix = 'eta_sq';
        esShortLbl  = '\eta^2_p';
        esThresh    = [0.01, 0.06, 0.14];   % small / medium / large (Cohen 1988)
        esThreshLbl = {'Small','Medium','Large'};
        esLabel     = 'Partial \eta^2';
    case 'omega_sq'
        meas_prefix = 'omega_sq';
        esShortLbl  = '\omega^2_p';
        esThresh    = [0.01, 0.06, 0.14];   % small / medium / large (Cohen 1988)
        esThreshLbl = {'Small','Medium','Large'};
        esLabel     = 'Partial \omega^2';
    otherwise
        error('effectSizePlot must be ''cohens_f'' or ''eta_sq''');
end

effect_size_mean_interaction = nan(1,nMuscle);
effect_size_mean_grp = nan(1,nMuscle);
effect_size_mean_vis = nan(1,nMuscle);
effect_size_ci_interaction = nan(2,nMuscle);
effect_size_ci_grp = nan(2,nMuscle);
effect_size_ci_vis = nan(2,nMuscle);

effnames = {'group:visit','group','visit'};
eff_ = {'interaction','grp','vis'};
for i=1:numel(eff_)
    idx_from_r = findTerm(eval(['effect_sizes(m).terms']), effnames{i});
    for m = 1:nMuscle
        eval(['effect_size_mean_' eff_{i} '(m) = effect_sizes(m).' meas_prefix '(idx_from_r);']);
        eval(['effect_size_ci_' eff_{i} '(:,m) = effect_sizes(m).' meas_prefix '_boot_ci(idx_from_r,:)'';']);
    end
end

msPerLeg = 10;
%this was accidentally done to be from distal to proximal
fig = emgAnalysis.aiUtils.plotEffectSizeBars(msPerLeg, ...
            fdr_interaction, fdr_grp, fdr_vis, ...
            effect_size_mean_grp, effect_size_mean_vis, effect_size_mean_interaction, ...
            effect_size_ci_grp, effect_size_ci_vis, effect_size_ci_interaction, ...
            msNames, esThresh, esThreshLbl, esLabel, grpLabels)

%% Plot the results with data, vertical bar graph with effect size in the middle, and sample size in the figure text.

