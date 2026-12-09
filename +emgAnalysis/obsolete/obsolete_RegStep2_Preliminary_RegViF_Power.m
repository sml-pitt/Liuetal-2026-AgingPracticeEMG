%Preliminary analysis before running the regression model (primary
%analysis)
%This step requires data extraction to be completed in Step1
%The script will do the following:
%1. check the data stability over days: a) similaritiy of TM and OGbase
%over sessions, b) similarity of key regressors over sessions.
%2. check regressor colinearity (contextual = SS of day3, reactive = late
%posShort of day1), need to have low colinearity
%3. Run ICC null model to get the ball park estimate of the effect size
%detectable. 

%% Step 0. Load Data
clear all; close all; clc;
localData = false;
getGroup = 0 ; getIndiv = 1;
saveResAndFigure = false;
[n_subjects,visitName,resDir,yaData,oaData,allData] = emgAnalysis.loadEMGDataForReg(localData,getGroup,getIndiv);

%% Step 0.2. set up log TODO
if saveResAndFigure
    dateStamp = char(datetime);
    dateStamp = regexprep(dateStamp, {' ',':'},{'-','-'});
    diaryFileName = [resDir filesep 'log-Preliminary-checkBaseSimi_RegSim_Group' num2str(getGroup) '_Ind' num2str(getIndSubjects) dateStamp '.log'];
    diary(diaryFileName)
end

%% Step1. Check similarity of baseline (should be similar) and regressors (should not be similar)
%% Step1.1. Check the TMBase and OGBase similarities over sessions (high similarity would mean that the muscle placement and activation patterns are stable over days)
close all; clc
dataNames = {'TMBase','OGBase'};%,'Reactive','Contextual'};
fh(1)=figure('Units','Normalized','OuterPosition',[0 0 1 1]);
fh(2)=figure('Units','Normalized','OuterPosition',[0 0 1 1]);
fh(3)=figure('Units','Normalized','OuterPosition',[0 0 1 1]);
totalCols = 4;
cutoffThr = 3; %anything outside of +-3 will be discarded.
rmOutlireStr = {'No','3MAD',['HardCutOffAt' num2str(cutoffThr)]};

baseVifs = nan(numel(rmOutlireStr),numel(dataNames),3); %outlier rm methods x data type (TM, OGBase) x 3 visits
baseCosine = nan(numel(rmOutlireStr),numel(dataNames),3,3); %outlier rm methods x data type (TM, OGBase) x (3x3 matrix for the 3 visits)
baseCorrCoef = nan(numel(rmOutlireStr),numel(dataNames),3,3); %outlier rm methods x data type (TM, OGBase) x (3x3 matrix for the 3 visits)
baseDiffNorm = nan(numel(rmOutlireStr),numel(dataNames),3); %outlier rm methods x data type (TM, OGBase) x 3 visits
baseDiffNormPerc = nan(numel(rmOutlireStr),numel(dataNames),3); %outlier rm methods x data type (TM, OGBase) x 3 visits
for j = 1:numel(dataNames) %for each column, compare each row
    for rmOutlier = 0:2 %0 = no, 1 =  remove 3MAD, 2 =  do hard cutoff
        figure(fh(rmOutlier+1));
        fprintf('var %s, outlierRmv Method: %s \n', dataNames{j}, rmOutlireStr{rmOutlier+1})

        datav1 = allData(allData.VisitIdx == 1,:);
        datav2 = allData(allData.VisitIdx == 2,:);
        datav3 = allData(allData.VisitIdx == 3,:);

        datav1 = sortrows(datav1,1);
        datav2 = sortrows(datav2,1);
        datav3 = sortrows(datav3,1);
        %I know a prior that V1 has the min # of subjects, so no remove the
        %data that are in v2, v3 but not in v1
        datav2(~ismember(datav2.SubID, datav1.SubID),:) = []; %remove the subjects that are not in V1
        datav3(~ismember(datav3.SubID, datav1.SubID),:) = []; %remove the subjects that are not in V1

        if isequal(datav1.SubID,datav2.SubID) && isequal(datav1.SubID,datav3.SubID) && isequal(datav2.SubID,datav3.SubID)
            fprintf('SubIDMatched\n')
        else
            error('Mismatching sub ID, check your data')
        end

        curData_full = [datav1{:,dataNames{j}},datav2{:,dataNames{j}},datav3{:,dataNames{j}}];
        curData = curData_full(~any(isnan(curData_full),2),:);
        if rmOutlier == 1
            nonOutlier = all(~isoutlier(curData),2);
            fprintf('Remaining data points after removing 3MAD from medain = %d/%d = %.2f\n',sum(nonOutlier),size(curData,1),sum(nonOutlier)/size(curData,1))
            curData = curData(nonOutlier,:); %only keep non outliers
        elseif rmOutlier == 2
            nonOutlier = all(abs(curData) <= cutoffThr,2);
            fprintf('Remaining data points after removing data that are outside of [-3,3] = %d/%d = %.2f\n',sum(nonOutlier),size(curData,1),sum(nonOutlier)/size(curData,1))
            curData = curData(nonOutlier,:); %only keep non outliers
        end
        %cosine, VIF, and corrcoef only works after removing nan...
        baseCosine(rmOutlier+1,j,:,:) = cosine(curData);
        baseCorrCoef(rmOutlier+1,j,:,:) = corrcoef(curData);
        baseVifs(rmOutlier+1,j,:) = vif(curData);
        %Results: the values are super small, to the point it's concerning... 
        %TODO: need a way to know that the data i'm getting after the sorting
        %is still valid data.
        %visualize the magnitude change, the data should follow the y=x line
        %closely
        subplot(numel(dataNames),totalCols,(j-1) * totalCols + 1) %col1
        plot(curData(:,1),curData(:,2),'.','MarkerSize',10,'DisplayName','data'); hold on; plot(curData(:,1),curData(:,1),'k-','DisplayName','y=x');
        xlabel('Visit1'); ylabel('Visit2');
        title([dataNames{j} ' ' rmOutlireStr{rmOutlier+1}]); legend();
        subplot(numel(dataNames),totalCols,(j-1) * totalCols + 2) %col3
        plot(curData(:,1),curData(:,3),'.','MarkerSize',10); hold on; plot(curData(:,1),curData(:,1),'k-');
        xlabel('Visit1'); ylabel('Visit3');
        subplot(numel(dataNames),totalCols,(j-1) * totalCols + 3) 
        plot(curData(:,3),curData(:,2),'.','MarkerSize',10); hold on; plot(curData(:,3),curData(:,3),'k-');
        xlabel('Visit3'); ylabel('Visit2');
        subplot(numel(dataNames),totalCols,(j-1) * totalCols + 4)
        boxplot(curData);
        
        %measure the difference in size
        baseDiffNorm(rmOutlier+1,j,:) = utils.obsolete_vecnorm_nan([diff(curData,1,2), curData(:,3)-curData(:,1)]); %2-1, 3-2, 3-1
        %norm change as a relative to the day1 norm
        baseDiffNormPerc(rmOutlier+1,j,:) = squeeze(baseDiffNorm(rmOutlier+1,j,:))'./utils.obsolete_vecnorm_nan(curData(:,1));
    end
end

if saveResAndFigure
    for rmOutlier = 0:2  
        saveas(fh(rmOutlier+1), [resDir 'Base_Regressor_Oversession_Comp_rmOutlire_' rmOutlireStr{rmOutlier+1} '.png'])
        saveas(fh(rmOutlier+1), [resDir 'Base_Regressor_Oversession_Comp_' rmOutlireStr{rmOutlier+1}]) 
    end
end
clear rmOutlier f
% Results: TMBase high VIF for v01, v02, 5-8, but < 5 for v03, cosine > 0.9 for all;
% corrCoef is > 0.9 for v01 and v02, but 0.85-0.88 for v03
% OGBase VIF is much lower, all < 5 (between 3-4), and cosine also between
% 0.85-0.9, lots of outliers with very large values that shouldn't be there.
% 
% Because of this observation, let's add a hardcutoff of no value should be
% outside of [-3 3] because the data is in % and the activaiton should never
% be higher than 300% of the max TMBase activity. EMGProfile change with
% speed is within 2 folds (ref:
% https://www.sciencedirect.com/science/article/pii/S0966636201002065#FIG1)
% 
% Results: OGBase remained low regardless of outlier removal method VIF
% between3-4, if not removing outlier, OGBase has Inf values. TMBase is at
% 7,8,4 for VIF with hardcutoff (removes no data) or keeps all data; TMBase
% if removing 3MAD actually lowers the VIF to 5,6,4
% Visualloy, removing 3MAD makes the data points across sessions follow the
% y=x better.
% ---> Since the VIF was similar in OGBase but lower with removing 3MAD,
% also 3MAD takes out more data than the hard-cutoff, decide that hardcutff is the preferrable approach, because
% is outlier likely will always return some outlier and reject some data but
% the hardcutoff could potentially preserve all data.

%% Step 1.2. similarity of key regressors (context vs reactive), since the simlarity between OG/TMBase is not that high, we want this to be much lower than the TM/OGBase
%just a low VIF is not enough, we want the VIF, Cosine, and corre to be
%much lower than the similarities observed in OG and TMBase, say 1/3

datav1 = allData(allData.VisitIdx == 1,:);
datav3 = allData(allData.VisitIdx == 3,:);
datav1 = sortrows(datav1,1);
datav3 = sortrows(datav3,1);
datav3(~ismember(datav3.SubID, datav1.SubID),:) = []; %remove the subjects that are not in V1

reactive = datav1.Reactive;
context = datav3.Contextual;

%find nan locations and identify participants with missing data
nanLoc = isnan(reactive) | isnan(context); 
missing_reg_v1 = datav1(nanLoc,:);
missing_reg_v3 = datav3(nanLoc,:);
%Results: Missing data is in AUF05Pre missing 2 muscles (sMG, sLG); AUF07Pre whole slow
%leg); AUC15Post (s and f BF and GLU) have no
%data; AUC05 no EMG for session1; 

reactive_nonNan = reactive(~nanLoc);
context_nonNan = context(~nanLoc);
regressor_vif = vif([reactive_nonNan,context_nonNan]);
regressorCos = cosine([reactive_nonNan,context_nonNan]);
regCorr = corrcoef([reactive_nonNan,context_nonNan]);

%Results: the VIF is very low, suggesting low colinearity

%% Step 1.3. Compare the regressor vif, cos, corr with the OGBase after hardcutoff, compare against TMBase was ok too but TMbase was scaled to be 0-1 so might not reflect the true stability
%TMBase will only show simlarity of the patterns (e.g., DS is higher than
%swing for a muscle, but won't give inights on the magnitude because they
%have all been scaled to 0-1)
%loc1 index = 3 = harcutoff, loc2 index = 2 = OGBase
squeeze(baseDiffNormPerc(3,2,:)) %the magnitude of the change between days, ||day2-day1||, ||day3-day2||, ||day3 - day1|| as a % of the day1's magnitude

ogbaseCorr = squeeze(baseCorrCoef(3,2,:,:));
ogbaseCos = squeeze(baseCosine(3,2,:,:));
ogbaseVif = squeeze(baseVifs(3,2,:));

tmbaseCorr = squeeze(baseCorrCoef(3,1,:,:))
tmbaseCos = squeeze(baseCosine(3,1,:,:))
tmbaseVif = squeeze(baseVifs(3,1,:))

% Results: good news is that the cosine and correlation of the regressors
% are much lower (0.02 vs 0.75+ for OG and 0.87+ for TM( compared to the TM/OGBase correlation and cosine
% The VIF for regressors are 1 vs 4+ and 3+ in TM and OGBase.
% ---> Ok to proceed and assume the regressors are independent (low
% colinearity assumptions of LME)

% %% Step2. TODO: Estimate what effect size can we detect.
% % For the overall dataset
% % model_icc = fitlme(ds, 'y ~ 1 + (1|subject) + (1|subject:muscle)');
% lme_null = fitlme(ds,'Yield ~ 1+(1|Soil) + (1|Soil:Tomato)')
% 
% % To see the results
% lme_null
% 
% % Get the random effects covariance parameters
% [~, ~, stats] = randomEffects(lme_null);
% 
% % Or more directly, look at the model display
% % The variance components are shown when you display the model
% lme_null.covarianceParameters

%% Mark muscles as flat/should be removed.
d_movvar = movvar(temp.EarlyAda,3);
bad = find(d_movvar < 1e-9);

%visually identified bad: 
%%
diary off