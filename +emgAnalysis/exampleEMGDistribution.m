%% Step1. Load data
close all; clc
% clear all except n_subjects visitName resDir yaData oaData localData getGroup getIndiv saveResAndFigure data
if ~exist('allData','var') %if have data already, skipping loading for performance
    localData = false;
    getGroup = 0 ; getIndiv = 1;
    saveResAndFigure = false;
    [n_subjects, visitName, resDir, yaData, oaData, data_bothleg, data_asym] = emgAnalysis.loadEMGDataForReg(localData,getGroup,getIndiv);
end
expResDir = setupDataPath('AUC','','','');
expResDir = split(expResDir,'Data');
expResDir = [expResDir{1},filesep, 'OAvsYAResults', filesep, sprintf('Group_%dYA_%dOA',n_subjects,n_subjects),filesep,'EMG' filesep 'ExampleEMGDistribution' filesep];

if saveResAndFigure
    if ~isfolder(expResDir)
        mkdir(expResDir);
    end
end

data = data_bothleg;
%first remove the practice session to get consistent outlier removal
%locaionts
data(ismember(data.visitFormatted,{'Practice'}),:) = [];

%% 1. Outliers and removal method comparisons
%% 1.1 Summary of impact on the data with various outlier removal methods.
%What about 3SD, is hardcutoff 3 better? what's the max/min after 3SD
%now also remove outlier data following a selected method
[dataTbl3MAD,rmStats3MAD] = utils.rmOutliersAndNansFromTbl(data, {'EarlyAda','Reactive','Contextual'}, emgAnalysis.rmOutlierMtd.threeMAD,...
    {},...
    false,[expResDir filesep legDataTypeStr filesep char(rmMethod)]);

[dataTbl3SD,rmStats3sd] = utils.rmOutliersAndNansFromTbl(data, {'EarlyAda','Reactive','Contextual'}, emgAnalysis.rmOutlierMtd.threeSD,...
    {},...
    false,[expResDir filesep legDataTypeStr filesep char(rmMethod)]);

[dataTbl3hard,rmStats3hard] = utils.rmOutliersAndNansFromTbl(data, {'EarlyAda','Reactive','Contextual'}, emgAnalysis.rmOutlierMtd.hardCut3,...
    {},...
    false,[expResDir filesep legDataTypeStr filesep char(rmMethod)]);

f = figure('units','normalized','outerposition',[0 0 1 1]);
subplot(1,4,1); boxplot(dataTbl3MAD.EarlyAda); title('After 3MAD'); ylabel('EarlyAda')
subplot(1,4,2); boxplot(dataTbl3SD.EarlyAda); title('After 3SD');
subplot(1,4,3); boxplot(dataTbl3hard.EarlyAda); title('After hardcutoff 3');
linkaxes
subplot(1,4,4); boxplot(data.EarlyAda); title('Raw'); 
sgtitle('Early Ada Data Distribution Outlier Removal Methods Comparison')

if saveResAndFigure
    saveas(f,[resDir 'OutlierRmvComp_EarlyAda'],'png')
    saveas(f,[resDir 'OutlierRmvComp_EarlyAda'],'fig')
end

%% 1.2. Extract examples of data that would have been outliers in 1 method but remained in the data using another method
%expect empty (return what's in A but not in B)
setdiff(strcat(dataTbl3MAD.SubID,dataTbl3MAD.VisitName,dataTbl3MAD.muscleLabels), strcat(dataTbl3hard.SubID,dataTbl3hard.VisitName,dataTbl3hard.muscleLabels))
%this returns what's left in 3HARD that was removed by 3MAD
rmdBy3MADNotHard3=setdiff(strcat(dataTbl3hard.SubID,dataTbl3hard.VisitName,dataTbl3hard.muscleLabels),strcat(dataTbl3MAD.SubID,dataTbl3MAD.VisitName,dataTbl3MAD.muscleLabels));
rmdBy3SDNotHard3=setdiff(strcat(dataTbl3hard.SubID,dataTbl3hard.VisitName,dataTbl3hard.muscleLabels), strcat(dataTbl3SD.SubID,dataTbl3SD.VisitName,dataTbl3SD.muscleLabels));
rmdBy3hardNot3SD=setdiff(strcat(dataTbl3SD.SubID,dataTbl3SD.VisitName,dataTbl3SD.muscleLabels), strcat(dataTbl3hard.SubID,dataTbl3hard.VisitName,dataTbl3hard.muscleLabels));
% ---> Removal amount: 3MAD > hardcutoff at 3 > 3SD, there are some
% scenarios that even a hardcutoff at 3 might have been too aggressive, see
% AUC02V01, perhaps 3SD is the best and more easily justifiable than a
% randomly chosen value.

%% Step2. Investigate the non normal distribution source, 1) do we see that in individual muscle (If so, indicating it's a feature of the data rather than noise introduced by our method, or by pulling the data)
close all; clc
subID = {'AUC02'};
muslces = {'fTAs'};
temp = ismember(data.SubID, subID) & ismember(data.visitFormatted,{'Pre'}) & ismember(data.muscleNameOnly, muslces);
if sum(temp) ~= 12*numel(muslces)
    erorr('MissingData')
end
f = figure('units','normalized','outerposition',[0 0 1 1]);
[hn_sw,p_sw, h_ks, p_ks] = utils.normalityTestWithFig(data.EarlyAda(temp),'EarlyAda',subplot(2,2,1),subplot(2,2,2));
[hn_sw,p_sw, h_ks, p_ks] = utils.normalityTestWithFig(data.TMBase(temp),'TMBase',subplot(2,2,3),subplot(2,2,4));
%Reference value: Skewness > 1 or < -1: Highly skewed (consider transformation)
%Kurtosis > 3: Heavy-tailed (outliers present)
titleStr = strcat(sprintf('%s,', subID{:}),sprintf('%s,', muslces{:}),' EarlyAda TMBase');
sgtitle(titleStr);
if saveResAndFigure
    saveStr = strrep(titleStr,',','_');
    saveas(f,[expResDir saveStr 'example_distr'],'png')
    saveas(f,[expResDir saveStr 'example_distr'],'fig')
end
