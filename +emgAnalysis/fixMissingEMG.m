%% 0. Fix OA data naming convention
oaData.allData.SubIdx = strrep(oaData.allData.SubIdx,'V04','');
oaData.allData_asym.SubIdx = strrep(oaData.allData_asym.SubIdx,'V04','');
oaData.allPracticeData.SubIdx = strrep(oaData.allPracticeData.SubIdx,'V04','');
oaData.allPracticeData_asym.SubIdx = strrep(oaData.allPracticeData_asym.SubIdx,'V04','');
allDataStruct = oaData.oaData;
allData = allDataStruct.allData; allData_asym = allDataStruct.allData_asym; 
allPracticeData = allDataStruct.allPracticeData; allPracticeData_asym = allDataStruct.allPracticeData_asym;
allvif = allDataStruct.allvif; subjectsToPlotID = allDataStruct.subjectsToPlotID;
description = allDataStruct.description;
visitNum = allDataStruct.visitNum;

dateStamp = char(datetime);
dateStamp = regexprep(dateStamp, {' ',':'},{'-','-'});

save(['/Volumes/Research/Shuqi/NirsAutomaticityStudy/Data/AUFGroupResults/Group21Sub/EMG/AllSessions/DataForReg_Group0_Ind1-' dateStamp '.mat'],...
    'allData','allData_asym','allPracticeData','allPracticeData_asym','allvif','subjectsToPlotID','description','visitNum');
save('/Volumes/Research/Shuqi/NirsAutomaticityStudy/Data/AUFGroupResults/Group21Sub/EMG/AllSessions/DataForReg_Group0_Ind1-Latest.mat',...
    'allData','allData_asym','allPracticeData','allPracticeData_asym','allvif','subjectsToPlotID','description','visitNum');

%% 1. Add filler nans for missing muscles in AUC14V02 in the params file, this was needed before EMG data extraction
%AUC14V02, colelcted with sGLU, both side VL and BF, and processed so, to
% make it work as a group, populate nan with these muscle labels to make
% them match with the rest of the group
auc14v02 = load('X:\Shuqi\YANirsAutomaticityStudy\Data\AUC14\V02\AUC14V02params.mat');
auc14v02 = auc14v02.adaptData;
auc1v02 = load('X:\Shuqi\YANirsAutomaticityStudy\Data\AUC01\V02\AUC01V02params.mat');
auc1v02 = auc1v02.adaptData;

muscleOrder={'TA', 'PER', 'SOL', 'LG', 'MG', 'BF', 'SEMT', 'VM', 'VL', 'GLU'};
newLabelPrefix=([strcat('f',muscleOrder) strcat('s',muscleOrder)]); %To display fast and slow
newLabelPrefix = strcat(newLabelPrefix,'_s');

% find out the proper labels that we should have
newLabelPrefix=reshape(newLabelPrefix,1,numel(newLabelPrefix)); %Putting in row form
aux=auc1v02.data.getLabelsThatMatch(['^' newLabelPrefix{1} '[ ]?\d+$']); %Assuming same suffix for all, so use 1st label to get all names
           
Np=length(aux);
suffixes=cellfun(@(x) x(length(newLabelPrefix{1})+1:end),aux,'UniformOutput',false); %Extracting suffixes from the 1st label, which are ' 1',' 2',... '12'
labels=strcat(repmat(newLabelPrefix,Np,1),repmat(suffixes,1,length(newLabelPrefix))); %now put the suffix behind each label

%now find the missing labels for muscles that should be there (existed in
%auc1v02) but not there in auc14v02
misLabels = ~contains(labels,auc14v02.data.labels);
misLabels = labels(misLabels);
% populate the data array with additional values of nan for all of the new labels
newData = nan(size(auc14v02.data.Data,1),length(misLabels));
newDescrip = repmat({'filler for missing EMG parameters, added to support group data EMG analysis'},length(misLabels),1);
auc14v02.data = auc14v02.data.appendData(newData,misLabels,newDescrip);

%now save it
adaptData = auc14v02;
save('X:\Shuqi\YANirsAutomaticityStudy\Data\AUC14\V02\AUC14V02params.mat','adaptData')

%% 2. After EMG data extraciton, now merge the newly extracted data with existing data files
close all; clc; clear all
allDataStruct = load('/Volumes/Research/Shuqi/YANirsAutomaticityStudy/Data/AUCGroupResults/Group21Sub/EMG/AllSessions/DataForReg_Group0_Ind1-Latest.mat');
auc14v02 = load('/Volumes/Research/Shuqi/YANirsAutomaticityStudy/Data/AUC14/V02/Results/EMG/DataForReg_Group0_Ind1-Latest.mat');
auc16v02 = load('/Volumes/Research/Shuqi/YANirsAutomaticityStudy/Data/AUC16/V02/Results/EMG/DataForReg_Group0_Ind1-Latest.mat');

%% 2.1. all data's subIdx was wrong, fix it by removing the visit tag. The subIdx should just be subject ID
allDataStruct.allData.SubIdx = strrep(allDataStruct.allData.SubIdx,'V03','');
allDataStruct.allData_asym.SubIdx = strrep(allDataStruct.allData_asym.SubIdx,'V03','');
allDataStruct.allPracticeData.SubIdx = strrep(allDataStruct.allPracticeData.SubIdx,'V03','');
allDataStruct.allPracticeData_asym.SubIdx = strrep(allDataStruct.allPracticeData_asym.SubIdx,'V03','');

%fix the visitIdx, should be 2 (processed with V02 only hence looks like
%index is 1)
auc14v02.allData.VisitIdx = repmat(2,height(auc14v02.allData),1);
auc14v02.allData_asym.VisitIdx = repmat(2,height(auc14v02.allData_asym),1);

auc16v02.allData.VisitIdx = repmat(2,height(auc16v02.allData),1);
auc16v02.allData_asym.VisitIdx = repmat(2,height(auc16v02.allData_asym),1);

%% 2.2. In the big table, first check if auc14 and 16v02 exists already, if so, remove them
%expected = 0 
sum(ismember(allDataStruct.allData.SubIdx,'AUC16') & ismember(allDataStruct.allData.VisitName,'V02'))
sum(ismember(allDataStruct.allData.SubIdx,'AUC14') & ismember(allDataStruct.allData.VisitName,'V02'))

%expected = 20 muscles*12intervals = 240 
sum(ismember(allDataStruct.allData.SubIdx,'AUC16') & ismember(allDataStruct.allData.VisitName,'V01'))
sum(ismember(allDataStruct.allData.SubIdx,'AUC14') & ismember(allDataStruct.allData.VisitName,'V03'))

%% 2.3. Now append the newly processed data in the end
%should increase by 480 rows
allDataStruct.allData = [allDataStruct.allData; auc14v02.allData; auc16v02.allData];
%should increase by 240 rows
allDataStruct.allData_asym = [allDataStruct.allData_asym; auc14v02.allData_asym; auc16v02.allData_asym];
%should increase by 960*2 = 1920 rows
allDataStruct.allPracticeData = [allDataStruct.allPracticeData; auc14v02.allPracticeData; auc16v02.allPracticeData];
%should increase by 960 rows
allDataStruct.allPracticeData_asym = [allDataStruct.allPracticeData_asym; auc14v02.allPracticeData_asym; auc16v02.allPracticeData_asym];

%% 2.4. Update the subjectsToPlot array, and all VIF
allDataStruct.subjectsToPlotID{2,14} = 'AUC14V02';
allDataStruct.subjectsToPlotID{2,16} = 'AUC16V02';

%The vif extraction seems to have failed for AUC14 and AUC16 so fill those
%with nan
for v = allDataStruct.allvif.Properties.VariableNames
    %display what they are
    v{1}
    auc14v02.allvif{'V02',v{1}}{1}
    auc16v02.allvif{'V02',v{1}}{1}
end

for v = allDataStruct.allvif.Properties.VariableNames
    v{1}
    %fill the allData table with nan.
    allDataStruct.allvif{'V02',v{1}}{1}(:,[14,16],:) = nan;
end

%% 2.5 Save all data
dateStamp = char(datetime);
dateStamp = regexprep(dateStamp, {' ',':'},{'-','-'});

allData = allDataStruct.allData; allData_asym = allDataStruct.allData_asym; 
allPracticeData = allDataStruct.allPracticeData; allPracticeData_asym = allDataStruct.allPracticeData_asym;
allvif = allDataStruct.allvif; subjectsToPlotID = allDataStruct.subjectsToPlotID;
description = allDataStruct.description;
visitNum = allDataStruct.visitNum;

save(['/Volumes/Research/Shuqi/YANirsAutomaticityStudy/Data/AUCGroupResults/Group21Sub/EMG/AllSessions/DataForReg_Group0_Ind1-' dateStamp '.mat'],...
    'allData','allData_asym','allPracticeData','allPracticeData_asym','allvif','subjectsToPlotID','description','visitNum');
save('/Volumes/Research/Shuqi/YANirsAutomaticityStudy/Data/AUCGroupResults/Group21Sub/EMG/AllSessions/DataForReg_Group0_Ind1-Latest.mat',...
    'allData','allData_asym','allPracticeData','allPracticeData_asym','allvif','subjectsToPlotID','description','visitNum');

%% 2.5 Save AUC14 with visitIdx updated
allData = auc16v02.allData; allData_asym = auc16v02.allData_asym; 
allPracticeData = auc16v02.allPracticeData; allPracticeData_asym = auc16v02.allPracticeData_asym;
allvif = auc16v02.allvif; subjectsToPlotID = auc16v02.subjectsToPlotID;
description = auc16v02.description;
visitNum = auc16v02.visitNum;

save(['/Volumes/Research/Shuqi/YANirsAutomaticityStudy/Data/AUC14/V02/Results/EMG/DataForReg_Group0_Ind1-' dateStamp '.mat'],...
    'allData','allData_asym','allPracticeData','allPracticeData_asym','allvif','subjectsToPlotID','description','visitNum');
save('/Volumes/Research/Shuqi/YANirsAutomaticityStudy/Data/AUC14/V02/Results/EMG/DataForReg_Group0_Ind1-Latest.mat',...
    'allData','allData_asym','allPracticeData','allPracticeData_asym','allvif','subjectsToPlotID','description','visitNum');

%% 2.6 Save AUC16 with visitIdx updated
allData = auc14v02.allData; allData_asym = auc14v02.allData_asym; 
allPracticeData = auc14v02.allPracticeData; allPracticeData_asym = auc14v02.allPracticeData_asym;
allvif = auc14v02.allvif; subjectsToPlotID = auc14v02.subjectsToPlotID;
description = auc14v02.description;
visitNum = auc14v02.visitNum;

save(['/Volumes/Research/Shuqi/YANirsAutomaticityStudy/Data/AUC16/V02/Results/EMG/DataForReg_Group0_Ind1-' dateStamp '.mat'],...
    'allData','allData_asym','allPracticeData','allPracticeData_asym','allvif','subjectsToPlotID','description','visitNum');
save('/Volumes/Research/Shuqi/YANirsAutomaticityStudy/Data/AUC16/V02/Results/EMG/DataForReg_Group0_Ind1-Latest.mat',...
    'allData','allData_asym','allPracticeData','allPracticeData_asym','allvif','subjectsToPlotID','description','visitNum');


%% 3. Update the AE and Cos for V02 in the big table
close all; clc; clear all
allDataStruct = load('/Volumes/Research/Shuqi/YANirsAutomaticityStudy/Data/AUCGroupResults/Group21Sub/EMG/EMGV02/Result_AEScalar_CosV02_Group0_Ind1-Latest.mat');
auc14data = load('/Volumes/Research/Shuqi/YANirsAutomaticityStudy/Data/AUC14/V02/Results/EMG/Result_AEScalar_CosV02_Group0_Ind1-Latest.mat');
auc16data = load('/Volumes/Research/Shuqi/YANirsAutomaticityStudy/Data/AUC16/V02/Results/EMG/Result_AEScalar_CosV02_Group0_Ind1-10-Feb-2026-11-09-37-AUC16V02.mat');

%% 3.1. check what we have in the big table first
allDataStruct.AEScalar(:,[14,16],:)
allDataStruct.cosAEWtBaseline(:,[14,16],:)
allDataStruct.allAsymCos{[14,16],:}

%now see what we have in the newly computed data, might still have nan in
%the cosAEWtBaseline from AUC16 since missing posshort but should have data
%elsewhere
auc14data.AEScalar
auc14data.cosAEWtBaseline
auc14data.allAsymCos{:,:}

auc16data.AEScalar
auc16data.cosAEWtBaseline
auc16data.allAsymCos{:,:}

%% 3.2. fill in the data
allDataStruct.AEScalar(:,[16],:) = auc16data.AEScalar;
allDataStruct.cosAEWtBaseline(:,[16],:) = auc16data.cosAEWtBaseline;
allDataStruct.allAsymCos{[16],1} = auc16data.allAsymCos{1};
allDataStruct.allAsymCos{[16],2} = auc16data.allAsymCos{2};

%fill in auc14
allDataStruct.AEScalar(:,[14],:) = auc14data.AEScalar;
allDataStruct.cosAEWtBaseline(:,[14],:) = auc14data.cosAEWtBaseline;
allDataStruct.allAsymCos{[14],1} = auc14data.allAsymCos{1};
allDataStruct.allAsymCos{[14],2} = auc14data.allAsymCos{2};

%% 3.3. Save the data
dateStamp = char(datetime);
dateStamp = regexprep(dateStamp, {' ',':'},{'-','-'});

AEScalar = allDataStruct.AEScalar;
allAsymCos = allDataStruct.allAsymCos;
cosAEWtBaseline = allDataStruct.cosAEWtBaseline;
description = allDataStruct.description;
subjectsToPlotID = allDataStruct.subjectsToPlotID;

save(['/Volumes/Research/Shuqi/YANirsAutomaticityStudy/Data/AUCGroupResults/Group21Sub/EMG/AllSessions/Result_AEScalar_CosV02_Group0_Ind1-' dateStamp '.mat'],...
    'AEScalar','allAsymCos','cosAEWtBaseline','description','subjectsToPlotID');
save('/Volumes/Research/Shuqi/YANirsAutomaticityStudy/Data/AUCGroupResults/Group21Sub/EMG/EMGV02/Result_AEScalar_CosV02_Group0_Ind1-Latest.mat',...
    'AEScalar','allAsymCos','cosAEWtBaseline','description','subjectsToPlotID');

%% TODO: AUC14 all VIF, AEScalar, allAsymCos, cosAEWtBaseline didn't quite work, still nans. not as relevant now so will move on and compute from the data later.

